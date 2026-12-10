package net.phyloviz.phylolib.command.algorithm.edmonds;

import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.command.algorithm.Algorithm;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.matrix.Centrality;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.MatrixStoragePlanner;
import net.phyloviz.phylolib.data.matrix.SchemeDistances;
import net.phyloviz.phylolib.data.matrix.Scale;
import net.phyloviz.phylolib.data.tree.Edge;
import net.phyloviz.phylolib.data.tree.Tree;
import net.phyloviz.phylolib.exception.MissingInputException;

import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.*;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a
 * {@link Matrix distance matrix} using the Edmonds algorithm.
 * <p>
 * By default this is the exact minimum spanning arborescence of the matrix. Two options prepare the matrix first as
 * GrapeTree's MSTree V2 does (Zhou et al., 2018; {@code methods._asymmetric} in {@code grapetree/module/MSTrees.py}):
 * <ul>
 *     <li>{@code --tiebreak=eburst|harmonic} ranks the profiles by {@link Centrality centrality}, rounds each distance
 *     to a whole number of differing loci and adds the weight of the source profile, so that among edges of the same
 *     rounded length the one from the more central profile is chosen;</li>
 *     <li>{@code --shortcut=n|auto} first attaches each profile directly to the more central profile, within n
 *     differing loci, that minimises distance plus weight, and leaves it out of the arborescence
 *     ({@code shortcut_links}); {@code auto} is 2, 5, 10 or 20 for fewer than 3000, 10000, 30000 or more profiles.</li>
 * </ul>
 * With either option, identical profiles are handled as one and attached to it afterwards with branches of length 0,
 * as GrapeTree does ({@code nonredundant}). Distances that are proportions, such as those of {@code asymmetric}, are
 * turned into numbers of differing loci by multiplying by the number of loci, which needs the profiles.
 * <p>
 * With either option, the branches of the tree carry the lengths with which MSTree V2 builds it, in the scale of the
 * matrix: for an edge of the arborescence, its distance after the shortcuts, rounded to a whole number of loci, and 1
 * less when GrapeTree's way of passing it to its Edmonds program takes it below that ({@link #edmondsLength}); for a
 * shortcut, the whole part of its distance plus the weight of its source. GrapeTree never shows these lengths, but its
 * branch recrafting starts from them, and so does {@code optimization lbr}; {@code lengths} gives the branches their
 * final lengths. Without the options, the branches carry the distances of the matrix.
 */
public final class Edmonds extends Algorithm {

	private static final String TIEBREAK = "edmonds: unknown --tiebreak '%s'; use one of %s";
	private static final String UNKNOWN_SCALE = "edmonds: the scale of the matrix is unknown, so --tiebreak and "
			+ "--shortcut read its values as numbers of differing loci";
	/**
	 * The bytes kept for each ordered pair of profiles: its adjusted weight, 8 bytes, and, when it enters a contracted
	 * cycle, its number in the list of edges into the cycle, 4 bytes.
	 */
	private static final long PAIR_BYTES = 12;

	private static final int NONE = -2;
	private static final int AUTO = -1;

	private boolean preparesForPlan;
	private Centrality tiebreak;
	private int shortcut = NONE;
	private Dataset dataset;

	private EdgeNodes nodes;
	private DisjointSet weaklyConnected;
	private DisjointSet stronglyConnected;
	private static final int[] EMPTY = {};

	private int[][] inEdges;
	private int[] slot;
	private int[] stamp;
	private int round;
	private LinkedList<Integer> roots;
	private Forest forest;
	private int[] inEdgeNode;
	private List<List<Integer>> edgeNodeCycle;

	@Override
	public void init(Context context, Options options) throws MissingInputException {
		String name = options.remove(Option.TIEBREAK);
		if (name != null && (tiebreak = Centrality.get(name)) == null)
			throw new IllegalArgumentException(String.format(TIEBREAK, name, Centrality.names()));
		String limit = options.remove(Option.SHORTCUT);
		if (limit != null)
			shortcut = limit.equals("auto") ? AUTO : Integer.parseInt(limit);
		if (prepares())
			try {
				dataset = context.getDataset(options);
			} catch (MissingInputException exception) {
				dataset = null; // a matrix of counts does not need the profiles
			}
	}

	@Override
	public List<String> warnings(Matrix matrix) {
		return prepares() && matrix.kind().scale() == Scale.UNKNOWN ? List.of(UNKNOWN_SCALE) : List.of();
	}

	/**
	 * Edmonds' algorithm copies the distances into its own table of weights, reading each pair as it does, so it does
	 * not need them stored.
	 */
	@Override
	public boolean storesDistances() {
		return false;
	}

	/**
	 * Notes, before the matrix is planned, whether the distances are prepared as MSTree V2 does, which changes the
	 * memory needed; the options are read again, and checked, when this algorithm is initialized.
	 */
	@Override
	public void configureRequiredDistanceScope(Options options) {
		preparesForPlan = options.get(Option.TIEBREAK) != null || options.get(Option.SHORTCUT) != null;
	}

	/**
	 * Estimates the memory besides the matrix. Exact Edmonds keeps, for every ordered pair of profiles, the weight of
	 * its edge and, at most, its number in a list. Prepared as MSTree V2 does, the distances are copied, n by n, a few
	 * times, and the weights are kept for the pairs of the distinct profiles left after the shortcuts only, which are
	 * not known before the distances are read and are not counted.
	 */
	@Override
	public long memory(int size, int loci) {
		return preparesForPlan ? MatrixStoragePlanner.square(size, 3L * Double.BYTES)
				: MatrixStoragePlanner.square(size, PAIR_BYTES);
	}

	@Override
	protected Tree processImpl(Matrix matrix) {
		return prepares() ? prepared(matrix) : exact(matrix);
	}

	private boolean prepares() {
		return tiebreak != null || shortcut != NONE;
	}

	/**
	 * Builds the tree from the matrix prepared as MSTree V2 does; see the class description.
	 */
	private Tree prepared(Matrix matrix) {
		int n = matrix.size();
		String[] ids = matrix.ids();
		SchemeDistances scheme = new SchemeDistances(matrix, dataset, "edmonds");
		int[] representative = scheme.representatives();
		List<Integer> distinct = scheme.distinct();
		int m = distinct.size();
		int[] copies = scheme.copies();
		// distances as numbers of differing loci, from profile a to the reference profile b
		double[][] d = scheme.distances();
		double[] weights = (tiebreak != null ? tiebreak : Centrality.EBURST).weights(d, copies);
		// GrapeTree keeps harmonic weights, and the sums made with them, in single precision
		boolean single = tiebreak == Centrality.HARMONIC;

		// shortcuts: each attached profile leaves the arborescence and its source takes over its outgoing edges
		List<int[]> links = new ArrayList<>();
		boolean[] attached = new boolean[m];
		double[][] e = d;
		if (shortcut != NONE) {
			links = shortcuts(d, weights, shortcut == AUTO ? auto(m) : shortcut);
			e = new double[m][];
			for (int a = 0; a < m; a++)
				e[a] = d[a].clone();
			for (int[] link : links) {
				for (int x = 0; x < m; x++)
					if (e[link[0]][x] > e[link[1]][x])
						e[link[0]][x] = e[link[1]][x];
				attached[link[1]] = true;
			}
		}

		List<Edge> edges = new ArrayList<>();
		List<Integer> kept = new ArrayList<>();
		for (int a = 0; a < m; a++)
			if (!attached[a])
				kept.add(a);
		if (kept.size() > 1) {
			int k = kept.size();
			double[][] values = new double[k][k];
			String[] names = new String[k];
			for (int a = 0; a < k; a++) {
				names[a] = ids[distinct.get(kept.get(a))];
				for (int b = 0; b < k; b++) {
					double value = e[kept.get(a)][kept.get(b)];
					values[a][b] = a == b ? 0 : tiebreak != null ? Math.rint(value) + weights[kept.get(a)] : value;
				}
			}
			double[][] built = e;
			exact(new Matrix(false, names, values)).edges().forEach(edge -> {
				int a = kept.get(edge.from()), b = kept.get(edge.to());
				double length = tiebreak != null ? edmondsLength(Math.rint((float) built[a][b]), weights[a], single)
						: built[a][b];
				edges.add(new Edge(distinct.get(a), distinct.get(b), length / scheme.factor()));
			});
		}
		for (int[] link : links)
			edges.add(new Edge(distinct.get(link[0]), distinct.get(link[1]),
					shortcutLength(d[link[0]][link[1]], weights[link[0]], single) / scheme.factor()));
		for (int i = 0; i < n; i++)
			if (representative[i] != i)
				edges.add(edge(matrix, representative[i], i));
		return new Tree(ids, edges);
	}

	/**
	 * Gets the length that GrapeTree's MSTree V2 gives an edge of its Edmonds tree, from the rounded distance and the
	 * weight of the source ({@code methods._asymmetric}): it writes {@code round(d) + weight + 0.999995} with five
	 * decimals to a file for its Edmonds program, which reads it in single precision and prints it with six significant
	 * digits, and then takes the whole part less 1. This is round(d), except that it is 1 less for the edges from the
	 * most central profile, whose weight is 0, unless the sum was rounded up on the way.
	 */
	static double edmondsLength(double rounded, double weight, boolean single) {
		double sum = single ? (float) ((float) ((float) rounded + (float) weight) + (float) (1 - 0.000005))
				: rounded + weight + (1 - 0.000005);
		String written = new BigDecimal(sum).setScale(5, RoundingMode.HALF_EVEN).toPlainString();
		float read = (float) Double.parseDouble(written);
		double printed = new BigDecimal(read).round(new MathContext(6, RoundingMode.HALF_EVEN)).doubleValue();
		return (long) printed - 1;
	}

	/**
	 * Gets the length that GrapeTree's MSTree V2 gives a shortcut: the whole part of the distance plus the weight of
	 * the source ({@code shortcut_links}).
	 */
	static double shortcutLength(double distance, double weight, boolean single) {
		return (long) (single ? (float) ((float) distance + (float) weight) : (float) distance + weight);
	}

	private static Edge edge(Matrix matrix, int from, int to) {
		return new Edge(from, to, matrix.distance(from, to));
	}

	/**
	 * Attaches each profile to the more central profile within the limit that minimises distance plus weight, as
	 * GrapeTree's {@code shortcut_links}.
	 *
	 * @return the links, each as {source, target}
	 */
	private static List<int[]> shortcuts(double[][] d, double[] weights, int limit) {
		List<int[]> links = new ArrayList<>();
		for (int t = 0; t < d.length; t++) {
			int best = -1;
			double score = Double.POSITIVE_INFINITY;
			for (int s = 0; s < d.length; s++)
				if (d[s][t] < limit + 1 && weights[s] < weights[t] && d[s][t] + weights[s] < score) {
					best = s;
					score = d[s][t] + weights[s];
				}
			if (best >= 0)
				links.add(new int[] { best, t });
		}
		return links;
	}

	private static int auto(int profiles) {
		return profiles < 3000 ? 2 : profiles < 10000 ? 5 : profiles < 30000 ? 10 : 20;
	}

	/**
	 * Builds the exact minimum spanning arborescence of the matrix, with Tarjan's (1977) version of Edmonds' algorithm
	 * for dense graphs and Camerini et al.'s (1979) forest to expand the cycles. The graph is complete, so each vertex,
	 * and each contracted cycle, keeps the edges into it in an array, with their weights adjusted for the cycles they
	 * enter, and the lightest is found by going through the array: about n² steps in all, instead of the n² log n of
	 * mergeable heaps. When a cycle is contracted, the arrays of its vertices are merged, keeping from each source
	 * only the edge that comes first. Edges come in order of adjusted weight, then of their smaller end, then of their
	 * larger end, so the edge chosen at each step, and the tree, do not depend on the order of the arrays.
	 */
	private Tree exact(Matrix matrix) {
		init(matrix);
		while (!roots.isEmpty()) {
			int root = roots.pop();
			int min = getMinEdgeNode(root);
			if (min == EdgeNodes.NONE)
				continue;
			processCameriniForest(min, root);
			int u = nodes.from(min);
			int v = nodes.to(min);
			if (weaklyConnected.findSet(u) != weaklyConnected.findSet(v)) {
				inEdgeNode[root] = min;
				weaklyConnected.unionSet(u, v);
			} else
				contract(u, root, min);
		}
		return forest.expansion(matrix);
	}

	private void init(Matrix matrix) {
		int size = matrix.size();
		this.nodes = new EdgeNodes(matrix);
		this.stronglyConnected = new DisjointSet(size);
		this.weaklyConnected = new DisjointSet(size);
		this.inEdgeNode = new int[size];
		this.forest = new Forest(size, nodes);
		this.roots = new LinkedList<>();
		this.edgeNodeCycle = new ArrayList<>(size);
		this.inEdges = new int[size][];
		this.slot = new int[size + 1];
		this.stamp = new int[size + 1];
		for (int i = 0; i < size; i++) {
			this.roots.add(i);
			this.inEdgeNode[i] = EdgeNodes.NONE;
			this.edgeNodeCycle.add(i, null);
		}
	}

	/**
	 * Gets the number of edges into a vertex or contracted cycle.
	 */
	private int inCount(int vertex) {
		return inEdges[vertex] == null ? nodes.vertices() - 1 : inEdges[vertex].length;
	}

	/**
	 * Gets an edge into a vertex or contracted cycle: until a vertex enters a cycle, its edges are the n - 1 edges
	 * into it, numbered together, and are not listed.
	 */
	private int inEdge(int vertex, int k) {
		return inEdges[vertex] == null ? nodes.first(vertex) + k : inEdges[vertex][k];
	}

	/**
	 * Compares two edges by adjusted weight, then by their smaller end, then by their larger end.
	 */
	private int compare(int a, int b) {
		int comparison = Double.compare(nodes.weight(a), nodes.weight(b));
		if (comparison != 0)
			return comparison;
		int fa = nodes.from(a), ta = nodes.to(a), fb = nodes.from(b), tb = nodes.to(b);
		comparison = Integer.compare(Math.min(fa, ta), Math.min(fb, tb));
		if (comparison != 0)
			return comparison;
		return Integer.compare(Math.max(fa, ta), Math.max(fb, tb));
	}

	private void contract(int u, int root, int min) {
		List<Integer> contractionSet = new ArrayList<>();
		contractionSet.add(root);
		List<Integer> cycle = new ArrayList<>();
		cycle.add(min);
		List<Double> weights = new ArrayList<>();
		weights.add(nodes.weight(min));
		inEdgeNode[root] = EdgeNodes.NONE;
		for (int i = stronglyConnected.findSet(u); inEdgeNode[i] != EdgeNodes.NONE; i = stronglyConnected
				.findSet(nodes.from(inEdgeNode[i]))) {
			cycle.add(inEdgeNode[i]);
			weights.add(nodes.weight(inEdgeNode[i]));
			contractionSet.add(i);
		}
		// the first of the heaviest
		int edge = cycle.get(0);
		double max = weights.get(0);
		for (int k = 1; k < cycle.size(); k++)
			if (compare(cycle.get(k), edge) > 0) {
				edge = cycle.get(k);
				max = weights.get(k);
			}
		int dst = stronglyConnected.findSet(nodes.to(edge));
		for (int node : cycle)
			stronglyConnected.unionSet(nodes.from(node), nodes.to(node));
		int rep = stronglyConnected.findSet(nodes.to(edge));
		roots.add(0, rep);
		merge(rep, contractionSet, weights, max);
		forest.updateMax(rep, dst);
		edgeNodeCycle.set(rep, cycle);
	}

	/**
	 * Merges the edges into the vertices of a cycle into the edges into the cycle: each edge's weight is raised by
	 * the weight of the heaviest edge of the cycle less that of the cycle's edge into the same vertex, edges from
	 * inside the cycle are dropped, and of the edges from the same source only the first is kept.
	 */
	private void merge(int rep, List<Integer> members, List<Double> chosenWeights, double max) {
		int total = 0;
		for (int member : members)
			total += inCount(member);
		int[] edges = new int[total];
		int count = 0;
		int mark = ++round;
		for (int k = 0; k < members.size(); k++) {
			int member = members.get(k);
			double raise = max - chosenWeights.get(k);
			for (int e = 0, n = inCount(member); e < n; e++) {
				int edge = inEdge(member, e);
				int source = stronglyConnected.findSet(nodes.from(edge));
				if (source == rep)
					continue;
				nodes.raise(edge, raise);
				if (stamp[source] != mark) {
					stamp[source] = mark;
					slot[source] = count;
					edges[count++] = edge;
				} else if (compare(edge, edges[slot[source]]) < 0)
					edges[slot[source]] = edge;
			}
			inEdges[member] = EMPTY;
		}
		inEdges[rep] = Arrays.copyOf(edges, count);
	}

	private int getMinEdgeNode(int root) {
		int n = inCount(root);
		if (n == 0) {
			forest.addEntryToRset(root);
			return EdgeNodes.NONE;
		}
		int min = inEdge(root, 0);
		double weight = nodes.weight(min);
		for (int e = 1; e < n; e++) {
			int edge = inEdge(root, e);
			double w = nodes.weight(edge);
			if (w < weight || !(w > weight) && compare(edge, min) < 0) {
				min = edge;
				weight = w;
			}
		}
		return min;
	}

	private void processCameriniForest(int min, int root) {
		forest.add(min);
		if (edgeNodeCycle.get(root) == null)
			forest.addPi(root, min);
		else
			for (int node : edgeNodeCycle.get(root)) {
				nodes.parent(node, min);
				nodes.addChild(min, node);
			}
	}

}
