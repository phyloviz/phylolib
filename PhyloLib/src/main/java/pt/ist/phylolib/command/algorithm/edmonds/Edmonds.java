package pt.ist.phylolib.command.algorithm.edmonds;

import pt.ist.phylolib.cli.Option;
import pt.ist.phylolib.cli.Options;
import pt.ist.phylolib.command.algorithm.Algorithm;
import pt.ist.phylolib.data.Context;
import pt.ist.phylolib.data.dataset.Dataset;
import pt.ist.phylolib.data.matrix.Centrality;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.matrix.MatrixStoragePlanner;
import pt.ist.phylolib.data.matrix.SchemeDistances;
import pt.ist.phylolib.data.matrix.Scale;
import pt.ist.phylolib.data.tree.Edge;
import pt.ist.phylolib.data.tree.Tree;
import pt.ist.phylolib.exception.MissingInputException;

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
	 * The bytes kept for each ordered pair of profiles: its weight and the fields of its node in the Camerini forest
	 * and in a binomial heap, 35 bytes, and its slot in the forest's hash table, up to 8.
	 */
	private static final long PAIR_BYTES = 44;

	private static final int NONE = -2;
	private static final int AUTO = -1;

	private boolean preparesForPlan;
	private Centrality tiebreak;
	private int shortcut = NONE;
	private Dataset dataset;

	private EdgeNodes nodes;
	private BinomialHeaps.Order order;
	private BinomialHeaps queues;
	private DisjointSet weaklyConnected;
	private WeightedDisjointSet stronglyConnected;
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
	 * Edmonds' algorithm copies the distances into its own tables and queues, reading each pair as it does, so it does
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
	 * Estimates the memory besides the matrix. Exact Edmonds keeps, for every ordered pair of profiles, an edge in a
	 * queue with its node. Prepared as MSTree V2 does, the distances are copied, n by n, a few times, and the queues
	 * hold the pairs of the distinct profiles left after the shortcuts only, which are not known before the distances
	 * are read and are not counted.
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
	 * Builds the exact minimum spanning arborescence of the matrix.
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
				contract(u, v, root, min);
		}
		return forest.expansion(matrix);
	}

	private void init(Matrix matrix) {
		int size = matrix.size();
		this.nodes = new EdgeNodes(size);
		// by adjusted weight, then by the smaller and the larger end
		this.order = (a, b) -> {
			int comparison = Double.compare(getAdjustedWeight(a), getAdjustedWeight(b));
			if (comparison != 0)
				return comparison;
			comparison = Integer.compare(Integer.min(nodes.from(a), nodes.to(a)), Integer.min(nodes.from(b), nodes.to(b)));
			if (comparison != 0)
				return comparison;
			return Integer.compare(Integer.max(nodes.from(a), nodes.to(a)), Integer.max(nodes.from(b), nodes.to(b)));
		};
		this.stronglyConnected = new WeightedDisjointSet(size);
		this.weaklyConnected = new DisjointSet(size);
		this.queues = new BinomialHeaps(size, (int) Math.max(0, (long) size * (size - 1)), order);
		this.inEdgeNode = new int[size];
		this.forest = new Forest(size, nodes);
		this.roots = new LinkedList<>();
		this.edgeNodeCycle = new ArrayList<>(size);
		for (int i = 0; i < size; i++) {
			this.roots.add(i);
			this.inEdgeNode[i] = EdgeNodes.NONE;
			this.edgeNodeCycle.add(i, null);
		}
		for (int i = 0; i < size; i++) {
			for (int j = 0; j < size; j++)
				if (i != j) {
					int edge = nodes.edge(i, j);
					nodes.weight(edge, matrix.distance(i, j));
					queues.push(j, edge);
				}
		}
	}

	private void contract(int u, int v, int root, int min) {
		List<Integer> contractionSet = new ArrayList<>();
		contractionSet.add(stronglyConnected.findSet(v));
		List<Integer> cycle = new ArrayList<>();
		cycle.add(min);
		Map<Integer, Integer> map = new HashMap<>();
		map.put(stronglyConnected.findSet(v), min);
		inEdgeNode[root] = EdgeNodes.NONE;
		for (int i = stronglyConnected.findSet(u); inEdgeNode[i] != EdgeNodes.NONE; i = stronglyConnected
				.findSet(nodes.from(inEdgeNode[i]))) {
			map.put(i, inEdgeNode[i]);
			cycle.add(inEdgeNode[i]);
			contractionSet.add(i);
		}
		// the first of the largest, as Collections.max
		int edge = cycle.get(0);
		for (int node : cycle)
			if (order.compare(node, edge) > 0)
				edge = node;
		int dst = stronglyConnected.findSet(nodes.to(edge));
		double max = getAdjustedWeight(edge);
		for (Integer node : contractionSet)
			stronglyConnected.addWeight(node, max - getAdjustedWeight(map.get(node)));
		for (int node : cycle)
			stronglyConnected.unionSet(nodes.from(node), nodes.to(node));
		int rep = stronglyConnected.findSet(nodes.to(edge));
		roots.add(0, rep);
		performHeapUnion(rep, contractionSet);
		forest.updateMax(rep, dst);
		edgeNodeCycle.set(rep, cycle);
	}

	private void performHeapUnion(int rep, List<Integer> contractionSet) {
		for (Integer node : contractionSet)
			if (rep != node)
				queues.union(rep, node);
	}

	private int getMinEdgeNode(int root) {
		if (queues.isEmpty(root)) {
			forest.addEntryToRset(root);
			return EdgeNodes.NONE;
		}
		int min = queues.pop(root);
		while (!queues.isEmpty(root) && stronglyConnected.sameSet(nodes.from(min), nodes.to(min)))
			min = queues.pop(root);
		if (stronglyConnected.sameSet(nodes.from(min), nodes.to(min))) {
			forest.addEntryToRset(root);
			return EdgeNodes.NONE;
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

	private double getAdjustedWeight(int edge) {
		return nodes.weight(edge) + stronglyConnected.findWeight(nodes.to(edge));
	}


}
