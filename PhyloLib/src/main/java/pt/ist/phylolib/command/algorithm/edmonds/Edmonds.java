package pt.ist.phylolib.command.algorithm.edmonds;

import pt.ist.phylolib.cli.Option;
import pt.ist.phylolib.cli.Options;
import pt.ist.phylolib.command.algorithm.Algorithm;
import pt.ist.phylolib.data.Context;
import pt.ist.phylolib.data.dataset.Dataset;
import pt.ist.phylolib.data.matrix.Centrality;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.matrix.Scale;
import pt.ist.phylolib.data.tree.Edge;
import pt.ist.phylolib.data.tree.Tree;
import pt.ist.phylolib.exception.MissingInputException;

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
 * turned into numbers of differing loci by multiplying by the number of loci, which needs the profiles. The edges of
 * the tree keep the distances of the matrix.
 */
public final class Edmonds extends Algorithm {

	private static final String TIEBREAK = "edmonds: unknown --tiebreak '%s'; use one of %s";
	private static final String NO_PROFILES = "edmonds --tiebreak or --shortcut needs the profiles (--dataset) to turn "
			+ "proportions into numbers of differing loci";
	private static final String NOT_IN_DATASET = "edmonds: profile '%s' of the matrix is not in the dataset";
	private static final String UNKNOWN_SCALE = "edmonds: the scale of the matrix is unknown, so --tiebreak and "
			+ "--shortcut read its values as numbers of differing loci";
	private static final int NONE = -2;
	private static final int AUTO = -1;

	private Centrality tiebreak;
	private int shortcut = NONE;
	private Dataset dataset;

	private Comparator<EdgeNode> comparator;
	private BinomialHeap[] queues;
	private DisjointSet weaklyConnected;
	private WeightedDisjointSet stronglyConnected;
	private LinkedList<Integer> roots;
	private Forest forest;
	private EdgeNode[] inEdgeNode;
	private List<List<EdgeNode>> edgeNodeCycle;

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
		double loci = loci(matrix);

		// identical profiles are handled as one, the first of them
		int[] representative = representatives(matrix);
		List<Integer> distinct = new ArrayList<>();
		int[] index = new int[n];
		for (int i = 0; i < n; i++)
			if (representative[i] == i) {
				index[i] = distinct.size();
				distinct.add(i);
			}
		int m = distinct.size();
		int[] copies = new int[m];
		for (int i = 0; i < n; i++)
			copies[index[representative[i]]]++;

		// distances as numbers of differing loci, from profile a to the reference profile b
		double[][] d = new double[m][m];
		for (int a = 0; a < m; a++)
			for (int b = 0; b < m; b++)
				d[a][b] = a == b ? 0 : loci(matrix.distance(distinct.get(a), distinct.get(b)) * loci);
		double[] weights = (tiebreak != null ? tiebreak : Centrality.EBURST).weights(d, copies);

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
			exact(new Matrix(false, names, values)).edges().forEach(edge -> edges.add(
					edge(matrix, distinct.get(kept.get(edge.from())), distinct.get(kept.get(edge.to())))));
		}
		for (int[] link : links)
			edges.add(edge(matrix, distinct.get(link[0]), distinct.get(link[1])));
		for (int i = 0; i < n; i++)
			if (representative[i] != i)
				edges.add(edge(matrix, representative[i], i));
		return new Tree(ids, edges);
	}

	private static Edge edge(Matrix matrix, int from, int to) {
		return new Edge(from, to, matrix.distance(from, to));
	}

	/**
	 * Gets the number that turns a distance of the matrix into a number of differing loci: the number of loci for
	 * proportions, 1 otherwise.
	 */
	private double loci(Matrix matrix) {
		if (matrix.kind().scale() != Scale.PROPORTION)
			return 1;
		if (dataset == null)
			throw new IllegalArgumentException(NO_PROFILES);
		return dataset.profile(0).size();
	}

	/**
	 * Rounds away the error of floating point arithmetic in a number of differing loci, such as 2.9999999999999996
	 * for 3, so that cutting or rounding it gives the same whole number as computing it exactly.
	 */
	private static double loci(double value) {
		double whole = Math.rint(value);
		return Math.abs(value - whole) <= 1e-9 * Math.max(1, Math.abs(value)) ? whole : value;
	}

	/**
	 * Gets, for each profile, the first profile identical to it, itself if there is none before it. Profiles are
	 * compared call by call when the profiles are known, and otherwise are identical when their distance is 0 both
	 * ways.
	 */
	private int[] representatives(Matrix matrix) {
		int n = matrix.size();
		int[] representative = new int[n];
		if (dataset != null) {
			Map<String, Integer> profiles = new HashMap<>();
			for (int i = 0; i < dataset.size(); i++)
				profiles.put(dataset.profile(i).id(), i);
			Map<List<Integer>, Integer> first = new HashMap<>();
			for (int i = 0; i < n; i++) {
				Integer p = profiles.get(matrix.ids()[i]);
				if (p == null)
					throw new IllegalArgumentException(String.format(NOT_IN_DATASET, matrix.ids()[i]));
				List<Integer> calls = new ArrayList<>();
				for (int l = 0; l < dataset.profile(p).size(); l++)
					calls.add(dataset.profile(p).locus(l));
				Integer earlier = first.putIfAbsent(calls, i);
				representative[i] = earlier == null ? i : earlier;
			}
			return representative;
		}
		List<Integer> distinct = new ArrayList<>();
		for (int i = 0; i < n; i++) {
			representative[i] = i;
			for (int r : distinct)
				if (matrix.distance(i, r) == 0 && matrix.distance(r, i) == 0) {
					representative[i] = r;
					break;
				}
			if (representative[i] == i)
				distinct.add(i);
		}
		return representative;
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
			EdgeNode min = getMinEdgeNode(root);
			if (min == null)
				continue;
			processCameriniForest(min, root);
			int u = min.getEdge().from();
			int v = min.getEdge().to();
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
		this.comparator = Comparator.comparing(EdgeNode::getEdge, Comparator.comparingDouble(this::getAdjustedWeight)
				.thenComparingInt(i -> Integer.min(i.from(), i.to()))
				.thenComparingInt(i -> Integer.max(i.from(), i.to())));
		this.stronglyConnected = new WeightedDisjointSet(size);
		this.weaklyConnected = new DisjointSet(size);
		this.queues = new BinomialHeap[size];
		this.inEdgeNode = new EdgeNode[size];
		this.forest = new Forest(size);
		this.roots = new LinkedList<>();
		this.edgeNodeCycle = new ArrayList<>(size);
		for (int i = 0; i < size; i++) {
			this.roots.add(i);
			this.queues[i] = new BinomialHeap(this.comparator);
			this.edgeNodeCycle.add(i, null);
		}
		for (int i = 0; i < size; i++) {
			for (int j = 0; j < size; j++)
				if (i != j)
					queues[j].push(new EdgeNode(new Edge(i, j, matrix.distance(i, j))));
		}
	}

	private void contract(int u, int v, int root, EdgeNode min) {
		List<Integer> contractionSet = new ArrayList<>();
		contractionSet.add(stronglyConnected.findSet(v));
		List<EdgeNode> nodes = new ArrayList<>();
		nodes.add(min);
		Map<Integer, EdgeNode> map = new HashMap<>();
		map.put(stronglyConnected.findSet(v), min);
		inEdgeNode[root] = null;
		for (int i = stronglyConnected.findSet(u); inEdgeNode[i] != null; i = stronglyConnected
				.findSet(inEdgeNode[i].getEdge().from())) {
			map.put(i, inEdgeNode[i]);
			nodes.add(inEdgeNode[i]);
			contractionSet.add(i);
		}
		Edge edge = Collections.max(nodes, comparator).getEdge();
		int dst = stronglyConnected.findSet(edge.to());
		double max = getAdjustedWeight(edge);
		for (Integer node : contractionSet)
			stronglyConnected.addWeight(node, max - getAdjustedWeight(map.get(node).getEdge()));
		for (EdgeNode node : nodes)
			stronglyConnected.unionSet(node.getEdge().from(), node.getEdge().to());
		int rep = stronglyConnected.findSet(edge.to());
		roots.add(0, rep);
		performHeapUnion(rep, contractionSet);
		forest.updateMax(rep, dst);
		edgeNodeCycle.set(rep, nodes);
	}

	private void performHeapUnion(int rep, List<Integer> contractionSet) {
		BinomialHeap heap = queues[rep];
		for (Integer node : contractionSet)
			if (rep != node)
				heap.union(queues[node]);
	}

	private EdgeNode getMinEdgeNode(int root) {
		BinomialHeap pq = queues[root];
		if (pq.isEmpty()) {
			forest.addEntryToRset(root);
			return null;
		}
		EdgeNode minEdgeNode = pq.pop();
		Edge min = minEdgeNode.getEdge();
		while (!pq.isEmpty() && stronglyConnected.sameSet(min.from(), min.to())) {
			minEdgeNode = pq.pop();
			min = minEdgeNode.getEdge();
		}
		if (stronglyConnected.sameSet(min.from(), min.to())) {
			forest.addEntryToRset(root);
			return null;
		}
		return minEdgeNode;
	}

	private void processCameriniForest(EdgeNode minEdgeNode, int root) {
		forest.add(minEdgeNode);
		if (edgeNodeCycle.get(root) == null)
			forest.addPi(root, minEdgeNode);
		else
			for (EdgeNode node : edgeNodeCycle.get(root)) {
				node.setParent(minEdgeNode);
				minEdgeNode.addChild(node);
			}
	}

	private double getAdjustedWeight(Edge edge) {
		return edge.distance() + stronglyConnected.findWeight(edge.to());
	}

}
