package pt.ist.phylolib.command.algorithm.edmonds;

import pt.ist.phylolib.data.tree.Edge;

import java.util.Arrays;

/**
 * The edges of a complete directed graph, with the nodes of the Camerini forest that Edmonds' algorithm builds over
 * them, kept in arrays indexed by the number of each edge so that they take little memory. The edges from vertex
 * {@code i} come in order of their target, skipping {@code i}: edge {@code i(n - 1) + j}, or {@code + j - 1} when
 * {@code j > i}, goes from {@code i} to {@code j}. A node has a weight, a parent, whether it was removed while the
 * forest is expanded, and its children, in the order in which they were added.
 */
final class EdgeNodes {

	static final int NONE = -1;

	private final int vertices;
	private final double[] weight;
	private final int[] parent;
	private final boolean[] removed;
	private final int[] firstChild;
	private final int[] lastChild;
	private final int[] nextSibling;
	private final boolean[] child;

	/**
	 * Creates the edges of a complete directed graph, without weights.
	 *
	 * @param vertices the number of vertices
	 * @throws IllegalArgumentException if there are too many edges to number
	 */
	EdgeNodes(int vertices) {
		long edges = (long) vertices * (vertices - 1);
		if (edges > Integer.MAX_VALUE - 8)
			throw new IllegalArgumentException(String.format("edmonds handles at most 46 340 profiles, but got %d",
					vertices));
		int m = (int) Math.max(edges, 0);
		this.vertices = vertices;
		this.weight = new double[m];
		this.parent = new int[m];
		this.removed = new boolean[m];
		this.firstChild = new int[m];
		this.lastChild = new int[m];
		this.nextSibling = new int[m];
		this.child = new boolean[m];
		Arrays.fill(parent, NONE);
		Arrays.fill(firstChild, NONE);
		Arrays.fill(lastChild, NONE);
		Arrays.fill(nextSibling, NONE);
	}

	/**
	 * Gets the number of the edge from one vertex to another.
	 */
	int edge(int from, int to) {
		return from * (vertices - 1) + (to < from ? to : to - 1);
	}

	int from(int edge) {
		return edge / (vertices - 1);
	}

	int to(int edge) {
		int from = from(edge);
		int to = edge - from * (vertices - 1);
		return to < from ? to : to + 1;
	}

	double weight(int edge) {
		return weight[edge];
	}

	void weight(int edge, double value) {
		weight[edge] = value;
	}

	/**
	 * Gets an edge as an edge of a tree.
	 */
	Edge asEdge(int edge) {
		return new Edge(from(edge), to(edge), weight[edge]);
	}

	boolean isRoot(int node) {
		return parent[node] == NONE;
	}

	int parent(int node) {
		return parent[node];
	}

	void parent(int node, int value) {
		parent[node] = value;
	}

	boolean removed(int node) {
		return removed[node];
	}

	void remove(int node) {
		removed[node] = true;
	}

	/**
	 * Adds a child to a node, after its other children.
	 *
	 * @throws IllegalStateException if the child is already the child of a node
	 */
	void addChild(int node, int value) {
		if (child[value])
			throw new IllegalStateException("A node of the Camerini forest is already the child of another.");
		child[value] = true;
		if (firstChild[node] == NONE)
			firstChild[node] = value;
		else
			nextSibling[lastChild[node]] = value;
		lastChild[node] = value;
	}

	int firstChild(int node) {
		return firstChild[node];
	}

	int nextSibling(int node) {
		return nextSibling[node];
	}

}
