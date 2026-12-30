package net.phyloviz.phylolib.command.algorithm.edmonds;

import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.tree.Edge;

import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;

/**
 * The edges of the complete directed graph of a matrix, with the nodes of the Camerini forest that Edmonds' algorithm
 * builds over them, kept in arrays indexed by the number of each edge so that they take little memory. The edges into
 * vertex {@code j} come together, in order of their source, skipping {@code j}: edge {@code j(n - 1) + i}, or
 * {@code + i - 1} when {@code i > j}, goes from {@code i} to {@code j}. Every edge has a weight, which starts as the
 * distance of the matrix and is raised as the edge enters contracted cycles. Only the edges that enter the forest, at
 * most 2n, are nodes: each has a parent, whether it was removed while the forest is expanded, and its children, in the
 * order in which they were added.
 */
final class EdgeNodes {

	static final int NONE = -1;

	private final Matrix matrix;
	private final int vertices;
	private final double[] weight;
	// the nodes of the forest, at most 2n, by their place in the arrays below
	private final Map<Integer, Integer> place = new HashMap<>();
	private int[] parent = new int[16];
	private boolean[] removed = new boolean[16];
	private int[] firstChild = new int[16];
	private int[] lastChild = new int[16];
	private int[] nextSibling = new int[16];
	private boolean[] child = new boolean[16];

	/**
	 * Creates the edges of the complete directed graph of a matrix, each weighing its distance.
	 *
	 * @param matrix the matrix
	 * @throws IllegalArgumentException if there are too many edges to number
	 */
	EdgeNodes(Matrix matrix) {
		int vertices = matrix.size();
		long edges = (long) vertices * (vertices - 1);
		if (edges > Integer.MAX_VALUE - 8)
			throw new IllegalArgumentException(String.format("edmonds handles at most 46 340 profiles, but got %d",
					vertices));
		this.vertices = vertices;
		this.weight = new double[(int) Math.max(edges, 0)];
		this.matrix = matrix;
		// read by rows, as the earlier versions did, so that a distance that cannot be computed is met at the same pair
		for (int i = 0; i < vertices; i++)
			for (int j = 0; j < vertices; j++)
				if (i != j)
					weight[j * (vertices - 1) + (i < j ? i : i - 1)] = matrix.distance(i, j);
	}

	/**
	 * Gets the number of the first edge into a vertex; the edges into it are this and the next n - 2.
	 */
	int first(int to) {
		return to * (vertices - 1);
	}

	int vertices() {
		return vertices;
	}

	int to(int edge) {
		return edge / (vertices - 1);
	}

	int from(int edge) {
		int to = to(edge);
		int from = edge - to * (vertices - 1);
		return from < to ? from : from + 1;
	}

	double weight(int edge) {
		return weight[edge];
	}

	void raise(int edge, double amount) {
		weight[edge] += amount;
	}

	/**
	 * Gets an edge as an edge of a tree, with the distance of the matrix.
	 */
	Edge asEdge(int edge) {
		int from = from(edge), to = to(edge);
		return new Edge(from, to, matrix.distance(from, to));
	}

	/**
	 * Gets the place of a node of the forest, making room for it the first time.
	 */
	private int place(int node) {
		Integer at = place.get(node);
		if (at != null)
			return at;
		int k = place.size();
		if (k == parent.length) {
			int length = 2 * k;
			parent = Arrays.copyOf(parent, length);
			removed = Arrays.copyOf(removed, length);
			firstChild = Arrays.copyOf(firstChild, length);
			lastChild = Arrays.copyOf(lastChild, length);
			nextSibling = Arrays.copyOf(nextSibling, length);
			child = Arrays.copyOf(child, length);
		}
		parent[k] = firstChild[k] = lastChild[k] = nextSibling[k] = NONE;
		place.put(node, k);
		return k;
	}

	boolean isRoot(int node) {
		return parent(node) == NONE;
	}

	int parent(int node) {
		Integer at = place.get(node);
		return at == null ? NONE : parent[at];
	}

	void parent(int node, int value) {
		int at = place(node); // before reading the array, which place may replace
		parent[at] = value;
	}

	boolean removed(int node) {
		Integer at = place.get(node);
		return at != null && removed[at];
	}

	void remove(int node) {
		int at = place(node);
		removed[at] = true;
	}

	/**
	 * Adds a child to a node, after its other children.
	 *
	 * @throws IllegalStateException if the child is already the child of a node
	 */
	void addChild(int node, int value) {
		int c = place(value), p = place(node);
		if (child[c])
			throw new IllegalStateException("A node of the Camerini forest is already the child of another.");
		child[c] = true;
		if (firstChild[p] == NONE)
			firstChild[p] = value;
		else {
			int last = place(lastChild[p]);
			nextSibling[last] = value;
		}
		lastChild[p] = value;
	}

	int firstChild(int node) {
		Integer at = place.get(node);
		return at == null ? NONE : firstChild[at];
	}

	int nextSibling(int node) {
		Integer at = place.get(node);
		return at == null ? NONE : nextSibling[at];
	}

}
