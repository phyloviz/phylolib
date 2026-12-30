package net.phyloviz.phylolib.command.optimization;

import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.tree.Edge;
import net.phyloviz.phylolib.data.tree.Tree;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Improves the topology of an unrooted tree under the balanced minimum evolution criterion (BME), as FastME 2.1.6
 * (Lefort, Desper and Gascuel, 2015) does with {@code -n B} (balanced NNI, Desper and Gascuel 2002) and with {@code -s}
 * (SPR, Hordijk and Gascuel 2005). This is a port of FastME's {@code bNNI.c}, {@code SPR.c} and of the parts of
 * {@code bme.c}, {@code graph.c}, {@code traverse.c}, {@code heap.c} and {@code newick.c} they use, with the same
 * order of traversal and the same choices among equal improvements.
 * <p>
 * FastME holds a tree rooted at a leaf, in which each node has a left and a right child. It builds that tree by
 * reading the Newick string its NJ writes and moving the root to a leaf ({@code readNewickString} and
 * {@code detrifurcate}), and it numbers the nodes in the order of that string. {@link #of} builds the same tree from a
 * tree of PhyloLib: the centre is the node joined last; in the string a joined pair is written with the subtree that
 * holds the profile of larger index first, and the three subtrees of the centre from the smallest to the largest. For
 * a tree from {@code saitounei}, {@code studierkepler} or {@code unj}, this is the string of FastME's NJ, so that the
 * result is the same as FastME's.
 */
final class BalancedMinimumEvolution {

	private static final int NONE = 0;
	private static final int UP = 1;
	private static final int DOWN = 2;
	private static final int LEFT = 3;
	private static final int RIGHT = 4;
	private static final int SKEW = 5;
	private static final double DBL_EPSILON = Math.ulp(1.0);
	private static final double FLT_EPSILON = Math.ulp(1.0f);
	private static final String NOT_BINARY = "%s needs a binary tree whose leaves are all the profiles, such as a "
			+ "tree from saitounei, studierkepler or unj";

	private static final class Node {
		final int index;
		final int profile; // the index in the matrix, or -1 for an internal node
		BEdge parentEdge, leftEdge, rightEdge, middleEdge;

		Node(int index, int profile) {
			this.index = index;
			this.profile = profile;
		}
	}

	private static final class BEdge {
		Node tail, head;
		double distance;

		BEdge(Node tail, Node head, double distance) {
			this.tail = tail;
			this.head = head;
			this.distance = distance;
		}
	}

	private final double[][] d;
	private final int profiles;
	private Node root;
	private final int size;
	private double weight;

	private BalancedMinimumEvolution(double[][] d, int profiles, Node root, int size) {
		this.d = d;
		this.profiles = profiles;
		this.root = root;
		this.size = size;
	}

	// ---------------------------------------------------------------------------------------------------- building

	/**
	 * Builds FastME's tree from the given tree, whose nodes below the number of profiles of the matrix are those
	 * profiles and whose other nodes are internal. Nodes of degree 2, such as a root at the midpoint, are left out.
	 *
	 * @throws IllegalArgumentException if, without them, the tree is not binary with every profile at a leaf
	 */
	static BalancedMinimumEvolution of(Matrix matrix, Tree tree, String command) {
		int n = matrix.size();
		double[][] d = new double[n][n];
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++)
				if (i != j)
					// a symmetric matrix has one distance per pair, read once
					d[i][j] = matrix.symmetric() && j < i ? d[j][i] : matrix.distance(i, j);
		Map<Integer, Map<Integer, Double>> adjacency = new HashMap<>();
		tree.edges().forEach(e -> link(adjacency, e.from(), e.to(), e.distance()));
		for (Integer v : new ArrayList<>(adjacency.keySet())) {
			Map<Integer, Double> neighbours = adjacency.get(v);
			if (v >= n && neighbours.size() == 2) {
				List<Map.Entry<Integer, Double>> two = new ArrayList<>(neighbours.entrySet());
				adjacency.get(two.get(0).getKey()).remove(v);
				adjacency.get(two.get(1).getKey()).remove(v);
				adjacency.remove(v);
				link(adjacency, two.get(0).getKey(), two.get(1).getKey(), two.get(0).getValue() + two.get(1).getValue());
			}
		}
		for (Map.Entry<Integer, Map<Integer, Double>> node : adjacency.entrySet())
			if ((node.getKey() < n) != (node.getValue().size() == 1) || (node.getKey() >= n && node.getValue().size() != 3))
				throw new IllegalArgumentException(String.format(NOT_BINARY, command));
		if (adjacency.keySet().stream().filter(v -> v < n).count() != n)
			throw new IllegalArgumentException(String.format(NOT_BINARY, command));
		int centre = adjacency.keySet().stream().mapToInt(Integer::intValue).max().orElseThrow();
		Map<Integer, Integer> largest = new HashMap<>();
		List<Integer> children = new ArrayList<>(adjacency.get(centre).keySet());
		for (int child : children)
			largestProfile(adjacency, child, centre, largest, n);
		// the centre lists its subtrees from the smallest to the largest profile, as FastME's FinishStr
		children.sort((a, b) -> Integer.compare(largest.get(a), largest.get(b)));
		int[] counter = { 0 };
		Node top = new Node(counter[0]++, -1);
		for (int child : children)
			attach(top, decode(adjacency, child, centre, largest, counter), adjacency.get(centre).get(child));
		BalancedMinimumEvolution bme = new BalancedMinimumEvolution(d, n, top, counter[0]);
		bme.detrifurcate();
		return bme;
	}

	private static void link(Map<Integer, Map<Integer, Double>> adjacency, int a, int b, double distance) {
		adjacency.computeIfAbsent(a, key -> new HashMap<>()).merge(b, distance, Double::sum);
		adjacency.computeIfAbsent(b, key -> new HashMap<>()).merge(a, distance, Double::sum);
	}

	private static int largestProfile(Map<Integer, Map<Integer, Double>> adjacency, int v, int parent,
	                                  Map<Integer, Integer> largest, int n) {
		int max = v < n ? v : Integer.MIN_VALUE;
		for (int w : adjacency.get(v).keySet())
			if (w != parent)
				max = Math.max(max, largestProfile(adjacency, w, v, largest, n));
		largest.put(v, max);
		return max;
	}

	/** As FastME's decodeNewickSubtree: a node takes its index before its subtrees. */
	private static Node decode(Map<Integer, Map<Integer, Double>> adjacency, int v, int parent,
	                           Map<Integer, Integer> largest, int[] counter) {
		Map<Integer, Double> neighbours = adjacency.get(v);
		if (neighbours.size() == 1)
			return new Node(counter[0]++, v);
		Node node = new Node(counter[0]++, -1);
		List<Integer> children = new ArrayList<>();
		for (int w : neighbours.keySet())
			if (w != parent)
				children.add(w);
		// FastME's NJ writes the pair with the subtree of larger index first (Best_pair's a > b)
		children.sort((a, b) -> Integer.compare(largest.get(b), largest.get(a)));
		for (int child : children)
			attach(node, decode(adjacency, child, v, largest, counter), neighbours.get(child));
		return node;
	}

	private static void attach(Node parent, Node child, double distance) {
		BEdge e = new BEdge(parent, child, distance);
		child.parentEdge = e;
		if (parent.leftEdge == null)
			parent.leftEdge = e;
		else if (parent.rightEdge == null)
			parent.rightEdge = e;
		else
			parent.middleEdge = e;
	}

	/** graph.c detrifurcate: roots the tree at a leaf, below the third subtree of the centre. */
	private void detrifurcate() {
		Node v = root;
		Node w = null;
		if (leaf(v))
			return;
		BEdge e = v.middleEdge;
		v.middleEdge = null;
		while (e != null) {
			w = e.head;
			v = e.tail;
			e.tail = w;
			e.head = v;
			BEdge f = w.leftEdge;
			v.parentEdge = e;
			w.leftEdge = e;
			w.parentEdge = null;
			e = f;
		}
		root = w;
	}

	private BalancedMinimumEvolution copy() {
		BalancedMinimumEvolution copy = new BalancedMinimumEvolution(d, profiles, copySubtree(root), size);
		copy.weight = weight;
		return copy;
	}

	private static Node copySubtree(Node v) {
		Node n = new Node(v.index, v.profile);
		if (v.leftEdge != null) {
			n.leftEdge = new BEdge(n, copySubtree(v.leftEdge.head), v.leftEdge.distance);
			n.leftEdge.head.parentEdge = n.leftEdge;
		}
		if (v.rightEdge != null) {
			n.rightEdge = new BEdge(n, copySubtree(v.rightEdge.head), v.rightEdge.distance);
			n.rightEdge.head.parentEdge = n.rightEdge;
		}
		return n;
	}

	/**
	 * Writes this tree as a tree of PhyloLib: profiles keep their index in the matrix, internal nodes are numbered
	 * from the number of profiles on.
	 */
	Tree toTree(String[] ids) {
		List<Edge> edges = new ArrayList<>();
		Map<Node, Integer> numbers = new HashMap<>();
		int[] next = { profiles };
		for (BEdge e = dft(null); e != null; e = dft(e))
			edges.add(new Edge(number(e.tail, numbers, next), number(e.head, numbers, next), e.distance));
		return new Tree(ids, edges);
	}

	private static int number(Node v, Map<Node, Integer> numbers, int[] next) {
		if (v.profile >= 0)
			return v.profile;
		return numbers.computeIfAbsent(v, key -> next[0]++);
	}

	// ---------------------------------------------------------------------------------------------------- improving

	/**
	 * Improves the tree as FastME's ImproveTree: NNI and SPR each start from the given tree, and the tree with the
	 * smallest total length is kept among the given tree (with its own lengths) and those found.
	 * <p>
	 * When NNI or SPR makes no move, its tree is the given tree with the lengths of balanced minimum evolution, whose
	 * total for a neighbour-joining tree is the same as with its own lengths. Which of the two is kept then depends on
	 * a rounding difference in the last digits, both in FastME and here, so that the branch lengths can differ from
	 * FastME's in such a case, though not the topology.
	 *
	 * @return the tree kept
	 */
	BalancedMinimumEvolution improve(boolean nni, boolean spr) {
		weighTree();
		BalancedMinimumEvolution best = this;
		BalancedMinimumEvolution t1 = null;
		BalancedMinimumEvolution t2 = null;
		if (nni) {
			t1 = copy();
			double[][] a = new double[size][size];
			t1.makeBMEAveragesTable(a);
			t1.bNNI(a);
			t1.assignBMEWeights(a);
		}
		if (spr) {
			t2 = copy();
			double[][] a = new double[size][size];
			t2.makeBMEAveragesTable(a);
			t2.spr(a);
			t2.assignBMEWeights(a);
		}
		if (t1 != null)
			t1.weighTree();
		if (t2 != null)
			t2.weighTree();
		if (t1 != null && best.weight > t1.weight)
			best = t1;
		if (t2 != null && best.weight > t2.weight)
			best = t2;
		return best;
	}

	// ---------------------------------------------------------------------------------------------------- graph.c

	private static boolean leaf(Node v) {
		int count = 0;
		if (v.parentEdge != null)
			count++;
		if (v.leftEdge != null)
			count++;
		if (v.rightEdge != null)
			count++;
		if (v.middleEdge != null)
			count++;
		return count <= 1;
	}

	private static BEdge siblingEdge(BEdge e) {
		return e == e.tail.leftEdge ? e.tail.rightEdge : e.tail.leftEdge;
	}

	private void weighTree() {
		weight = 0;
		for (BEdge e = dft(null); e != null; e = dft(e))
			weight += e.distance;
	}

	private Node indexedNode(int i) {
		for (BEdge e = dft(null); e != null; e = dft(e))
			if (e.head.index == i)
				return e.head;
		return root.index == i ? root : null;
	}

	private BEdge indexedEdge(int i) {
		for (BEdge e = dft(null); e != null; e = dft(e))
			if (e.head.index == i)
				return e;
		return null;
	}

	// ---------------------------------------------------------------------------------------------------- traverse.c

	private static BEdge findBottomLeft(BEdge e) {
		while (e.head.leftEdge != null)
			e = e.head.leftEdge;
		return e;
	}

	private static BEdge moveRight(BEdge e) {
		BEdge f = e.tail.rightEdge;
		return f != null ? findBottomLeft(f) : null;
	}

	/** depthFirstTraverse: the edges in post-order, left before right. */
	private BEdge dft(BEdge e) {
		if (e == null)
			return root.leftEdge != null ? findBottomLeft(root.leftEdge) : null;
		if (e.tail.leftEdge == e)
			return moveRight(e);
		return e.tail.parentEdge;
	}

	// ---------------------------------------------------------------------------------------------------- heap.c

	private static int[] initPerm(int size) {
		int[] p = new int[size];
		for (int i = 0; i < size; i++)
			p[i] = i;
		return p;
	}

	private static void permInverse(int[] p, int[] q, int length) {
		for (int i = 0; i < length; i++)
			q[p[i]] = i;
	}

	private static void swap(int[] p, int[] q, int i, int j) {
		int temp = p[i];
		p[i] = p[j];
		p[j] = temp;
		q[p[i]] = i;
		q[p[j]] = j;
	}

	private static void heapify(int[] p, int[] q, double[] v, int i, int n) {
		while (true) {
			int left = 2 * i;
			int right = 2 * i + 1;
			int smallest = left <= n && v[p[left]] < v[p[i]] ? left : i;
			if (right <= n && v[p[right]] < v[p[smallest]])
				smallest = right;
			if (smallest == i)
				return;
			swap(p, q, i, smallest);
			i = smallest;
		}
	}

	private static void reHeapElement(int[] p, int[] q, double[] v, int length, int i) {
		int here = i;
		int up = i / 2;
		if (up > 0 && v[p[here]] < v[p[up]]) {
			while (up > 0 && v[p[here]] < v[p[up]]) {
				swap(p, q, up, here);
				here = up;
				up = here / 2;
			}
		} else
			heapify(p, q, v, i, length);
	}

	private static void popHeap(int[] p, int[] q, double[] v, int length, int i) {
		swap(p, q, i, length);
		reHeapElement(p, q, v, length - 1, i);
	}

	private static void pushHeap(int[] p, int[] q, double[] v, int length, int i) {
		swap(p, q, i, length + 1);
		reHeapElement(p, q, v, length + 1, length + 1);
	}

	private static int makeThreshHeap(int[] p, int[] q, double[] v, int arraySize, double thresh) {
		int heapsize = 0;
		for (int i = 1; i < arraySize; i++)
			if (v[q[i]] < thresh)
				pushHeap(p, q, v, heapsize++, i);
		return heapsize;
	}

	// ---------------------------------------------------------------------------------------------------- bme.c

	private static void balWFext(BEdge e, double[][] a) {
		if (leaf(e.head) && leaf(e.tail))
			e.distance = a[e.head.index][e.head.index];
		else if (leaf(e.head)) {
			BEdge f = e.tail.parentEdge;
			BEdge g = siblingEdge(e);
			e.distance = 0.5 * (a[e.head.index][g.head.index] + a[e.head.index][f.head.index]
					- a[g.head.index][f.head.index]);
		} else {
			BEdge f = e.head.leftEdge;
			BEdge g = e.head.rightEdge;
			e.distance = 0.5 * (a[g.head.index][e.head.index] + a[f.head.index][e.head.index]
					- a[f.head.index][g.head.index]);
		}
	}

	private static void balWFint(BEdge e, double[][] a) {
		int up = e.tail.index;
		int down = siblingEdge(e).head.index;
		int left = e.head.leftEdge.head.index;
		int right = e.head.rightEdge.head.index;
		e.distance = 0.25 * (a[up][left] + a[up][right] + a[left][down] + a[right][down])
				- 0.5 * (a[down][up] + a[left][right]);
	}

	/** assignBMEWeights: the branch lengths of balanced minimum evolution. */
	private void assignBMEWeights(double[][] a) {
		for (BEdge e = dft(null); e != null; e = dft(e))
			if (leaf(e.head) || leaf(e.tail))
				balWFext(e, a);
			else
				balWFint(e, a);
	}

	private static void calcUpAverages(double[][] a, BEdge e, BEdge g) {
		if (!leaf(g.tail)) {
			calcUpAverages(a, e, g.tail.parentEdge);
			BEdge s = siblingEdge(g);
			Node u = g.tail;
			Node v = s.head;
			a[e.head.index][g.head.index] = a[g.head.index][e.head.index] =
					0.5 * (a[e.head.index][u.index] + a[e.head.index][v.index]);
		}
	}

	/** makeBMEAveragesTable: the balanced average distances between the subtrees of the tree. */
	private void makeBMEAveragesTable(double[][] a) {
		BEdge e = root.leftEdge;
		for (BEdge f = dft(null); f != null; f = dft(f)) {
			if (leaf(f.head))
				a[e.head.index][f.head.index] = a[f.head.index][e.head.index] = d[e.tail.profile][f.head.profile];
			else {
				Node u = f.head.leftEdge.head;
				Node v = f.head.rightEdge.head;
				a[e.head.index][f.head.index] = a[f.head.index][e.head.index] =
						0.5 * (a[e.head.index][u.index] + a[e.head.index][v.index]);
			}
		}
		for (e = dft(null); root.leftEdge != e; e = dft(e)) {
			BEdge exclude = e;
			for (BEdge f = e; root.leftEdge != f; f = dft(f)) {
				if (f == exclude)
					exclude = exclude.tail.parentEdge;
				else if (leaf(e.head)) {
					if (leaf(f.head))
						a[e.head.index][f.head.index] = a[f.head.index][e.head.index] =
								d[e.head.profile][f.head.profile];
					else {
						Node u = f.head.leftEdge.head;
						Node v = f.head.rightEdge.head;
						a[e.head.index][f.head.index] = a[f.head.index][e.head.index] =
								0.5 * (a[e.head.index][u.index] + a[e.head.index][v.index]);
					}
				} else {
					Node u = e.head.leftEdge.head;
					Node v = e.head.rightEdge.head;
					a[e.head.index][f.head.index] = a[f.head.index][e.head.index] =
							0.5 * (a[f.head.index][u.index] + a[f.head.index][v.index]);
				}
			}
		}
		for (e = dft(null); root.leftEdge != e; e = dft(e))
			calcUpAverages(a, e, e);
	}

	private static void updatePair(double[][] a, BEdge nearEdge, BEdge farEdge, Node v, Node root, double dcoeff,
	                               int direction) {
		if (direction == UP) {
			if (farEdge.head.leftEdge != null)
				updatePair(a, nearEdge, farEdge.head.leftEdge, v, root, dcoeff, UP);
			if (farEdge.head.rightEdge != null)
				updatePair(a, nearEdge, farEdge.head.rightEdge, v, root, dcoeff, UP);
			int f = farEdge.head.index;
			int n = nearEdge.head.index;
			a[f][n] = a[n][f] = a[f][n] + dcoeff * a[f][v.index] - dcoeff * a[f][root.index];
		} else if (direction == DOWN) {
			if (farEdge.tail.parentEdge != null)
				updatePair(a, nearEdge, farEdge.tail.parentEdge, v, root, dcoeff, DOWN);
			BEdge sib = siblingEdge(farEdge);
			if (sib != null)
				updatePair(a, nearEdge, sib, v, root, dcoeff, UP);
			int f = farEdge.head.index;
			int n = nearEdge.head.index;
			a[f][n] = a[n][f] = a[f][n] + dcoeff * a[v.index][f] - dcoeff * a[f][root.index];
		}
	}

	// ---------------------------------------------------------------------------------------------------- bNNI.c

	private static double wf5(double dAD, double dBC, double dAC, double dBD, double dAB, double dCD) {
		return 0.25 * (dAC + dBD + dAD + dBC) + 0.5 * (dAB + dCD);
	}

	private static int bNNIEdgeTest(BEdge e, double[][] a, double[] weights, int k) {
		if (leaf(e.tail) || leaf(e.head))
			return NONE;
		BEdge f = siblingEdge(e);
		int l = e.head.leftEdge.head.index;
		int r = e.head.rightEdge.head.index;
		int u = e.tail.index;
		int dn = f.head.index;
		double dLR = a[l][r];
		double dLU = a[l][u];
		double dLD = a[l][dn];
		double dRU = a[r][u];
		double dRD = a[r][dn];
		double dDU = a[u][dn];
		double w0 = wf5(dRU, dLD, dLU, dRD, dDU, dLR); // current configuration
		double w1 = wf5(dRU, dLD, dDU, dLR, dLU, dRD); // L <-> D
		double w2 = wf5(dDU, dLR, dLU, dRD, dRU, dLD); // R <-> D
		if (w0 <= w1) {
			if (w0 <= w2) {
				weights[k] = 0.0;
				return NONE;
			}
			weights[k] = w2 - w0;
			return RIGHT;
		} else if (w2 <= w1) {
			weights[k] = w2 - w0;
			return RIGHT;
		} else {
			weights[k] = w1 - w0;
			return LEFT;
		}
	}

	private static void updateSubTreeAfterNNI(double[][] a, Node v, BEdge rootEdge, Node closer, Node further,
	                                          double dcoeff, int direction) {
		int r = rootEdge.head.index;
		switch (direction) {
			case UP -> {
				if (rootEdge.head.leftEdge != null)
					updateSubTreeAfterNNI(a, v, rootEdge.head.leftEdge, closer, further, 0.5 * dcoeff, UP);
				if (rootEdge.head.rightEdge != null)
					updateSubTreeAfterNNI(a, v, rootEdge.head.rightEdge, closer, further, 0.5 * dcoeff, UP);
				updatePair(a, rootEdge, rootEdge, closer, further, dcoeff, UP);
				BEdge sib = siblingEdge(v.parentEdge);
				a[r][v.index] = a[v.index][r] = 0.5 * a[r][sib.head.index] + 0.5 * a[r][v.parentEdge.tail.index];
			}
			case DOWN -> {
				BEdge sib = siblingEdge(rootEdge);
				if (sib != null)
					updateSubTreeAfterNNI(a, v, sib, closer, further, 0.5 * dcoeff, SKEW);
				if (rootEdge.tail.parentEdge != null)
					updateSubTreeAfterNNI(a, v, rootEdge.tail.parentEdge, closer, further, 0.5 * dcoeff, DOWN);
				updatePair(a, rootEdge, rootEdge, closer, further, dcoeff, DOWN);
				a[r][v.index] = a[v.index][r] =
						0.5 * a[r][v.leftEdge.head.index] + 0.5 * a[r][v.rightEdge.head.index];
			}
			case SKEW -> {
				if (rootEdge.head.leftEdge != null)
					updateSubTreeAfterNNI(a, v, rootEdge.head.leftEdge, closer, further, 0.5 * dcoeff, SKEW);
				if (rootEdge.head.rightEdge != null)
					updateSubTreeAfterNNI(a, v, rootEdge.head.rightEdge, closer, further, 0.5 * dcoeff, SKEW);
				updatePair(a, rootEdge, rootEdge, closer, further, dcoeff, UP);
				a[r][v.index] = a[v.index][r] =
						0.5 * a[r][v.leftEdge.head.index] + 0.5 * a[r][v.rightEdge.head.index];
			}
			default -> throw new IllegalStateException();
		}
	}

	private static void bNNIupdateAverages(double[][] a, Node v, BEdge par, BEdge skew, BEdge swap, BEdge fixed) {
		a[v.index][v.index] = 0.25 * (a[fixed.head.index][par.head.index] + a[fixed.head.index][swap.head.index]
				+ a[skew.head.index][par.head.index] + a[skew.head.index][swap.head.index]);
		updateSubTreeAfterNNI(a, v, fixed, skew.head, swap.head, 0.25, UP);
		updateSubTreeAfterNNI(a, v, par, swap.head, skew.head, 0.25, DOWN);
		updateSubTreeAfterNNI(a, v, skew, fixed.head, par.head, 0.25, UP);
		updateSubTreeAfterNNI(a, v, swap, par.head, fixed.head, 0.25, SKEW);
	}

	private static void bNNItopSwitch(BEdge e, int direction, double[][] a) {
		BEdge down = siblingEdge(e);
		Node u = e.tail;
		Node v = e.head;
		BEdge swap;
		BEdge fixed;
		if (direction == LEFT) {
			swap = e.head.leftEdge;
			fixed = e.head.rightEdge;
			v.leftEdge = down;
		} else {
			swap = e.head.rightEdge;
			fixed = e.head.leftEdge;
			v.rightEdge = down;
		}
		swap.tail = u;
		down.tail = v;
		if (e.tail.leftEdge == e)
			u.rightEdge = swap;
		else
			u.leftEdge = swap;
		bNNIupdateAverages(a, v, e.tail.parentEdge, down, swap, fixed);
	}

	private void bNNI(double[][] a) {
		int n = size + 1;
		int[] p = initPerm(n);
		int[] q = initPerm(n);
		BEdge[] edgeArray = new BEdge[n];
		double[] weights = new double[n];
		int[] location = new int[n];
		assignBMEWeights(a);
		weighTree();
		for (BEdge e = findBottomLeft(root.leftEdge); e != null; e = dft(e)) {
			int k = e.head.index + 1;
			edgeArray[k] = e;
			location[k] = bNNIEdgeTest(e, a, weights, k);
		}
		int possibleSwaps = makeThreshHeap(p, q, weights, n, 0.0);
		permInverse(p, q, n);
		while (weights[p[1]] < -DBL_EPSILON) {
			weight += weights[p[1]];
			bNNItopSwitch(edgeArray[p[1]], location[p[1]], a);
			location[p[1]] = NONE;
			weights[p[1]] = 0.0;
			popHeap(p, q, weights, possibleSwaps--, 1);
			for (BEdge e = dft(null); e != null; e = dft(e)) {
				// bNNIRetestEdge
				int k = e.head.index + 1;
				int tloc = location[k];
				location[k] = bNNIEdgeTest(e, a, weights, k);
				if (location[k] == NONE) {
					if (tloc != NONE)
						popHeap(p, q, weights, possibleSwaps--, q[k]);
				} else if (tloc == NONE)
					pushHeap(p, q, weights, possibleSwaps++, q[k]);
				else
					reHeapElement(p, q, weights, possibleSwaps, q[k]);
			}
		}
		assignBMEWeights(a);
	}

	// ---------------------------------------------------------------------------------------------------- SPR.c

	private static void assignDownWeightsUp(BEdge etest, Node vtest, Node va, BEdge back, Node cprev, double oldDAB,
	                                        double coeff, double[][] a, double[][][] sw) {
		BEdge par = etest.tail.parentEdge;
		BEdge skew = siblingEdge(etest);
		if (back == null) {
			if (par == null)
				return;
			assignDownWeightsUp(par, vtest, va, etest, va, a[va.index][vtest.index], 0.5, a, sw);
			assignDownWeightsSkew(skew, vtest, va, etest, va, a[va.index][vtest.index], 0.5, a, sw);
		} else {
			BEdge sib = siblingEdge(back);
			double dBD = a[vtest.index][etest.head.index];
			double dCD = a[sib.head.index][etest.head.index];
			double dAC = a[sib.head.index][back.head.index]
					+ coeff * (a[sib.head.index][va.index] - a[sib.head.index][vtest.index]);
			double dAB = 0.5 * (oldDAB + a[vtest.index][cprev.index]);
			sw[0][vtest.index][etest.head.index] = sw[0][vtest.index][back.head.index] + (dAC + dBD - dAB - dCD);
			if (par != null) {
				assignDownWeightsUp(par, vtest, va, etest, sib.head, dAB, 0.5 * coeff, a, sw);
				assignDownWeightsSkew(skew, vtest, va, etest, sib.head, dAB, 0.5 * coeff, a, sw);
			}
		}
	}

	private static void assignDownWeightsSkew(BEdge etest, Node vtest, Node va, BEdge back, Node cprev,
	                                          double oldDAB, double coeff, double[][] a, double[][][] sw) {
		BEdge par = etest.tail.parentEdge;
		BEdge left = etest.head.leftEdge;
		BEdge right = etest.head.rightEdge;
		if (back == null) {
			if (left == null)
				return;
			assignDownWeightsDown(left, vtest, va, etest, etest.tail, a[vtest.index][etest.tail.index], 0.5, a, sw);
			assignDownWeightsDown(right, vtest, va, etest, etest.tail, a[vtest.index][etest.tail.index], 0.5, a, sw);
		} else {
			double dBD = a[vtest.index][etest.head.index];
			double dCD = a[par.head.index][etest.head.index];
			double dAC = a[back.head.index][par.head.index]
					+ coeff * (a[va.index][par.head.index] - a[vtest.index][par.head.index]);
			double dAB = 0.5 * (oldDAB + a[vtest.index][cprev.index]);
			sw[0][vtest.index][etest.head.index] = sw[0][vtest.index][back.head.index] + (dAC + dBD - dAB - dCD);
			if (left != null) {
				assignDownWeightsDown(left, vtest, va, etest, etest.tail, dAB, 0.5 * coeff, a, sw);
				assignDownWeightsDown(right, vtest, va, etest, etest.tail, dAB, 0.5 * coeff, a, sw);
			}
		}
	}

	private static void assignDownWeightsDown(BEdge etest, Node vtest, Node va, BEdge back, Node cprev,
	                                          double oldDAB, double coeff, double[][] a, double[][][] sw) {
		BEdge sib = siblingEdge(etest);
		BEdge left = etest.head.leftEdge;
		BEdge right = etest.head.rightEdge;
		double dBD = a[vtest.index][etest.head.index];
		double dCD = a[sib.head.index][etest.head.index];
		double dAC = a[sib.head.index][back.head.index]
				+ coeff * (a[sib.head.index][va.index] - a[sib.head.index][vtest.index]);
		double dAB = 0.5 * (oldDAB + a[vtest.index][cprev.index]);
		sw[0][vtest.index][etest.head.index] = sw[0][vtest.index][back.head.index] + (dAC + dBD - dAB - dCD);
		if (left != null) {
			assignDownWeightsDown(left, vtest, va, etest, sib.head, dAB, 0.5 * coeff, a, sw);
			assignDownWeightsDown(right, vtest, va, etest, sib.head, dAB, 0.5 * coeff, a, sw);
		}
	}

	private static void assignUpWeights(BEdge etest, Node vtest, Node va, BEdge back, Node cprev, double oldDAB,
	                                    double coeff, double[][] a, double[][][] sw) {
		BEdge sib = siblingEdge(etest);
		BEdge left = etest.head.leftEdge;
		BEdge right = etest.head.rightEdge;
		if (back == null) {
			if (left == null)
				return;
			assignUpWeights(left, vtest, va, etest, va, a[va.index][vtest.index], 0.5, a, sw);
			assignUpWeights(right, vtest, va, etest, va, a[va.index][vtest.index], 0.5, a, sw);
		} else {
			double dBD = a[vtest.index][etest.head.index];
			double dCD = a[sib.head.index][etest.head.index];
			double dAC = a[back.head.index][sib.head.index]
					+ coeff * (a[va.index][sib.head.index] - a[vtest.index][sib.head.index]);
			double dAB = 0.5 * (oldDAB + a[vtest.index][cprev.index]);
			sw[1][vtest.index][etest.head.index] = sw[1][vtest.index][back.head.index] + (dAC + dBD - dAB - dCD);
			if (left != null) {
				assignUpWeights(left, vtest, va, etest, sib.head, dAB, 0.5 * coeff, a, sw);
				assignUpWeights(right, vtest, va, etest, sib.head, dAB, 0.5 * coeff, a, sw);
			}
		}
	}

	private static void assignSPRWeights(Node vtest, double[][] a, double[][][] sw) {
		BEdge etest = vtest.parentEdge;
		BEdge left = vtest.leftEdge;
		BEdge right = vtest.rightEdge;
		BEdge par = etest.tail.parentEdge;
		BEdge sib = siblingEdge(etest);
		if (par != null)
			assignDownWeightsUp(par, vtest, sib.head, null, null, 0.0, 1.0, a, sw);
		if (sib != null)
			assignDownWeightsSkew(sib, vtest, sib.tail, null, null, 0.0, 1.0, a, sw);
		if (left != null) {
			assignUpWeights(left, vtest, right.head, null, null, 0.0, 1.0, a, sw);
			assignUpWeights(right, vtest, left.head, null, null, 0.0, 1.0, a, sw);
		}
	}

	private static void pruneSubtree(BEdge p, BEdge u, BEdge d) {
		p.tail.parentEdge = null;
		u.head = d.head;
		d.head.parentEdge = u;
		d.head = null;
	}

	private static void sprSplitEdge(BEdge e, BEdge p, BEdge d) {
		d.head = e.head;
		e.head = p.tail;
		p.tail.parentEdge = e;
		d.head.parentEdge = d;
	}

	private static void sprDownShift(Node v, BEdge e) {
		BEdge vpar = v.parentEdge;
		BEdge vdown = siblingEdge(vpar);
		BEdge vup = vpar.tail.parentEdge;
		pruneSubtree(vpar, vup, vdown);
		sprSplitEdge(e, vpar, vdown);
	}

	private static void sprUpShift(Node vmove, BEdge esplit) {
		int pathLength = 1;
		for (BEdge f = esplit.tail.parentEdge; f.tail != vmove; f = f.tail.parentEdge)
			pathLength++;
		BEdge[] path = new BEdge[pathLength];
		Node[] v = new Node[pathLength];
		BEdge[] sib = new BEdge[pathLength + 1];
		sib[pathLength] = siblingEdge(esplit);
		int i = pathLength;
		BEdge f = esplit.tail.parentEdge;
		while (i > 0) {
			i--;
			path[i] = f;
			sib[i] = siblingEdge(f);
			v[i] = f.head;
			f = f.tail.parentEdge;
		}
		if (esplit == esplit.tail.leftEdge) {
			vmove.leftEdge = esplit;
			vmove.rightEdge = path[pathLength - 1];
		} else {
			vmove.rightEdge = esplit;
			vmove.leftEdge = path[pathLength - 1];
		}
		esplit.tail = vmove;
		for (i = 0; i < pathLength - 1; i++)
			path[i].tail = v[i + 1];
		path[pathLength - 1].tail = vmove;
		for (i = 1; i < pathLength; i++)
			if (sib[i + 1] == v[i].leftEdge)
				v[i].rightEdge = path[i - 1];
			else
				v[i].leftEdge = path[i - 1];
		if (sib[1] == v[0].leftEdge)
			v[0].rightEdge = sib[0];
		else
			v[0].leftEdge = sib[0];
		sib[0].tail = v[0];
	}

	private void spr(double[][] a) {
		makeBMEAveragesTable(a);
		assignBMEWeights(a);
		weighTree();
		double[][][] sw = new double[2][size][size];
		double swapValue;
		do {
			for (double[][] layer : sw)
				for (double[] row : layer)
					java.util.Arrays.fill(row, 0.0);
			for (BEdge e = dft(null); e != null; e = dft(e))
				assignSPRWeights(e.head, a, sw);
			// findTableMin: the first minimum in the order of the table
			int mi = 0;
			int mj = 0;
			int mk = 0;
			double min = 0.0;
			for (int i = 0; i < 2; i++)
				for (int j = 0; j < size; j++)
					for (int k = 0; k < size; k++)
						if (sw[i][j][k] < min) {
							min = sw[i][j][k];
							mi = i;
							mj = j;
							mk = k;
						}
			swapValue = sw[mi][mj][mk];
			if (swapValue < -FLT_EPSILON) {
				Node v = indexedNode(mj);
				BEdge f = indexedEdge(mk);
				if (2 - mi == DOWN)
					sprDownShift(v, f);
				else
					sprUpShift(v, f);
				makeBMEAveragesTable(a);
				assignBMEWeights(a);
				weighTree();
			}
		} while (swapValue < -FLT_EPSILON);
	}

}
