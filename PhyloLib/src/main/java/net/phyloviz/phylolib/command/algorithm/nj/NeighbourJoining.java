package net.phyloviz.phylolib.command.algorithm.nj;

import net.phyloviz.phylolib.command.Expectations;
import net.phyloviz.phylolib.command.algorithm.Algorithm;
import net.phyloviz.phylolib.data.Origin;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.MatrixStoragePlanner;
import net.phyloviz.phylolib.data.tree.Edge;
import net.phyloviz.phylolib.data.tree.Tree;

import java.util.List;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a {@link Matrix distance matrix} using the
 * Neighbour Joining algorithm.
 * <p>
 * The profiles keep their place in the order of the input. At each step, the sums S of the distances of every
 * subtree left are computed, and the pair with the smallest criterion Q = (r - 2) d(x, y) - S(x) - S(y) is joined,
 * where r is the number of subtrees left; among pairs with the same criterion, the first in the order of the input
 * (by the later of the two, then by the earlier) is joined, as in FastME, which keeps the first pair whose criterion
 * is smaller than the best one so far by more than 2.2 x 10^-16. The joined subtree takes the place of the later of
 * the two. When three subtrees are left, they are joined to a last node. The variants differ in the branch lengths
 * and in the distances to the joined pair.
 */
public abstract class NeighbourJoining extends Algorithm {

	/**
	 * FastME's {@code DBL_EPSILON}: a pair is better than the best so far only if its criterion is smaller by more.
	 */
	private static final double EPSILON = Math.ulp(1.0);

	/** The distances between the subtrees left, by their place: {@code distances[x][y]} for {@code y < x}. */
	protected double[][] distances;

	private double[] sums;   // by place: the sum of the distances to the other subtrees left
	private int[] places;    // the places of the subtrees left, in order
	private int left;        // the number of subtrees left
	private int[] nodes;     // by place: the node of the tree of the subtree there
	private int next;        // the next node of the tree

	/**
	 * Neighbour joining copies the distances into its own table, reading each pair as it does, so it does not need them
	 * stored.
	 */
	@Override
	public boolean storesDistances() {
		return false;
	}

	/**
	 * Estimates its own table of distances, the lower triangle.
	 */
	@Override
	public long memory(int size, int loci) {
		return MatrixStoragePlanner.estimateDenseBytes(size, true);
	}

	@Override
	public List<String> warnings(Matrix matrix) {
		String name = Expectations.name(this);
		return Expectations.all(
				Expectations.symmetric(name, matrix),
				Expectations.notFrom(name, matrix, Origin.ALLELIC, "assumes additive distances"));
	}

	@Override
	protected Tree processImpl(Matrix matrix) {
		Tree tree = init(matrix);
		while (left > 3) {
			sums();
			int[] pair = select();
			join(pair[0], pair[1], tree);
		}
		finish(tree);
		tree.rootAtMidpoint();
		return tree;
	}

	private Tree init(Matrix matrix) {
		int size = matrix.size();
		distances = new double[size][];
		for (int x = 0; x < size; x++) {
			distances[x] = new double[x];
			for (int y = 0; y < x; y++)
				// a symmetric matrix has one distance per pair, read once; an asymmetric one, the smaller of the two
				distances[x][y] = matrix.symmetric() ? matrix.distance(x, y)
						: Math.min(matrix.distance(x, y), matrix.distance(y, x));
		}
		sums = new double[size];
		places = new int[size];
		nodes = new int[size];
		for (int x = 0; x < size; x++) {
			places[x] = x;
			nodes[x] = x;
		}
		left = size;
		next = size;
		start(size);
		return new Tree(ids(matrix));
	}

	private String[] ids(Matrix matrix) {
		if (matrix.ids() != null)
			return matrix.ids();
		String[] ids = new String[matrix.size()];
		for (int i = 0; i < ids.length; i++)
			ids[i] = String.valueOf(i);
		return ids;
	}

	/**
	 * Prepares a variant for the given number of profiles, before the first step.
	 *
	 * @param size the number of profiles
	 */
	protected void start(int size) { }

	/**
	 * Gets the distance between the subtrees at two places.
	 */
	protected final double distance(int x, int y) {
		return x > y ? distances[x][y] : distances[y][x];
	}

	/**
	 * Sets the distance between the subtrees at two places.
	 */
	protected final void distance(int x, int y, double value) {
		if (x > y)
			distances[x][y] = value;
		else
			distances[y][x] = value;
	}

	/**
	 * Gets the sum of the distances from the subtree at a place to the others left.
	 */
	protected final double sum(int x) {
		return sums[x];
	}

	/**
	 * Gets the number of subtrees left.
	 */
	protected final int left() {
		return left;
	}

	/**
	 * Gets the place of the {@code k}-th subtree left, in the order of the input.
	 */
	protected final int place(int k) {
		return places[k];
	}

	/**
	 * Computes the sum of the distances of each subtree left to the others, adding them in the order of the places,
	 * as FastME does; the lower triangle is read by rows, which gives each sum the same order of additions.
	 */
	private void sums() {
		for (int k = 0; k < left; k++)
			sums[places[k]] = 0;
		for (int k = 0; k < left; k++) {
			int x = places[k];
			double[] row = distances[x];
			double sum = sums[x];
			for (int c = 0; c < k; c++) {
				int y = places[c];
				double value = row[y];
				sum += value;
				sums[y] += value;
			}
			sums[x] = sum;
		}
	}

	/**
	 * Selects the pair to join: the first, in the order of the places, whose criterion is smaller than the best so far
	 * by more than {@link #EPSILON}.
	 *
	 * @return the later and the earlier place of the pair
	 */
	private int[] select() {
		double factor = left - 2;
		double best = 1.0e300;
		int a = -1;
		int b = -1;
		for (int k = 1; k < left; k++) {
			int x = places[k];
			double[] row = distances[x];
			double sx = sums[x];
			for (int c = 0; c < k; c++) {
				int y = places[c];
				double criterion = factor * row[y] - sx - sums[y];
				if (criterion < best - EPSILON) {
					best = criterion;
					a = x;
					b = y;
				}
			}
		}
		if (a < 0)
			throw new IllegalStateException("No pair of subtrees to join: the distances are not finite");
		return new int[] { a, b };
	}

	private void join(int a, int b, Tree tree) {
		double[] lengths = branches(a, b);
		int u = next++;
		tree.add(new Edge(u, nodes[a], written(a, lengths[0])));
		tree.add(new Edge(u, nodes[b], written(b, lengths[1])));
		// the joined subtree takes the place of a; b is left out
		reduce(a, b, lengths[0], lengths[1]);
		nodes[a] = u;
		int at = 0;
		while (places[at] != b)
			at++;
		System.arraycopy(places, at + 1, places, at, left - at - 1);
		left--;
	}

	/**
	 * Gets the lengths of the branches from a joined pair to its new node, as written in the tree.
	 *
	 * @param a the later place of the pair
	 * @param b the earlier place of the pair
	 * @return the length of the branch to the subtree at {@code a} and that to the subtree at {@code b}
	 */
	protected abstract double[] branches(int a, int b);

	/**
	 * Replaces the distances from the subtree at {@code a} to every other subtree left, but {@code b}, by the distances
	 * from the joined pair, in the order of the places.
	 *
	 * @param a  the later place of the pair, which the joined pair takes
	 * @param b  the earlier place of the pair
	 * @param la the length of the branch from {@code a} to the new node, as computed for the distances
	 * @param lb the length of the branch from {@code b} to the new node, as computed for the distances
	 */
	protected abstract void reduce(int a, int b, double la, double lb);

	/**
	 * Gets the lengths of the branches from the last three subtrees to the last node.
	 *
	 * @param i the first of the three places
	 * @param j the second
	 * @param k the third
	 * @return the lengths of the branches to the subtrees at {@code i}, {@code j} and {@code k}
	 */
	protected abstract double[] finish(int i, int j, int k);

	private void finish(Tree tree) {
		if (left == 2) {
			tree.add(new Edge(nodes[places[0]], nodes[places[1]], finish(places[0], places[1])));
			return;
		}
		if (left < 2)
			return;
		int i = places[0], j = places[1], k = places[2];
		double[] lengths = finish(i, j, k);
		int u = next++;
		tree.add(new Edge(u, nodes[i], written(i, lengths[0])));
		tree.add(new Edge(u, nodes[j], written(j, lengths[1])));
		tree.add(new Edge(u, nodes[k], written(k, lengths[2])));
	}

	/**
	 * Gets the length written in the tree for a branch to the subtree at a place, from the length computed for the
	 * distances; by default, the same.
	 */
	protected double written(int place, double length) {
		return length;
	}

	/**
	 * Gets the length of the branch between the only two profiles.
	 */
	protected double finish(int i, int j) {
		return distance(i, j);
	}

}
