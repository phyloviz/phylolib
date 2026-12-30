package net.phyloviz.phylolib.command.algorithm.nj;

import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.tree.Tree;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a {@link Matrix distance matrix} using the Unweighted Neighbour Joining algorithm.
 * <p>
 * As in Gascuel (1997), each subtree weighs as many profiles as it holds, both in the branch lengths and in the
 * distances to a joined pair; pairs are selected as in {@link StudierKepler}. The weights are kept as FastME keeps them
 * ({@code -m U -w none}): as variances, 1 between two profiles, and V(u, i) = V(a, i) V(b, i) / (V(a, i) + V(b, i))
 * for a joined pair, which is 1 / (n(i) (n(a) + n(b))); the formulas, and the order of the operations, are FastME's,
 * so the trees are the same as FastME's, ties included. They are also those of DecentTree ({@code -t UNJ}).
 */
public final class UNJ extends NeighbourJoining {

	/** FastME's {@code DBL_EPSILON}, the smallest sum of variances. */
	private static final double EPSILON = Math.ulp(1.0);

	private double[][] variances; // by place, as the distances: variances[x][y] for y < x

	/**
	 * Estimates its own tables of distances and of variances, the lower triangles.
	 */
	@Override
	public long memory(int size, int loci) {
		return 2 * super.memory(size, loci);
	}

	@Override
	protected void start(int size) {
		variances = new double[size][];
		for (int x = 0; x < size; x++) {
			variances[x] = new double[x];
			java.util.Arrays.fill(variances[x], 1);
		}
	}

	private double variance(int x, int y) {
		return x > y ? variances[x][y] : variances[y][x];
	}

	private void variance(int x, int y, double value) {
		if (x > y)
			variances[x][y] = value;
		else
			variances[y][x] = value;
	}

	/** FastME's sum of two variances, never below {@link #EPSILON}. */
	private double varsum(int a, int b, int i) {
		double varsum = variance(a, i) + variance(b, i);
		return varsum < EPSILON ? EPSILON : varsum;
	}

	/** FastME's {@code mu}: half the inverse of the sum of the inverses of the sums of variances. */
	private double mu(int a, int b) {
		double sv = 0;
		for (int k = 0; k < left(); k++) {
			int i = place(k);
			if (i != a && i != b)
				sv += 1 / varsum(a, b, i);
		}
		if (sv < EPSILON)
			sv = EPSILON;
		return 0.5 * (1 / sv);
	}

	/** FastME's {@code Branch_lengthMVR}. */
	@Override
	protected double[] branches(int a, int b) {
		double u = mu(a, b);
		double dxu = 0;
		double dyu = 0;
		double ab = distance(a, b);
		for (int k = 0; k < left(); k++) {
			int i = place(k);
			if (i != a && i != b) {
				double wi = u / varsum(a, b, i);
				dxu = dxu + (wi * (ab + distance(a, i) - distance(b, i)));
				dyu = dyu + (wi * (ab + distance(b, i) - distance(a, i)));
			}
		}
		return new double[] { dxu, dyu };
	}

	/** FastME's {@code LamdaMVR}, {@code Reduction10MVR} and {@code Reduction11MVR}. */
	@Override
	protected void reduce(int a, int b, double la, double lb) {
		for (int k = 0; k < left(); k++) {
			int i = place(k);
			if (i != a && i != b) {
				double lambda = variance(b, i) / varsum(a, b, i);
				double dui = (lambda * distance(a, i)) + ((1 - lambda) * distance(b, i)) - (lambda * la)
						- ((1 - lambda) * lb);
				double vui = (variance(a, i) * variance(b, i)) / varsum(a, b, i);
				distance(a, i, dui);
				variance(a, i, vui);
			}
		}
	}

	/** FastME's {@code Finish_branch_length_MVR}, for each of the last three. */
	@Override
	protected double[] finish(int i, int j, int k) {
		return new double[] { last(i, j, k), last(j, i, k), last(k, j, i) };
	}

	private double last(int i, int j, int k) {
		double u = mu(i, j);
		double wi = u / varsum(i, j, k);
		double dxu = wi * (distance(i, j) + distance(i, k) - distance(j, k));
		return dxu / (2 * wi);
	}

}
