package net.phyloviz.phylolib.command.algorithm.nj;

import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.tree.Tree;
import net.phyloviz.phylolib.reflection.Alias;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a {@link Matrix distance matrix} using the Neighbour Joining algorithm by Studier and Kepler.
 * <p>
 * As in Studier and Keppler (1988), the branch lengths are subtracted from the distances to a joined pair. The
 * formulas, and the order of the operations, are those of FastME ({@code -m N -w none}), so the trees are the same as
 * FastME's, ties included; they are also those of scikit-bio and Biopython.
 */
@Alias(value = "studierkeppler", deprecated = true)
public final class StudierKepler extends NeighbourJoining {

	@Override
	protected double[] branches(int a, int b) {
		return lengths(this, a, b);
	}

	@Override
	protected void reduce(int a, int b, double la, double lb) {
		for (int k = 0; k < left(); k++) {
			int i = place(k);
			if (i != a && i != b)
				// FastME's Reduction4, with lambda = 1/2
				distance(a, i, 0.5 * (distance(a, i) - la) + (1 - 0.5) * (distance(b, i) - lb));
		}
	}

	@Override
	protected double[] finish(int i, int j, int k) {
		return star(this, i, j, k);
	}

	/**
	 * The branch lengths of a joined pair, as FastME's {@code Branch_length}.
	 */
	static double[] lengths(NeighbourJoining nj, int a, int b) {
		double d = nj.distance(a, b);
		int r = nj.left();
		return new double[] { (d + (nj.sum(a) - nj.sum(b)) / (r - 2)) / 2, (d + (nj.sum(b) - nj.sum(a)) / (r - 2)) / 2 };
	}

	/**
	 * The branch lengths of the last three subtrees, as FastME's {@code Finish_branch_length}.
	 */
	static double[] star(NeighbourJoining nj, int i, int j, int k) {
		return new double[] {
				0.5 * (nj.distance(i, j) + nj.distance(i, k) - nj.distance(j, k)),
				0.5 * (nj.distance(j, i) + nj.distance(j, k) - nj.distance(i, k)),
				0.5 * (nj.distance(k, j) + nj.distance(k, i) - nj.distance(j, i)) };
	}

}
