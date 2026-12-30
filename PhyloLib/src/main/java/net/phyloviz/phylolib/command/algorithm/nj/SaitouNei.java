package net.phyloviz.phylolib.command.algorithm.nj;

import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.tree.Tree;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a {@link Matrix distance matrix} using the Neighbour Joining algorithm by Saitou and Nei.
 * <p>
 * As in Saitou and Nei (1987), the distance to a joined pair is the average of the distances to the pair (eq. 5), and
 * the branch above a joined pair is shortened by half the distance between the pair. Pairs are selected, and branch
 * lengths computed, as in {@link StudierKepler}; it gives the same trees (Gascuel 1994).
 */
public final class SaitouNei extends NeighbourJoining {

	private double[] excess; // by place: what the distances from the subtree there add to its branch

	@Override
	protected void start(int size) {
		excess = new double[size];
	}

	@Override
	protected double[] branches(int a, int b) {
		return StudierKepler.lengths(this, a, b);
	}

	@Override
	protected void reduce(int a, int b, double la, double lb) {
		for (int k = 0; k < left(); k++) {
			int i = place(k);
			if (i != a && i != b)
				// eq. 5: the average of the distances to the pair
				distance(a, i, 0.5 * distance(a, i) + (1 - 0.5) * distance(b, i));
		}
		excess[a] = 0.5 * la + (1 - 0.5) * lb;
	}

	@Override
	protected double written(int place, double length) {
		return length - excess[place];
	}

	@Override
	protected double[] finish(int i, int j, int k) {
		return StudierKepler.star(this, i, j, k);
	}

}
