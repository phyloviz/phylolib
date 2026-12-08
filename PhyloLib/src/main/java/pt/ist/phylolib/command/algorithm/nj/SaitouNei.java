package pt.ist.phylolib.command.algorithm.nj;

import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.tree.Tree;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a {@link Matrix distance matrix} using the Neighbour Joining algorithm by Saitou and Nei.
 * <p>
 * As in Saitou and Nei (1987), the distance to a joined pair is the average of the distances to the pair (eq. 5), and
 * the branch above a joined pair is shortened by half the distance between the pair. It gives the same trees as
 * {@link StudierKepler} (Gascuel 1994).
 */
public final class SaitouNei extends NeighbourJoining {

	@Override
	protected int weight(Cluster i) {
		return 1;
	}

	@Override
	protected double lambda(Cluster ci, Cluster cj) {
		return 0.5;
	}

	@Override
	protected double length(double distance) {
		return 0;
	}

}
