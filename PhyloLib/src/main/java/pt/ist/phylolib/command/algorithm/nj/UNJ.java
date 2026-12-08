package pt.ist.phylolib.command.algorithm.nj;

import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.tree.Tree;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a {@link Matrix distance matrix} using the Unweighted Neighbour Joining algorithm.
 * <p>
 * As in Gascuel (1997), each cluster weighs as many profiles as it holds, both in the branch lengths and in the
 * distances to a joined pair; pairs are selected as in {@link StudierKepler}. It gives the same trees as FastME
 * ({@code -m U -w none}) and DecentTree ({@code -t UNJ}).
 */
public final class UNJ extends NeighbourJoining {

	@Override
	protected int weight(Cluster i) {
		return i.elements;
	}

	@Override
	protected double lambda(Cluster ci, Cluster cj) {
		return ci.elements / (double) (ci.elements + cj.elements);
	}

	@Override
	protected double length(double distance) {
		return distance;
	}

}
