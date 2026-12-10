package net.phyloviz.phylolib.command.algorithm.gcp;

import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.tree.Tree;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a {@link Matrix distance matrix} using the Single-Linkage algorithm.
 */
public final class SL extends GloballyClosestPairs {

	@Override
	protected double dissimilarity(double ij, double ik, double jk, int ci, int cj) {
		return Math.min(ik, jk);
	}

	/**
	 * Found with {@link Scheme#MINIMUM_SPANNING_TREE}: single linkage is the minimum spanning tree of the distances
	 * (Gower and Ross 1969).
	 */
	@Override
	protected Scheme scheme() {
		return Scheme.MINIMUM_SPANNING_TREE;
	}

}
