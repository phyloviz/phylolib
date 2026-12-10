package net.phyloviz.phylolib.command.algorithm.gcp;

import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.tree.Tree;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a {@link Matrix distance matrix} using the Weighted Pair Group Method with Arithmetic-mean algorithm.
 */
public final class WPGMA extends GloballyClosestPairs {

	@Override
	protected double dissimilarity(double ij, double ik, double jk, int ci, int cj) {
		return (ik + jk) / 2;
	}

	@Override
	protected String assumption() {
		return "assumes a strict molecular clock (ultrametric distances)";
	}

}
