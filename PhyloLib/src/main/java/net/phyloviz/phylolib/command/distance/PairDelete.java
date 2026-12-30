package net.phyloviz.phylolib.command.distance;

import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.Scale;

/**
 * Responsible for calculating a {@link Matrix distance matrix} from a {@link Dataset phylogenetic dataset} as the rate
 * of differences over the loci called in both profiles, rescaled to the number of loci.
 * <p>
 * Missing data: only loci called in both profiles are compared (pairwise deletion), and the rate of differences is
 * multiplied by the number of loci L: {@code L · (diff + ε) / (comp + ε)} with ε = {@value #EPSILON}. This is model
 * §1 {@code pair_delete} (Algorithm 1) of the missing-data models document ({@code missing_data_models_formulas.docx}),
 * GrapeTree's default {@code -y 0}. The pseudocount makes a pair with no comparable locus L, the largest value, and
 * puts two different but identical profiles at about ε rather than 0; the matrix diagonal is always 0.
 */
public final class PairDelete extends Distance {

	/**
	 * The pseudocount ε, as in GrapeTree.
	 */
	public static final double EPSILON = 0.01;

	@Override
	protected boolean symmetric() {
		return true;
	}

	@Override
	protected Scale scale() {
		return Scale.RESCALED;
	}

	@Override
	protected double distance(Profile i, Profile j) {
		double differences = 0;
		double comparable = 0;
		for (int l = 0; l < i.size(); l++) {
			// §1, Algorithm 1, lines 6 to 8: compare only loci called in both profiles
			if (i.locus(l) != null && j.locus(l) != null) {
				comparable++;
				if (!i.locus(l).equals(j.locus(l)))
					differences++;
			}
		}
		// §1, Algorithm 1, line 9
		return i.size() * (differences + EPSILON) / (comparable + EPSILON);
	}

}
