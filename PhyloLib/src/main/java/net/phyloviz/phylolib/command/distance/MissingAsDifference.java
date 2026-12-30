package net.phyloviz.phylolib.command.distance;

import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.Scale;

/**
 * Responsible for calculating a {@link Matrix distance matrix} from a {@link Dataset phylogenetic dataset} counting
 * every locus that differs or has a missing call.
 * <p>
 * Missing data: a locus with a missing call in either profile counts as a difference, including when both are missing,
 * so the result is the largest distance any values of the missing calls could give. This is model §9
 * {@code missing_as_difference} (Algorithm 8) of the missing-data models document
 * ({@code missing_data_models_formulas.docx}).
 */
public final class MissingAsDifference extends Distance {

	@Override
	protected boolean symmetric() {
		return true;
	}

	@Override
	protected Scale scale() {
		return Scale.COUNT;
	}

	@Override
	protected double distance(Profile i, Profile j) {
		double differences = 0;
		for (int l = 0; l < i.size(); l++)
			// §9, Algorithm 8, line 6: a missing call in either profile is a difference
			if (i.locus(l) == null || j.locus(l) == null || !i.locus(l).equals(j.locus(l)))
				differences++;
		return differences;
	}

}
