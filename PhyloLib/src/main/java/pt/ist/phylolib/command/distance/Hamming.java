package pt.ist.phylolib.command.distance;

import pt.ist.phylolib.data.dataset.Dataset;
import pt.ist.phylolib.data.dataset.Profile;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.matrix.Scale;

/**
 * Responsible for calculating a {@link Matrix distance matrix} from a {@link Dataset phylogenetic dataset} using the Hamming distance calculation.
 * <p>
 * Missing data: only loci called in both profiles are compared, and the result is the number of those that differ
 * (pairwise deletion, as a raw count). This is model §4 {@code absolute_distance} (Algorithm 4) of the missing-data
 * models document ({@code missing_data_models_formulas.docx}), the distance computed by cgmlst-dists.
 */
public final class Hamming extends Distance {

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
			// §4, Algorithm 4, line 6: compare only loci called in both profiles
			if (i.locus(l) != null && j.locus(l) != null && !i.locus(l).equals(j.locus(l)))
				differences++;
		return differences;
	}

}
