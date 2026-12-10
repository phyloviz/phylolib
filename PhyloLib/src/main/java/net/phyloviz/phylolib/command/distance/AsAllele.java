package net.phyloviz.phylolib.command.distance;

import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.Scale;

import java.util.Objects;

/**
 * Responsible for calculating a {@link Matrix distance matrix} from a {@link Dataset phylogenetic dataset} treating a
 * missing call as one more allele.
 * <p>
 * Missing data: every locus is compared and a missing call is a value of its own, so two missing calls at the same
 * locus match and a missing call differs from any allele. This is model §3 {@code as_allele} (Algorithm 3) of the
 * missing-data models document ({@code missing_data_models_formulas.docx}), GrapeTree's {@code -y 2}.
 */
public final class AsAllele extends Distance {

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
			// §3, Algorithm 3, line 6: missing against missing is equal
			if (!Objects.equals(i.locus(l), j.locus(l)))
				differences++;
		return differences;
	}

}
