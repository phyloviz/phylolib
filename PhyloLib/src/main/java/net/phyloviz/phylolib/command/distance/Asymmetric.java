package net.phyloviz.phylolib.command.distance;

import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.Scale;
import net.phyloviz.phylolib.reflection.Alias;

/**
 * Responsible for calculating a {@link Matrix distance matrix} from a {@link Dataset phylogenetic dataset} using the
 * asymmetric distance of GrapeTree's MSTree V2. Its former name, {@code grapetree}, is a deprecated alias.
 * <p>
 * Missing data: only loci called in the reference profile {@code j} are compared, so the matrix is asymmetric. This
 * is model §6 {@code asymmetric} (Algorithm 5) of the missing-data models document
 * ({@code missing_data_models_formulas.docx}), the distance of MSTree V2. It returns {@code diff / obs}, a proportion;
 * GrapeTree builds its trees from {@code L · diff / obs}, which differs by the constant factor L (§6), and writes
 * {@code diff / obs} as its distance matrix, the same values as here. When the reference has no called locus, nothing
 * can be compared and the distance is 1, the largest value on this scale. For wgMLST schemes, see {@link WgMLST}.
 */
@Alias(value = "grapetree", deprecated = true)
public final class Asymmetric extends Distance {

	@Override
	protected boolean symmetric() {
		return false;
	}

	@Override
	protected Scale scale() {
		return Scale.PROPORTION;
	}

	@Override
	protected double distance(Profile i, Profile j) {
		double differences = 0;
		double nonmissing = 0;
		for (int l = 0; l < i.size(); l++) {
			// §6, Algorithm 5, line 6: mask on the reference j only
			if (j.locus(l) != null) {
				nonmissing++;
				if (!j.locus(l).equals(i.locus(l)))
					differences++;
			}
		}
		if (nonmissing == 0)
			return 1;
		// §6, Algorithm 5, line 9, on the PhyloLib scale diff / obs
		return differences / nonmissing;
	}

}
