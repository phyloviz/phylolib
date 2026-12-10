package net.phyloviz.phylolib.command.distance;

import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.Scale;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

/**
 * Responsible for calculating a {@link Matrix distance matrix} from a {@link Dataset phylogenetic dataset} using the
 * asymmetric distance of GrapeTree's MSTree V2 for wgMLST schemes, whose accessory loci may be truly absent.
 * <p>
 * Missing data: as in {@link Asymmetric}, only loci called in the reference profile {@code j} are compared, but a
 * locus missing in {@code i} and called in {@code j} counts {@code p_l} instead of a full difference, where
 * {@code p_l = n_l (n_l − 1) / (N (N − 1))}, n_l is the number of distinct profiles calling locus l and N the number
 * of distinct profiles: about 1 for a core locus that almost every profile has, about 0 for a rare accessory locus.
 * Identical profiles count once, as in GrapeTree, which joins them before computing distances. The result is
 * {@code (diff + Σ p_l) / obs}, with obs the number of loci called in the reference. This is model §7
 * {@code asymmetric --wgMLST} of the missing-data models document ({@code missing_data_models_formulas.docx}),
 * GrapeTree's {@code asymmetric_wgMLST}, on the same scale as the distance matrix GrapeTree writes. When the reference
 * has no called locus, the distance is 1, the largest value on this scale.
 */
public final class WgMLST extends Distance {

	private double[] prevalence;

	@Override
	protected boolean symmetric() {
		return false;
	}

	@Override
	protected Scale scale() {
		return Scale.PROPORTION;
	}

	@Override
	protected void prepare(Dataset dataset) {
		int loci = dataset.size() == 0 ? 0 : dataset.profile(0).size();
		prevalence = new double[loci];
		// identical profiles count once, as GrapeTree joins them before computing distances ({@code nonredundant})
		Set<List<Integer>> distinct = new HashSet<>();
		for (int i = 0; i < dataset.size(); i++) {
			Profile profile = dataset.profile(i);
			List<Integer> calls = new ArrayList<>(loci);
			for (int l = 0; l < loci; l++)
				calls.add(profile.locus(l));
			distinct.add(calls);
		}
		int n = distinct.size();
		if (n < 2)
			return;
		double pairs = (double) n * (n - 1);
		for (int l = 0; l < loci; l++) {
			long called = 0;
			for (List<Integer> calls : distinct)
				if (calls.get(l) != null)
					called++;
			// §7: probability that two distinct profiles drawn without replacement both call locus l
			prevalence[l] = called * (called - 1) / pairs;
		}
	}

	@Override
	protected double distance(Profile i, Profile j) {
		double differences = 0;
		double observed = 0;
		for (int l = 0; l < i.size(); l++) {
			if (j.locus(l) == null)
				continue;
			observed++;
			if (i.locus(l) == null)
				// §7: absent in i but called in the reference j, weighted by how common the locus is
				differences += prevalence[l];
			else if (!i.locus(l).equals(j.locus(l)))
				differences++;
		}
		if (observed == 0)
			return 1;
		return differences / observed;
	}

}
