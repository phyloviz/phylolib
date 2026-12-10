package net.phyloviz.phylolib.command.filter;

import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.logging.Log;

import java.util.List;
import java.util.stream.IntStream;

/**
 * Responsible for keeping only the profiles (isolates) with calls at no less than a given proportion τ of the loci.
 * <p>
 * This is the optional isolate threshold that accompanies model §10 {@code core_filter_absolute} in the missing-data
 * models document ({@code missing_data_models_formulas.docx}): a profile is kept if
 * {@code called ≥ τ · L}, where L is the number of loci.
 */
public final class Isolates extends Filter {

	private static final String KEPT = "Kept %d of %d profiles with calls at no less than %s of %d loci";
	private static final String TOO_FEW = "Fewer than two profiles have calls at no less than %s of the loci";

	@Override
	public Dataset process(Dataset dataset) {
		int loci = dataset.profile(0).size();
		List<Profile> kept = IntStream.range(0, dataset.size())
				.mapToObj(dataset::profile)
				.filter(p -> reaches(p.size() - p.missing(), threshold(), loci))
				.toList();
		Log.info(KEPT, kept.size(), dataset.size(), threshold(), loci);
		if (kept.size() < 2)
			throw new IllegalStateException(String.format(TOO_FEW, threshold()));
		return new Dataset(kept, dataset.origin());
	}

}
