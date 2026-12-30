package net.phyloviz.phylolib.command.filter;

import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.logging.Log;

import java.util.ArrayList;
import java.util.List;
import java.util.stream.IntStream;

/**
 * Responsible for keeping only the loci called in at least a given proportion τ of the profiles.
 * <p>
 * This is the first step of model §10 {@code core_filter_absolute} (Algorithm 9, lines 1 to 4) of the missing-data
 * models document ({@code missing_data_models_formulas.docx}): locus l is kept if {@code n_l ≥ τ · N}, where n_l is
 * the number of profiles with a call at l and N the number of profiles. Followed by {@code distance hamming} (§4) it
 * gives §10; with τ = 1 only loci called in every profile are kept, which gives §2 {@code complete_delete}.
 */
public final class Loci extends Filter {

	private static final String KEPT = "Kept %d of %d loci called in at least %s of %d profiles";
	private static final String NONE = "No locus is called in at least %s of the profiles";
	private static final String EMPTY = "%d profile(s) have no called locus left; consider 'filter isolates'";

	@Override
	public Dataset process(Dataset dataset) {
		int profiles = dataset.size();
		int loci = dataset.profile(0).size();
		int[] kept = IntStream.range(0, loci)
				.filter(l -> reaches(called(dataset, l), threshold(), profiles))
				.toArray();
		Log.info(KEPT, kept.length, loci, threshold(), profiles);
		if (kept.length == 0)
			throw new IllegalStateException(String.format(NONE, threshold()));
		List<Profile> filtered = new ArrayList<>(profiles);
		for (int i = 0; i < profiles; i++) {
			Profile profile = dataset.profile(i);
			filtered.add(new Profile(profile.id(), IntStream.of(kept).mapToObj(profile::locus).toArray(Integer[]::new)));
		}
		long empty = filtered.stream().filter(p -> p.missing() == p.size()).count();
		if (empty > 0)
			Log.warning(EMPTY, empty);
		return new Dataset(filtered, dataset.origin());
	}

	private static long called(Dataset dataset, int locus) {
		return IntStream.range(0, dataset.size()).filter(i -> dataset.profile(i).locus(locus) != null).count();
	}

}
