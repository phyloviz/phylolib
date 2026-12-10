package net.phyloviz.phylolib.command.filter;

import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;

import java.util.Arrays;

final class FilterTestSupport {

	private FilterTestSupport() { }

	/**
	 * Builds a dataset from profiles written one character per locus, a space being a missing call.
	 */
	static Dataset dataset(String... profiles) {
		return new Dataset(Arrays.stream(profiles).map(p -> new Profile(p, p)).toList());
	}

	static <F extends Filter> F filter(F filter, String threshold) {
		Options options = new Options();
		if (threshold != null)
			options.put(Option.THRESHOLD, threshold);
		filter.init(null, options);
		return filter;
	}

}
