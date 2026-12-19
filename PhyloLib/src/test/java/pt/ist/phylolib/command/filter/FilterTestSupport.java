package pt.ist.phylolib.command.filter;

import pt.ist.phylolib.cli.Option;
import pt.ist.phylolib.cli.Options;
import pt.ist.phylolib.data.dataset.Dataset;
import pt.ist.phylolib.data.dataset.Profile;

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
