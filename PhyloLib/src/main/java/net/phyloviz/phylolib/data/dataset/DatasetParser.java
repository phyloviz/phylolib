package net.phyloviz.phylolib.data.dataset;

import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.data.IReader;
import net.phyloviz.phylolib.data.Origin;
import net.phyloviz.phylolib.logging.Log;

import java.util.ArrayList;
import java.util.Iterator;
import java.util.List;
import java.util.stream.Stream;

/**
 * Responsible for parsing {@link Dataset phylogenetic datasets} from Strings.
 */
public abstract class DatasetParser implements IReader<Dataset> {

	private static final String INVALID = "Ignored invalid profile '%s'";
	private static final String NO_CALLS = "Ignored profile '%s' with no called loci";
	private static final String SUMMARY = "Read %d profiles with %d loci; %d of %d calls are missing (%.1f%%)";

	@Override
	public Dataset parse(Stream<String> data, Options options) {
		Iterator<String> iterator = data.iterator();
		List<Profile> profiles = new ArrayList<>();
		init(iterator);
		while (iterator.hasNext()) {
			Profile profile = parse(iterator);
			if (profile == null)
				continue;
			if (profile.size() <= 1 || (!profiles.isEmpty() && profile.size() != profiles.getFirst().size()))
				Log.warning(INVALID, Log.shorten(profile.id()));
			else if (profile.missing() == profile.size())
				Log.warning(NO_CALLS, Log.shorten(profile.id()));
			else
				profiles.add(profile);
		}
		finish();
		if (profiles.size() <= 1)
			return null;
		summarize(profiles);
		return new Dataset(profiles, origin());
	}

	private static void summarize(List<Profile> profiles) {
		int loci = profiles.getFirst().size();
		long calls = (long) profiles.size() * loci;
		long missing = profiles.stream().mapToLong(Profile::missing).sum();
		Log.info(SUMMARY, profiles.size(), loci, missing, calls, 100.0 * missing / calls);
	}

	/**
	 * Initializes the state of the processor by parsing the first lines of the dataset.
	 * <p>
	 * By default, does not parse anything.
	 *
	 * @param iterator the iterator containing the lines of the dataset
	 */
	protected void init(Iterator<String> iterator) { }

	/**
	 * Finalizes the state of the processor once every profile has been parsed, for example to report what was read.
	 * <p>
	 * By default, does nothing.
	 */
	protected void finish() { }

	/**
	 * Gets the kind of data this format holds, recorded in the datasets it parses.
	 * <p>
	 * By default, {@link Origin#UNKNOWN}.
	 *
	 * @return the origin of the data in this format
	 */
	protected Origin origin() {
		return Origin.UNKNOWN;
	}

	/**
	 * Parses one profile from the given Strings.
	 *
	 * @param iterator the iterator containing the lines of the dataset
	 *
	 * @return a new profile resultant from parsing lines of the dataset, or {@code null} if the lines parsed hold no
	 * profile, such as a header
	 */
	protected abstract Profile parse(Iterator<String> iterator);

}
