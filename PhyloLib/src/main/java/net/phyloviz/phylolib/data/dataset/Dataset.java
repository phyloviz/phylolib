package net.phyloviz.phylolib.data.dataset;

import net.phyloviz.phylolib.data.Origin;

import java.util.Arrays;
import java.util.List;

/**
 * Represents a phylogenetic dataset as {@link Profile profiles}.
 */
public final class Dataset {

	private final Profile[] profiles;
	private final Origin origin;

	/**
	 * Creates a phylogenetic dataset corresponding to the given profiles.
	 *
	 * @param profiles the profiles to composing this dataset
	 */
	public Dataset(List<Profile> profiles) {
		this(profiles, Origin.UNKNOWN);
	}

	/**
	 * Creates a phylogenetic dataset corresponding to the given profiles, which come from the given kind of data.
	 *
	 * @param profiles the profiles composing this dataset
	 * @param origin   the kind of data the profiles come from
	 */
	public Dataset(List<Profile> profiles, Origin origin) {
		this.profiles = profiles.toArray(Profile[]::new);
		this.origin = origin;
	}

	/**
	 * Gets the kind of data the profiles of this dataset come from.
	 *
	 * @return the origin of this dataset
	 */
	public Origin origin() {
		return origin;
	}

	public String[] ids() {
		return Arrays.stream(profiles).map(Profile::id).toArray(String[]::new);
	}

	public int size() {
		return profiles.length;
	}

	public Profile profile(int i) {
		return profiles[i];
	}

}
