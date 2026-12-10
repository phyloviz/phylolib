package net.phyloviz.phylolib.data.dataset;

import java.util.Arrays;
import java.util.Objects;
import java.util.stream.Stream;

/**
 * Represents a profile as an id and a set of loci. A locus whose value is {@code null} is a missing call.
 */
public final class Profile {

	private final String id;
	private final Integer[] loci;

	/**
	 * Creates a profile corresponding to the given id and loci represented by characters. A space or a {@code -} is a
	 * missing call.
	 *
	 * @param id   the id of this profile
	 * @param loci the characters composing the loci of this profile
	 */
	public Profile(String id, String loci) {
		this(id, loci.chars().mapToObj(value -> value == ' ' || value == '-' ? null : value).toArray(Integer[]::new));
	}

	/**
	 * Creates a profile corresponding to the given id and loci. A {@code null} locus is a missing call.
	 *
	 * @param id   the id of this profile
	 * @param loci the values of the loci of this profile; the array is used as given, not copied
	 */
	public Profile(String id, Integer[] loci) {
		this.id = id;
		this.loci = Objects.requireNonNull(loci);
	}

	/**
	 * Creates a profile corresponding to the given id and loci represented by allele calls, read with
	 * {@link AlleleCalls}. Missing codes and unrecognised values become missing calls, and so does an allele whose
	 * label does not fit in an {@code int}.
	 *
	 * @param id   the id of this profile
	 * @param loci the allele calls composing the loci of this profile
	 * @deprecated parse allele calls with a {@link DatasetParser}, such as {@link ML}, and use
	 * {@link #Profile(String, Integer[])}. A parser keeps alleles consistent across profiles and supports labels of
	 * any size.
	 */
	@Deprecated
	public Profile(String id, Stream<String> loci) {
		this(id, loci.map(Profile::allele).toArray(Integer[]::new));
	}

	private static Integer allele(String value) {
		AlleleCalls.Call call = AlleleCalls.parse(value);
		if (call.kind() != AlleleCalls.Kind.ALLELE)
			return null;
		try {
			return Integer.valueOf(call.allele());
		} catch (NumberFormatException exception) {
			return null;
		}
	}

	public String id() {
		return id;
	}

	public int size() {
		return loci.length;
	}

	public Integer locus(int i) {
		return loci[i];
	}

	/**
	 * Counts the missing calls of this profile.
	 *
	 * @return the number of loci whose value is missing
	 */
	public int missing() {
		return (int) Arrays.stream(loci).filter(Objects::isNull).count();
	}

}
