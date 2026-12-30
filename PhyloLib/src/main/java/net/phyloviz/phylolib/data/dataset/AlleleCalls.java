package net.phyloviz.phylolib.data.dataset;

import java.util.Locale;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Interprets the allele calls of allelic profiles (MLST, cgMLST, wgMLST, MLVA).
 * <p>
 * Each call is either a {@link Kind#MISSING missing call} or an {@link Kind#ALLELE allele}:
 * <ul>
 *     <li>a missing call: the allele {@code 0}, a negative number such as {@code -1}, or any of the
 *     {@link #MISSING_CODES missing codes}, compared without regard to case;</li>
 *     <li>a numbered allele: a non-negative integer, optionally written as an inferred allele ({@code INF-12}) or
 *     with a leading {@code *}; leading zeros are ignored, so {@code 007}, {@code INF-7} and {@code *7} are the same
 *     allele;</li>
 *     <li>any other value is an allele label, such as a hashed allele ({@code c4ca4238a0b923820dcc509a6f75849b}),
 *     kept exactly as written: labels that differ only in case are different alleles, as hashes in Base64 can.</li>
 * </ul>
 * To support a new missing-data code, add it to {@link #MISSING_CODES}.
 * <p>
 * This is the encoding of the allele matrix A in the missing-data models document
 * ({@code missing_data_models_formulas.docx}, introduction): a missing call is the value 0 there and {@code null} in a
 * {@link Profile}, and alleles are encoded independently within each locus.
 */
public final class AlleleCalls {

	/**
	 * Values that denote a missing call, in upper case. Besides the generic codes, it includes the ones that tables
	 * written by other programs hold in place of a value, such as {@code NaN} from pandas, {@code NULL} from a
	 * database and {@code .} from the variant-call formats, and the classification codes that chewBBACA writes in
	 * place of an allele. A negative number is a missing call as well; it is not in this set, which holds only whole
	 * values.
	 */
	public static final Set<String> MISSING_CODES = Set.of(
			"", "-", "?", ".", "N", "NA", "NAN", "NULL", "NONE", "#N/A", "0",
			"LNF", "PLNF", "ASM", "ALM", "NIPH", "NIPHEM", "PLOT3", "PLOT5", "LOTSC", "PAMA");

	private static final Pattern NUMBER = Pattern.compile("(?:INF-)?\\*?0*(\\d+)");
	/** A number below zero, which some programs write for a call they could not make, such as {@code -1}. */
	private static final Pattern NEGATIVE = Pattern.compile("-0*\\d+");

	private static final Call MISSING = new Call(Kind.MISSING, null, false);

	private AlleleCalls() { }

	/**
	 * Classifies one allele call.
	 *
	 * @param value the call as written in the input
	 * @return the classified call, carrying the allele label when it is an allele: the number without leading zeros
	 * for a numbered allele, and the value as written, without surrounding spaces, otherwise
	 */
	public static Call parse(String value) {
		String stripped = value.strip();
		String normalized = stripped.toUpperCase(Locale.ROOT);
		if (MISSING_CODES.contains(normalized) || NEGATIVE.matcher(normalized).matches())
			return MISSING;
		Matcher matcher = NUMBER.matcher(normalized);
		if (!matcher.matches())
			return new Call(Kind.ALLELE, stripped, false);
		String allele = matcher.group(1);
		return allele.equals("0") ? MISSING : new Call(Kind.ALLELE, allele, true);
	}

	/**
	 * The kinds of allele call.
	 */
	public enum Kind {
		ALLELE, MISSING
	}

	/**
	 * A classified allele call.
	 *
	 * @param kind     the kind of the call
	 * @param allele   the allele label, or {@code null} when the call is missing
	 * @param numbered whether the allele is a number, such as {@code 12}, rather than a label, such as a hash
	 */
	public record Call(Kind kind, String allele, boolean numbered) { }

}
