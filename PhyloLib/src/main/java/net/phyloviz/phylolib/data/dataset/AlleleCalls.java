package net.phyloviz.phylolib.data.dataset;

import java.util.Locale;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Interprets the allele calls of allelic profiles (MLST, cgMLST, wgMLST, MLVA).
 * <p>
 * Each call is classified as one of three {@link Kind kinds}:
 * <ul>
 *     <li>an allele: a non-negative integer, optionally written as an inferred allele ({@code INF-12}) or with a
 *     leading {@code *}; leading zeros are ignored, so {@code 007}, {@code INF-7} and {@code *7} are the same
 *     allele;</li>
 *     <li>a missing call: the allele {@code 0} or any of the {@link #MISSING_CODES missing codes}, compared without
 *     regard to case;</li>
 *     <li>an unrecognised value: anything else. Parsers treat it as a missing call and report it.</li>
 * </ul>
 * To support a new missing-data code, add it to {@link #MISSING_CODES}.
 * <p>
 * This is the encoding of the allele matrix A in the missing-data models document
 * ({@code missing_data_models_formulas.docx}, introduction): a missing call is the value 0 there and {@code null} in a
 * {@link Profile}, and alleles are encoded independently within each locus.
 */
public final class AlleleCalls {

	/**
	 * Values that denote a missing call, in upper case. Besides the generic codes, it includes the classification
	 * codes that chewBBACA writes in place of an allele.
	 */
	public static final Set<String> MISSING_CODES = Set.of(
			"", "-", "?", "N", "NA", "0",
			"LNF", "PLNF", "ASM", "ALM", "NIPH", "NIPHEM", "PLOT3", "PLOT5", "LOTSC", "PAMA");

	private static final Pattern ALLELE = Pattern.compile("(?:INF-)?\\*?0*(\\d+)");

	private static final Call MISSING = new Call(Kind.MISSING, null);
	private static final Call UNRECOGNISED = new Call(Kind.UNRECOGNISED, null);

	private AlleleCalls() { }

	/**
	 * Classifies one allele call.
	 *
	 * @param value the call as written in the input
	 * @return the classified call, carrying the canonical allele label when it is an allele
	 */
	public static Call parse(String value) {
		String normalized = value.strip().toUpperCase(Locale.ROOT);
		if (MISSING_CODES.contains(normalized))
			return MISSING;
		Matcher matcher = ALLELE.matcher(normalized);
		if (!matcher.matches())
			return UNRECOGNISED;
		String allele = matcher.group(1);
		return allele.equals("0") ? MISSING : new Call(Kind.ALLELE, allele);
	}

	/**
	 * The kinds of allele call.
	 */
	public enum Kind {
		ALLELE, MISSING, UNRECOGNISED
	}

	/**
	 * A classified allele call.
	 *
	 * @param kind   the kind of the call
	 * @param allele the canonical allele label (digits without leading zeros), or {@code null} when the call is not an
	 *               allele
	 */
	public record Call(Kind kind, String allele) { }

}
