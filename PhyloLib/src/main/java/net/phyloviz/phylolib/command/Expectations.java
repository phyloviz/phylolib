package net.phyloviz.phylolib.command;

import net.phyloviz.phylolib.data.Origin;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.Scale;

import java.util.Arrays;
import java.util.List;

/**
 * Builds the warnings that commands report when their input does not meet what they assume. A check whose property
 * is not known (such as the scale of a matrix read from a file) gives no warning.
 */
public final class Expectations {

	private static final String SYMMETRIC = "'%s' expects a symmetric matrix, but the matrix is asymmetric";
	private static final String SCALE = "'%s' expects distances on scale %s, but the matrix is on scale %s";
	private static final String ORIGIN = "'%s' %s, which distances from %s data do not meet";

	private Expectations() { }

	/**
	 * Gets the name under which a command is used, the lower-case name of its class.
	 *
	 * @param command the command
	 * @return the name of the command
	 */
	public static String name(Object command) {
		return command.getClass().getSimpleName().toLowerCase();
	}

	/**
	 * Warns if the matrix is not symmetric.
	 *
	 * @param command the name of the command
	 * @param matrix  the input matrix
	 * @return the warning, if any
	 */
	public static List<String> symmetric(String command, Matrix matrix) {
		return matrix.symmetric() ? List.of() : List.of(String.format(SYMMETRIC, command));
	}

	/**
	 * Warns if the scale of the matrix is known and is none of the given ones.
	 *
	 * @param command the name of the command
	 * @param matrix  the input matrix
	 * @param scales  the scales the command expects
	 * @return the warning, if any
	 */
	public static List<String> scale(String command, Matrix matrix, Scale... scales) {
		Scale scale = matrix.kind().scale();
		if (scale == Scale.UNKNOWN || Arrays.asList(scales).contains(scale))
			return List.of();
		String expected = scales.length == 1 ? scales[0].toString() : Arrays.toString(scales);
		return List.of(String.format(SCALE, command, expected, scale));
	}

	/**
	 * Warns if the matrix was computed from the given kind of data.
	 *
	 * @param command    the name of the command
	 * @param matrix     the input matrix
	 * @param origin     the kind of data that does not meet the assumption
	 * @param assumption what the command assumes, such as "assumes a strict molecular clock"
	 * @return the warning, if any
	 */
	public static List<String> notFrom(String command, Matrix matrix, Origin origin, String assumption) {
		return notFrom(command, matrix.kind().origin(), origin, assumption);
	}

	/**
	 * Warns if the data come from the given kind of data.
	 *
	 * @param command    the name of the command
	 * @param actual     the kind of data the input comes from
	 * @param origin     the kind of data that does not meet the assumption
	 * @param assumption what the command assumes, such as "compares nucleotides"
	 * @return the warning, if any
	 */
	public static List<String> notFrom(String command, Origin actual, Origin origin, String assumption) {
		return actual == origin
				? List.of(String.format(ORIGIN, command, assumption, origin.toString().toLowerCase()))
				: List.of();
	}

	/**
	 * Joins several lists of warnings.
	 *
	 * @param warnings the lists of warnings
	 * @return all the warnings, in order
	 */
	@SafeVarargs
	public static List<String> all(List<String>... warnings) {
		return Arrays.stream(warnings).flatMap(List::stream).toList();
	}

}
