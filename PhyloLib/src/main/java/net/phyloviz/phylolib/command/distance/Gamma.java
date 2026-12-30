package net.phyloviz.phylolib.command.distance;

import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;

/**
 * The gamma correction for rate heterogeneity among sites, given with {@code --gamma=α}: the rates of the sites follow
 * a gamma distribution of shape α, and each logarithm {@code −c · ln(x)} of a substitution model becomes
 * {@code c · α · (x^(−1/α) − 1)} (Jin and Nei 1990). Without {@code --gamma}, every site evolves at the same rate.
 */
public final class Gamma {

	private static final String INVALID = "%s: --gamma must be a number above 0, not '%s'";

	private final Double alpha;

	private Gamma(Double alpha) {
		this.alpha = alpha;
	}

	/**
	 * Reads {@code --gamma} from the given options.
	 *
	 * @param options the options of a command
	 * @param command the name of the command, for the error message
	 * @return the correction, which may be none
	 */
	public static Gamma of(Options options, String command) {
		String value = options.remove(Option.GAMMA);
		if (value == null)
			return new Gamma(null);
		double alpha = Double.parseDouble(value);
		if (!(alpha > 0) || Double.isInfinite(alpha))
			throw new IllegalArgumentException(String.format(INVALID, command, value));
		return new Gamma(alpha);
	}

	/**
	 * Gets no gamma correction.
	 *
	 * @return the absence of a gamma correction
	 */
	public static Gamma none() {
		return new Gamma(null);
	}

	/**
	 * Gets a gamma correction of the given shape.
	 *
	 * @param alpha the shape α, above 0
	 * @return the correction
	 */
	public static Gamma of(double alpha) {
		return new Gamma(alpha);
	}

	/**
	 * Gets the term {@code −c · ln(x)} of a substitution model, or its gamma form {@code c · α · (x^(−1/α) − 1)}.
	 *
	 * @param c the coefficient of the logarithm
	 * @param x the argument of the logarithm, above 0
	 * @return the term
	 */
	public double log(double c, double x) {
		return alpha == null ? -c * Math.log(x) : c * alpha * (Math.pow(x, -1.0 / alpha) - 1);
	}

}
