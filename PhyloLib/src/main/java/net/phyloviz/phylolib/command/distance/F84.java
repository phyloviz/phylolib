package net.phyloviz.phylolib.command.distance;

/**
 * Responsible for calculating a distance matrix from aligned nucleotide sequences under the F84 model (Felsenstein,
 * in PHYLIP 1984; Kishino and Hasegawa 1989): Kimura's two parameters with unequal base frequencies π. With
 * {@code A = πAπG/πR + πCπT/πY}, {@code B = πAπG + πCπT} and {@code C = πRπY}, and P and Q the proportions of
 * transitions and transversions,
 * {@code d = −2A ln(1 − P/(2A) − (A − B)Q/(2AC)) − 2(B + C − A) ln(1 − Q/(2C))}. With equal frequencies it is
 * {@code kimura}. It gives the same values as FastME's {@code -d4} and scikit-bio's {@code f84} (see
 * {@link NucleotideModel} for the base frequencies).
 */
public final class F84 extends NucleotideModel {

	@Override
	protected double distance(double purines, double pyrimidines, double transversions, Gamma gamma) {
		double p = purines + pyrimidines;
		double q = transversions;
		double r = pi[0] + pi[2];
		double y = pi[1] + pi[3];
		double a = pi[0] * pi[2] / r + pi[1] * pi[3] / y;
		double b = pi[0] * pi[2] + pi[1] * pi[3];
		double c = r * y;
		double first = 1 - p / (2 * a) - q * (a - b) / (2 * a * c);
		double second = 1 - q / (2 * c);
		return term(gamma, 2 * a, first) + term(gamma, 2 * (b + c - a), second);
	}

}
