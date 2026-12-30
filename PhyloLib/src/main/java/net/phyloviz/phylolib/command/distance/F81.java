package net.phyloviz.phylolib.command.distance;

/**
 * Responsible for calculating a distance matrix from aligned nucleotide sequences under the model of Felsenstein
 * (1981), F81: the Jukes and Cantor model with unequal base frequencies π,
 * {@code d = −B ln(1 − p/B)} with {@code B = 1 − Σ π²} and p the proportion of differing sites. With equal
 * frequencies it is {@code jukescantor}. It gives the same values as FastME's {@code -d1} and scikit-bio's {@code f81}
 * (see {@link NucleotideModel} for the base frequencies).
 */
public final class F81 extends NucleotideModel {

	@Override
	protected double distance(double purines, double pyrimidines, double transversions, Gamma gamma) {
		double p = purines + pyrimidines + transversions;
		double b = 1 - (pi[0] * pi[0] + pi[1] * pi[1] + pi[2] * pi[2] + pi[3] * pi[3]);
		return term(gamma, b, 1 - p / b);
	}

}
