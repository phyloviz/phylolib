package net.phyloviz.phylolib.command.distance;

/**
 * Responsible for calculating a distance matrix from aligned nucleotide sequences under the model of Tamura and Nei
 * (1993), TN93: unequal base frequencies π and three kinds of differences, transitions between purines (P1, A-G),
 * transitions between pyrimidines (P2, C-T) and transversions (Q):
 * {@code d = −(2πAπG/πR) ln(1 − πR P1/(2πAπG) − Q/(2πR)) − (2πCπT/πY) ln(1 − πY P2/(2πCπT) − Q/(2πY))
 * − 2(πRπY − πAπGπY/πR − πCπTπR/πY) ln(1 − Q/(2πRπY))}. It gives the same values as FastME's {@code -dT} and
 * scikit-bio's {@code tn93} (see {@link NucleotideModel} for the base frequencies).
 */
public final class TN93 extends NucleotideModel {

	@Override
	protected double distance(double purines, double pyrimidines, double transversions, Gamma gamma) {
		double ag = pi[0] * pi[2];
		double ct = pi[1] * pi[3];
		double r = pi[0] + pi[2];
		double y = pi[1] + pi[3];
		double first = 1 - r * purines / (2 * ag) - transversions / (2 * r);
		double second = 1 - y * pyrimidines / (2 * ct) - transversions / (2 * y);
		double third = 1 - transversions / (2 * r * y);
		return term(gamma, 2 * ag / r, first) + term(gamma, 2 * ct / y, second)
				+ term(gamma, 2 * (r * y - ag * y / r - ct * r / y), third);
	}

}
