package net.phyloviz.phylolib.command.distance;

import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.command.Expectations;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.Origin;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.Scale;
import net.phyloviz.phylolib.exception.UndefinedDistanceException;

import java.util.List;

/**
 * Responsible for calculating a {@link Matrix distance matrix} from a {@link Dataset phylogenetic dataset} using the Kimura distance calculation.
 * <p>
 * The Kimura two-parameter distance (K80) is {@code −½ ln(1 − 2P − Q) − ¼ ln(1 − 2Q)}, where P and Q are the
 * proportions of transitions (A↔G, C↔T) and of transversions.
 * <p>
 * Missing data: only sites called in both sequences are compared (pairwise deletion), so P and Q are proportions of
 * those sites. A gap, {@code N}, {@code ?} or an IUPAC code is missing (see {@link net.phyloviz.phylolib.data.dataset.FASTA}).
 * With {@code --gamma=α}, the rates of the sites follow a {@link Gamma gamma distribution}:
 * {@code d = α(½(1 − 2P − Q)^(−1/α) + ¼(1 − 2Q)^(−1/α) − ¾)}.
 * <p>
 * The distance is undefined for a pair with no site called in both, or too divergent for the logarithms
 * ({@code 1 − 2P − Q ≤ 0} or {@code 1 − 2Q ≤ 0}). It gives the same values as scikit-bio's {@code k2p} and FastME's
 * {@code -dK}.
 */
public final class Kimura extends Distance {

	private static final String NO_SITES = "kimura is undefined for profiles %s and %s: they have no site called in "
			+ "both";
	private static final String DIVERGENT = "kimura is undefined for profiles %s and %s: with P = %s transitions and "
			+ "Q = %s transversions per site, 1 - 2P - Q and 1 - 2Q must be above 0";

	@Override
	protected boolean symmetric() {
		return true;
	}

	private static final String NUCLEOTIDES = "compares nucleotides, telling transitions (A-G, C-T) from transversions";

	private Gamma gamma = Gamma.none();

	@Override
	public void init(Context context, Options options) {
		gamma = Gamma.of(options, Expectations.name(this));
	}

	/**
	 * Sets the gamma correction, as with {@code --gamma}.
	 *
	 * @param gamma the gamma correction
	 */
	void gamma(Gamma gamma) {
		this.gamma = gamma;
	}

	@Override
	public List<String> warnings(Dataset dataset) {
		String name = Expectations.name(this);
		return Expectations.all(
				Expectations.notFrom(name, dataset.origin(), Origin.ALLELIC, NUCLEOTIDES),
				Expectations.notFrom(name, dataset.origin(), Origin.BINARY, NUCLEOTIDES));
	}

	@Override
	protected Scale scale() {
		return Scale.SUBSTITUTIONS;
	}

	@Override
	protected double distance(Profile i, Profile j) {
		int transitions = 0;
		int transversions = 0;
		int comparable = 0;
		for (int l = 0; l < i.size(); l++) {
			Integer first = i.locus(l);
			Integer second = j.locus(l);
			if (first == null || second == null)
				continue;
			comparable++;
			if (first.equals(second))
				continue;
			int min = Math.min(first, second);
			int max = Math.max(first, second);
			if ((min == 'A' && max == 'G') || (min == 'C' && max == 'T'))
				transitions++;
			else
				transversions++;
		}
		if (comparable == 0)
			throw new UndefinedDistanceException(String.format(NO_SITES, i.id(), j.id()));
		if (transitions + transversions == 0)
			return 0;
		// 1 - 2P - Q and 1 - 2Q, as whole numbers of sites over the comparable sites, so that a pair at the limit is
		// exactly 0 and not a rounding error just above it
		int transitionsTerm = comparable - 2 * transitions - transversions;
		int transversionsTerm = comparable - 2 * transversions;
		if (transitionsTerm <= 0 || transversionsTerm <= 0)
			throw new UndefinedDistanceException(String.format(DIVERGENT, i.id(), j.id(),
					transitions / (double) comparable, transversions / (double) comparable));
		return gamma.log(0.5, transitionsTerm / (double) comparable)
				+ gamma.log(0.25, transversionsTerm / (double) comparable);
	}

}
