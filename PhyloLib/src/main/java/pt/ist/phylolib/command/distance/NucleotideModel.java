package pt.ist.phylolib.command.distance;

import pt.ist.phylolib.cli.Options;
import pt.ist.phylolib.command.Expectations;
import pt.ist.phylolib.data.Context;
import pt.ist.phylolib.data.Origin;
import pt.ist.phylolib.data.dataset.Dataset;
import pt.ist.phylolib.data.dataset.Profile;
import pt.ist.phylolib.data.matrix.Scale;
import pt.ist.phylolib.exception.UndefinedDistanceException;

import java.util.List;

/**
 * Responsible for calculating a distance matrix from aligned nucleotide sequences under a substitution model with
 * unequal base frequencies, such as F81, F84 or TN93.
 * <p>
 * The base frequencies π are counted over the whole alignment, as in FastME and ape: the proportion of A, C, G and T
 * among all the bases of all the sequences, leaving out the missing sites. Each pair is then compared at the sites
 * called in both sequences (pairwise deletion), counting the proportions of transitions between purines (A-G),
 * transitions between pyrimidines (C-T) and transversions. With {@code --gamma=α}, the rates of the sites follow a
 * {@link Gamma gamma distribution}.
 * <p>
 * A distance is undefined for a pair with no site called in both, or too divergent for the model, and for an
 * alignment that lacks one of the four bases; PhyloLib then stops before writing any output.
 */
public abstract class NucleotideModel extends Distance {

	private static final String NUCLEOTIDES = "models four nucleotides with their frequencies";
	private static final String NO_SITES = "%s is undefined for profiles %s and %s: they have no site called in both";
	private static final String DIVERGENT = "%s is undefined for profiles %s and %s: they are too divergent for the "
			+ "model";
	private static final String NO_BASE = "%s is undefined: the alignment has no %s";

	/** The base frequencies, in the order A, C, G, T. */
	protected double[] pi;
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
	protected final boolean symmetric() {
		return true;
	}

	@Override
	protected final Scale scale() {
		return Scale.SUBSTITUTIONS;
	}

	@Override
	protected final boolean undefinable() {
		return true;
	}

	@Override
	protected final void prepare(Dataset dataset) {
		long[] counts = new long[4];
		long total = 0;
		for (int i = 0; i < dataset.size(); i++) {
			Profile profile = dataset.profile(i);
			for (int l = 0; l < profile.size(); l++) {
				int base = base(profile.locus(l));
				if (base >= 0) {
					counts[base]++;
					total++;
				}
			}
		}
		pi = new double[4];
		for (int b = 0; b < 4; b++) {
			if (counts[b] == 0)
				throw new UndefinedDistanceException(String.format(NO_BASE, Expectations.name(this), "ACGT".charAt(b)));
			pi[b] = counts[b] / (double) total;
		}
	}

	private static int base(Integer site) {
		if (site == null)
			return -1;
		return switch ((int) site) {
			case 'A' -> 0;
			case 'C' -> 1;
			case 'G' -> 2;
			case 'T' -> 3;
			default -> -1;
		};
	}

	@Override
	protected final double distance(Profile i, Profile j) {
		int comparable = 0;
		int purines = 0;
		int pyrimidines = 0;
		int transversions = 0;
		for (int l = 0; l < i.size(); l++) {
			int a = base(i.locus(l));
			int b = base(j.locus(l));
			if (a < 0 || b < 0)
				continue;
			comparable++;
			if (a == b)
				continue;
			if ((a == 0 && b == 2) || (a == 2 && b == 0))
				purines++;
			else if ((a == 1 && b == 3) || (a == 3 && b == 1))
				pyrimidines++;
			else
				transversions++;
		}
		String name = Expectations.name(this);
		if (comparable == 0)
			throw new UndefinedDistanceException(String.format(NO_SITES, name, i.id(), j.id()));
		if (purines + pyrimidines + transversions == 0)
			return 0;
		double distance = distance(purines / (double) comparable, pyrimidines / (double) comparable,
				transversions / (double) comparable, gamma);
		if (Double.isNaN(distance))
			throw new UndefinedDistanceException(String.format(DIVERGENT, name, i.id(), j.id()));
		return distance;
	}

	/**
	 * Calculates the distance from the proportions of differences of each kind among the sites called in both
	 * sequences.
	 *
	 * @param purines       the proportion of transitions between purines, A-G
	 * @param pyrimidines   the proportion of transitions between pyrimidines, C-T
	 * @param transversions the proportion of transversions
	 * @param gamma         the gamma correction, which may be none
	 * @return the distance, or NaN if the model is undefined for these proportions
	 */
	protected abstract double distance(double purines, double pyrimidines, double transversions, Gamma gamma);

	/**
	 * Gets the term {@code −c · ln(x)}, or its gamma form, or NaN if x is not above 0.
	 *
	 * @param gamma the gamma correction
	 * @param c     the coefficient
	 * @param x     the argument of the logarithm
	 * @return the term
	 */
	protected static double term(Gamma gamma, double c, double x) {
		return x > 0 ? gamma.log(c, x) : Double.NaN;
	}

}
