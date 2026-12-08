package pt.ist.phylolib.command.distance;

import pt.ist.phylolib.data.dataset.Dataset;
import pt.ist.phylolib.data.dataset.Profile;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.matrix.Scale;
import pt.ist.phylolib.exception.UndefinedDistanceException;

/**
 * Responsible for calculating a {@link Matrix distance matrix} from a {@link Dataset phylogenetic dataset} as the
 * proportion of differing sites, the p-distance.
 * <p>
 * Missing data: only sites (or loci) called in both profiles are compared (pairwise deletion), and the result is the
 * number of those that differ divided by their number. A gap, {@code N}, {@code ?} or an IUPAC code is missing (see
 * {@link pt.ist.phylolib.data.dataset.FASTA}). The p-distance is undefined for a pair with no site called in both.
 * <p>
 * It gives the proportions that {@code correction jukescantor} expects, and the same values as scikit-bio's
 * {@code pdist} and FastME's {@code -dp}.
 */
public final class PDistance extends Distance {

	private static final String UNDEFINED = "pdistance is undefined for profiles %s and %s: they have no site called "
			+ "in both";

	@Override
	protected boolean symmetric() {
		return true;
	}

	@Override
	protected boolean undefinable() {
		return true;
	}

	@Override
	protected Scale scale() {
		return Scale.PROPORTION;
	}

	@Override
	protected double distance(Profile i, Profile j) {
		int differences = 0;
		int comparable = 0;
		for (int l = 0; l < i.size(); l++) {
			Integer first = i.locus(l);
			Integer second = j.locus(l);
			if (first != null && second != null) {
				comparable++;
				if (!first.equals(second))
					differences++;
			}
		}
		if (comparable == 0)
			throw new UndefinedDistanceException(String.format(UNDEFINED, i.id(), j.id()));
		return differences / (double) comparable;
	}

}
