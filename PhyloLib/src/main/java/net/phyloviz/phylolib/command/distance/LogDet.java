package net.phyloviz.phylolib.command.distance;

import net.phyloviz.phylolib.command.Expectations;
import net.phyloviz.phylolib.data.Origin;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.matrix.Scale;
import net.phyloviz.phylolib.exception.UndefinedDistanceException;

import java.util.List;

/**
 * Responsible for calculating a distance matrix from aligned nucleotide sequences with the LogDet transformation
 * (Lockhart et al. 1994), also called the paralinear distance (Lake 1994):
 * {@code d = −¼ (ln det F − ½ ln(fA·fC·fG·fT · gA·gC·gG·gT))}, where F is the 4 × 4 matrix of the proportions of sites
 * with each pair of bases in the two sequences, and f and g are its row and column sums, the base frequencies of each
 * sequence. It does not assume that the base frequencies are the same along the tree, and has no gamma form.
 * <p>
 * Missing data: only sites called in both sequences are counted (pairwise deletion), so F, f and g are proportions of
 * those sites. The distance is undefined for a pair with no site called in both, with a base missing from one of the
 * two sequences, or too divergent ({@code det F ≤ 0}); PhyloLib then stops before writing any output. It is the
 * formula of PHYLIP's {@code dnadist} and gives the same values as scikit-bio's {@code paralin}; FastME's {@code -dL}
 * uses another formula, with {@code −½ ln det F}.
 */
public final class LogDet extends Distance {

	private static final String NUCLEOTIDES = "compares the four nucleotides of the two sequences";
	private static final String NO_SITES = "logdet is undefined for profiles %s and %s: they have no site called in "
			+ "both";
	private static final String UNDEFINED = "logdet is undefined for profiles %s and %s: %s";

	@Override
	public List<String> warnings(Dataset dataset) {
		String name = Expectations.name(this);
		return Expectations.all(
				Expectations.notFrom(name, dataset.origin(), Origin.ALLELIC, NUCLEOTIDES),
				Expectations.notFrom(name, dataset.origin(), Origin.BINARY, NUCLEOTIDES));
	}

	@Override
	protected boolean symmetric() {
		return true;
	}

	@Override
	protected Scale scale() {
		return Scale.SUBSTITUTIONS;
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
	protected double distance(Profile i, Profile j) {
		long[][] counts = new long[4][4];
		long comparable = 0;
		boolean different = false;
		for (int l = 0; l < i.size(); l++) {
			int a = base(i.locus(l));
			int b = base(j.locus(l));
			if (a >= 0 && b >= 0) {
				counts[a][b]++;
				comparable++;
				different |= a != b;
			}
		}
		if (comparable == 0)
			throw new UndefinedDistanceException(String.format(NO_SITES, i.id(), j.id()));
		// sequences equal over the sites called in both are 0 apart, whichever bases those sites hold, so this is
		// decided before the checks below, which a pair holding only two or three of the four bases would not pass
		if (!different)
			return 0;
		double[][] f = new double[4][4];
		double[] rows = new double[4];
		double[] columns = new double[4];
		for (int a = 0; a < 4; a++)
			for (int b = 0; b < 4; b++) {
				f[a][b] = counts[a][b] / (double) comparable;
				rows[a] += f[a][b];
				columns[b] += f[a][b];
			}
		double frequencies = 0;
		for (int a = 0; a < 4; a++) {
			if (rows[a] == 0 || columns[a] == 0)
				throw new UndefinedDistanceException(String.format(UNDEFINED, i.id(), j.id(),
						"base " + "ACGT".charAt(a) + " is missing from one of them"));
			frequencies += Math.log(rows[a]) + Math.log(columns[a]);
		}
		double determinant = determinant(f);
		if (!(determinant > 0))
			throw new UndefinedDistanceException(String.format(UNDEFINED, i.id(), j.id(),
					"they are too divergent (det F ≤ 0)"));
		return -0.25 * (Math.log(determinant) - 0.5 * frequencies);
	}

	/** The determinant of a square matrix, by Gaussian elimination with partial pivoting. */
	static double determinant(double[][] matrix) {
		int n = matrix.length;
		double[][] m = new double[n][];
		for (int r = 0; r < n; r++)
			m[r] = matrix[r].clone();
		double determinant = 1;
		for (int c = 0; c < n; c++) {
			int pivot = c;
			for (int r = c + 1; r < n; r++)
				if (Math.abs(m[r][c]) > Math.abs(m[pivot][c]))
					pivot = r;
			if (m[pivot][c] == 0)
				return 0;
			if (pivot != c) {
				double[] swap = m[pivot];
				m[pivot] = m[c];
				m[c] = swap;
				determinant = -determinant;
			}
			determinant *= m[c][c];
			for (int r = c + 1; r < n; r++) {
				double factor = m[r][c] / m[c][c];
				for (int k = c; k < n; k++)
					m[r][k] -= factor * m[c][k];
			}
		}
		return determinant;
	}

}
