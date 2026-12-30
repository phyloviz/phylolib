package net.phyloviz.phylolib.command.distance;

import net.phyloviz.phylolib.command.ICommand;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.MatrixKind;
import net.phyloviz.phylolib.data.matrix.Scale;
import net.phyloviz.phylolib.exception.UndefinedDistanceException;

/**
 * Responsible for calculating a {@link Matrix distance matrix} from a {@link Dataset phylogenetic dataset}.
 */
public abstract class Distance implements ICommand<Dataset, Matrix> {

	/**
	 * Gets the distances between every pair of profiles of the dataset. The distances are computed when they are first
	 * read: the command that reads them decides, from the memory available and from how it reads them, whether to keep
	 * all of them, only some, or none (see {@link net.phyloviz.phylolib.data.matrix.MatrixStoragePlanner}), so that each
	 * distance is computed only once whenever it fits in memory. A distance that is undefined for a pair of profiles,
	 * such as a corrected distance between saturated sequences, throws an {@link UndefinedDistanceException} when it
	 * is read; every command reads all the distances it needs before writing any output, and so does the writing of
	 * the matrix itself.
	 *
	 * @param dataset the dataset
	 * @return the matrix of the distances
	 */
	@Override
	public final Matrix process(Dataset dataset) {
		prepare(dataset);
		return new Matrix(symmetric(), dataset.ids(), (i, j) -> distance(dataset, i, j))
				.describedAs(new MatrixKind(scale(), dataset.origin()));
	}

	private double distance(Dataset dataset, int i, int j) {
		try {
			return distance(dataset.profile(i), dataset.profile(j));
		} catch (UndefinedDistanceException exception) {
			// a symmetric matrix reads the pair with the later profile first; it is reported in the order of the input
			if (symmetric() && i > j)
				distance(dataset.profile(j), dataset.profile(i));
			throw exception;
		}
	}

	/**
	 * Checks the symmetry of the distance matrix calculated by this distance command.
	 *
	 * @return a flag indicating whether the distance matrix calculated by this distance command is symmetric or asymmetric
	 */
	protected abstract boolean symmetric();

	/**
	 * Prepares this distance for the given dataset before any pair is compared, for a distance that depends on the
	 * whole dataset and not only on the pair, such as one that weighs loci by how common they are.
	 * <p>
	 * By default, does nothing.
	 *
	 * @param dataset the dataset whose pairs will be compared
	 */
	protected void prepare(Dataset dataset) { }

	/**
	 * Gets the scale of the distances this distance computes, recorded in the matrices it produces so that later
	 * steps can check it.
	 *
	 * @return the scale of the distances
	 */
	protected abstract Scale scale();

	/**
	 * Calculates the phylogenetic distance between the two given profiles.
	 *
	 * @param i one profile
	 * @param j another profile
	 *
	 * @return the phylogenetic distance between the profiles
	 */
	protected abstract double distance(Profile i, Profile j);

}
