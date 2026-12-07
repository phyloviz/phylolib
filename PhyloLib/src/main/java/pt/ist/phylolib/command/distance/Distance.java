package pt.ist.phylolib.command.distance;

import pt.ist.phylolib.command.ICommand;
import pt.ist.phylolib.data.dataset.Dataset;
import pt.ist.phylolib.data.dataset.Profile;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.matrix.MatrixKind;
import pt.ist.phylolib.data.matrix.Scale;

/**
 * Responsible for calculating a {@link Matrix distance matrix} from a {@link Dataset phylogenetic dataset}.
 */
public abstract class Distance implements ICommand<Dataset, Matrix> {

	@Override
	public final Matrix process(Dataset dataset) {
		prepare(dataset);
		return new Matrix(symmetric(), dataset.ids(), (i, j) -> distance(dataset.profile(i), dataset.profile(j)))
				.describedAs(new MatrixKind(scale(), dataset.origin()));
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
