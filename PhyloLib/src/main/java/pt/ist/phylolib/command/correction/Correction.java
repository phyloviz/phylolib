package pt.ist.phylolib.command.correction;

import pt.ist.phylolib.command.ICommand;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.matrix.MatrixKind;
import pt.ist.phylolib.data.matrix.Scale;

/**
 * Responsible for correcting a {@link Matrix distance matrix} into another.
 */
public abstract class Correction implements ICommand<Matrix, Matrix> {

	@Override
	public final Matrix process(Matrix matrix) {
		return matrix.correct(this::correct).describedAs(new MatrixKind(scale(), matrix.kind().origin()));
	}

	/**
	 * Corrects the given phylogenetic distance.
	 *
	 * @param distance the distance to correct
	 *
	 * @return the value resultant from correcting the phylogenetic distance
	 */
	protected abstract double correct(double distance);

	/**
	 * Gets the scale of the corrected distances, recorded in the matrices this correction produces.
	 *
	 * @return the scale of the corrected distances
	 */
	protected abstract Scale scale();

}
