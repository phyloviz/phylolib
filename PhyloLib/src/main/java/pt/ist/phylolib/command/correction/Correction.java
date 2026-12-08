package pt.ist.phylolib.command.correction;

import pt.ist.phylolib.command.ICommand;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.matrix.MatrixKind;
import pt.ist.phylolib.data.matrix.Scale;
import pt.ist.phylolib.exception.UndefinedDistanceException;

/**
 * Responsible for correcting a {@link Matrix distance matrix} into another.
 */
public abstract class Correction implements ICommand<Matrix, Matrix> {

	@Override
	public final Matrix process(Matrix matrix) {
		if (undefinable())
			check(matrix);
		return matrix.correct(this::correct).describedAs(new MatrixKind(scale(), matrix.kind().origin()));
	}

	/**
	 * Checks whether this correction can be undefined for a distance, throwing an
	 * {@link UndefinedDistanceException} for it. If so, every distance is corrected once
	 * before the matrix is returned, so that PhyloLib stops before writing any output.
	 * <p>
	 * By default, a correction is always defined.
	 *
	 * @return whether this correction can be undefined for a distance
	 */
	protected boolean undefinable() {
		return false;
	}

	private void check(Matrix matrix) {
		for (int i = 0; i < matrix.size(); i++)
			for (int j = matrix.symmetric() ? i + 1 : 0; j < matrix.size(); j++)
				if (i != j)
					try {
						correct(matrix.distance(i, j));
					} catch (UndefinedDistanceException exception) {
						throw new UndefinedDistanceException(String.format("%s (profiles %s and %s)",
								exception.getMessage(), id(matrix, i), id(matrix, j)));
					}
	}

	private static String id(Matrix matrix, int i) {
		return matrix.ids() != null ? matrix.ids()[i] : String.valueOf(i);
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
