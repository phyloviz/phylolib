package net.phyloviz.phylolib.command.correction;

import net.phyloviz.phylolib.command.ICommand;
import net.phyloviz.phylolib.data.matrix.DistanceScope;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.MatrixKind;
import net.phyloviz.phylolib.data.matrix.Scale;
import net.phyloviz.phylolib.exception.UndefinedDistanceException;

/**
 * Responsible for correcting a {@link Matrix distance matrix} into another.
 */
public abstract class Correction implements ICommand<Matrix, Matrix> {

	/**
	 * Corrects every distance of the matrix. A matrix whose distances are kept in memory gives one whose corrected
	 * distances are kept too, each corrected once; a matrix whose distances are computed when they are read gives one
	 * whose distances are corrected when they are read, so that the command that reads them decides what to keep. A
	 * correction that is undefined for a distance throws an {@link UndefinedDistanceException} naming the pair of
	 * profiles; every command reads all the distances it needs before writing any output.
	 *
	 * @param matrix the matrix
	 * @return the matrix of the corrected distances
	 * @throws UndefinedDistanceException if the matrix is kept in memory and the correction is undefined for one of
	 *                                    its distances
	 */
	@Override
	public final Matrix process(Matrix matrix) {
		if (!(matrix.distanceScope() instanceof DistanceScope.Complete))
			throw new UnsupportedOperationException("Distance correction requires complete pairwise matrix coverage.");
		Matrix corrected = new Matrix(matrix.symmetric(), matrix.ids(), (i, j) -> correct(matrix, i, j));
		return (matrix.stored() ? corrected.store() : corrected)
				.describedAs(new MatrixKind(scale(), matrix.kind().origin()));
	}

	private double correct(Matrix matrix, int i, int j) {
		try {
			return correct(matrix.distance(i, j));
		} catch (UndefinedDistanceException exception) {
			// the lower-numbered profile first, as when every pair is checked in order
			throw new UndefinedDistanceException(String.format("%s (profiles %s and %s)",
					exception.getMessage(), id(matrix, Math.min(i, j)), id(matrix, Math.max(i, j))));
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
