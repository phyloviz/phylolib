package net.phyloviz.phylolib.data.matrix;

import net.phyloviz.phylolib.data.Origin;

/**
 * Describes what the values of a {@link Matrix distance matrix} are: their {@link Scale scale} and the {@link Origin
 * kind of data} they were computed from. Whether a matrix is symmetric is given by {@link Matrix#symmetric()}.
 *
 * @param scale  the scale of the distances
 * @param origin the kind of data the distances were computed from
 */
public record MatrixKind(Scale scale, Origin origin) {

	/**
	 * The kind of a matrix whose scale and origin are not known.
	 */
	public static final MatrixKind UNKNOWN = new MatrixKind(Scale.UNKNOWN, Origin.UNKNOWN);

}
