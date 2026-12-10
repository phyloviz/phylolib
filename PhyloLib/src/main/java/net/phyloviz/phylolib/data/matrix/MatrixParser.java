package net.phyloviz.phylolib.data.matrix;

import net.phyloviz.phylolib.data.IReader;
import net.phyloviz.phylolib.data.IWriter;

import java.util.stream.Stream;

/**
 * Responsible for parsing {@link Matrix distance matrices} from and to
 * Strings.
 */
public abstract class MatrixParser implements IReader<Matrix>, IWriter<Matrix> {

    /**
     * Parses with the scope and storage override supplied by matrix loading.
     */
    public Matrix parse(Stream<String> data, DistanceScope requiredScope, boolean forceDense) {
        return parse(data, requiredScope, forceDense, size -> 0);
    }

    /**
     * Reads a matrix for a command that needs the given scope and the given memory besides the matrix, keeping every
     * distance if they fit with it, or only those in a bounded scope otherwise.
     *
     * @param data          the lines of the matrix
     * @param requiredScope the pairs whose distances the command needs
     * @param forceDense    whether to keep every distance whatever the estimate
     * @param extra         the bytes the command needs besides the matrix, for a number of profiles
     * @return the matrix, or {@code null} if the lines are not a matrix of this format
     */
    public abstract Matrix parse(Stream<String> data, DistanceScope requiredScope, boolean forceDense,
                                 java.util.function.IntToLongFunction extra);

}
