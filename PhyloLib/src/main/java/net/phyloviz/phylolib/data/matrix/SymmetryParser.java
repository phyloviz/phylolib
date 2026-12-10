package net.phyloviz.phylolib.data.matrix;

import net.phyloviz.phylolib.cli.Format;
import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;

import java.io.BufferedWriter;
import java.io.IOException;
import java.util.Arrays;
import java.util.Iterator;
import java.util.stream.Stream;

/**
 * Responsible for parsing {@link Matrix distance matrices} from and to Strings.
 * Implements streaming write support for memory-efficient output of large
 * matrices.
 * Uses the matrix loading scope and storage override for large inputs.
 */
public abstract class SymmetryParser extends MatrixParser {

    private static final MatrixStoragePlanner STORAGE_PLANNER = new MatrixStoragePlanner();

    /**
     * Checks the symmetry of this distance matrix processor.
     *
     * @return true if symmetric (triangle), false if asymmetric (square)
     */
    protected abstract boolean symmetric();

    /**
     * A protected seam keeps parser tests small while production uses the
     * common large-matrix limit.
     */
    protected MatrixStoragePlanner storagePlanner() {
        return STORAGE_PLANNER;
    }

    @Override
    public final Matrix parse(Stream<String> data, Options options) {
        return parse(data, DistanceScope.Complete.INSTANCE, Boolean.parseBoolean(options.get(Option.FORCE_DENSE)));
    }

    @Override
    public final Matrix parse(Stream<String> data, DistanceScope requiredScope, boolean forceDense,
                              java.util.function.IntToLongFunction extra) {
        Iterator<String> iterator = data.iterator();
        String start;

        // 1. Parse Header
        if (!iterator.hasNext() || !Format.NATURAL.matches(start = iterator.next()))
            return null;

        int size = Integer.parseInt(start);
        if (size <= 1) // Size must be at least 2 for a meaningful distance matrix
            return null;

        String[] ids = new String[size];
        // a matrix read from a file cannot be computed again: it is kept whole, or only up to a bounded scope
        return switch (storagePlanner().choose(size, symmetric(), requiredScope, true, extra.applyAsLong(size),
                forceDense, false)) {
            case DENSE -> parseDense(iterator, size, ids);
            case THRESHOLD_SPARSE -> {
                if (!(requiredScope instanceof DistanceScope.Bounded bounded))
                    throw new IllegalStateException("Threshold sparse storage requires a bounded distance scope.");
                yield parseThresholdSparse(iterator, size, ids, bounded.maxDistance());
            }
            case ON_DEMAND -> throw new IllegalStateException("A matrix read from a file cannot be computed again.");
        };
    }

    /**
     * Standard parsing for small/medium matrices.
     * Stores ALL values in a primitive double[][] array.
     */
    private Matrix parseDense(Iterator<String> iterator, int size, String[] ids) {
        double[][] matrix = new double[size][];
        int i = 0;

        while (iterator.hasNext()) {
            if (i >= size)
                return null;

            String line = iterator.next();
            int tabIndex = line.indexOf('\t');
            if (tabIndex == -1) {
                int rowSize = symmetric() ? i : size;
                if (rowSize == 0) {
                    ids[i] = line;
                    matrix[i] = new double[0];
                    i++;
                    continue;
                } else {
                    return null;
                }
            }

            ids[i] = line.substring(0, tabIndex);

            // Allocate row
            int rowSize = symmetric() ? i : size;
            matrix[i] = new double[rowSize];

            // Fast Parse Loop
            int col = 0;
            int lastTab = tabIndex;

            while (col < rowSize && lastTab < line.length()) {
                int nextTab = line.indexOf('\t', lastTab + 1);
                if (nextTab == -1)
                    nextTab = line.length();

                // Validate bounds
                if (lastTab + 1 >= line.length()) {
                    return null;
                }

                String valStr = line.substring(lastTab + 1, nextTab);

                // Try to parse, return null if invalid
                try {
                    matrix[i][col] = Double.parseDouble(valStr);
                } catch (NumberFormatException e) {
                    return null;
                }

                lastTab = nextTab;
                col++;
            }

            // Validation check - must have parsed exactly rowSize values
            if (col != rowSize)
                return null;

            // If lastTab is not at end of line and there's non-empty content, it's invalid
            if (lastTab < line.length()) {
                String remaining = line.substring(lastTab).trim();
                if (!remaining.isEmpty())
                    return null;
            }

            i++;
        }

        return i == size ? new Matrix(symmetric(), ids, matrix) : null;
    }

    /**
     * Threshold-filtered parsing for a policy that has proven no larger
     * distance can influence the active algorithm.
     */
    private Matrix parseThresholdSparse(Iterator<String> iterator, int size, String[] ids,
                                        double retainedThreshold) {
        // CSR Storage
        int[][] colIndices = new int[size][];
        double[][] values = new double[size][];

        // Reusable buffers (max possible size per row)
        int[] tempCols = new int[size];
        double[] tempVals = new double[size];

        int i = 0;
        while (iterator.hasNext()) {
            String line = iterator.next();
            int tabIndex = line.indexOf('\t');
            if (tabIndex == -1) {
                int rowSize = symmetric() ? i : size;
                if (rowSize == 0) {
                    ids[i] = line;
                    colIndices[i] = new int[0];
                    values[i] = new double[0];
                    i++;
                    continue;
                } else {
                    return null;
                }
            }

            ids[i] = line.substring(0, tabIndex);

            int rowSize = symmetric() ? i : size;
            int count = 0; // Valid neighbors found

            int col = 0;
            int lastTab = tabIndex;

            while (col < rowSize) {
                int nextTab = line.indexOf('\t', lastTab + 1);
                if (nextTab == -1)
                    nextTab = line.length();

                String valStr = line.substring(lastTab + 1, nextTab);
                double val = Double.parseDouble(valStr);

                // FILTER: Only store relevant edges
                if (val <= retainedThreshold) {
                    tempCols[count] = col;
                    tempVals[count] = val;
                    count++;
                }

                lastTab = nextTab;
                col++;
                if (lastTab >= line.length())
                    break;
            }

            // Commit Compact Row
            colIndices[i] = Arrays.copyOf(tempCols, count);
            values[i] = Arrays.copyOf(tempVals, count);
            i++;
        }

        return i == size
                ? new ThresholdSparseMatrix(symmetric(), ids, colIndices, values, retainedThreshold)
                : null;
    }

    @Override
    public final String parse(Matrix matrix) {
        // Fallback for small string outputs
        StringBuilder data = new StringBuilder();
        int size = matrix.size();
        data.append(size);
        for (int i = 0; i < size; i++) {
            data.append('\n').append(matrix.ids()[i]);
            for (int j = 0; j < (symmetric() ? i : size); j++)
                data.append('\t').append(matrix.distance(i, j));
        }
        return data.toString();
    }

    @Override
    public void streamParse(Matrix matrix, BufferedWriter writer) throws IOException {
        int size = matrix.size();
        writer.write(String.valueOf(size));

        for (int i = 0; i < size; i++) {
            writer.newLine();
            writer.write(matrix.ids()[i]);

            int cols = symmetric() ? i : size;
            for (int j = 0; j < cols; j++) {
                writer.write('\t');
                // Threshold-filtered matrices return Infinity for unavailable values.
                // Standard Dense output expects a value here.
                writer.write(String.valueOf(matrix.distance(i, j)));
            }
        }
    }
}
