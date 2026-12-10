package net.phyloviz.phylolib.data.matrix;

import java.util.function.IntConsumer;

public class Matrix {

    private final boolean symmetric;
    private final String[] ids;
    private final double[][] distances;
    private final IDistance distance;
    private MatrixKind kind = MatrixKind.UNKNOWN;
    private final DistanceScope distanceScope;

    public Matrix(boolean symmetric, String[] ids, IDistance distance) {
        this(symmetric, ids, distance, DistanceScope.Complete.INSTANCE);
    }

    protected Matrix(boolean symmetric, String[] ids, IDistance distance, DistanceScope distanceScope) {
        this.symmetric = symmetric;
        this.ids = ids;
        this.distances = new double[ids.length][];
        this.distance = distance;
        this.distanceScope = distanceScope;
    }

    public Matrix(boolean symmetric, String[] ids, double[][] distances) {
        this(symmetric, ids, distances, DistanceScope.Complete.INSTANCE);
    }

    protected Matrix(boolean symmetric, String[] ids, double[][] distances, DistanceScope distanceScope) {
        this.symmetric = symmetric;
        this.ids = ids;
        this.distances = distances;
        this.distance = null;
        this.distanceScope = distanceScope;
    }

    public String[] ids() {
        return ids;
    }

    public int size() {
        return distances.length;
    }

    /**
     * Indicates whether this matrix is represented as symmetric.
     */
    public boolean symmetric() {
        return symmetric;
    }

    /**
     * Describes which pairwise distances this matrix retains.
     */
    public DistanceScope distanceScope() {
        return distanceScope;
    }

    /**
     * Describes what the values of this matrix are: their scale and the kind of data they were computed from.
     *
     * @return the kind of this matrix, {@link MatrixKind#UNKNOWN} unless the producer of the matrix set it
     */
    public MatrixKind kind() {
        return kind;
    }

    /**
     * Records what the values of this matrix are, as set by the command that produced it.
     *
     * @param kind the kind of this matrix
     * @return this matrix
     */
    public Matrix describedAs(MatrixKind kind) {
        this.kind = java.util.Objects.requireNonNull(kind);
        return this;
    }

    public double distance(int i, int j) {
        if (i == j)
            return 0;
        if (symmetric) {
            int k = i;
            i = Math.max(i, j);
            j = Math.min(k, j);
        }
        if (distance != null)
            return distance.get(i, j);

        // No null check needed for primitives (default is 0.0, but array exists)
        return distances[i][j];
    }

    /**
     * Tells whether the distances of this matrix are kept in memory, or are computed each time they are read, as when
     * they come from the profiles and did not fit in memory.
     *
     * @return {@code true} if the distances are kept in memory
     */
    public boolean stored() {
        return distance == null;
    }

    /**
     * Gets this matrix with every distance kept in memory, computing each of them once, by rows and in the order in
     * which they are read, so that the values are exactly those read before. A matrix whose distances are already kept
     * in memory is returned as it is.
     *
     * @return a matrix with the same distances, kept in memory
     */
    public Matrix store() {
        return store(1);
    }

    /**
     * Gets this matrix with every distance kept in memory, as {@link #store()}, computing the rows in the given number
     * of threads; the distances, and any exception, are the same as in one thread.
     *
     * @param threads the number of threads
     * @return a matrix with the same distances, kept in memory
     */
    public Matrix store(int threads) {
        if (stored())
            return this;
        int size = size();
        double[][] values = new double[size][];
        if (threads <= 1)
            // the loop of one thread, as before, without the indirection of the rows of several
            for (int i = 0; i < size; i++)
                values[i] = row(i);
        else
            Rows.compute(size, threads, i -> values[i] = row(i), i -> { });
        return new Matrix(symmetric, ids, values, distanceScope).describedAs(kind);
    }

    private double[] row(int i) {
        int columns = symmetric ? i : size();
        double[] row = new double[columns];
        for (int j = 0; j < columns; j++)
            if (i != j)
                row[j] = distance.get(i, j);
        return row;
    }

    /**
     * Reads every distance of this matrix once, in the given number of threads, without keeping them, so that an
     * exception a distance throws, the same as in one thread, is thrown before any of them is used.
     *
     * @param threads the number of threads
     */
    public void check(int threads) {
        if (stored())
            return;
        int size = size();
        if (threads <= 1)
            for (int i = 0; i < size; i++)
                read(i);
        else
            Rows.compute(size, threads, this::read, i -> { });
    }

    private void read(int i) {
        for (int j = 0; j < (symmetric ? i : size()); j++)
            if (i != j)
                distance.get(i, j);
    }

    /**
     * Gets this matrix with only the distances up to the given one kept in memory, computing each distance once; the
     * others are read as infinite, as when a matrix with a bounded scope is read from a file. Every distance below the
     * diagonal, kept or not, is given to the check.
     *
     * @param threshold the largest distance kept
     * @param check     checks each distance computed
     * @param budget    the number of bytes the distances kept may take
     * @return a matrix with the distances up to the threshold
     * @throws IllegalStateException if the distances kept do not fit in the budget
     */
    public Matrix bounded(double threshold, MatrixUse check, long budget) {
        return bounded(threshold, check, budget, 1);
    }

    /**
     * Gets this matrix with only the distances up to the given one kept in memory, as
     * {@link #bounded(double, MatrixUse, long)}, computing the rows in the given number of threads; the distances, the
     * checks that fail and the memory counted are the same as in one thread.
     *
     * @param threshold the largest distance kept
     * @param check     checks each distance computed
     * @param budget    the number of bytes the distances kept may take
     * @param threads   the number of threads
     * @return a matrix with the distances up to the threshold
     * @throws IllegalStateException if the distances kept do not fit in the budget
     */
    public Matrix bounded(double threshold, MatrixUse check, long budget, int threads) {
        if (stored())
            return this;
        int size = size();
        int[][] columns = new int[size][];
        double[][] values = new double[size][];
        long[] bytes = { 0 };
        IntConsumer account = i -> {
            // in the order of the rows, as in one thread
            bytes[0] += 32 + 12L * columns[i].length;
            if (bytes[0] > budget)
                throw new IllegalStateException(String.format(java.util.Locale.ROOT, "Not enough memory: the "
                        + "pairs of profiles at most %s apart need more than %s, the budget, %d%% of the maximum "
                        + "Java heap. Run Java with a larger maximum heap, as in java -Xmx16g -jar ..., or use a "
                        + "smaller level.", threshold, MatrixStoragePlanner.format(budget),
                        Math.round(MatrixStoragePlanner.HEAP_FRACTION * 100)));
        };
        if (threads <= 1) {
            int[] keptColumns = new int[size];
            double[] keptValues = new double[size];
            for (int i = 0; i < size; i++) {
                bounded(i, threshold, check, columns, values, keptColumns, keptValues);
                account.accept(i);
            }
        } else {
            // one buffer of each per thread, reused for its rows
            ThreadLocal<int[]> columnBuffers = ThreadLocal.withInitial(() -> new int[size]);
            ThreadLocal<double[]> valueBuffers = ThreadLocal.withInitial(() -> new double[size]);
            Rows.compute(size, threads, i -> bounded(i, threshold, check, columns, values, columnBuffers.get(),
                    valueBuffers.get()), account);
        }
        return new ThresholdSparseMatrix(symmetric, ids, columns, values, threshold).describedAs(kind);
    }

    private void bounded(int i, double threshold, MatrixUse check, int[][] columns, double[][] values,
                         int[] keptColumns, double[] keptValues) {
        int count = 0;
        int row = symmetric ? i : size();
        for (int j = 0; j < row; j++) {
            double value = i == j ? 0 : distance.get(i, j);
            if (j < i)
                check.check(ids, i, j, value);
            if (value <= threshold) {
                keptColumns[count] = j;
                keptValues[count] = value;
                count++;
            }
        }
        columns[i] = java.util.Arrays.copyOf(keptColumns, count);
        values[i] = java.util.Arrays.copyOf(keptValues, count);
    }

    /**
     * Represents a phylogenetic distance provider between two profiles.
     */
    public interface IDistance {

        /**
         * Calculates the phylogenetic distance between two given profiles.
         *
         * @param i a number identifying one profile
         * @param j a number identifying another profile
         * @return the calculated phylogenetic distance between the profiles identified
         * by i and j
         */
        double get(int i, int j);

    }


}
