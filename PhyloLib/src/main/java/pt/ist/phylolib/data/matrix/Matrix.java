package pt.ist.phylolib.data.matrix;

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
        if (stored())
            return this;
        int size = size();
        double[][] values = new double[size][];
        for (int i = 0; i < size; i++) {
            int columns = symmetric ? i : size;
            values[i] = new double[columns];
            for (int j = 0; j < columns; j++)
                if (i != j)
                    values[i][j] = distance.get(i, j);
        }
        return new Matrix(symmetric, ids, values, distanceScope).describedAs(kind);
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
        if (!stored()) {
            int size = size();
            int[][] columns = new int[size][];
            double[][] values = new double[size][];
            int[] keptColumns = new int[size];
            double[] keptValues = new double[size];
            long bytes = 0;
            for (int i = 0; i < size; i++) {
                int count = 0;
                int row = symmetric ? i : size;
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
                bytes += 32 + 12L * count;
                if (bytes > budget)
                    throw new IllegalStateException(String.format(java.util.Locale.ROOT, "Not enough memory: the "
                            + "pairs of profiles at most %s apart need more than %s, the budget, %d%% of the maximum "
                            + "Java heap. Run Java with a larger maximum heap, as in java -Xmx16g -jar ..., or use a "
                            + "smaller level.", threshold, MatrixStoragePlanner.format(budget),
                            Math.round(MatrixStoragePlanner.HEAP_FRACTION * 100)));
            }
            return new ThresholdSparseMatrix(symmetric, ids, columns, values, threshold).describedAs(kind);
        }
        return this;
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
