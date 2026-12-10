package net.phyloviz.phylolib.data.matrix;

import java.util.Locale;
import java.util.Objects;

/**
 * Decides, before any distance is computed or read, how the distances of a matrix are kept: all of them in memory,
 * only those up to a distance, or none, computing each of them when it is read. The decision compares an estimate of
 * the memory needed (the matrix and what the command using it needs besides) with a budget, by default 90% of the
 * maximum Java heap ({@code -Xmx}); the rest is left for the Java virtual machine itself.
 */
public final class MatrixStoragePlanner {

    /**
     * The fraction of the maximum Java heap ({@code -Xmx}) that the default budget is.
     */
    public static final double HEAP_FRACTION = 0.9;

    /**
     * A Java system property that, if set, fixes the default budget to its value in bytes, as in
     * {@code java -Dphylolib.budget=1000000 -jar ...}; meant for testing the plans for little memory.
     */
    public static final String BUDGET_PROPERTY = "phylolib.budget";

    private final long budget;

    /**
     * Creates a planner whose budget is {@link #HEAP_FRACTION} of the maximum Java heap ({@code -Xmx}).
     */
    public MatrixStoragePlanner() {
        this(heapBudget());
    }

    /**
     * Creates a planner with the given budget, as for tests.
     *
     * @param budget the number of bytes the matrix and the command using it may take
     */
    public MatrixStoragePlanner(long budget) {
        if (budget < 0)
            throw new IllegalArgumentException("The memory budget cannot be negative.");
        this.budget = budget;
    }

    /**
     * Gets {@link #HEAP_FRACTION} of the maximum Java heap ({@code -Xmx}).
     *
     * @return the default budget, in bytes
     */
    public static long heapBudget() {
        // a fixed budget, in bytes, to try the plans for little memory without a tiny heap, as the tests do
        String fixed = System.getProperty(BUDGET_PROPERTY);
        if (fixed != null)
            return Long.parseLong(fixed);
        long max = Runtime.getRuntime().maxMemory();
        return max == Long.MAX_VALUE ? Long.MAX_VALUE : (long) (max * HEAP_FRACTION);
    }

    /**
     * Gets the budget of this planner.
     *
     * @return the number of bytes the matrix and the command using it may take
     */
    public long budget() {
        return budget;
    }

    /**
     * Tells whether the given number of bytes fits in the budget.
     *
     * @param bytes a number of bytes
     * @return {@code true} if it fits
     */
    public boolean fits(long bytes) {
        return bytes <= budget;
    }

    /**
     * Chooses how to keep the distances of a matrix read from a file, for a command that needs them stored and needs
     * no other memory.
     *
     * @param matrixSize    the number of profiles
     * @param symmetric     whether the matrix is symmetric
     * @param requiredScope the pairs whose distances the command needs
     * @param forceDense    whether to keep every distance whatever the estimate
     * @return how to keep the distances
     * @throws IllegalStateException if the command needs every distance and they do not fit
     */
    public Storage choose(int matrixSize, boolean symmetric, DistanceScope requiredScope, boolean forceDense) {
        return choose(matrixSize, symmetric, requiredScope, true, 0, forceDense, false);
    }

    /**
     * Chooses how to keep the distances of a matrix:
     * <ol>
     * <li>all of them, if they fit in the budget together with what the command needs besides, or if
     * {@code forceDense};</li>
     * <li>otherwise, only those up to the distance of a bounded scope;</li>
     * <li>otherwise, none, computing each when it is read, if the command does not need them stored and they can be
     * computed, that is, if the matrix comes from the profiles and not from a file;</li>
     * <li>otherwise, the command cannot run, and this stops with a message saying how much memory it needs.</li>
     * </ol>
     *
     * @param matrixSize    the number of profiles
     * @param symmetric     whether the matrix is symmetric
     * @param requiredScope the pairs whose distances the command needs
     * @param stores        whether the command needs the distances stored
     * @param extra         the bytes the command needs besides the matrix
     * @param forceDense    whether to keep every distance whatever the estimate
     * @param computable    whether the distances can be computed when they are read
     * @return how to keep the distances
     * @throws IllegalStateException if none of these is possible
     */
    public Storage choose(int matrixSize, boolean symmetric, DistanceScope requiredScope, boolean stores, long extra,
                          boolean forceDense, boolean computable) {
        if (matrixSize < 0)
            throw new IllegalArgumentException("The matrix size cannot be negative.");
        Objects.requireNonNull(requiredScope, "required distance scope");

        long dense = estimateDenseBytes(matrixSize, symmetric);
        long needed = add(dense, Math.max(0, extra));
        if (forceDense || fits(needed))
            return Storage.DENSE;
        // the pairs up to the distance are not known before they are computed or read; a command with a bounded scope
        // needs little memory besides them
        if (requiredScope instanceof DistanceScope.Bounded)
            return Storage.THRESHOLD_SPARSE;
        if (!stores && computable && fits(Math.max(0, extra)))
            return Storage.ON_DEMAND;

        if (!stores && computable)
            // it could have run computing the distances as it reads them, but its own tables do not fit either
            throw new IllegalStateException(String.format(Locale.ROOT, "Not enough memory: with %d profiles the "
                            + "command itself needs about %s, but the budget is %s, %d%% of the maximum Java heap. Run "
                            + "Java with a larger maximum heap, as in java -Xmx%dg -jar ..., or supply --force-dense "
                            + "to try anyway.", matrixSize, format(Math.max(0, extra)), format(budget),
                    Math.round(HEAP_FRACTION * 100), suggestedGigabytes(Math.max(0, extra))));
        throw new IllegalStateException(String.format(Locale.ROOT, "Not enough memory: %d profiles need about %s, "
                        + "%s for every distance and %s for the command itself, but the budget is %s, %d%% of the "
                        + "maximum Java heap. Run Java with a larger maximum heap, as in java -Xmx%dg -jar ..., or "
                        + "supply --force-dense to try anyway.", matrixSize, format(needed), format(dense),
                format(Math.max(0, extra)), format(budget), Math.round(HEAP_FRACTION * 100), suggestedGigabytes(needed)));
    }

    /**
     * Estimates the bytes of every distance of a matrix kept as primitive {@code double} values: the lower triangle of
     * a symmetric matrix, or every entry of an asymmetric one. The estimate saturates, so that it can be compared with
     * a budget for any number of profiles.
     *
     * @param matrixSize the number of profiles
     * @param symmetric  whether the matrix is symmetric
     * @return the estimated number of bytes
     */
    public static long estimateDenseBytes(int matrixSize, boolean symmetric) {
        if (matrixSize < 0)
            throw new IllegalArgumentException("The matrix size cannot be negative.");
        long size = matrixSize;
        long values = symmetric ? size * (size - 1) / 2 : size * size;
        return values > Long.MAX_VALUE / Double.BYTES ? Long.MAX_VALUE : values * Double.BYTES;
    }

    /**
     * Estimates the bytes of an {@code n} by {@code n} table of values of the given size, as an algorithm's own copy of
     * the distances. The estimate saturates.
     *
     * @param n     the number of rows and columns
     * @param bytes the bytes of each value
     * @return the estimated number of bytes
     */
    public static long square(long n, long bytes) {
        return n > 0 && n > Math.sqrt(Long.MAX_VALUE / (double) Math.max(1, bytes)) ? Long.MAX_VALUE : n * n * bytes;
    }

    /**
     * Adds two numbers of bytes, saturating.
     *
     * @param a a number of bytes
     * @param b another number of bytes
     * @return their sum, or {@link Long#MAX_VALUE} if it overflows
     */
    public static long add(long a, long b) {
        long sum = a + b;
        return ((a ^ sum) & (b ^ sum)) < 0 ? Long.MAX_VALUE : sum;
    }

    /**
     * Writes a number of bytes for a person to read.
     *
     * @param bytes a number of bytes
     * @return the number in KB, MB, GB or TB
     */
    public static String format(long bytes) {
        if (bytes == Long.MAX_VALUE)
            return "more than 8 EB";
        String[] units = { "bytes", "KB", "MB", "GB", "TB", "PB" };
        double value = bytes;
        int unit = 0;
        while (value >= 1000 && unit < units.length - 1) {
            value /= 1000;
            unit++;
        }
        return unit == 0 ? bytes + " bytes" : String.format(Locale.ROOT, "%.1f %s", value, units[unit]);
    }

    private static long suggestedGigabytes(long needed) {
        if (needed == Long.MAX_VALUE)
            return Long.MAX_VALUE / (1L << 30);
        return (long) Math.ceil(needed / HEAP_FRACTION / (1L << 30));
    }

    /**
     * How the distances of a matrix are kept.
     */
    public enum Storage {
        /** Every distance, in memory. */
        DENSE,
        /** Only the distances up to the distance of a bounded scope, in memory; the others are infinite. */
        THRESHOLD_SPARSE,
        /** None: each distance is computed when it is read. */
        ON_DEMAND
    }
}
