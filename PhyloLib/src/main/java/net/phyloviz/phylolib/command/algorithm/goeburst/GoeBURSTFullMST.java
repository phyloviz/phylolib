package net.phyloviz.phylolib.command.algorithm.goeburst;

import net.phyloviz.phylolib.command.Expectations;
import net.phyloviz.phylolib.command.algorithm.Algorithm;
import net.phyloviz.phylolib.data.matrix.DistanceScope;
import net.phyloviz.phylolib.data.matrix.MatrixStoragePlanner;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.Scale;
import net.phyloviz.phylolib.data.tree.Edge;
import net.phyloviz.phylolib.data.tree.Tree;

import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

/**
 * Builds a complete goeBURST Full MST from an LV/Hamming-style distance matrix.
 * <p>
 * Unlike {@link GoeBURST}, this algorithm does not impose a user threshold. It
 * uses every observed LV level and fails if the input does not represent a
 * complete, finite, non-negative, integral distance graph between distinct
 * matrix rows. Distinct IDs at distance zero remain separate vertices.
 */
public final class GoeBURSTFullMST extends Algorithm {

    private static final String PREFIX = "goeBURST Full MST requires ";

    @Override
    public DistanceScope requiredDistanceScope() {
        return DistanceScope.Complete.INSTANCE;
    }

    /**
     * The goeBURST Full MST reads every distance a few times and in order, and keeps only one candidate link per
     * profile, so it runs without the distances stored, computing them as it reads them, when they do not fit.
     */
    @Override
    public boolean storesDistances() {
        return false;
    }

    /**
     * Estimates the counts of variants at every level, up to the number of loci, and the tables of one entry per
     * profile.
     */
    @Override
    public long memory(int size, int loci) {
        // the counts grow by a quarter at a time, so they may take a quarter more than the greatest level
        return MatrixStoragePlanner.add(5L * size * Math.max(loci, 0), 64L * size);
    }

    @Override
    public List<String> warnings(Matrix matrix) {
        String name = Expectations.name(this);
        return Expectations.all(Expectations.symmetric(name, matrix), Expectations.scale(name, matrix, Scale.COUNT));
    }

    @Override
    protected Tree processImpl(Matrix matrix) {
        validateMatrixShape(matrix);

        int size = matrix.size();
        String[] ids = matrix.ids();
        int[][] lv = locusVariants(matrix);

        // Matrix input does not retain profile frequencies. Equal frequency is
        // the deterministic, explicitly documented matrix-only interpretation.
        int[] frequency = new int[size];
        Arrays.fill(frequency, 1);

        // Parent presence, not distance, distinguishes a candidate from an
        // unset vertex so legitimate zero-weight edges remain valid.
        int[] parent = new int[size];
        int[] distance = new int[size];
        boolean[] visited = new boolean[size];
        Arrays.fill(parent, -1);

        CandidateComparator comparator = new CandidateComparator(parent, distance, lv, ids, frequency);
        MinHeap heap = new MinHeap(size, comparator::compareVertices);
        Tree tree = new Tree(ids);

        while (!heap.isEmpty()) {
            int u = heap.extractMin();
            visited[u] = true;

            if (parent[u] != -1) {
                tree.add(new Edge(parent[u], u, distance[u]));
            } else if (tree.edges().findAny().isPresent()) {
                throw new IllegalArgumentException(PREFIX + "a connected complete matrix.");
            }

            for (int v = 0; v < size; v++) {
                if (visited[v])
                    continue;

                int candidateDistance = (int) matrix.distance(u, v);
                if (parent[v] == -1 || comparator.compareEdges(u, v, candidateDistance,
                        parent[v], v, distance[v]) < 0) {
                    parent[v] = u;
                    distance[v] = candidateDistance;
                    // The comparator includes LV/frequency/ID ties, so this is
                    // required even when candidateDistance is unchanged.
                    heap.updateKey(v);
                }
            }
        }

        if (tree.edges().count() != size - 1)
            throw new IllegalStateException(PREFIX + "one connected tree.");
        return tree;
    }

    private void validateMatrixShape(Matrix matrix) {
        if (!matrix.symmetric())
            throw new IllegalArgumentException(PREFIX + "a symmetric matrix.");
        if (matrix.size() < 2)
            throw new IllegalArgumentException(PREFIX + "at least two profiles.");

        Set<String> uniqueIds = new HashSet<>();
        for (String id : matrix.ids()) {
            if (id == null || id.isBlank() || !uniqueIds.add(id))
                throw new IllegalArgumentException(PREFIX + "distinct, non-empty profile IDs.");
        }
    }

    /**
     * Checks every distance and counts the locus variants of each profile, the profiles at each positive LV level,
     * in one pass over the pairs, so that distances computed as they are read are computed once here. The counts go
     * up to the greatest
     * observed level: distinct matrix rows may represent identical profiles, so an off-diagonal distance of zero is
     * valid but belongs to no positive-LV bucket, and for a valid complete integral matrix, buckets above the greatest
     * observed level would be zero for every vertex and are therefore comparator-equivalent to knowing the
     * biological locus count. The table grows as greater levels are found, and is cut to the greatest at the end.
     *
     * @throws IllegalArgumentException at the first invalid distance, in the order of the pairs
     */
    private int[][] locusVariants(Matrix matrix) {
        int size = matrix.size();
        for (int i = 0; i < size; i++) {
            double value = matrix.distance(i, i);
            if (value != 0) {
                throw new IllegalArgumentException(PREFIX + "zero diagonal distances; invalid value " + value
                        + " for '" + matrix.ids()[i] + "'.");
            }
        }
        int maxLevel = 0;
        int[][] lv = new int[size][0];
        for (int i = 1; i < size; i++) {
            for (int j = 0; j < i; j++) {
                double value = matrix.distance(i, j);
                if (!Double.isFinite(value) || value < 0 || value != Math.rint(value)
                        || value > Integer.MAX_VALUE) {
                    throw new IllegalArgumentException(PREFIX
                            + "finite, non-negative, integral off-diagonal LV distances; invalid value "
                            + value + " between '" + matrix.ids()[i] + "' and '" + matrix.ids()[j] + "'.");
                }
                int distance = (int) value;
                if (distance == 0)
                    continue;
                if (distance > lv[0].length)
                    lv = grow(lv, distance);
                maxLevel = Math.max(maxLevel, distance);
                int level = distance - 1;
                lv[i][level]++;
                lv[j][level]++;
            }
        }
        if (lv.length > 0 && lv[0].length != maxLevel)
            for (int i = 0; i < size; i++)
                lv[i] = Arrays.copyOf(lv[i], maxLevel);
        return lv;
    }

    /**
     * Widens every row of the counts to hold the given level, by at least a quarter, so that they are widened only a
     * few times (about 30 times for 3000 loci) and take at most a quarter more than the greatest level.
     */
    private static int[][] grow(int[][] lv, int level) {
        int width = (int) Math.min(Integer.MAX_VALUE - 8, Math.max(level, lv[0].length + lv[0].length / 4L + 1));
        for (int i = 0; i < lv.length; i++)
            lv[i] = Arrays.copyOf(lv[i], width);
        return lv;
    }

    /**
     * Primitive representation of PHYLOViZ's GOeBurstDistance.EdgeComparator.
     * A negative result means that the first candidate edge is preferred.
     */
    private static final class CandidateComparator {

        private final int[] parent;
        private final int[] distance;
        private final int[][] lv;
        private final String[] ids;
        private final int[] frequency;

        private CandidateComparator(int[] parent, int[] distance, int[][] lv, String[] ids, int[] frequency) {
            this.parent = parent;
            this.distance = distance;
            this.lv = lv;
            this.ids = ids;
            this.frequency = frequency;
        }

        private int compareVertices(int first, int second) {
            if (parent[first] == -1 || parent[second] == -1)
                return compareId(ids[first], ids[second]);
            return compareEdges(parent[first], first, distance[first], parent[second], second, distance[second]);
        }

        private int compareEdges(int firstFrom, int firstTo, int firstDistance,
                                 int secondFrom, int secondTo, int secondDistance) {
            int comparison = Integer.compare(firstDistance, secondDistance);
            if (comparison != 0)
                return comparison;

            for (int level = 0; level < lv[firstFrom].length; level++) {
                comparison = Integer.compare(
                        Math.max(lv[secondFrom][level], lv[secondTo][level]),
                        Math.max(lv[firstFrom][level], lv[firstTo][level]));
                if (comparison != 0)
                    return comparison;

                comparison = Integer.compare(
                        Math.min(lv[secondFrom][level], lv[secondTo][level]),
                        Math.min(lv[firstFrom][level], lv[firstTo][level]));
                if (comparison != 0)
                    return comparison;
            }

            comparison = Integer.compare(Math.max(frequency[secondFrom], frequency[secondTo]),
                    Math.max(frequency[firstFrom], frequency[firstTo]));
            if (comparison != 0)
                return comparison;
            comparison = Integer.compare(Math.min(frequency[secondFrom], frequency[secondTo]),
                    Math.min(frequency[firstFrom], frequency[firstTo]));
            if (comparison != 0)
                return comparison;

            int firstMin = compareId(ids[firstFrom], ids[firstTo]) < 0 ? firstFrom : firstTo;
            int firstMax = firstMin == firstFrom ? firstTo : firstFrom;
            int secondMin = compareId(ids[secondFrom], ids[secondTo]) < 0 ? secondFrom : secondTo;
            int secondMax = secondMin == secondFrom ? secondTo : secondFrom;

            // GOeBurstDistance selects endpoint min/max with compareId, then
            // compares the selected strings lexically as its final rule.
            comparison = ids[firstMin].compareTo(ids[secondMin]);
            return comparison != 0 ? comparison : ids[firstMax].compareTo(ids[secondMax]);
        }

        private static int compareId(String first, String second) {
            int comparison = Integer.compare(first.length(), second.length());
            return comparison != 0 ? comparison : first.compareTo(second);
        }
    }
}
