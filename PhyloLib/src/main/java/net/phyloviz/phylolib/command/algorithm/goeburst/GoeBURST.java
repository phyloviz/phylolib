package net.phyloviz.phylolib.command.algorithm.goeburst;

import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.command.Expectations;
import net.phyloviz.phylolib.command.algorithm.Algorithm;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.matrix.DistanceScope;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.Scale;
import net.phyloviz.phylolib.data.tree.Edge;
import net.phyloviz.phylolib.data.tree.Tree;
import net.phyloviz.phylolib.exception.MissingInputException;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.Deque;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Responsible for calculating the goeBURST forest of a {@link Matrix distance matrix} at a level ℓ, as the PHYLOViZ
 * desktop application does (Francisco et al., 2009; Nascimento et al., 2017).
 * <p>
 * Profiles at most ℓ loci apart are linked, and each connected group of profiles is a clonal complex. Within each
 * clonal complex, the edges of the tree are chosen by Kruskal's algorithm, comparing edges by:
 * <ol>
 *     <li>their distance, the smaller first;</li>
 *     <li>for single-, double- and triple-locus variants and then for the profiles more than three loci away, counted
 *     within the clonal complex: the larger count of the two profiles of the edge, then the smaller one, the higher
 *     first;</li>
 *     <li>the frequency of the profiles, the number of identical profiles each stands for: the larger, then the
 *     smaller, the higher first;</li>
 *     <li>the ids of the profiles, by length and then alphabetically: the smaller, then the larger.</li>
 * </ol>
 * This is {@code GOeBurstWithStats}, {@code GOeBurstClusterWithStats.updateVisibleEdges} and the edge comparator of
 * {@code GOeBurstDistance} in the PHYLOViZ desktop application ({@code net-phyloviz-goeburst}). As there, the counts
 * of variants are compared only up to the number of loci.
 * <p>
 * Identical profiles are handled as one profile whose frequency is the number of copies, as PHYLOViZ handles a
 * sequence type and its isolates, and each copy is attached to it afterwards with a branch of length 0; this needs the
 * profiles. Profiles at distance 0 that are not identical, such as two that differ only where one has a missing call,
 * are linked by an edge of length 0. Each tree is rooted at its profile that comes first in the input.
 */
public class GoeBURST extends Algorithm {

    private static final String NOT_WHOLE = "goeburst requires non-negative whole-number distances, such as those of "
            + "'distance hamming', but found %s between '%s' and '%s'";
    private static final String NOT_IN_DATASET = "goeburst: profile '%s' of the matrix is not in the dataset";
    /**
     * The variants counted one by one, single-, double- and triple-locus, before the profiles further away.
     */
    private static final int VARIANTS = 3;

    private int lvs = 3;
    private boolean distanceScopeConfigured;
    private Dataset dataset;

    @Override
    public DistanceScope requiredDistanceScope() {
        // the variants are counted up to triple-locus ones, even when the profiles are linked at a lower level
        return new DistanceScope.Bounded(Math.max(lvs, VARIANTS));
    }

    /**
     * Estimates the counts of variants and the other tables of one entry per profile; the links at level ℓ, which are
     * few at the usual levels, are not counted.
     */
    @Override
    public long memory(int size, int loci) {
        return 128L * size;
    }

    /**
     * Checks that a distance is a whole number of loci, also when only the distances up to the level are kept.
     */
    @Override
    public void check(String[] ids, int i, int j, double distance) {
        if (Double.isNaN(distance) || distance < 0 || (!Double.isInfinite(distance) && distance != Math.rint(distance)))
            throw new IllegalArgumentException(String.format(NOT_WHOLE, distance, ids[i], ids[j]));
    }

    @Override
    public void configureRequiredDistanceScope(Options options) {
        if (distanceScopeConfigured)
            return;
        String configuredLvs = options.remove(Option.LVS);
        lvs = Integer.parseInt(configuredLvs);
        distanceScopeConfigured = true;
    }

    @Override
    public void init(Context context, Options options) {
        // Preserve direct programmatic use of init while the CLI configures
        // the scope before loading the matrix.
        configureRequiredDistanceScope(options);
        dataset = null; // without the profiles, every profile has frequency 1
        if (context != null)
            try {
                dataset = context.getDataset(options);
            } catch (MissingInputException exception) {
                dataset = null;
            }
    }

    @Override
    public List<String> warnings(Matrix matrix) {
        String name = Expectations.name(this);
        return Expectations.all(Expectations.symmetric(name, matrix), Expectations.scale(name, matrix, Scale.COUNT));
    }

    @Override
    protected Tree processImpl(Matrix matrix) {
        String[] ids = matrix.ids();
        int size = matrix.size();
        for (int i = 0; i < size; i++)
            for (int j = 0; j < i; j++) {
                // Pairs above a sparse matrix's threshold are infinite and simply not linked
                check(ids, i, j, matrix.distance(i, j));
            }

        // identical profiles are handled as one, the first of them, with the number of copies as its frequency
        int[] representative = representatives(matrix);
        int[] frequency = new int[size];
        for (int i = 0; i < size; i++)
            frequency[representative[i]]++;
        List<Integer> nodes = new ArrayList<>();
        for (int i = 0; i < size; i++)
            if (representative[i] == i)
                nodes.add(i);

        // the links at level ℓ and the clonal complexes they form
        List<int[]> links = new ArrayList<>();
        UnionFind complexes = new UnionFind(size);
        for (int a = 0; a < nodes.size(); a++)
            for (int b = a + 1; b < nodes.size(); b++) {
                int u = nodes.get(a), v = nodes.get(b);
                if (matrix.distance(u, v) <= lvs) {
                    links.add(new int[] { u, v });
                    complexes.union(u, v);
                }
            }

        // single-, double- and triple-locus variants and the profiles further away, within each clonal complex
        int[][] lv = new int[size][VARIANTS + 1];
        for (int a = 0; a < nodes.size(); a++)
            for (int b = a + 1; b < nodes.size(); b++) {
                int u = nodes.get(a), v = nodes.get(b);
                if (complexes.find(u) != complexes.find(v))
                    continue;
                double d = matrix.distance(u, v);
                if (d == 0)
                    continue; // not identical, as those were joined, but indistinguishable: not a variant
                int level = d <= VARIANTS ? (int) d - 1 : VARIANTS;
                lv[u][level]++;
                lv[v][level]++;
            }

        int compared = Math.min(VARIANTS + 1, loci());
        Comparator<int[]> order = Comparator.<int[]>comparingDouble(e -> matrix.distance(e[0], e[1]));
        for (int k = 0; k < compared; k++) {
            int level = k;
            order = order.thenComparing(e -> -Math.max(lv[e[0]][level], lv[e[1]][level]), Comparator.naturalOrder())
                    .thenComparing(e -> -Math.min(lv[e[0]][level], lv[e[1]][level]), Comparator.naturalOrder());
        }
        order = order.thenComparing(e -> -Math.max(frequency[e[0]], frequency[e[1]]), Comparator.naturalOrder())
                .thenComparing(e -> -Math.min(frequency[e[0]], frequency[e[1]]), Comparator.naturalOrder())
                .thenComparing((e, f) -> {
                    int c = ids[smaller(ids, e)].compareTo(ids[smaller(ids, f)]);
                    return c != 0 ? c : ids[larger(ids, e)].compareTo(ids[larger(ids, f)]);
                });
        links.sort(order);

        // Kruskal's algorithm
        UnionFind trees = new UnionFind(size);
        List<List<Integer>> neighbours = new ArrayList<>();
        for (int i = 0; i < size; i++)
            neighbours.add(new ArrayList<>());
        for (int[] link : links)
            if (trees.find(link[0]) != trees.find(link[1])) {
                trees.union(link[0], link[1]);
                neighbours.get(link[0]).add(link[1]);
                neighbours.get(link[1]).add(link[0]);
            }

        // each tree is rooted at its profile that comes first in the input
        Tree tree = new Tree(ids);
        boolean[] visited = new boolean[size];
        for (int root : nodes) {
            if (visited[root])
                continue;
            visited[root] = true;
            Deque<Integer> queue = new ArrayDeque<>(List.of(root));
            while (!queue.isEmpty()) {
                int u = queue.poll();
                for (int v : neighbours.get(u))
                    if (!visited[v]) {
                        visited[v] = true;
                        tree.add(new Edge(u, v, matrix.distance(u, v)));
                        queue.add(v);
                    }
            }
        }
        for (int i = 0; i < size; i++)
            if (representative[i] != i)
                tree.add(new Edge(representative[i], i, matrix.distance(representative[i], i)));
        return tree;
    }

    /**
     * Gets the number of loci up to which PHYLOViZ compares the counts of variants: the number of loci of the profiles,
     * or every count when the profiles are not known.
     */
    private int loci() {
        return dataset == null || dataset.size() == 0 ? VARIANTS + 1 : dataset.profile(0).size();
    }

    /**
     * Gets, for each profile, the first profile identical to it, call by call, or itself; without the profiles, every
     * profile stands for itself.
     */
    private int[] representatives(Matrix matrix) {
        int n = matrix.size();
        int[] representative = new int[n];
        for (int i = 0; i < n; i++)
            representative[i] = i;
        if (dataset == null)
            return representative;
        Map<String, Integer> profiles = new HashMap<>();
        for (int i = 0; i < dataset.size(); i++)
            profiles.put(dataset.profile(i).id(), i);
        Map<List<Integer>, Integer> first = new HashMap<>();
        for (int i = 0; i < n; i++) {
            Integer p = profiles.get(matrix.ids()[i]);
            if (p == null)
                throw new IllegalArgumentException(String.format(NOT_IN_DATASET, matrix.ids()[i]));
            Integer earlier = first.putIfAbsent(Arrays.asList(calls(p)), i);
            representative[i] = earlier == null ? i : earlier;
        }
        return representative;
    }

    private Integer[] calls(int profile) {
        Integer[] calls = new Integer[dataset.profile(profile).size()];
        for (int l = 0; l < calls.length; l++)
            calls[l] = dataset.profile(profile).locus(l);
        return calls;
    }

    private static int smaller(String[] ids, int[] edge) {
        return compareId(ids[edge[0]], ids[edge[1]]) < 0 ? edge[0] : edge[1];
    }

    private static int larger(String[] ids, int[] edge) {
        return smaller(ids, edge) == edge[0] ? edge[1] : edge[0];
    }

    private static int compareId(String first, String second) {
        int comparison = Integer.compare(first.length(), second.length());
        return comparison != 0 ? comparison : first.compareTo(second);
    }

    private static final class UnionFind {

        private final int[] parent;

        private UnionFind(int n) {
            parent = new int[n];
            for (int i = 0; i < n; i++)
                parent[i] = i;
        }

        private int find(int i) {
            while (parent[i] != i)
                i = parent[i] = parent[parent[i]];
            return i;
        }

        private void union(int i, int j) {
            parent[find(i)] = find(j);
        }

    }

}
