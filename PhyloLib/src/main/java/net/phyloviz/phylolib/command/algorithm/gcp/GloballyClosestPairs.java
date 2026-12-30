package net.phyloviz.phylolib.command.algorithm.gcp;

import net.phyloviz.phylolib.command.Expectations;
import net.phyloviz.phylolib.command.algorithm.Algorithm;
import net.phyloviz.phylolib.data.Origin;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.MatrixStoragePlanner;
import net.phyloviz.phylolib.data.tree.Edge;
import net.phyloviz.phylolib.data.tree.Tree;

import java.util.Arrays;
import java.util.List;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a {@link Matrix distance matrix} by agglomerative
 * hierarchical clustering: the two closest clusters are joined, again and again, and the distances to the joined
 * cluster are given by the method's Lance–Williams formula ({@link #dissimilarity}). Each joined cluster becomes a
 * node at half the distance at which it was joined.
 * <p>
 * The clusters are found with the algorithms SciPy's {@code linkage} uses, ported from SciPy 1.18, with the same
 * order of the profiles and the same comparisons, so that the trees are SciPy's, ties included: the minimum spanning
 * tree for single linkage (Gower and Ross 1969), the nearest-neighbour chain for the reducible methods (Murtagh 1983;
 * Müllner 2011), and Müllner's generic algorithm (2011) for the others. Each gives the hierarchy that joining the
 * globally closest pair at every step gives; among equal distances, the choice is SciPy's. The distances are kept as
 * one copy of the lower triangle.
 */
public abstract class GloballyClosestPairs extends Algorithm {

  /**
   * The algorithm that finds the clusters.
   */
  protected enum Scheme {
    /** Prim's minimum spanning tree, for single linkage, as SciPy's {@code mst_single_linkage}. */
    MINIMUM_SPANNING_TREE,
    /** The nearest-neighbour chain, for reducible methods, as SciPy's {@code nn_chain}. */
    NEAREST_NEIGHBOUR_CHAIN,
    /** Müllner's generic algorithm, for any method, as SciPy's {@code fast_linkage}. */
    GENERIC
  }

  // 65 536 is the largest n whose pairs, n (n - 1) / 2, are at most VALUES
  private static final String TOO_MANY = "The hierarchical clusterings handle at most 65 536 profiles, but got %d";
  /** The most values one array holds, so the most distances the table of the lower triangle can keep. */
  private static final int VALUES = Integer.MAX_VALUE - 8;

  private int n;
  private double[] distances; // condensed: the distance between i < j at index(i, j)

  /**
   * The globally closest pairs copy the distances into their own table, reading each pair as they do, so they do not
   * need them stored.
   */
  @Override
  public boolean storesDistances() {
    return false;
  }

  /**
   * Estimates its own table of distances, the lower triangle, and its tables of one entry per profile.
   */
  @Override
  public long memory(int size, int loci) {
    return MatrixStoragePlanner.add(MatrixStoragePlanner.estimateDenseBytes(size, true), 64L * size);
  }

  @Override
  public List<String> warnings(Matrix matrix) {
    String name = Expectations.name(this);
    String assumption = assumption();
    return Expectations.all(
        Expectations.symmetric(name, matrix),
        assumption == null ? List.of() : Expectations.notFrom(name, matrix, Origin.ALLELIC, assumption));
  }

  /**
   * Gets what this algorithm assumes about the distances, warned about when they come from allelic data.
   *
   * @return the assumption, or {@code null} if this algorithm makes none
   */
  protected String assumption() {
    return null;
  }

  /**
   * Gets the algorithm that finds the clusters of this method.
   *
   * @return the nearest-neighbour chain, which needs a reducible method, by default
   */
  protected Scheme scheme() {
    return Scheme.NEAREST_NEIGHBOUR_CHAIN;
  }

  @Override
  protected Tree processImpl(Matrix matrix) {
    n = matrix.size();
    // the pairs are counted in long and the table is given their number: counted in int they overflow above 46 341
    // profiles, which left the table empty and the first distance written past its end
    long pairs = (long) n * (n - 1) / 2;
    if (pairs > VALUES)
      throw new IllegalArgumentException(String.format(TOO_MANY, n));
    distances = new double[(int) pairs];
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++) {
        // a symmetric matrix has one distance per pair, read once; an asymmetric one, the smaller of the two
        double distance = matrix.symmetric() ? matrix.distance(i, j)
            : Math.min(matrix.distance(i, j), matrix.distance(j, i));
        if (!Double.isFinite(distance))
          throw new IllegalArgumentException(String.format("The distances must be finite, but the distance between "
              + "'%s' and '%s' is %s", matrix.ids()[i], matrix.ids()[j], distance));
        distances[index(i, j)] = distance;
      }
    Tree tree = new Tree(matrix.ids());
    if (n < 2)
      return tree;
    double[][] z = switch (scheme()) {
      case MINIMUM_SPANNING_TREE -> label(sorted(minimumSpanningTree()));
      case NEAREST_NEIGHBOUR_CHAIN -> label(sorted(nearestNeighbourChain()));
      case GENERIC -> generic();
    };
    double[] height = new double[n - 1];
    for (int k = 0; k < n - 1; k++) {
      int a = (int) z[k][0];
      int b = (int) z[k][1];
      int u = n + k;
      height[k] = z[k][2] / 2;
      tree.add(new Edge(u, a, height[k] - (a < n ? 0 : height[a - n])));
      tree.add(new Edge(u, b, height[k] - (b < n ? 0 : height[b - n])));
    }
    distances = null;
    return tree;
  }

  /** SciPy's {@code condensed_index}. */
  private int index(int i, int j) {
    if (i > j) {
      int t = i;
      i = j;
      j = t;
    }
    return (int) ((long) n * i - ((long) i * (i + 1) / 2) + (j - i - 1));
  }

  /**
   * SciPy's {@code mst_single_linkage}: Prim's algorithm from the first profile, the next profile being the first of
   * the closest to the tree.
   */
  private double[][] minimumSpanningTree() {
    double[][] z = new double[n - 1][4];
    boolean[] merged = new boolean[n];
    double[] d = new double[n];
    Arrays.fill(d, Double.POSITIVE_INFINITY);
    int x = 0;
    int y = 0;
    for (int k = 0; k < n - 1; k++) {
      double currentMin = Double.POSITIVE_INFINITY;
      merged[x] = true;
      for (int i = 0; i < n; i++) {
        if (merged[i])
          continue;
        double dist = distances[index(x, i)];
        if (d[i] > dist)
          d[i] = dist;
        if (d[i] < currentMin) {
          y = i;
          currentMin = d[i];
        }
      }
      z[k][0] = x;
      z[k][1] = y;
      z[k][2] = currentMin;
      x = y;
    }
    return z;
  }

  /**
   * SciPy's {@code nn_chain}: a chain of nearest neighbours is followed, preferring the previous cluster of the chain,
   * until two clusters are each other's nearest; they are joined, and the joined cluster takes the place of the later.
   */
  private double[][] nearestNeighbourChain() {
    double[][] z = new double[n - 1][4];
    int[] size = new int[n];
    Arrays.fill(size, 1);
    int[] chain = new int[n];
    int length = 0;
    int x = 0;
    int y = 0;
    for (int k = 0; k < n - 1; k++) {
      if (length == 0) {
        length = 1;
        for (int i = 0; i < n; i++)
          if (size[i] > 0) {
            chain[0] = i;
            break;
          }
      }
      double currentMin;
      while (true) {
        x = chain[length - 1];
        if (length > 1) {
          y = chain[length - 2];
          currentMin = distances[index(x, y)];
        } else
          currentMin = Double.POSITIVE_INFINITY;
        for (int i = 0; i < n; i++) {
          if (size[i] == 0 || x == i)
            continue;
          double dist = distances[index(x, i)];
          if (dist < currentMin) {
            currentMin = dist;
            y = i;
          }
        }
        if (length > 1 && y == chain[length - 2])
          break;
        chain[length++] = y;
      }
      length -= 2;
      if (x > y) {
        int t = x;
        x = y;
        y = t;
      }
      int nx = size[x];
      int ny = size[y];
      z[k][0] = x;
      z[k][1] = y;
      z[k][2] = currentMin;
      z[k][3] = nx + ny;
      size[x] = 0;
      size[y] = nx + ny;
      for (int i = 0; i < n; i++) {
        int ni = size[i];
        if (ni == 0 || i == y)
          continue;
        distances[index(i, y)] = dissimilarity(currentMin, distances[index(i, x)], distances[index(i, y)], nx, ny);
      }
    }
    return z;
  }

  /**
   * SciPy's {@code fast_linkage}, Müllner's generic algorithm: each cluster keeps a candidate nearest neighbour among
   * the later clusters and a lower bound of the distance to it, in a heap; the candidate at the top is checked, and
   * searched again if its distance changed.
   */
  private double[][] generic() {
    double[][] z = new double[n - 1][4];
    int[] size = new int[n];
    Arrays.fill(size, 1);
    int[] clusterId = new int[n];
    for (int i = 0; i < n; i++)
      clusterId[i] = i;
    int[] neighbor = new int[n - 1];
    double[] minDist = new double[n - 1];
    for (int x = 0; x < n - 1; x++) {
      long pair = findMinDist(size, x);
      neighbor[x] = (int) pair;
      minDist[x] = nearest;
    }
    Heap heap = new Heap(minDist);
    for (int k = 0; k < n - 1; k++) {
      int x = 0;
      int y = 0;
      double dist = 0;
      for (int attempt = 0; attempt < n - k; attempt++) {
        x = heap.minKey();
        dist = heap.minValue();
        y = neighbor[x];
        if (dist == distances[index(x, y)])
          break;
        y = (int) findMinDist(size, x);
        dist = nearest;
        neighbor[x] = y;
        minDist[x] = dist;
        heap.changeValue(x, dist);
      }
      heap.removeMin();
      int idX = clusterId[x];
      int idY = clusterId[y];
      int nx = size[x];
      int ny = size[y];
      z[k][0] = Math.min(idX, idY);
      z[k][1] = Math.max(idX, idY);
      z[k][2] = dist;
      z[k][3] = nx + ny;
      size[x] = 0;
      size[y] = nx + ny;
      clusterId[y] = n + k;
      for (int i = 0; i < n; i++) {
        int ni = size[i];
        if (ni == 0 || i == y)
          continue;
        distances[index(i, y)] = dissimilarity(dist, distances[index(i, x)], distances[index(i, y)], nx, ny);
      }
      for (int i = 0; i < x; i++)
        if (size[i] > 0 && neighbor[i] == x)
          neighbor[i] = y;
      for (int i = 0; i < y; i++) {
        if (size[i] == 0)
          continue;
        double d = distances[index(i, y)];
        if (d < minDist[i]) {
          neighbor[i] = y;
          minDist[i] = d;
          heap.changeValue(i, d);
        }
      }
      if (y < n - 1) {
        int i = (int) findMinDist(size, y);
        neighbor[y] = i;
        minDist[y] = nearest;
        heap.changeValue(y, nearest);
      }
    }
    return z;
  }

  private double nearest; // the distance found by the last findMinDist

  /**
   * SciPy's {@code find_min_dist}: the first of the closest later clusters.
   *
   * @return the cluster, with its distance in {@link #nearest}
   */
  private long findMinDist(int[] size, int x) {
    double currentMin = Double.POSITIVE_INFINITY;
    int y = -1;
    for (int i = x + 1; i < n; i++) {
      if (size[i] == 0)
        continue;
      double dist = distances[index(x, i)];
      if (dist < currentMin) {
        currentMin = dist;
        y = i;
      }
    }
    if (y == -1)
      throw new IllegalStateException("No cluster closer than infinity: the distances must be finite");
    nearest = currentMin;
    return y;
  }

  /**
   * Sorts the joins by distance, keeping the order of equal ones, as NumPy's stable {@code argsort} does.
   */
  private static double[][] sorted(double[][] z) {
    Integer[] order = new Integer[z.length];
    for (int k = 0; k < z.length; k++)
      order[k] = k;
    // equal distances, 0.0 and -0.0 included, keep their order
    Arrays.sort(order, (a, b) -> z[a][2] < z[b][2] ? -1 : z[a][2] > z[b][2] ? 1 : 0);
    double[][] result = new double[z.length][];
    for (int k = 0; k < z.length; k++)
      result[k] = z[order[k]];
    return result;
  }

  /**
   * SciPy's {@code label}: gives each join the ids of the clusters it joins, the earlier first, and gives the joined
   * cluster the next id.
   */
  private double[][] label(double[][] z) {
    int[] parent = new int[2 * n - 1];
    int[] size = new int[2 * n - 1];
    for (int i = 0; i < parent.length; i++) {
      parent[i] = i;
      size[i] = 1;
    }
    int next = n;
    for (double[] join : z) {
      int xRoot = find(parent, (int) join[0]);
      int yRoot = find(parent, (int) join[1]);
      join[0] = Math.min(xRoot, yRoot);
      join[1] = Math.max(xRoot, yRoot);
      parent[xRoot] = next;
      parent[yRoot] = next;
      size[next] = size[xRoot] + size[yRoot];
      join[3] = size[next];
      next++;
    }
    return z;
  }

  private static int find(int[] parent, int x) {
    int p = x;
    while (parent[x] != x)
      x = parent[x];
    while (parent[p] != x) {
      int up = parent[p];
      parent[p] = x;
      p = up;
    }
    return x;
  }

  /**
   * Calculates the dissimilarity between a given previously existing node and a
   * given node created by joining two existing nodes.
   *
   * @param ij the distance between the two existing nodes that were joined
   * @param ik the distance between one of the nodes that was joined and the
   *           previously existing node
   * @param jk the distance between another of the nodes that was joined and the
   *           previously existing node
   * @param ci the number of elements in the cluster of one of the nodes that were
   *           joined
   * @param cj the number of elements in the cluster of another of the nodes that
   *           were joined
   *
   * @return the dissimilarity between the previously existing node and the
   *         created node
   */
  protected abstract double dissimilarity(double ij, double ik, double jk, int ci, int cj);

  /**
   * SciPy's binary heap of values whose keys are 0 to n - 1, with the same sifts, so that ties are broken in the
   * same way.
   */
  private static final class Heap {

    private final int[] indexByKey;
    private final int[] keyByIndex;
    private final double[] values;
    private int size;

    private Heap(double[] values) {
      this.size = values.length;
      this.indexByKey = new int[size];
      this.keyByIndex = new int[size];
      for (int i = 0; i < size; i++) {
        indexByKey[i] = i;
        keyByIndex[i] = i;
      }
      this.values = values.clone();
      for (int i = size / 2 - 1; i >= 0; i--)
        siftDown(i);
    }

    private int minKey() {
      return keyByIndex[0];
    }

    private double minValue() {
      return values[0];
    }

    private void removeMin() {
      swap(0, size - 1);
      size--;
      siftDown(0);
    }

    private void changeValue(int key, double value) {
      int index = indexByKey[key];
      double old = values[index];
      values[index] = value;
      if (value < old)
        siftUp(index);
      else
        siftDown(index);
    }

    private void siftUp(int index) {
      int parent = (index - 1) >> 1;
      while (index > 0 && values[parent] > values[index]) {
        swap(index, parent);
        index = parent;
        parent = (index - 1) >> 1;
      }
    }

    private void siftDown(int index) {
      int child = (index << 1) + 1;
      while (child < size) {
        if (child + 1 < size && values[child + 1] < values[child])
          child++;
        if (values[index] > values[child]) {
          swap(index, child);
          index = child;
          child = (index << 1) + 1;
        } else
          break;
      }
    }

    private void swap(int i, int j) {
      double value = values[i];
      values[i] = values[j];
      values[j] = value;
      int keyI = keyByIndex[i];
      int keyJ = keyByIndex[j];
      keyByIndex[i] = keyJ;
      keyByIndex[j] = keyI;
      indexByKey[keyI] = j;
      indexByKey[keyJ] = i;
    }

  }

}
