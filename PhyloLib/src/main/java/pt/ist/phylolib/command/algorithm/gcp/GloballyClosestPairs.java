package pt.ist.phylolib.command.algorithm.gcp;

import pt.ist.phylolib.command.Expectations;
import pt.ist.phylolib.command.algorithm.Algorithm;
import pt.ist.phylolib.command.algorithm.ClusterOrder;
import pt.ist.phylolib.data.Origin;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.matrix.MatrixStoragePlanner;
import pt.ist.phylolib.data.tree.Edge;
import pt.ist.phylolib.data.tree.Tree;

import java.util.List;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a
 * {@link Matrix distance matrix} using the Globally Closest Pairs algorithm.
 */
public abstract class GloballyClosestPairs extends Algorithm {

  private int cluster;
  private int[] elements;     // by cluster id; 0 once joined
  private double[] offset;    // by cluster id: half the distance at which it was formed
  private int[] slot;         // by cluster id: its row in distances
  private double[][] distances;
  private int[] rank;         // by cluster id: its position in the order in which clusters are visited
  private int[] live;         // the clusters not yet joined, in that order
  private int active;
  private Heap edges;

  /**
   * The globally closest pairs copy the distances into their own table, reading each pair as they do, so they do not
   * need them stored.
   */
  @Override
  public boolean storesDistances() {
    return false;
  }

  /**
   * Estimates its own table of distances, n by n, and its queue of pairs: the (n - 1)^2 pairs it ever holds, each with
   * two profiles, a distance and a place in the queue.
   */
  @Override
  public long memory(int size, int loci) {
    return MatrixStoragePlanner.add(MatrixStoragePlanner.square(size, Double.BYTES),
        MatrixStoragePlanner.square(Math.max(size - 1, 0), 4 + 4 + 8 + 4));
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

  @Override
  protected Tree processImpl(Matrix matrix) {
    Tree tree = init(matrix);
    while (active > 1) {
      int e = select();
      join(e, tree);
    }
    return tree;
  }

  private Tree init(Matrix matrix) {
    int size = matrix.size();
    int ids = Math.max(2 * size - 1, size);
    cluster = size;
    elements = new int[ids];
    offset = new double[ids];
    slot = new int[ids];
    distances = new double[size][size];
    int[] order = ClusterOrder.of(size, ids); // as before, so that the trees stay the same
    rank = new int[ids];
    for (int k = 0; k < ids; k++)
      rank[order[k]] = k;
    live = new int[size];
    int filled = 0;
    for (int id : order)
      if (id < size)
        live[filled++] = id;
    active = size;
    edges = new Heap(size);
    for (int i = 0; i < size; i++) {
      elements[i] = 1;
      slot[i] = i;
    }
    for (int i = 0; i < size; i++)
      for (int j = i + 1; j < size; j++) {
        // a symmetric matrix has one distance per pair, read once; an asymmetric one, the smaller of the two
        double distance = matrix.symmetric() ? matrix.distance(i, j)
            : Math.min(matrix.distance(i, j), matrix.distance(j, i));
        distances[i][j] = distances[j][i] = distance;
        edges.add(i, j, distance);
      }
    return new Tree(matrix.ids());
  }

  /** Among equal distances, the pair whose clusters hold more profiles comes first; a pair already joined, last. */
  private int tiebreak(int from, int to) {
    return elements[from] == 0 || elements[to] == 0 ? 0 : -(elements[from] + elements[to]);
  }

  private int compare(int a, int b) {
    int distance = Double.compare(edges.distance[a], edges.distance[b]);
    return distance != 0 ? distance
        : Integer.compare(tiebreak(edges.from[a], edges.to[a]), tiebreak(edges.from[b], edges.to[b]));
  }

  private int select() {
    int e = edges.remove();
    while (elements[edges.from[e]] == 0 || elements[edges.to[e]] == 0)
      e = edges.remove();
    return e;
  }

  private void join(int e, Tree tree) {
    int i = edges.from[e];
    int j = edges.to[e];
    double ij = edges.distance[e];
    int ci = elements[i];
    int cj = elements[j];
    elements[i] = 0;
    elements[j] = 0;
    remove(i);
    remove(j);
    double branch = ij / 2;
    tree.add(new Edge(cluster, i, branch - offset[i]));
    tree.add(new Edge(cluster, j, branch - offset[j]));
    reduce(i, j, ij, ci, cj);
  }

  private void reduce(int i, int j, double ij, int ci, int cj) {
    int u = cluster++;
    int row = slot[i]; // the new cluster takes the row of i
    double[] rowI = distances[row];
    double[] rowJ = distances[slot[j]];
    for (int c = 0; c < active; c++) {
      int k = live[c];
      int s = slot[k];
      double dissimilarity = dissimilarity(ij, rowI[s], rowJ[s], ci, cj);
      rowI[s] = distances[s][row] = dissimilarity;
      edges.add(k, u, dissimilarity);
    }
    slot[u] = row;
    elements[u] = ci + cj;
    offset[u] = ij / 2;
    insert(u);
  }

  private void remove(int id) {
    int at = 0;
    while (live[at] != id)
      at++;
    System.arraycopy(live, at + 1, live, at, active - at - 1);
    active--;
  }

  private void insert(int id) {
    int at = active;
    while (at > 0 && rank[live[at - 1]] > rank[id])
      at--;
    System.arraycopy(live, at, live, at + 1, active - at);
    live[at] = id;
    active++;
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
   * The pairs still to join, as a binary heap that orders them, and breaks their ties, exactly as the
   * {@code java.util.PriorityQueue} used before did, so that the trees stay the same. The pairs are kept in parallel
   * arrays and not as objects.
   */
  private final class Heap {

    private int[] from;
    private int[] to;
    private double[] distance;
    private int[] queue; // the positions of the pairs, in heap order
    private int size;
    private int count;

    private Heap(int profiles) {
      // every pair at the start, n(n - 1)/2, and one per cluster left at each join, (n - 1)(n - 2)/2: (n - 1)^2
      int capacity = (int) Math.min(Integer.MAX_VALUE - 8, Math.max(16L, (long) (profiles - 1) * (profiles - 1)));
      from = new int[capacity];
      to = new int[capacity];
      distance = new double[capacity];
      queue = new int[capacity];
    }

    private void add(int i, int j, double d) {
      if (count == from.length) {
        int capacity = from.length * 2;
        from = java.util.Arrays.copyOf(from, capacity);
        to = java.util.Arrays.copyOf(to, capacity);
        distance = java.util.Arrays.copyOf(distance, capacity);
      }
      if (size == queue.length)
        queue = java.util.Arrays.copyOf(queue, queue.length * 2);
      int e = count++;
      from[e] = i;
      to[e] = j;
      distance[e] = d;
      // PriorityQueue.siftUpUsingComparator
      int k = size++;
      while (k > 0) {
        int parent = (k - 1) >>> 1;
        int p = queue[parent];
        if (compare(e, p) >= 0)
          break;
        queue[k] = p;
        k = parent;
      }
      queue[k] = e;
    }

    private int remove() {
      if (size == 0)
        throw new java.util.NoSuchElementException();
      int result = queue[0];
      int n = --size;
      int x = queue[n];
      if (n > 0) {
        // PriorityQueue.siftDownUsingComparator
        int k = 0;
        int half = n >>> 1;
        while (k < half) {
          int child = (k << 1) + 1;
          int c = queue[child];
          int right = child + 1;
          if (right < n && compare(c, queue[right]) > 0)
            c = queue[child = right];
          if (compare(x, c) <= 0)
            break;
          queue[k] = c;
          k = child;
        }
        queue[k] = x;
      }
      return result;
    }

  }

}
