package pt.ist.phylolib.command.algorithm.nj;

import pt.ist.phylolib.command.Expectations;
import pt.ist.phylolib.command.algorithm.Algorithm;
import pt.ist.phylolib.data.Origin;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.tree.Edge;
import pt.ist.phylolib.data.tree.Tree;

import java.util.List;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a
 * {@link Matrix distance matrix} using the Neighbour Joining algorithm.
 */
public abstract class NeighbourJoining extends Algorithm {

	private int cluster;
	private int size;
	private Cluster[] clusters;   // by cluster id; null once joined
	private int[] slot;           // by cluster id: its row in distances
	private double[][] distances; // by slot, both ways
	private int[] rank;           // by cluster id: its position in the order in which clusters are visited
	private int[] live;           // the clusters not yet joined, in the order in which they are visited
	private int active;

	@Override
	public List<String> warnings(Matrix matrix) {
		String name = Expectations.name(this);
		return Expectations.all(
				Expectations.symmetric(name, matrix),
				Expectations.notFrom(name, matrix, Origin.ALLELIC, "assumes additive distances"));
	}

	@Override
	protected Tree processImpl(Matrix matrix) {
		Tree tree = init(matrix);
		while (active > 2) {
			int[] pair = select();
			join(pair[0], pair[1], tree);
		}
		finish(tree);
		tree.rootAtMidpoint();
		return tree;
	}

	private Tree init(Matrix matrix) {
		size = matrix.size();
		cluster = size;
		int ids = Math.max(2 * size - 1, size);
		clusters = new Cluster[ids];
		slot = new int[ids];
		distances = new double[size][size];
		int[] order = order(size, ids);
		rank = new int[ids];
		for (int k = 0; k < ids; k++)
			rank[order[k]] = k;
		live = new int[size];
		int filled = 0;
		for (int id : order)
			if (id < size)
				live[filled++] = id;
		active = size;
		for (int i = 0; i < size; i++) {
			clusters[i] = new Cluster(1);
			slot[i] = i;
		}
		for (int i = 0; i < size; i++) {
			Cluster ci = clusters[i];
			for (int j = i + 1; j < size; j++) {
				double distance = Math.min(matrix.distance(i, j), matrix.distance(j, i));
				distances[i][j] = distances[j][i] = distance;
				ci.sum += distance;
				clusters[j].sum += distance;
			}
		}
		return new Tree(ids(matrix));
	}

	/**
	 * The order in which the clusters are visited, which decides between pairs of equal criterion and the order of
	 * the sums. It is the order of a {@code HashMap} of the cluster ids made for {@code size} entries, as in earlier
	 * versions of PhyloLib, so that the trees stay the same: by id modulo the capacity of the table, then by id.
	 */
	private static int[] order(int size, int ids) {
		int capacity = Integer.highestOneBit(Math.max(size - 1, 1)) << 1; // HashMap.tableSizeFor(size)
		if (size <= 1)
			capacity = 1;
		while (size > (int) (capacity * 0.75f))
			capacity <<= 1;
		int mask = capacity - 1;
		Integer[] order = new Integer[ids];
		for (int i = 0; i < ids; i++)
			order[i] = i;
		// HashMap.hash: the bucket of an Integer key is (key ^ key >>> 16) & (capacity - 1)
		java.util.Arrays.sort(order, (a, b) -> {
			int ba = (a ^ a >>> 16) & mask;
			int bb = (b ^ b >>> 16) & mask;
			return ba != bb ? Integer.compare(ba, bb) : Integer.compare(a, b);
		});
		int[] result = new int[ids];
		for (int i = 0; i < ids; i++)
			result[i] = order[i];
		return result;
	}

	private String[] ids(Matrix matrix) {
		if (matrix.ids() != null)
			return matrix.ids();
		String[] ids = new String[matrix.size()];
		for (int i = 0; i < ids.length; i++)
			ids[i] = String.valueOf(i);
		return ids;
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

	private double distance(int i, int j) {
		return distances[slot[i]][slot[j]];
	}

	/** The pair of smallest criterion, the first found when several have it; i is below j. */
	private int[] select() {
		int[] min = null;
		double value = 0;
		int r = active - 2;
		for (int a = 0; a < active; a++) {
			int i = live[a];
			Cluster ci = clusters[i];
			double[] row = distances[slot[i]];
			for (int b = 0; b < active; b++) {
				int j = live[b];
				if (j <= i)
					continue;
				Cluster cj = clusters[j];
				double current = r * row[slot[j]] - ci.sum - cj.sum;
				if (min == null || value > current) {
					if (min == null)
						min = new int[2];
					min[0] = i;
					min[1] = j;
					value = current;
				}
			}
		}
		if (min == null)
			throw new IllegalStateException("Cannot select a pair from fewer than two clusters");
		return min;
	}

	private void join(int i, int j, Tree tree) {
		Cluster ci = clusters[i];
		Cluster cj = clusters[j];
		clusters[i] = null;
		clusters[j] = null;
		remove(i);
		remove(j);
		double ij = distance(i, j);
		double iu = branch(i, j, ij);
		double ju = ij - iu;
		int u = cluster++;
		tree.add(new Edge(u, i, iu - ci.excess));
		tree.add(new Edge(u, j, ju - cj.excess));
		reduce(i, j, u, ci, cj, iu, ju);
	}

	/**
	 * Estimates the length of the branch from the first cluster of the given pair to the new node, as
	 * {@code d(i,j)/2 + Σ w(k)(d(i,k) − d(j,k)) / (2 Σ w(k))}, where k ranges over the other clusters and w is the
	 * {@link #weight(Cluster) weight}. With unit weights this is the formula of Saitou and Nei (1987, eq. 6a), and of
	 * Studier and Keppler (1988); with the number of profiles as weight it is the one of UNJ (Gascuel 1997).
	 */
	private double branch(int i, int j, double ij) {
		double difference = 0;
		double weights = 0;
		double[] rowI = distances[slot[i]];
		double[] rowJ = distances[slot[j]];
		for (int c = 0; c < active; c++) {
			Cluster ck = clusters[live[c]];
			int k = slot[live[c]];
			difference += weight(ck) * (rowI[k] - rowJ[k]);
			weights += weight(ck);
		}
		return ij / 2 + difference / (2 * weights);
	}

	/**
	 * Gets the weight of a given cluster.
	 *
	 * @param i the cluster to get the weight from
	 *
	 * @return the weight of the cluster
	 */
	protected abstract int weight(Cluster i);

	private void reduce(int i, int j, int u, Cluster ci, Cluster cj, double iu, double ju) {
		Cluster cu = new Cluster(ci.elements + cj.elements);
		double lambda = lambda(ci, cj);
		cu.excess = lambda * (iu - length(iu)) + (1 - lambda) * (ju - length(ju));
		// the new cluster takes the row of i
		int row = slot[i];
		double[] rowI = distances[row];
		double[] rowJ = distances[slot[j]];
		for (int c = 0; c < active; c++) {
			int k = live[c];
			Cluster ck = clusters[k];
			int s = slot[k];
			double ik = rowI[s];
			double jk = rowJ[s];
			double dissimilarity = dissimilarity(ci, cj, iu, ju, ik, jk);
			rowI[s] = distances[s][row] = dissimilarity;
			ck.sum += dissimilarity - ik - jk;
			cu.sum += dissimilarity;
		}
		slot[u] = row;
		clusters[u] = cu;
		insert(u);
	}

	private double dissimilarity(Cluster ci, Cluster cj, double iu, double ju, double ik, double jk) {
		double lambda = lambda(ci, cj);
		return lambda * (ik - length(iu)) + (1 - lambda) * (jk - length(ju));
	}

	/**
	 * Gets the proportion of a given cluster according to another.
	 *
	 * @param ci the cluster to get the proportion of
	 * @param cj the cluster to take into account in the proportion
	 *
	 * @return the proportion of the cluster according to the other
	 */
	protected abstract double lambda(Cluster ci, Cluster cj);

	/**
	 * Gets the length corresponding to the given distance.
	 *
	 * @param distance the distance to get the length of
	 *
	 * @return the length corresponding to the distance
	 */
	protected abstract double length(double distance);

	private void finish(Tree tree) {
		int i = live[0];
		int j = live[1];
		Cluster ci = clusters[i];
		Cluster cj = clusters[j];
		tree.add(new Edge(i, j, distance(i, j) - ci.excess - cj.excess));
	}

	/**
	 * Represents a cluster as the amount of elements in it, the sum of its distances to the other clusters, and its
	 * excess.
	 * <p>
	 * The excess is how much the distances from this cluster exceed the distances from its node, because the
	 * reduction did not subtract the branch lengths (as in Saitou and Nei, 1987, eq. 5). It is subtracted from the
	 * estimated length of the branch above the cluster, as Saitou and Nei do (for example, L_AB = L_(1-2)B − D_12/2).
	 * It is zero for single profiles, and for the reductions that subtract the branch lengths.
	 */
	protected final class Cluster {

		protected final int elements;
		private double sum;
		private double excess;

		private Cluster(int elements) {
			this.elements = elements;
		}

	}

}
