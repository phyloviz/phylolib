package pt.ist.phylolib.command.algorithm.nj;

import pt.ist.phylolib.command.Expectations;
import pt.ist.phylolib.command.algorithm.Algorithm;
import pt.ist.phylolib.data.Origin;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.tree.Edge;
import pt.ist.phylolib.data.tree.Tree;

import java.util.HashMap;
import java.util.Iterator;
import java.util.List;
import java.util.Map;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a
 * {@link Matrix distance matrix} using the Neighbour Joining algorithm.
 */
public abstract class NeighbourJoining extends Algorithm {

	private int cluster;
	private Map<Integer, Cluster> clusters;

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
		while (clusters.size() > 2) {
			Edge edge = select();
			Pair<Pair<Cluster, Cluster>, Pair<Double, Double>> values = join(edge, tree);
			Pair<Cluster, Cluster> clusters = values.first;
			Pair<Double, Double> distances = values.second;
			reduce(edge, clusters.first, clusters.second, distances.first, distances.second);
		}
		finish(tree);
		tree.rootAtMidpoint();
		return tree;
	}

	private Tree init(Matrix matrix) {
		int size = matrix.size();
		this.cluster = size;
		this.clusters = new HashMap<>(size);
		for (int i = 0; i < size; i++)
			this.clusters.put(i, new Cluster(1));
		for (int i = 0; i < size; i++) {
			Cluster cluster = this.clusters.get(i);
			for (int j = i + 1; j < size; j++) {
				double distance = Math.min(matrix.distance(i, j), matrix.distance(j, i));
				cluster.distances.put(j, distance);
				cluster.sum += distance;
				this.clusters.get(j).sum += distance;
			}
		}
		return new Tree(ids(matrix));
	}

	private String[] ids(Matrix matrix) {
		if (matrix.ids() != null)
			return matrix.ids();
		String[] ids = new String[matrix.size()];
		for (int i = 0; i < ids.length; i++)
			ids[i] = String.valueOf(i);
		return ids;
	}

	private Edge select() {
		Pair<Edge, Double> min = null;
		for (Map.Entry<Integer, Cluster> i : clusters.entrySet()) {
			for (Map.Entry<Integer, Cluster> j : clusters.entrySet()) {
				if (j.getKey() > i.getKey()) {
					Pair<Edge, Double> current = dissimilarity(i.getKey(), j.getKey(), i.getValue(), j.getValue());
					if (min == null || min.second > current.second)
						min = current;
				}
			}
		}
		if (min == null)
			throw new IllegalStateException("Cannot select a pair from fewer than two clusters");
		return min.first;
	}

	private Pair<Edge, Double> dissimilarity(int i, int j, Cluster ci, Cluster cj) {
		double ij = ci.distances.get(j);
		return new Pair<>(new Edge(i, j, ij), (clusters.size() - 2) * ij - ci.sum - cj.sum);
	}

	private Pair<Pair<Cluster, Cluster>, Pair<Double, Double>> join(Edge edge, Tree tree) {
		Cluster ci = clusters.remove(edge.from());
		Cluster cj = clusters.remove(edge.to());
		double iu = branch(edge, ci, cj);
		double ju = edge.distance() - iu;
		tree.add(new Edge(cluster, edge.from(), iu - ci.excess));
		tree.add(new Edge(cluster, edge.to(), ju - cj.excess));
		return new Pair<>(new Pair<>(ci, cj), new Pair<>(iu, ju));
	}

	/**
	 * Estimates the length of the branch from the first cluster of the given pair to the new node, as
	 * {@code d(i,j)/2 + Σ w(k)(d(i,k) − d(j,k)) / (2 Σ w(k))}, where k ranges over the other clusters and w is the
	 * {@link #weight(Cluster) weight}. With unit weights this is the formula of Saitou and Nei (1987, eq. 6a), and of
	 * Studier and Keppler (1988); with the number of profiles as weight it is the one of UNJ (Gascuel 1997).
	 */
	private double branch(Edge edge, Cluster ci, Cluster cj) {
		int i = edge.from();
		int j = edge.to();
		double difference = 0;
		double weights = 0;
		for (Map.Entry<Integer, Cluster> entry : clusters.entrySet()) {
			int k = entry.getKey();
			Cluster ck = entry.getValue();
			difference += weight(ck) * (distance(i, ci, k, ck) - distance(j, cj, k, ck));
			weights += weight(ck);
		}
		return edge.distance() / 2 + difference / (2 * weights);
	}

	private static double distance(int i, Cluster ci, int k, Cluster ck) {
		return k < i ? ck.distances.get(i) : ci.distances.get(k);
	}

	/**
	 * Gets the weight of a given cluster.
	 *
	 * @param i the cluster to get the weight from
	 *
	 * @return the weight of the cluster
	 */
	protected abstract int weight(Cluster i);

	private void reduce(Edge edge, Cluster ci, Cluster cj, double iu, double ju) {
		int i = edge.from();
		int j = edge.to();
		int u = cluster++;
		Cluster cu = new Cluster(ci.elements + cj.elements);
		double lambda = lambda(ci, cj);
		cu.excess = lambda * (iu - length(iu)) + (1 - lambda) * (ju - length(ju));
		clusters.forEach((k, ck) -> {
			Map<Integer, Double> dk = ck.distances;
			Double ik = k < i ? dk.remove(i) : ci.distances.remove(k);
			Double jk = k < j ? dk.remove(j) : cj.distances.remove(k);
			double dissimilarity = dissimilarity(ci, cj, iu, ju, ik, jk);
			dk.put(u, dissimilarity);
			ck.sum += dissimilarity - ik - jk;
			cu.sum += dissimilarity;
		});
		clusters.put(u, cu);
	}

	private double dissimilarity(Cluster ci, Cluster cj, double iu, double ju, Double ik, Double jk) {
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
		Iterator<Map.Entry<Integer, Cluster>> iterator = clusters.entrySet().iterator();
		Map.Entry<Integer, Cluster> first = iterator.next();
		int i = first.getKey();
		Cluster ci = first.getValue();
		Map.Entry<Integer, Cluster> second = iterator.next();
		int j = second.getKey();
		Cluster cj = second.getValue();
		tree.add(new Edge(i, j, distance(i, ci, j, cj) - ci.excess - cj.excess));
	}

	private static final class Pair<T, R> {

		private final T first;
		private final R second;

		private Pair(T first, R second) {
			this.first = first;
			this.second = second;
		}

	}

	/**
	 * Represents a cluster as the amount of elements in it, the sum of its distances to the other clusters, the
	 * distances to other clusters, and its excess.
	 * <p>
	 * The excess is how much the distances from this cluster exceed the distances from its node, because the
	 * reduction did not subtract the branch lengths (as in Saitou and Nei, 1987, eq. 5). It is subtracted from the
	 * estimated length of the branch above the cluster, as Saitou and Nei do (for example, L_AB = L_(1-2)B − D_12/2).
	 * It is zero for single profiles, and for the reductions that subtract the branch lengths.
	 */
	protected final class Cluster {

		protected final int elements;
		private final Map<Integer, Double> distances;
		private double sum;
		private double excess;

		private Cluster(int elements) {
			this.elements = elements;
			this.sum = 0;
			this.distances = new HashMap<>(clusters.size());
		}

	}

}
