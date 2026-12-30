package net.phyloviz.phylolib.command.optimization;

import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.matrix.Centrality;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.MatrixStoragePlanner;
import net.phyloviz.phylolib.data.matrix.SchemeDistances;
import net.phyloviz.phylolib.data.tree.Edge;
import net.phyloviz.phylolib.data.tree.Tree;
import net.phyloviz.phylolib.exception.MissingInputException;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.Deque;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * Responsible for optimizing a {@link Tree minimum spanning tree} by local branch recrafting, the last step of
 * GrapeTree's MSTree V2 (Zhou et al., 2018): {@code methods._branch_recraft} and {@code contemporary} in
 * {@code grapetree/module/MSTrees.py}.
 * <p>
 * The branches are taken from the shortest to the longest, joining groups of profiles as they go. For each branch, a
 * profile of the group on either side may take the place of its end, when a likelihood test says that the two
 * profiles are contemporary or that one descends from the other: first among the three most central profiles of the
 * group, then walking along the branches already joined. The profiles are ranked by {@link Centrality centrality}
 * with {@code --weights}, {@code harmonic} by default as in MSTree V2.
 * <p>
 * As in GrapeTree, distances are read as numbers of differing loci, and identical profiles are handled as one and
 * attached to it afterwards with branches of length 0. Each branch starts with its length in the input tree, which
 * decides when the remaining branches are sorted again: after {@code edmonds --tiebreak --shortcut}, these are the
 * lengths with which MSTree V2 builds its tree, so that the result is the same as GrapeTree's. The output keeps the
 * distances of the matrix on its branches; {@code lengths hamming} gives the branch lengths that GrapeTree writes.
 */
public final class LBR extends Optimization {

	private static final String WEIGHTS = "lbr: unknown --weights '%s'; use one of %s";

	private Centrality weights;

	/**
	 * Estimates its own copy of the distances between the distinct profiles, n by n, as numbers of differing loci.
	 */
	@Override
	public long memory(int size, int loci) {
		return MatrixStoragePlanner.square(size, Double.BYTES);
	}

	@Override
	public void init(Context context, Options options) throws MissingInputException {
		super.init(context, options);
		String name = options.remove(Option.WEIGHTS);
		if ((weights = Centrality.get(name)) == null)
			throw new IllegalArgumentException(String.format(WEIGHTS, name, Centrality.names()));
	}

	@Override
	protected Tree optimize(Matrix matrix, Dataset dataset, Tree tree) {
		SchemeDistances scheme = new SchemeDistances(matrix, dataset, "lbr");
		int[] representative = scheme.representatives();
		List<Integer> distinct = scheme.distinct();
		int m = distinct.size();
		Map<Integer, Integer> index = new HashMap<>();
		for (int a = 0; a < m; a++)
			index.put(distinct.get(a), a);
		double[][] dist = scheme.distances();
		double[] w = weights.weights(dist, scheme.copies());

		// the branches between distinct profiles, each starting with its length in the tree, as a number of loci
		List<Branch> branches = new ArrayList<>();
		Set<Long> seen = new HashSet<>();
		int root = -1;
		Set<Integer> children = new HashSet<>();
		tree.edges().forEach(e -> children.add(e.to()));
		for (Edge e : tree.edges().toList()) {
			int a = index.get(representative[e.from()]), b = index.get(representative[e.to()]);
			if (!children.contains(e.from()) && root < 0)
				root = a;
			if (a != b && seen.add(Math.min(a, b) * (long) m + Math.max(a, b)))
				branches.add(new Branch(a, b, SchemeDistances.whole(e.distance() * scheme.factor())));
		}

		List<Branch> recrafted = recraft(branches, dist, w, scheme.loci());

		// the tree, rooted where the input was rooted, with the distances of the matrix on its branches
		List<List<Integer>> neighbours = new ArrayList<>();
		for (int a = 0; a < m; a++)
			neighbours.add(new ArrayList<>());
		for (Branch b : recrafted) {
			neighbours.get(b.src).add(b.tgt);
			neighbours.get(b.tgt).add(b.src);
		}
		Tree result = new Tree(matrix.ids());
		boolean[] visited = new boolean[m];
		List<Integer> roots = new ArrayList<>();
		if (root >= 0)
			roots.add(root);
		for (int a = 0; a < m; a++)
			roots.add(a);
		for (int r : roots) {
			if (visited[r])
				continue;
			visited[r] = true;
			Deque<Integer> queue = new ArrayDeque<>(List.of(r));
			while (!queue.isEmpty()) {
				int u = queue.poll();
				for (int v : neighbours.get(u))
					if (!visited[v]) {
						visited[v] = true;
						int from = distinct.get(u), to = distinct.get(v);
						result.add(new Edge(from, to, matrix.distance(from, to)));
						queue.add(v);
					}
			}
		}
		for (int i = 0; i < representative.length; i++)
			if (representative[i] != i)
				result.add(new Edge(representative[i], i, matrix.distance(representative[i], i)));
		return result;
	}

	/**
	 * Recrafts the branches as GrapeTree's {@code _branch_recraft}, step by step, including the way its target walk
	 * reuses the last profile tried among the three most central ones.
	 */
	private static List<Branch> recraft(List<Branch> input, double[][] dist, double[] w, double loci) {
		int n = dist.length;
		int[] groupId = new int[n];
		Map<Integer, List<Integer>> groups = new HashMap<>();
		List<List<Integer>> childrens = new ArrayList<>();
		for (int a = 0; a < n; a++) {
			groupId[a] = a;
			groups.put(a, new ArrayList<>(List.of(a)));
			childrens.add(new ArrayList<>());
		}
		List<Branch> branches = new ArrayList<>(input);
		branches.sort(Comparator.<Branch>comparingDouble(b -> dist[b.src][b.tgt])
				.thenComparingDouble(b -> Math.min(w[b.src], w[b.tgt]))
				.thenComparingDouble(b -> Math.max(w[b.src], w[b.tgt])));
		int i = 0;
		while (i < branches.size()) {
			int src = branches.get(i).src, tgt = branches.get(i).tgt;
			List<Integer> sources = groups.get(groupId[src]), targets = groups.get(groupId[tgt]);
			Map<Integer, Integer> tried = new HashMap<>();
			if (sources.size() > 1) {
				int target = tgt;
				for (int s : central(sources, w, x -> dist[x][target])) {
					if (s == src)
						break;
					double d = dist[s][tgt];
					if (d < 1.5 * dist[src][tgt] && contemporary(dist[s][src], dist[src][s], d, dist[src][tgt], loci)) {
						tried.put(src, s);
						src = s;
						break;
					}
				}
				while (!tried.containsKey(src)) {
					tried.put(src, src);
					int source = src;
					List<Integer> mid = new ArrayList<>();
					for (int s : childrens.get(src))
						if (!tried.containsKey(s) && dist[s][tgt] < 2 * dist[src][tgt])
							mid.add(s);
					mid.sort(order(w, x -> dist[x][target]));
					for (int s : mid) {
						double d = dist[s][tgt];
						if (d < dist[src][tgt]) {
							if (!contemporary(dist[src][s], dist[s][src], dist[src][tgt], d, loci)) {
								tried.put(src, s);
								src = s;
								break;
							}
						} else if (w[s] < w[src]) {
							if (contemporary(dist[s][src], dist[src][s], d, dist[src][tgt], loci)) {
								tried.put(src, s);
								src = s;
								break;
							}
						}
						tried.put(s, source);
					}
				}
			}
			if (targets.size() > 1) {
				int source = src;
				// GrapeTree's walk below compares against the last profile tried here, not against the profile it
				// walks to; both are reproduced as they are
				int last = -1;
				for (int t : central(targets, w, x -> dist[source][x])) {
					last = t;
					if (t == tgt)
						break;
					double d = dist[src][t];
					if (d < 1.5 * dist[src][tgt] && contemporary(dist[t][tgt], dist[tgt][t], d, dist[src][tgt], loci)) {
						tried.put(tgt, t);
						tgt = t;
						break;
					}
				}
				while (!tried.containsKey(tgt)) {
					tried.put(tgt, tgt);
					int target = tgt;
					List<Integer> mid = new ArrayList<>();
					for (int t : childrens.get(tgt))
						if (!tried.containsKey(t) && dist[src][t] < 2 * dist[src][tgt])
							mid.add(t);
					mid.sort(order(w, x -> dist[source][x]));
					for (int x : mid) {
						double d = dist[src][x];
						if (d < dist[src][tgt]) {
							if (!contemporary(dist[tgt][last], dist[last][tgt], dist[src][tgt], d, loci)) {
								tried.put(tgt, last);
								tgt = last;
								break;
							}
						} else if (w[x] < w[tgt]) {
							if (contemporary(dist[last][tgt], dist[tgt][last], d, dist[src][tgt], loci)) {
								tried.put(tgt, last);
								tgt = last;
								break;
							}
						}
						tried.put(last, target);
					}
				}
			}
			double length = dist[src][tgt];
			branches.set(i, new Branch(src, tgt, length));
			if (i >= branches.size() - 1 || branches.get(i + 1).length >= length) {
				int tid = groupId[tgt];
				for (int t : targets)
					groupId[t] = groupId[src];
				List<Integer> joined = groups.remove(tid);
				groups.get(groupId[src]).addAll(joined == null ? List.of() : joined);
				childrens.get(src).add(tgt);
				childrens.get(tgt).add(src);
				i++;
			} else
				// a shorter branch now comes next: sort the rest by length, keeping the order of equal ones
				branches.subList(i, branches.size()).sort(Comparator.comparingDouble(b -> b.length));
		}
		return branches;
	}

	/**
	 * Gets up to three profiles of the group, ordered by weight, then by the given distance, then by index.
	 */
	private static List<Integer> central(List<Integer> group, double[] w, java.util.function.IntToDoubleFunction d) {
		List<Integer> sorted = new ArrayList<>(new LinkedHashSet<>(group));
		sorted.sort(order(w, d));
		return sorted.subList(0, Math.min(3, sorted.size()));
	}

	private static Comparator<Integer> order(double[] w, java.util.function.IntToDoubleFunction d) {
		return Comparator.<Integer>comparingDouble(x -> w[x]).thenComparingDouble(d::applyAsDouble)
				.thenComparingInt(x -> x);
	}

	/**
	 * Tells whether two profiles are more likely contemporary, both descending from a common ancestor, than one
	 * descending from the other, given their distances to a third profile: GrapeTree's {@code contemporary}.
	 *
	 * @param a0 the distance from the first profile to the second
	 * @param a1 the distance from the second profile to the first
	 * @param b  the distance between the first profile and the third
	 * @param c  the distance between the second profile and the third
	 * @param n  the number of loci
	 */
	static boolean contemporary(double a0, double a1, double b, double c, double n) {
		a0 = Math.max(Math.min(a0, n - 0.5), 0.5);
		a1 = Math.max(Math.min(a1, n - 0.5), 0.5);
		b = Math.max(Math.min(b, n - 0.5), 0.5);
		c = Math.max(Math.min(c, n - 0.5), 0.5);
		if (b >= a0 + c && b >= a1 + c)
			return false;
		else if (b == c)
			return true;
		double s11 = Math.sqrt(1 - a0 / n), s12 = (2 * n - b - c) / 2 / Math.sqrt(n * (n - a0));
		double v = 1 - ((n - a1) * (n - c) / n + (n - b)) / 2 / n;
		double s21 = 1 + a1 * v / (b - 2 * n * v), s22 = 1 + c * v / (b - 2 * n * v);
		double p1 = a0 * Math.log(1 - s11 * s11) + (n - a0) * Math.log(s11 * s11)
				+ (b + c) * Math.log(1 - s11 * s12) + (2 * n - b - c) * Math.log(s11 * s12);
		double p2 = a1 * Math.log(1 - s21) + (n - a1) * Math.log(s21) + b * Math.log(1 - s21 * s22)
				+ (n - b) * Math.log(s21 * s22) + c * Math.log(1 - s22) + (n - c) * Math.log(s22);
		return p1 >= p2;
	}

	private record Branch(int src, int tgt, double length) {
	}

}
