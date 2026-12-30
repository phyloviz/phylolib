package net.phyloviz.phylolib.command.cluster;

import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.clustering.Clustering;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.logging.Log;

import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * Responsible for finding which cluster memberships at a cutoff hold whatever the values of the missing calls are.
 * <p>
 * For each pair of profiles, the true number of differing loci lies between D_min, counting only loci called in both
 * (§4), and D_max = D_min + U, also counting every locus with a missing call in either (§9). At cutoff t, single
 * linkage on the pairs with D_max ≤ t gives the certain clusters and on the pairs with D_min ≤ t the possible
 * clusters; the true clusters lie between them. A pair with D_min ≤ t &lt; D_max is undetermined. This is §13
 * (Algorithms 10 and 11) of the missing-data models document ({@code missing_data_models_formulas.docx}); with t equal
 * to a goeBURST level ℓ, the clusters are the clonal complexes at that level.
 * <p>
 * Both bounds are computed in one pass over the pairs, without storing a matrix. With {@code --threads=n} the pairs
 * are compared in n threads, each keeping its own clusters and counts, which are merged once they are all done; the
 * clusters and the counts written are the same whatever the number of threads ({@link Counts}).
 */
public final class Bounds extends Cluster {

	private static final String MISSING = "cluster bounds requires --cutoff, the largest number of differing loci "
			+ "between two profiles of the same cluster";
	private static final String SUMMARY = "At cutoff %s: %d certain and %d possible clusters; %d of %d pairs are "
			+ "undetermined";
	/** Below this number of pairs, threads would cost more than they save, as for the rows of a matrix. */
	private static final long FEW_PAIRS = 20_000;
	/** The rows one thread takes at a time, few enough that the last of them do not leave the others waiting. */
	private static final int BLOCK = 16;

	private double cutoff;
	private int threads = 1;

	@Override
	public void init(Context context, Options options) {
		String value = options.remove(Option.CUTOFF);
		if (value == null)
			throw new IllegalArgumentException(MISSING);
		cutoff = Double.parseDouble(value);
		threads = context.threads();
	}

	@Override
	public Clustering process(Dataset dataset) {
		int n = dataset.size();
		long all = (long) n * (n - 1) / 2;
		int workers = all < FEW_PAIRS ? 1 : Math.max(1, Math.min(threads, n));
		Counts[] counts = new Counts[workers];
		for (int w = 0; w < workers; w++)
			counts[w] = new Counts(n);
		if (workers == 1)
			counts[0].rows(dataset, 0, n);
		else
			compare(dataset, counts);
		Counts total = counts[0];
		for (int w = 1; w < workers; w++)
			total.merge(counts[w]);
		int[] certainLabels = total.certain.labels();
		int[] possibleLabels = total.possible.labels();
		Log.info(SUMMARY, format(cutoff), count(certainLabels), count(possibleLabels), total.pairs, all);
		LinkedHashMap<String, int[]> columns = new LinkedHashMap<>();
		columns.put("certain", certainLabels);
		columns.put("possible", possibleLabels);
		columns.put("undetermined", total.undetermined);
		return new Clustering(dataset.ids(), columns);
	}

	/**
	 * Compares the pairs in one thread per {@link Counts}, each taking blocks of rows as it finishes them, since a
	 * later row holds fewer pairs than an earlier one. The threads share nothing that they write, so the loop needs no
	 * lock.
	 *
	 * @throws RuntimeException the exception of the first thread that threw one
	 */
	private void compare(Dataset dataset, Counts[] counts) {
		int n = dataset.size();
		AtomicInteger next = new AtomicInteger();
		Throwable[] failures = new Throwable[counts.length];
		Thread[] pool = new Thread[counts.length];
		for (int w = 0; w < pool.length; w++) {
			Counts own = counts[w];
			int worker = w;
			pool[w] = new Thread(() -> {
				try {
					for (int i = next.getAndAdd(BLOCK); i < n; i = next.getAndAdd(BLOCK))
						own.rows(dataset, i, Math.min(n, i + BLOCK));
				} catch (Throwable throwable) {
					// without this the thread would die and leave the clusters of its rows out of the result
					failures[worker] = throwable;
				}
			}, "phylolib-bounds-" + w);
			pool[w].setDaemon(true);
			pool[w].start();
		}
		for (Thread thread : pool)
			join(thread);
		for (Throwable failure : failures)
			if (failure != null) {
				if (failure instanceof Error error)
					throw error;
				if (failure instanceof RuntimeException exception)
					throw exception;
				throw new IllegalStateException(failure);
			}
	}

	private static void join(Thread thread) {
		try {
			thread.join();
		} catch (InterruptedException exception) {
			Thread.currentThread().interrupt();
			throw new IllegalStateException("Interrupted while comparing the profiles", exception);
		}
	}

	private static int count(int[] labels) {
		return Arrays.stream(labels).max().orElse(0);
	}

	private static String format(double value) {
		return value == Math.rint(value) ? String.valueOf((long) value) : String.valueOf(value);
	}

	/**
	 * The clusters and the counts of the pairs one thread compares.
	 * <p>
	 * Single linkage joins the profiles into connected components, and the components of a union of edges are the
	 * components of each merged, so the clusters of the threads are merged by joining every profile to the root its
	 * own thread gave it. Which profile a set keeps as its root, and so the order in which the pairs were joined,
	 * does not reach the result: {@link UnionFind#labels()} numbers the sets in the order of their first profile.
	 */
	private final class Counts {

		private final UnionFind certain;
		private final UnionFind possible;
		private final int[] undetermined;
		private long pairs;

		private Counts(int n) {
			certain = new UnionFind(n);
			possible = new UnionFind(n);
			undetermined = new int[n];
		}

		private void merge(Counts other) {
			for (int i = 0; i < undetermined.length; i++) {
				certain.union(i, other.certain.find(i));
				possible.union(i, other.possible.find(i));
				undetermined[i] += other.undetermined[i];
			}
			pairs += other.pairs;
		}

		private void rows(Dataset dataset, int from, int to) {
			int n = dataset.size();
			for (int i = from; i < to; i++) {
				Profile p = dataset.profile(i);
				for (int j = i + 1; j < n; j++)
					pair(i, j, p, dataset.profile(j));
			}
		}

		/**
		 * Compares one pair and joins it where the cutoff allows: §13, Algorithm 10 counts the loci that differ among
		 * those called in both (D_min) and the loci missing in either (U), and Algorithm 11 joins the pair.
		 * <p>
		 * This runs once per pair of profiles and is nearly the whole cost of the command. It is a method of its own
		 * because within the loops over the pairs the same code runs about twice as slowly: 67 s against 34 s on 900
		 * sequences of 88 562 sites.
		 */
		private void pair(int i, int j, Profile p, Profile q) {
			int min = 0;
			int unknown = 0;
			for (int l = 0; l < p.size(); l++) {
				Integer a = p.locus(l);
				Integer b = q.locus(l);
				if (a == null || b == null)
					unknown++;
				else if (!a.equals(b))
					min++;
			}
			int max = min + unknown;
			if (max <= cutoff)
				certain.union(i, j);
			if (min <= cutoff)
				possible.union(i, j);
			if (min <= cutoff && cutoff < max) {
				undetermined[i]++;
				undetermined[j]++;
				pairs++;
			}
		}

	}

}
