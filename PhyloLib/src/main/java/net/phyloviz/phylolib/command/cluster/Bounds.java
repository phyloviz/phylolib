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
 * Both bounds are computed in one pass over the pairs, without storing a matrix.
 */
public final class Bounds extends Cluster {

	private static final String MISSING = "cluster bounds requires --cutoff, the largest number of differing loci "
			+ "between two profiles of the same cluster";
	private static final String SUMMARY = "At cutoff %s: %d certain and %d possible clusters; %d of %d pairs are "
			+ "undetermined";

	private double cutoff;

	@Override
	public void init(Context context, Options options) {
		String value = options.remove(Option.CUTOFF);
		if (value == null)
			throw new IllegalArgumentException(MISSING);
		cutoff = Double.parseDouble(value);
	}

	@Override
	public Clustering process(Dataset dataset) {
		int n = dataset.size();
		UnionFind certain = new UnionFind(n);
		UnionFind possible = new UnionFind(n);
		int[] undetermined = new int[n];
		long pairs = 0;
		for (int i = 0; i < n; i++) {
			Profile p = dataset.profile(i);
			for (int j = i + 1; j < n; j++) {
				Profile q = dataset.profile(j);
				// §13, Algorithm 10: D_min counts differences at loci called in both, U the loci missing in either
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
				// §13, Algorithm 11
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
		int[] certainLabels = certain.labels();
		int[] possibleLabels = possible.labels();
		Log.info(SUMMARY, format(cutoff), count(certainLabels), count(possibleLabels), pairs, (long) n * (n - 1) / 2);
		LinkedHashMap<String, int[]> columns = new LinkedHashMap<>();
		columns.put("certain", certainLabels);
		columns.put("possible", possibleLabels);
		columns.put("undetermined", undetermined);
		return new Clustering(dataset.ids(), columns);
	}

	private static int count(int[] labels) {
		return Arrays.stream(labels).max().orElse(0);
	}

	private static String format(double value) {
		return value == Math.rint(value) ? String.valueOf((long) value) : String.valueOf(value);
	}

}
