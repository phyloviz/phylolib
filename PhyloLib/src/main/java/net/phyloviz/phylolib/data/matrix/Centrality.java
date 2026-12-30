package net.phyloviz.phylolib.data.matrix;

import java.util.Arrays;
import java.util.Comparator;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

/**
 * Enumerates the ways of ranking profiles from the most central, the likely founder of a group, to the least central,
 * used to break ties between edges of a minimum spanning tree and to guide branch recrafting.
 * <p>
 * Each way gives every profile a weight {@code k / n}, where k is its rank from 0, the most central, to n - 1. These are
 * the heuristics of GrapeTree (Zhou et al., 2018), {@code distance_matrix.eBurst} and {@code distance_matrix.harmonic}
 * in {@code grapetree/module/MSTrees.py}, chosen there with {@code --heuristic}; MSTree V2 always uses
 * {@code harmonic}, and the classic MSTree uses {@code eBurst} by default.
 * <p>
 * The distances are read as numbers of differing loci: entry {@code [i][j]} is the distance from profile i to the
 * reference profile j. Ties left by the ranking keep the order of the profiles.
 */
public enum Centrality {

	/**
	 * Ranks first the profiles with more single-locus variants, then more double-locus variants, and so on, and last
	 * the profiles with more identical copies, as goeBURST does; GrapeTree's {@code eBurst}.
	 */
	EBURST {
		@Override
		public double[] weights(double[][] distances, int[] copies) {
			int n = distances.length;
			int max = 0;
			for (double[] row : distances)
				for (double d : row)
					max = Math.max(max, (int) d);
			// counts[i][v]: how many profiles are at distance v from profile i, the distance cut to a whole number
			int[][] counts = new int[n][max + 1];
			for (int i = 0; i < n; i++) {
				for (double d : distances[i])
					counts[i][(int) d]++;
				counts[i][0] += copies[i];
			}
			int levels = max;
			Comparator<Integer> order = (a, b) -> {
				for (int v = 1; v <= levels; v++)
					if (counts[a][v] != counts[b][v])
						return Integer.compare(counts[b][v], counts[a][v]);
				return Integer.compare(counts[b][0], counts[a][0]);
			};
			return rank(n, order);
		}
	},

	/**
	 * Ranks first the profiles with the smallest harmonic mean distance to all profiles, then those with more identical
	 * copies; GrapeTree's {@code harmonic}, the one MSTree V2 uses.
	 */
	HARMONIC {
		@Override
		public double[] weights(double[][] distances, int[] copies) {
			// in single precision and summed in the order NumPy sums, as GrapeTree computes it: profiles whose means
			// are nearly equal would otherwise be ranked the other way round
			int n = distances.length;
			float[] mean = new float[n];
			float[] terms = new float[n];
			for (int i = 0; i < n; i++) {
				for (int j = 0; j < n; j++)
					terms[j] = 1f / ((float) distances[i][j] + 0.1f);
				mean[i] = n / pairwise(terms, 0, n);
			}
			return rank(n, Comparator.<Integer>comparingDouble(i -> mean[i]).thenComparing(i -> -copies[i]));
		}

		/**
		 * Sums in single precision as NumPy does ({@code pairwise_sum}): eight running sums over blocks of up to 128
		 * values, and halves of larger arrays summed separately.
		 */
		private float pairwise(float[] a, int from, int n) {
			if (n < 8) {
				float sum = 0;
				for (int i = 0; i < n; i++)
					sum += a[from + i];
				return sum;
			}
			if (n <= 128) {
				float[] r = new float[8];
				System.arraycopy(a, from, r, 0, 8);
				int i = 8;
				for (; i < n - n % 8; i += 8)
					for (int j = 0; j < 8; j++)
						r[j] += a[from + i + j];
				float sum = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
				for (; i < n; i++)
					sum += a[from + i];
				return sum;
			}
			int half = n / 2;
			half -= half % 8;
			return pairwise(a, from, half) + pairwise(a, from + half, n - half);
		}
	};

	/**
	 * Gets the weight of each profile.
	 *
	 * @param distances the distances between the profiles, as numbers of differing loci; entry {@code [i][j]} is the
	 *                  distance from profile i to the reference profile j, and the diagonal is 0
	 * @param copies    the number of identical profiles that each profile stands for, itself included
	 *
	 * @return the weight {@code k / n} of each profile, where k is its rank from 0, the most central
	 */
	public abstract double[] weights(double[][] distances, int[] copies);

	/**
	 * Gets the way of ranking with the given name.
	 *
	 * @param name the name, in any case
	 *
	 * @return the way of ranking, or null if there is none with that name
	 */
	public static Centrality get(String name) {
		return Arrays.stream(values()).filter(c -> c.name().equalsIgnoreCase(name)).findFirst().orElse(null);
	}

	/**
	 * Gets the names of the ways of ranking, for messages.
	 *
	 * @return the names, separated by commas
	 */
	public static String names() {
		return Arrays.stream(values()).map(Centrality::toString).collect(Collectors.joining(", "));
	}

	@Override
	public String toString() {
		return name().toLowerCase();
	}

	private static double[] rank(int n, Comparator<Integer> order) {
		Integer[] sorted = IntStream.range(0, n).boxed().toArray(Integer[]::new);
		Arrays.sort(sorted, order); // stable: ties keep the order of the profiles
		double[] weights = new double[n];
		for (int k = 0; k < n; k++)
			weights[sorted[k]] = k / (double) n;
		return weights;
	}

}
