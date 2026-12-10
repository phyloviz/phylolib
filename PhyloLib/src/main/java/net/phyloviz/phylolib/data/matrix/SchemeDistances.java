package net.phyloviz.phylolib.data.matrix;

import net.phyloviz.phylolib.data.dataset.Dataset;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Reads the distances of a matrix as numbers of differing loci, and finds identical profiles, as GrapeTree's MSTree V2
 * does before building and recrafting a tree ({@code nonredundant} and {@code methods.MSTree} in
 * {@code grapetree/module/MSTrees.py}).
 * <p>
 * Distances that are proportions, such as those of {@code asymmetric} and {@code wgmlst}, are multiplied by the number
 * of loci, which needs the profiles; other distances are read as they are.
 */
public final class SchemeDistances {

	private static final String NO_PROFILES = "%s needs the profiles (--dataset) to turn proportions into numbers of "
			+ "differing loci";
	private static final String NOT_IN_DATASET = "%s: profile '%s' of the matrix is not in the dataset";

	private final Matrix matrix;
	private final int[] representative;
	private final List<Integer> distinct;
	private final int[] copies;
	private final double[][] distances;
	private final double loci;
	private final double factor;

	/**
	 * Reads the given matrix.
	 *
	 * @param matrix  the distance matrix
	 * @param dataset the profiles of the matrix, or null if they are not known
	 * @param command the name of the command, for messages
	 */
	public SchemeDistances(Matrix matrix, Dataset dataset, String command) {
		this.matrix = matrix;
		boolean proportions = matrix.kind().scale() == Scale.PROPORTION;
		if (proportions && dataset == null)
			throw new IllegalArgumentException(String.format(NO_PROFILES, command));
		this.loci = dataset != null && dataset.size() > 0 ? dataset.profile(0).size() : Double.NaN;
		this.factor = proportions ? loci : 1;
		this.representative = representatives(matrix, dataset, command);
		this.distinct = new ArrayList<>();
		int n = matrix.size();
		int[] index = new int[n];
		for (int i = 0; i < n; i++)
			if (representative[i] == i) {
				index[i] = distinct.size();
				distinct.add(i);
			}
		int m = distinct.size();
		this.copies = new int[m];
		for (int i = 0; i < n; i++)
			copies[index[representative[i]]]++;
		this.distances = new double[m][m];
		for (int a = 0; a < m; a++)
			for (int b = 0; b < m; b++)
				distances[a][b] = a == b ? 0 : whole(matrix.distance(distinct.get(a), distinct.get(b)) * factor);
	}

	/**
	 * Gets, for each profile of the matrix, the first profile identical to it, itself if there is none before it.
	 */
	public int[] representatives() {
		return representative;
	}

	/**
	 * Gets the profiles of the matrix that are not copies of an earlier one, by their index in the matrix.
	 */
	public List<Integer> distinct() {
		return distinct;
	}

	/**
	 * Gets the number of identical profiles that each distinct profile stands for, itself included.
	 */
	public int[] copies() {
		return copies;
	}

	/**
	 * Gets the distances between the distinct profiles as numbers of differing loci; entry {@code [a][b]} is the
	 * distance from profile a to the reference profile b.
	 */
	public double[][] distances() {
		return distances;
	}

	/**
	 * Gets the number of loci of the profiles, or the largest distance when the profiles are not known, as GrapeTree
	 * does when it is not given the number of loci.
	 */
	public double loci() {
		if (!Double.isNaN(loci))
			return loci;
		double max = 0;
		for (double[] row : distances)
			for (double d : row)
				max = Math.max(max, d);
		return max;
	}

	/**
	 * Gets the number that turns a distance of the matrix into a number of differing loci: the number of loci for
	 * proportions, 1 otherwise.
	 */
	public double factor() {
		return factor;
	}

	/**
	 * Gets the matrix that was read.
	 */
	public Matrix matrix() {
		return matrix;
	}

	/**
	 * Rounds away the error of floating point arithmetic in a number of differing loci, such as 2.9999999999999996
	 * for 3, so that cutting or rounding it gives the same whole number as computing it exactly.
	 */
	public static double whole(double value) {
		double whole = Math.rint(value);
		return Math.abs(value - whole) <= 1e-9 * Math.max(1, Math.abs(value)) ? whole : value;
	}

	/**
	 * Profiles are compared call by call when the profiles are known, and otherwise are identical when their distance
	 * is 0 both ways.
	 */
	private static int[] representatives(Matrix matrix, Dataset dataset, String command) {
		int n = matrix.size();
		int[] representative = new int[n];
		if (dataset != null) {
			Map<String, Integer> profiles = new HashMap<>();
			for (int i = 0; i < dataset.size(); i++)
				profiles.put(dataset.profile(i).id(), i);
			Map<List<Integer>, Integer> first = new HashMap<>();
			for (int i = 0; i < n; i++) {
				Integer p = profiles.get(matrix.ids()[i]);
				if (p == null)
					throw new IllegalArgumentException(String.format(NOT_IN_DATASET, command, matrix.ids()[i]));
				List<Integer> calls = new ArrayList<>();
				for (int l = 0; l < dataset.profile(p).size(); l++)
					calls.add(dataset.profile(p).locus(l));
				Integer earlier = first.putIfAbsent(calls, i);
				representative[i] = earlier == null ? i : earlier;
			}
			return representative;
		}
		List<Integer> distinct = new ArrayList<>();
		for (int i = 0; i < n; i++) {
			representative[i] = i;
			for (int r : distinct)
				if (matrix.distance(i, r) == 0 && matrix.distance(r, i) == 0) {
					representative[i] = r;
					break;
				}
			if (representative[i] == i)
				distinct.add(i);
		}
		return representative;
	}

}
