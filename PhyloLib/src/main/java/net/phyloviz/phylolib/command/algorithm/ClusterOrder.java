package net.phyloviz.phylolib.command.algorithm;

import java.util.Arrays;

/**
 * The order in which the agglomerative algorithms visit their clusters. It decides between pairs that tie and the
 * order in which sums are made, and so the last digits of some distances. It is the order in which a
 * {@code HashMap} of the cluster ids, made for {@code size} entries, iterates them, as the earlier versions of these
 * algorithms, which kept their clusters in such a map, did: by bucket, that is, by id modulo the capacity of the table,
 * then by id. Keeping it keeps their trees the same.
 * @deprecated No longer used: neighbour joining and the hierarchical clusterings now follow the order of the
 * input, as FastME and SciPy. Kept until the code is cleaned up, then deleted.
 */
@Deprecated
public final class ClusterOrder {

	private ClusterOrder() { }

	/**
	 * Gets the order of the cluster ids.
	 *
	 * @param size the number of profiles, for which the map was made
	 * @param ids  the number of cluster ids, from 0
	 * @return every id from 0 to {@code ids - 1}, in the order in which they are visited
	 */
	public static int[] of(int size, int ids) {
		// HashMap(size): a table of tableSizeFor(size) buckets, doubled while size exceeds 0.75 of it
		int capacity = size <= 1 ? 1 : Integer.highestOneBit(size - 1) << 1;
		while (size > (int) (capacity * 0.75f))
			capacity <<= 1;
		int mask = capacity - 1;
		Integer[] order = new Integer[ids];
		for (int i = 0; i < ids; i++)
			order[i] = i;
		// HashMap.hash: the bucket of an Integer key is (key ^ key >>> 16) & (capacity - 1)
		Arrays.sort(order, (a, b) -> {
			int ba = (a ^ a >>> 16) & mask;
			int bb = (b ^ b >>> 16) & mask;
			return ba != bb ? Integer.compare(ba, bb) : Integer.compare(a, b);
		});
		int[] result = new int[ids];
		for (int i = 0; i < ids; i++)
			result[i] = order[i];
		return result;
	}

}
