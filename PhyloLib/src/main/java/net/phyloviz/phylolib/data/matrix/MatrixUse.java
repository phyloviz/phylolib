package net.phyloviz.phylolib.data.matrix;

/**
 * Describes how a command uses the distances of a matrix, so that the matrix it receives can be planned before it
 * starts: which pairs it needs, whether it must have them stored, and how much memory it needs besides the matrix.
 * With this, each distance is computed only once, and a command that cannot fit in the maximum Java heap ({@code -Xmx})
 * stops before it starts, with a clear message, instead of running out of memory midway.
 *
 * @see MatrixStoragePlanner
 */
public interface MatrixUse {

	/**
	 * Gets the pairs of profiles whose distances this command needs: all of them, or only those up to a distance.
	 *
	 * @return the distance scope this command needs
	 */
	default DistanceScope requiredDistanceScope() {
		return DistanceScope.Complete.INSTANCE;
	}

	/**
	 * Tells whether this command needs the distances stored, or whether it can have each of them computed when it
	 * reads it, which it does a few times and in order. When the matrix is computed from the profiles and does not fit
	 * in memory, a command that does not need it stored still runs, computing the distances as it reads them.
	 *
	 * @return {@code true} if this command needs the distances stored
	 */
	default boolean storesDistances() {
		return true;
	}

	/**
	 * Estimates the memory this command needs besides the matrix it receives, such as its own copy of the distances.
	 *
	 * @param size  the number of profiles of the matrix
	 * @param loci  the number of loci or sites of the profiles, or 0 if the profiles are not known
	 * @return the estimated number of bytes
	 */
	default long memory(int size, int loci) {
		return 0;
	}

	/**
	 * Checks a distance this command will receive, when the matrix is computed from the profiles and only the
	 * distances in its {@link #requiredDistanceScope() scope} are kept: the distances left out are checked too, so
	 * that an invalid distance is reported as if every distance were kept.
	 *
	 * @param ids      the ids of the profiles of the matrix
	 * @param i        a profile
	 * @param j        another profile
	 * @param distance the distance between them
	 * @throws IllegalArgumentException if this command cannot use the distance
	 */
	default void check(String[] ids, int i, int j, double distance) {
	}

}
