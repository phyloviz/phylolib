package net.phyloviz.phylolib.data.matrix;

/**
 * Enumerates the scales a distance can be expressed on. Steps that need a specific scale, such as goeBURST or a
 * substitution correction, check it before running.
 */
public enum Scale {

	/**
	 * Whole numbers of differing loci or sites, such as {@code hamming}.
	 */
	COUNT,

	/**
	 * Proportions of differing loci or sites, between 0 and 1, such as {@code asymmetric}.
	 */
	PROPORTION,

	/**
	 * A rate of differences multiplied by the number of loci, not a whole number, such as {@code pairdelete}.
	 */
	RESCALED,

	/**
	 * Estimated substitutions per site, after a substitution model, such as {@code kimura} or {@code jukescantor}.
	 */
	SUBSTITUTIONS,

	/**
	 * Not known, for example for a distance matrix read from a file.
	 */
	UNKNOWN

}
