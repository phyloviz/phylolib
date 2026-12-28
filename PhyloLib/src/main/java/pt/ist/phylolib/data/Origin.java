package pt.ist.phylolib.data;

/**
 * Enumerates the kinds of data a dataset, and the distances computed from it, can come from.
 */
public enum Origin {

	/**
	 * Allelic profiles (MLST, cgMLST, wgMLST, MLVA): each locus holds an allele label, with no model of how alleles
	 * change into one another.
	 */
	ALLELIC,

	/**
	 * Aligned sequences or SNP matrices: each position holds a character, so substitution models apply.
	 */
	SEQUENCE,

	/**
	 * Not known, for example for a distance matrix read from a file.
	 */
	UNKNOWN

}
