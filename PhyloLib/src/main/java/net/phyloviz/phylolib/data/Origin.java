package net.phyloviz.phylolib.data;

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
	 * Aligned nucleotide sequences, including alignments of SNP sites written with bases: each position holds a
	 * nucleotide, so nucleotide substitution models apply.
	 */
	SEQUENCE,

	/**
	 * SNP matrices of presence and absence ({@code 0} and {@code 1}): each position holds one of two states, so the
	 * models of four nucleotides, such as Jukes and Cantor's or Kimura's, do not apply.
	 */
	BINARY,

	/**
	 * Not known, for example for a distance matrix read from a file.
	 */
	UNKNOWN

}
