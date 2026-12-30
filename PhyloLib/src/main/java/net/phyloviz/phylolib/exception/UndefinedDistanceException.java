package net.phyloviz.phylolib.exception;

/**
 * Signals that a distance, or a correction of a distance, is not defined for a pair of profiles, such as a substitution
 * model for two sequences too divergent for it. PhyloLib stops with its message, before writing any output.
 */
public class UndefinedDistanceException extends RuntimeException {

	public UndefinedDistanceException(String message) {
		super(message);
	}

}
