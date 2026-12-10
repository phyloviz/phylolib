package net.phyloviz.phylolib.command.filter;

import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.command.ICommand;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.dataset.Dataset;

/**
 * Responsible for filtering a {@link Dataset phylogenetic dataset} into another, before any distance is computed.
 * <p>
 * Filters can be chained; they run in the order in which they are given. A new filter only needs to extend this class:
 * it is found by the lower-case name of its class.
 */
public abstract class Filter implements ICommand<Dataset, Dataset> {

	/**
	 * Tolerance for comparing a count with a fraction of a total, so that a threshold such as 0.95 of 20 keeps a count
	 * of 19 despite floating-point rounding.
	 */
	protected static final double TOLERANCE = 1e-9;

	private double threshold;

	@Override
	public void init(Context context, Options options) {
		threshold = Double.parseDouble(options.remove(Option.THRESHOLD));
	}

	/**
	 * Gets the threshold given to this filter, a proportion between 0 and 1.
	 *
	 * @return the threshold of this filter
	 */
	protected double threshold() {
		return threshold;
	}

	/**
	 * Checks whether a count reaches a given fraction of a total.
	 *
	 * @param count    the count to check
	 * @param fraction the fraction, between 0 and 1
	 * @param total    the total
	 * @return true if {@code count ≥ fraction · total}
	 */
	protected static boolean reaches(long count, double fraction, long total) {
		return count >= fraction * total - TOLERANCE;
	}

}
