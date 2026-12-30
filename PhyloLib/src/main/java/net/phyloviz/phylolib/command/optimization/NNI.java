package net.phyloviz.phylolib.command.optimization;

import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.exception.MissingInputException;

/**
 * Responsible for improving a neighbour-joining tree by nearest neighbour interchanges under balanced minimum
 * evolution, as FastME's {@code -n B} (Desper and Gascuel 2002): the interchange that shortens the tree most is made
 * until none shortens it. With {@code --spr}, SPR is also tried from the same tree, as FastME's {@code -n B -s}, and
 * the shorter tree is kept.
 */
public final class NNI extends MinimumEvolution {

	private boolean spr;

	public NNI() { }

	/**
	 * Creates an NNI optimization that also tries SPR, as with {@code --spr}, or not.
	 *
	 * @param spr whether to also try SPR
	 */
	NNI(boolean spr) {
		this.spr = spr;
	}

	@Override
	public void init(Context context, Options options) throws MissingInputException {
		spr = Boolean.parseBoolean(options.remove(Option.SPR)); // before the matrix, whose plan depends on it
		super.init(context, options);
	}

	@Override
	protected boolean nni() {
		return true;
	}

	@Override
	protected boolean spr() {
		return spr;
	}

}
