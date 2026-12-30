package net.phyloviz.phylolib.command.optimization;

/**
 * Responsible for improving a neighbour-joining tree by subtree pruning and regrafting under balanced minimum
 * evolution, as FastME's {@code -s} (Hordijk and Gascuel 2005): the move of a subtree that shortens the tree most is
 * made until none shortens it.
 */
public final class SPR extends MinimumEvolution {

	@Override
	protected boolean nni() {
		return false;
	}

	@Override
	protected boolean spr() {
		return true;
	}

}
