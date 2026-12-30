package net.phyloviz.phylolib.command.optimization;

import net.phyloviz.phylolib.command.Expectations;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.MatrixStoragePlanner;
import net.phyloviz.phylolib.data.tree.Tree;

/**
 * Responsible for improving the topology of a neighbour-joining tree under the balanced minimum evolution criterion,
 * as FastME does after building its tree (Desper and Gascuel 2002; Hordijk and Gascuel 2005).
 * <p>
 * Each improvement starts from the given tree, and the tree with the smallest total length is kept, among the given
 * tree, with its own branch lengths, and those found, whose branches get the lengths of balanced minimum evolution.
 * The result is rooted at its midpoint, as the trees of the neighbour-joining family.
 */
abstract class MinimumEvolution extends Optimization {

	/** The stack for the recursions of FastME's algorithms, which go as deep as the tree. */
	private static final long STACK = 1L << 30;

	/**
	 * Estimates its own copy of the distances, n by n, and the tables of balanced minimum evolution over the 2n - 2
	 * nodes of the tree, as FastME's: one of averages for NNI, and three for SPR, which also keeps two of swap values.
	 */
	@Override
	public final long memory(int size, int loci) {
		long tables = MatrixStoragePlanner.square(2L * size, Double.BYTES);
		long own = spr() ? MatrixStoragePlanner.add(tables, MatrixStoragePlanner.add(tables, tables)) : tables;
		return MatrixStoragePlanner.add(MatrixStoragePlanner.square(size, Double.BYTES), own);
	}

	@Override
	protected final boolean nodesAreProfiles() {
		return false;
	}

	@Override
	protected final Tree optimize(Matrix matrix, Dataset dataset, Tree tree) {
		if (matrix.size() < 3)
			return tree;
		String name = Expectations.name(this);
		BalancedMinimumEvolution start = BalancedMinimumEvolution.of(matrix, tree, name);
		BalancedMinimumEvolution[] result = new BalancedMinimumEvolution[1];
		RuntimeException[] failure = new RuntimeException[1];
		Thread thread = new Thread(null, () -> {
			try {
				result[0] = start.improve(nni(), spr());
			} catch (RuntimeException exception) {
				failure[0] = exception;
			}
		}, name, STACK);
		thread.start();
		try {
			thread.join();
		} catch (InterruptedException exception) {
			Thread.currentThread().interrupt();
			throw new IllegalStateException(exception);
		}
		if (failure[0] != null)
			throw failure[0];
		Tree improved = result[0].toTree(matrix.ids());
		improved.rootAtMidpoint();
		return improved;
	}

	/**
	 * Checks whether to improve the tree with nearest neighbour interchanges (FastME's {@code -n B}).
	 *
	 * @return whether to improve with NNI
	 */
	protected abstract boolean nni();

	/**
	 * Checks whether to improve the tree with subtree pruning and regrafting (FastME's {@code -s}).
	 *
	 * @return whether to improve with SPR
	 */
	protected abstract boolean spr();

}
