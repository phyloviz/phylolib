package net.phyloviz.phylolib.command.optimization;

import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.command.ICommand;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.MatrixUse;
import net.phyloviz.phylolib.data.tree.Edge;
import net.phyloviz.phylolib.data.tree.Tree;
import net.phyloviz.phylolib.exception.MissingInputException;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.SortedSet;
import java.util.TreeSet;

/**
 * Responsible for optimizing a {@link Tree phylogenetic tree} into another, using the distances between its profiles.
 */
public abstract class Optimization implements ICommand<Tree, Tree>, MatrixUse {

	private static final String NOT_IN_MATRIX = "%s needs every node of the tree to be a profile of the matrix, but %s "
			+ "is not";

	private Matrix matrix;
	private Dataset dataset;

	/**
	 * The optimizations copy the distances they need into their own tables, so they do not need them stored.
	 */
	@Override
	public boolean storesDistances() {
		return false;
	}

	@Override
	public void init(Context context, Options options) throws MissingInputException {
		matrix = context.getMatrix(options, this);
		try {
			dataset = context.getDataset(options);
		} catch (MissingInputException exception) {
			dataset = null; // a matrix of counts does not need the profiles
		}
	}

	@Override
	public final Tree process(Tree tree) {
		String name = getClass().getSimpleName().toLowerCase();
		// the nodes of the tree, matched to the profiles of the matrix by id
		Map<String, Integer> index = new HashMap<>();
		String[] ids = matrix.ids();
		for (int i = 0; i < ids.length; i++)
			index.put(ids[i], i);
		String[] nodes = tree.ids();
		// a node that is not a profile is internal: unnamed, written "_" in a tree read from a file, or, where the
		// leaves are the profiles, any node inside the tree, whatever its label, which may be a support value that is
		// also the id of a profile
		Map<Integer, Integer> degree = new HashMap<>();
		tree.edges().forEach(e -> {
			degree.merge(e.from(), 1, Integer::sum);
			degree.merge(e.to(), 1, Integer::sum);
		});
		SortedSet<Integer> internal = new TreeSet<>();
		degree.forEach((v, d) -> {
			if (v >= nodes.length || (!index.containsKey(nodes[v]) && unnamed(nodes[v]))
					|| (!nodesAreProfiles() && d > 1))
				internal.add(v);
		});
		if (nodesAreProfiles() && !internal.isEmpty())
			throw new IllegalArgumentException(String.format(NOT_IN_MATRIX, name, "an unnamed node"));
		Map<Integer, Integer> map = new HashMap<>();
		for (int i = 0; i < nodes.length; i++) {
			if (internal.contains(i))
				continue;
			Integer j = index.get(nodes[i]);
			if (j == null)
				throw new IllegalArgumentException(String.format(NOT_IN_MATRIX, name, "node '" + nodes[i] + "'"));
			map.put(i, j);
		}
		// internal nodes keep their order, numbered after the profiles
		int next = ids.length;
		for (int v : internal)
			map.put(v, next++);
		List<Edge> edges = new ArrayList<>();
		tree.edges().forEach(e -> edges.add(new Edge(map.get(e.from()), map.get(e.to()), e.distance())));
		return optimize(matrix, dataset, new Tree(ids, edges));
	}

	private static boolean unnamed(String id) {
		return id == null || id.isBlank() || id.equals("_");
	}

	/**
	 * Checks whether this optimization needs every node of the tree to be a profile, as in a minimum spanning tree.
	 * If not, the other nodes are internal, and keep numbers from the number of profiles of the matrix on.
	 * <p>
	 * By default, every node must be a profile.
	 *
	 * @return whether every node of the tree must be a profile
	 */
	protected boolean nodesAreProfiles() {
		return true;
	}

	/**
	 * Optimizes the given tree, whose nodes are the profiles of the given matrix.
	 *
	 * @param matrix  the distances between the profiles
	 * @param dataset the profiles, or null if they are not known
	 * @param tree    the tree to optimize, with the same ids as the matrix; with {@link #nodesAreProfiles()} false,
	 *                its internal nodes are numbered from the number of profiles on
	 *
	 * @return the optimized tree, with the same ids as the matrix
	 */
	protected abstract Tree optimize(Matrix matrix, Dataset dataset, Tree tree);

}
