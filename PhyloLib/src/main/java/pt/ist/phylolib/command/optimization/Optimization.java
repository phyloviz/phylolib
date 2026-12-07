package pt.ist.phylolib.command.optimization;

import pt.ist.phylolib.cli.Options;
import pt.ist.phylolib.command.ICommand;
import pt.ist.phylolib.data.Context;
import pt.ist.phylolib.data.dataset.Dataset;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.tree.Edge;
import pt.ist.phylolib.data.tree.Tree;
import pt.ist.phylolib.exception.MissingInputException;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Responsible for optimizing a {@link Tree phylogenetic tree} into another, using the distances between its profiles.
 */
public abstract class Optimization implements ICommand<Tree, Tree> {

	private static final String NOT_IN_MATRIX = "%s needs every node of the tree to be a profile of the matrix, but %s "
			+ "is not";

	private Matrix matrix;
	private Dataset dataset;

	@Override
	public void init(Context context, Options options) throws MissingInputException {
		matrix = context.getMatrix(options);
		try {
			dataset = context.getDataset(options);
		} catch (MissingInputException exception) {
			dataset = null; // a matrix of counts does not need the profiles
		}
	}

	@Override
	public final Tree process(Tree tree) {
		// the nodes of the tree, matched to the profiles of the matrix by id
		Map<String, Integer> index = new HashMap<>();
		String[] ids = matrix.ids();
		for (int i = 0; i < ids.length; i++)
			index.put(ids[i], i);
		String[] nodes = tree.ids();
		int[] map = new int[nodes.length];
		for (int i = 0; i < nodes.length; i++) {
			Integer j = index.get(nodes[i]);
			if (j == null)
				throw new IllegalArgumentException(String.format(NOT_IN_MATRIX, getClass().getSimpleName().toLowerCase(),
						"node '" + nodes[i] + "'"));
			map[i] = j;
		}
		List<Edge> edges = new ArrayList<>();
		tree.edges().forEach(e -> {
			if (Math.max(e.from(), e.to()) >= map.length)
				throw new IllegalArgumentException(String.format(NOT_IN_MATRIX,
						getClass().getSimpleName().toLowerCase(), "an unnamed node"));
			edges.add(new Edge(map[e.from()], map[e.to()], e.distance()));
		});
		return optimize(matrix, dataset, new Tree(ids, edges));
	}

	/**
	 * Optimizes the given tree, whose nodes are the profiles of the given matrix.
	 *
	 * @param matrix  the distances between the profiles
	 * @param dataset the profiles, or null if they are not known
	 * @param tree    the tree to optimize, with the same ids as the matrix
	 *
	 * @return the optimized tree, with the same ids as the matrix
	 */
	protected abstract Tree optimize(Matrix matrix, Dataset dataset, Tree tree);

}
