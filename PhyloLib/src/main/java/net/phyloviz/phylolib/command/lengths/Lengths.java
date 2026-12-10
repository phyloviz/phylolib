package net.phyloviz.phylolib.command.lengths;

import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.command.Expectations;
import net.phyloviz.phylolib.command.ICommand;
import net.phyloviz.phylolib.command.distance.Distance;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.tree.Edge;
import net.phyloviz.phylolib.data.tree.Tree;
import net.phyloviz.phylolib.exception.MissingInputException;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Responsible for replacing the branch lengths of a {@link Tree tree} with the distances between the profiles that
 * each branch joins, computed with any {@link Distance distance}, while keeping the edges of the tree.
 * <p>
 * The types of this command are the distances, so {@code lengths hamming} gives each branch the number of differing
 * loci called in both profiles.
 * <p>
 * This is the last step of GrapeTree's MSTree V2 (Zhou et al., 2018). GrapeTree chooses the edges with the asymmetric
 * distance and then, after branch recrafting, replaces each branch length with that count: see
 * {@code distance_matrix.symmetric_link}, called at the end of {@code methods.MSTree} in
 * {@code grapetree/module/MSTrees.py}. With GrapeTree's default handling of missing calls ({@code -y 0}), the count is
 * {@code lengths hamming}.
 * <p>
 * Every node of the tree must be a profile of the dataset, as in a minimum spanning tree; a tree with unnamed
 * internal nodes, such as one from neighbour-joining, has no profiles to compare at those nodes.
 */
public final class Lengths implements ICommand<Tree, Tree> {

	private static final String UNKNOWN = "lengths %s needs every node of the tree to be a profile of the dataset, "
			+ "but %s is not";
	private static final String ASYMMETRIC = "lengths %s: this distance is asymmetric, so each branch gets the distance "
			+ "from its parent to its child";
	private static final String UNNAMED = "an unnamed node";

	private final Distance distance;
	private Dataset dataset;
	private Matrix matrix;

	/**
	 * Creates the command that recomputes branch lengths with the given distance.
	 *
	 * @param distance the distance between the two profiles of each branch
	 */
	public Lengths(Distance distance) {
		this.distance = distance;
	}

	@Override
	public void init(Context context, Options options) throws MissingInputException {
		distance.init(context, options);
		dataset = context.getDataset(options);
		matrix = distance.process(dataset); // only the distances along the branches are computed
	}

	@Override
	public List<String> warnings(Tree tree) {
		return matrix.symmetric() ? List.of() : List.of(String.format(ASYMMETRIC, Expectations.name(distance)));
	}

	@Override
	public Tree process(Tree tree) {
		Map<String, Integer> index = new HashMap<>();
		String[] ids = dataset.ids();
		for (int i = 0; i < ids.length; i++)
			index.put(ids[i], i);
		String[] nodes = tree.ids();
		int[] map = new int[nodes.length];
		for (int i = 0; i < nodes.length; i++) {
			Integer j = index.get(nodes[i]);
			if (j == null)
				throw new IllegalArgumentException(String.format(UNKNOWN, Expectations.name(distance),
						nodes[i].isBlank() || nodes[i].equals("_") ? UNNAMED : "node '" + nodes[i] + "'"));
			map[i] = j;
		}
		List<Edge> edges = new ArrayList<>();
		tree.edges().forEach(e -> {
			// a node without an id, such as an internal node of a neighbour-joining tree, is not a profile
			if (Math.max(e.from(), e.to()) >= map.length)
				throw new IllegalArgumentException(String.format(UNKNOWN, Expectations.name(distance), UNNAMED));
			edges.add(new Edge(e.from(), e.to(), matrix.distance(map[e.from()], map[e.to()])));
		});
		return new Tree(nodes, edges);
	}

}
