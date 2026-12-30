package net.phyloviz.phylolib;

import net.phyloviz.phylolib.data.tree.Tree;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

/**
 * Describes a tree without its root, for comparing trees in tests: each branch as the set of profiles on the side that
 * does not hold profile 0, with the length of the branch.
 */
public final class TreeSplits {

	private TreeSplits() { }

	/**
	 * Gets the splits given as pairs of a comma-separated list of profiles and a length.
	 *
	 * @param pairs the profiles of each split, as "1,2", followed by its length
	 * @return the splits with their lengths
	 */
	public static Map<Set<Integer>, Double> expected(Object... pairs) {
		Map<Set<Integer>, Double> splits = new HashMap<>();
		for (int i = 0; i < pairs.length; i += 2) {
			Set<Integer> split = new TreeSet<>();
			for (String profile : ((String) pairs[i]).split(","))
				split.add(Integer.parseInt(profile));
			splits.put(split, (Double) pairs[i + 1]);
		}
		return splits;
	}

	/**
	 * Gets the splits of the given tree, leaving out nodes of degree 2 such as a root.
	 *
	 * @param tree     the tree
	 * @param profiles the number of profiles, which are the nodes 0 to profiles - 1
	 * @return the splits with their lengths
	 */
	public static Map<Set<Integer>, Double> of(Tree tree, int profiles) {
		Map<Integer, Map<Integer, Double>> adjacency = new HashMap<>();
		tree.edges().forEach(edge -> link(adjacency, edge.from(), edge.to(), edge.distance()));
		for (Integer node : new ArrayList<>(adjacency.keySet())) {
			Map<Integer, Double> neighbours = adjacency.get(node);
			if (node >= profiles && neighbours.size() == 2) {
				List<Map.Entry<Integer, Double>> two = new ArrayList<>(neighbours.entrySet());
				adjacency.get(two.get(0).getKey()).remove(node);
				adjacency.get(two.get(1).getKey()).remove(node);
				adjacency.remove(node);
				link(adjacency, two.get(0).getKey(), two.get(1).getKey(), two.get(0).getValue() + two.get(1).getValue());
			}
		}
		Map<Set<Integer>, Double> splits = new HashMap<>();
		adjacency.forEach((a, neighbours) -> neighbours.forEach((b, length) -> {
			if (a < b)
				splits.put(side(adjacency, a, b, profiles), length);
		}));
		return splits;
	}

	private static void link(Map<Integer, Map<Integer, Double>> adjacency, int a, int b, double length) {
		adjacency.computeIfAbsent(a, key -> new HashMap<>()).merge(b, length, Double::sum);
		adjacency.computeIfAbsent(b, key -> new HashMap<>()).merge(a, length, Double::sum);
	}

	private static Set<Integer> side(Map<Integer, Map<Integer, Double>> adjacency, int a, int b, int profiles) {
		Set<Integer> side = new TreeSet<>();
		List<int[]> stack = new ArrayList<>(List.of(new int[] { a, b }));
		while (!stack.isEmpty()) {
			int[] step = stack.removeLast();
			if (step[1] < profiles)
				side.add(step[1]);
			for (int next : adjacency.get(step[1]).keySet())
				if (next != step[0])
					stack.add(new int[] { step[1], next });
		}
		if (!side.contains(0))
			return side;
		Set<Integer> others = new TreeSet<>();
		for (int i = 0; i < profiles; i++)
			if (!side.contains(i))
				others.add(i);
		return others;
	}

}
