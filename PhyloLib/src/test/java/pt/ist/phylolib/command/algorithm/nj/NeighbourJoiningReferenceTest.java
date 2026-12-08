package pt.ist.phylolib.command.algorithm.nj;

import org.testng.annotations.Test;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.tree.Tree;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

import static org.testng.Assert.assertEquals;

/**
 * Compares the Neighbour Joining variants with published results: the example of Saitou and Nei (1987, Table 1),
 * and the trees that FastME 2.1.6 ({@code -m N} and {@code -m U}, with {@code -w none}) gives for a matrix that is not
 * additive. Trees are compared without their root, as the set of splits with the length of each branch.
 */
public class NeighbourJoiningReferenceTest {

	private static final double EPSILON = 1e-9;

	/** Table 1 of Saitou and Nei (1987), with OTUs 1 to 8 as profiles 0 to 7. */
	private static final double[][] SAITOU_NEI = {
			{ },
			{ 7 },
			{ 8, 5 },
			{ 11, 8, 5 },
			{ 13, 10, 7, 8 },
			{ 16, 13, 10, 11, 5 },
			{ 13, 10, 7, 8, 6, 9 },
			{ 17, 14, 11, 12, 10, 13, 8 } };

	/** The tree of Saitou and Nei (1987, Figure 1), which the method recovers exactly from Table 1. */
	private static final Map<Set<Integer>, Double> SAITOU_NEI_TREE = splits(
			"1", 2.0, "2", 1.0, "3", 3.0, "4", 1.0, "5", 4.0, "6", 2.0, "7", 6.0, "4,5", 2.0, "6,7", 1.0,
			"4,5,6,7", 2.0, "3,4,5,6,7", 1.0, "2,3,4,5,6,7", 2.0, "1,2,3,4,5,6,7", 5.0);

	private static final double[][] NOT_ADDITIVE = {
			{ },
			{ 5.6 },
			{ 9.8, 5.9 },
			{ 1.7, 9.1, 9.4 },
			{ 6.5, 5.3, 2.6, 5.4 },
			{ 4.4, 4.9, 6.5, 5.5, 6.2 },
			{ 8.2, 8.1, 7.3, 9.6, 3.4, 7.9 } };

	/** FastME 2.1.6, {@code -m N -w none}. */
	private static final Map<Set<Integer>, Double> NOT_ADDITIVE_NJ = splits(
			"1", 2.525, "2", 2.478125, "3", 1.3, "4", -0.115625, "5", 1.6875, "6", 3.515625,
			"4,6", 0.771875, "2,4,6", 1.434375, "1,2,4,6", 1.125, "1,2,4,5,6", 2.4125, "1,2,3,4,5,6", 0.4);

	/** FastME 2.1.6, {@code -m U -w none}. */
	private static final Map<Set<Integer>, Double> NOT_ADDITIVE_UNJ = splits(
			"1", 2.6222222222222222, "2", 2.51, "3", 1.3, "4", 0.09, "5", 1.6875, "6", 3.4625,
			"2,4", 0.5875, "2,4,6", 1.3986111111111111, "1,2,4,6", 1.1736111111111111, "1,2,4,5,6", 2.4125,
			"1,2,3,4,5,6", 0.4);

	@Test
	public void saitouNei_Table1_RecoversTheTree() {
		assertSplits(new SaitouNei(), SAITOU_NEI, SAITOU_NEI_TREE);
	}

	@Test
	public void studierKepler_Table1_RecoversTheTree() {
		assertSplits(new StudierKepler(), SAITOU_NEI, SAITOU_NEI_TREE);
	}

	@Test
	public void unj_Table1_RecoversTheTree() {
		assertSplits(new UNJ(), SAITOU_NEI, SAITOU_NEI_TREE);
	}

	@Test
	public void saitouNei_NotAdditive_AsFastME() {
		assertSplits(new SaitouNei(), NOT_ADDITIVE, NOT_ADDITIVE_NJ);
	}

	@Test
	public void studierKepler_NotAdditive_AsFastME() {
		assertSplits(new StudierKepler(), NOT_ADDITIVE, NOT_ADDITIVE_NJ);
	}

	@Test
	public void unj_NotAdditive_AsFastME() {
		assertSplits(new UNJ(), NOT_ADDITIVE, NOT_ADDITIVE_UNJ);
	}

	private static void assertSplits(NeighbourJoining algorithm, double[][] values, Map<Set<Integer>, Double> expected) {
		Tree tree = algorithm.process(new Matrix(true, null, values));
		Map<Set<Integer>, Double> actual = splits(tree, values.length);

		assertEquals(actual.keySet(), expected.keySet());
		expected.forEach((split, length) -> assertEquals(actual.get(split), length, EPSILON, "split " + split));
	}

	private static Map<Set<Integer>, Double> splits(Object... pairs) {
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
	 * Gets the splits of the given tree, without its root: each branch as the set of profiles on the side that does not
	 * hold profile 0, with its length.
	 */
	private static Map<Set<Integer>, Double> splits(Tree tree, int profiles) {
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

	/** The profiles reachable from b without going through a, or the others when these hold profile 0. */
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
