package net.phyloviz.phylolib.command.algorithm.nj;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.TreeSplits;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.tree.Tree;

import java.util.Map;
import java.util.Set;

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
	private static final Map<Set<Integer>, Double> SAITOU_NEI_TREE = TreeSplits.expected(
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
	private static final Map<Set<Integer>, Double> NOT_ADDITIVE_NJ = TreeSplits.expected(
			"1", 2.525, "2", 2.478125, "3", 1.3, "4", -0.115625, "5", 1.6875, "6", 3.515625,
			"4,6", 0.771875, "2,4,6", 1.434375, "1,2,4,6", 1.125, "1,2,4,5,6", 2.4125, "1,2,3,4,5,6", 0.4);

	/** FastME 2.1.6, {@code -m U -w none}. */
	private static final Map<Set<Integer>, Double> NOT_ADDITIVE_UNJ = TreeSplits.expected(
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
		Map<Set<Integer>, Double> actual = TreeSplits.of(tree, values.length);

		assertEquals(actual.keySet(), expected.keySet());
		expected.forEach((split, length) -> assertEquals(actual.get(split), length, EPSILON, "split " + split));
	}

}
