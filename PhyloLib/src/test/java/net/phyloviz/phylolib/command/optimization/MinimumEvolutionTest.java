package net.phyloviz.phylolib.command.optimization;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.TreeSplits;
import net.phyloviz.phylolib.command.algorithm.nj.StudierKepler;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.tree.Edge;
import net.phyloviz.phylolib.data.tree.Tree;
import net.phyloviz.phylolib.exception.MissingInputException;

import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertThrows;

/**
 * Compares {@code nni} and {@code spr} after {@code studierkepler} with FastME 2.1.6 ({@code -m N -nB}, {@code -m N -s}
 * and {@code -m N -nB -s}) on a matrix where NNI and SPR give different trees, both other than the NJ tree.
 */
public class MinimumEvolutionTest {

	private static final double EPSILON = 1e-9;

	private static final double[][] VALUES = {
			{ },
			{ 9.9 },
			{ 7.1, 2.7 },
			{ 7.5, 1.5, 9.3 },
			{ 1.7, 3.9, 7.7, 9.6 },
			{ 3.8, 3.5, 9.0, 5.8, 6.8 },
			{ 6.1, 3.8, 4.5, 2.3, 3.4, 8.2 },
			{ 9.7, 1.0, 9.1, 7.3, 2.1, 5.6, 7.3 } };

	/** FastME 2.1.6, {@code -m N -nB}. */
	private static final Map<Set<Integer>, Double> NNI = TreeSplits.expected(
			"1", -1.0999999999999996, "2", 3.8, "3", 1.5500000000000007, "4", 0.4624999999999999,
			"5", 2.5062500000000005, "6", 0.7499999999999991, "7", 2.5812500000000003, "1,2", 0.44374999999999964,
			"3,6", 1.8312499999999998, "1,2,3,6", 1.2062499999999998, "1,2,3,6,7", 0.5187499999999998,
			"1,2,3,5,6,7", 1.94375, "1,2,3,4,5,6,7", 1.2375000000000003);

	/** FastME 2.1.6, {@code -m N -s}, and also {@code -m N -nB -s}, where SPR gives the shorter tree. */
	private static final Map<Set<Integer>, Double> SPR = TreeSplits.expected(
			"1", -0.6250000000000004, "2", 3.3250000000000006, "3", 1.7874999999999992, "4", 0.19375000000000053,
			"5", 1.7687499999999994, "6", 0.5125000000000002, "7", 1.9062499999999996, "1,2", 0.7874999999999996,
			"3,6", 1.4875000000000007, "4,7", 1.4375, "1,2,3,6", 1.2875000000000005, "1,2,3,4,6,7", 1.5625,
			"1,2,3,4,5,6,7", 2.03125);

	@Test
	public void nni_AfterNJ_AsFastME() {
		assertSplits(new NNI(), NNI);
	}

	@Test
	public void spr_AfterNJ_AsFastME() {
		assertSplits(new SPR(), SPR);
	}

	@Test
	public void nniAndSpr_AfterNJ_KeepsTheShorterAsFastME() {
		assertSplits(new NNI(true), SPR);
	}

	@Test
	public void nni_NotABinaryTree_Throws() {
		Matrix matrix = new Matrix(true, new String[] { "a", "b", "c", "d" },
				new double[][] { { }, { 1 }, { 2, 1 }, { 3, 2, 1 } });
		// a path a-b-c-d, as a minimum spanning tree: b and c are profiles inside the tree
		Tree path = new Tree(matrix.ids(), List.of(new Edge(0, 1, 1), new Edge(1, 2, 1), new Edge(2, 3, 1)));

		assertThrows(IllegalArgumentException.class, () -> new NNI().optimize(matrix, null, path));
	}

	@Test
	public void nni_SupportValueThatIsAProfileId_Optimizes() throws MissingInputException {
		// '((1:1,2:1)100:1,(3:1,4:1)99:1,100:1);': the support value 100 is also the id of a profile
		Matrix matrix = new Matrix(true, new String[] { "1", "2", "3", "4", "100" },
				new double[][] { { }, { 2 }, { 6, 6 }, { 6, 6, 2 }, { 8, 8, 8, 8 } });
		Tree tree = new Tree(new String[] { "1", "2", "100", "3", "4", "99", "100", "_" },
				List.of(new Edge(2, 0, 1), new Edge(2, 1, 1), new Edge(5, 3, 1), new Edge(5, 4, 1),
						new Edge(7, 2, 1), new Edge(7, 5, 1), new Edge(7, 6, 1)));
		Context context = new Context();
		context.setMatrix(new Options(), matrix);
		NNI nni = new NNI();
		nni.init(context, new Options());

		assertEquals(nni.process(tree).ids(), matrix.ids());
	}

	private static void assertSplits(MinimumEvolution optimization, Map<Set<Integer>, Double> expected) {
		Matrix matrix = new Matrix(true, new String[] { "0", "1", "2", "3", "4", "5", "6", "7" }, VALUES);
		Tree nj = new StudierKepler().process(matrix);

		Map<Set<Integer>, Double> actual = TreeSplits.of(optimization.optimize(matrix, null, nj), VALUES.length);

		assertEquals(actual.keySet(), expected.keySet());
		expected.forEach((split, length) -> assertEquals(actual.get(split), length, EPSILON, "split " + split));
	}

}
