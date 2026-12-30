package net.phyloviz.phylolib.command.algorithm.edmonds;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.tree.Edge;
import net.phyloviz.phylolib.data.tree.Tree;

import java.util.Random;
import java.util.Set;
import java.util.stream.Collectors;

import static org.testng.Assert.assertEquals;

/**
 * Checks that the Edmonds algorithm gives a minimum spanning arborescence, against every arborescence of small
 * matrices.
 */
public class EdmondsOptimalityTest {

	private static Tree edmonds(double[][] values) {
		String[] ids = new String[values.length];
		for (int i = 0; i < ids.length; i++)
			ids[i] = "p" + i;
		return new Edmonds().process(new Matrix(false, ids, values));
	}

	private static double cost(Tree tree) {
		return tree.edges().mapToDouble(Edge::distance).sum();
	}

	// the smallest cost over every arborescence, by trying every parent for every profile but the root
	private static double best(double[][] d) {
		int n = d.length;
		int[] parent = new int[n];
		double best = Double.POSITIVE_INFINITY;
		for (int root = 0; root < n; root++) {
			long count = (long) Math.pow(n, n - 1);
			for (long code = 0; code < count; code++) {
				long c = code;
				double cost = 0;
				boolean valid = true;
				for (int v = 0; v < n && valid; v++) {
					if (v == root) {
						parent[v] = -1;
						continue;
					}
					parent[v] = (int) (c % n);
					c /= n;
					valid = parent[v] != v;
					cost += valid ? d[parent[v]][v] : 0;
				}
				for (int v = 0; v < n && valid; v++) {
					int steps = 0;
					for (int u = v; u != root && valid; u = parent[u])
						valid = ++steps <= n;
				}
				if (valid)
					best = Math.min(best, cost);
			}
		}
		return best;
	}

	@Test
	public void process_RootIsChosenByTheOptimisation() {
		// the previous implementation gave 0→1, 1→2, 3→0, of cost 5; the optimum, rooted at 0, costs 3
		double[][] d = { { 0, 1, 3, 2 }, { 3, 0, 1, 1 }, { 3, 4, 0, 5 }, { 3, 5, 1, 0 } };

		Tree tree = edmonds(d);

		assertEquals(cost(tree), 3.0);
		assertEquals(tree.edges().map(Edge::to).collect(Collectors.toSet()), Set.of(1, 2, 3));
	}

	@Test
	public void process_RandomMatrices_Optimal() {
		Random random = new Random(1);
		for (int trial = 0; trial < 300; trial++) {
			int n = 3 + random.nextInt(4);
			double[][] d = new double[n][n];
			for (int i = 0; i < n; i++)
				for (int j = 0; j < n; j++)
					if (i != j)
						// half with many ties, half with real values
						d[i][j] = trial % 2 == 0 ? 1 + random.nextInt(5) : 10 * random.nextDouble();

			Tree tree = edmonds(d);

			assertEquals(tree.edges().count(), (long) n - 1, "trial " + trial);
			assertEquals(cost(tree), best(d), 1e-9, "trial " + trial);
		}
	}

}
