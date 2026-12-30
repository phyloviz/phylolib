package net.phyloviz.phylolib.command.distance;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.matrix.Matrix;

import java.util.Arrays;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertFalse;

public class WgMLSTTest {

	private static final double DELTA = 1e-12;

	private static Dataset dataset(String... profiles) {
		return new Dataset(Arrays.stream(profiles).map(p -> new Profile(p, p)).toList());
	}

	/**
	 * GrapeTree's own hand-calculated wgMLST case (review/harness/verify_wgmlst.py): profiles a = 1 1 1, b = 1 0 2 and
	 * c = 2 1 0, where 0 is missing. GrapeTree's raw values, divided by the number of loci (3) as in the distance matrix
	 * it writes.
	 */
	@Test
	public void process_GrapeTreeHandCase_SameValues() {
		Matrix matrix = new WgMLST().process(dataset("111", "1 2", "21 "));

		double[][] expected = {
				{ 0, 1.5 / 3, 1.5 / 3 },
				{ (4.0 / 3) / 3, 0, 2.0 / 3 },
				{ (4.0 / 3) / 3, 2.0 / 3, 0 }
		};
		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++)
				assertEquals(matrix.distance(i, j), expected[i][j], DELTA, i + "," + j);
		assertFalse(matrix.symmetric());
	}

	@Test
	public void process_IdenticalProfiles_CountOnceInPrevalence() {
		// a copy of a changes nothing, as in GrapeTree: the values among a, b and c are those of the hand case
		Matrix matrix = new WgMLST().process(new Dataset(Arrays.asList(new Profile("a", "111"), new Profile("b", "1 2"),
				new Profile("c", "21 "), new Profile("a2", "111"))));

		double[][] expected = {
				{ 0, 1.5 / 3, 1.5 / 3 },
				{ (4.0 / 3) / 3, 0, 2.0 / 3 },
				{ (4.0 / 3) / 3, 2.0 / 3, 0 }
		};
		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++)
				assertEquals(matrix.distance(i, j), expected[i][j], DELTA, i + "," + j);
	}

	@Test
	public void process_NoMissingCalls_SameAsAsymmetric() {
		Dataset complete = dataset("1111", "1211", "2212", "1112");

		Matrix wgmlst = new WgMLST().process(complete);
		Matrix asymmetric = new Asymmetric().process(complete);

		for (int i = 0; i < 4; i++)
			for (int j = 0; j < 4; j++)
				assertEquals(wgmlst.distance(i, j), asymmetric.distance(i, j), DELTA);
	}

	@Test
	public void process_RareAccessoryLocus_AlmostNoPenalty() {
		// Locus 4 is called only in profile 0: its prevalence is 0, so missing it costs nothing
		Matrix matrix = new WgMLST().process(dataset("1111", "111 ", "111 ", "111 "));

		assertEquals(matrix.distance(1, 0), 0, DELTA);
	}

	@Test
	public void process_CoreLocusMissing_PenaltyByPrevalence() {
		// Locus 1 is called in 3 of 4 distinct profiles: p = 3 · 2 / (4 · 3) = 0.5, over 2 loci called in the reference
		Matrix matrix = new WgMLST().process(dataset("11", "12", "21", " 1"));

		assertEquals(matrix.distance(3, 0), 0.5 / 2, DELTA);
		assertEquals(matrix.distance(0, 3), 0, DELTA);
	}

	@Test
	public void process_ReferenceWithoutCalls_One() {
		WgMLST wgmlst = new WgMLST();
		wgmlst.prepare(dataset("11", "  "));

		assertEquals(wgmlst.distance(new Profile("a", "11"), new Profile("b", "  ")), 1, DELTA);
	}

}
