package net.phyloviz.phylolib.data.matrix;

import org.testng.annotations.Test;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertNull;

public class CentralityTest {

	// a is 1 from b and c; d is far from everyone
	private static final double[][] DISTANCES = {
			{ 0, 1, 1, 5 },
			{ 1, 0, 2, 5 },
			{ 1, 2, 0, 4 },
			{ 5, 5, 4, 0 } };

	@Test
	public void harmonic_SmallestMeanFirst() {
		assertEquals(Centrality.HARMONIC.weights(DISTANCES, new int[] { 1, 1, 1, 1 }),
				new double[] { 0, 0.5, 0.25, 0.75 });
	}

	@Test
	public void eburst_MostSingleLocusVariantsFirst() {
		// a has two SLVs; b and c one SLV and one DLV each, and c has a profile at distance 4 where b has none
		assertEquals(Centrality.EBURST.weights(DISTANCES, new int[] { 1, 1, 1, 1 }),
				new double[] { 0, 0.5, 0.25, 0.75 });
	}

	@Test
	public void eburst_TieBrokenByCopies() {
		double[][] distances = { { 0, 1 }, { 1, 0 } };

		assertEquals(Centrality.EBURST.weights(distances, new int[] { 1, 3 }), new double[] { 0.5, 0 });
	}

	@Test
	public void get_AnyCase() {
		assertEquals(Centrality.get("Harmonic"), Centrality.HARMONIC);
		assertNull(Centrality.get("other"));
	}

}
