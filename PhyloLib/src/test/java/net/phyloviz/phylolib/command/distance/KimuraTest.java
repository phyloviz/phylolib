package net.phyloviz.phylolib.command.distance;

import net.phyloviz.phylolib.exception.UndefinedDistanceException;
import net.phyloviz.phylolib.data.dataset.Profile;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertThrows;

public class KimuraTest {

	@DataProvider
	public Object[][] data() {
		return new Object[][] {
				{ "ACTG", "ACTG", 0 },
				{ "A TG", "A TG", 0 },
				{ "A TG", "ACTG", 0 },
				{ "ACTG", "A TG", 0 },
				{ "ACTG", "GCTG", -Math.log(0.5) / 2.0 },
				{ "ACTG", "ACGG", -Math.log(0.75 * Math.sqrt(0.5)) / 2.0 },
				{ "ACTG", "GCGG", -Math.log(0.25 * Math.sqrt(0.5)) / 2.0 }
		};
	}

	@Test(dataProvider = "data")
	public void distance_Valid_Success(String i, String j, double result) {
		assertEquals(new Kimura().distance(new Profile(null, i), new Profile(null, j)), result);
	}

	@Test
	public void distance_MissingSites_ProportionsOfSitesCalledInBoth() {
		// 1 transition in the 4 sites called in both: P = 1/4, not 1/6 as over all 6 sites
		assertEquals(new Kimura().distance(new Profile(null, "AC--TT"), new Profile(null, "GC  TT")),
				-Math.log(1 - 2 * 0.25) / 2, 1e-12);
	}

	@Test
	public void distance_Identical_PositiveZero() {
		assertEquals(Double.compare(new Kimura().distance(new Profile(null, "ACTG"), new Profile(null, "ACTG")), 0.0), 0);
	}

	@Test
	public void distance_NoSiteCalledInBoth_Throws() {
		assertThrows(UndefinedDistanceException.class,
				() -> new Kimura().distance(new Profile("a", "AC--"), new Profile("b", "--TG")));
	}

	@Test
	public void distance_TooDivergent_Throws() {
		// P = 1/2: 1 - 2P - Q = 0
		assertThrows(UndefinedDistanceException.class,
				() -> new Kimura().distance(new Profile("a", "AC"), new Profile("b", "GC")));
	}

}
