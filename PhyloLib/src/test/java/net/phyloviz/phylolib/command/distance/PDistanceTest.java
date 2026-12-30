package net.phyloviz.phylolib.command.distance;

import net.phyloviz.phylolib.exception.UndefinedDistanceException;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import net.phyloviz.phylolib.data.dataset.Profile;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertThrows;

public class PDistanceTest {

	@DataProvider
	public Object[][] data() {
		return new Object[][] {
				{ "ACTG", "ACTG", 0.0 },
				{ "ACTG", "GCTG", 0.25 },
				{ "ACTG", "GATC", 0.75 },
				{ "A TG", "ACTG", 0.0 },
				{ "A-TG", "GCTC", 2 / 3.0 },
				{ "AC-G", "A-TC", 0.5 }
		};
	}

	@Test(dataProvider = "data")
	public void distance_Valid_Success(String i, String j, double result) {
		assertEquals(new PDistance().distance(new Profile(null, i), new Profile(null, j)), result, 1e-12);
	}

	@Test
	public void distance_NoSiteCalledInBoth_Throws() {
		assertThrows(UndefinedDistanceException.class,
				() -> new PDistance().distance(new Profile("a", "AC--"), new Profile("b", "--TG")));
	}

}
