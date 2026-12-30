package net.phyloviz.phylolib.command.distance;

import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import net.phyloviz.phylolib.data.dataset.Profile;

import static org.testng.Assert.assertEquals;

public class PairDeleteTest {

	private static final double DELTA = 1e-12;

	@DataProvider
	public Object[][] data() {
		return new Object[][] {
				// Section 5 of the missing-data models document: d(ST1, ·) = 0.01, 1.3422, 2.01 (rounded there)
				{ "1111", "1111", 4 * 0.01 / 4.01 },
				{ "1111", "121 ", 4 * 1.01 / 3.01 },
				{ "1111", "12  ", 4 * 1.01 / 2.01 },
				{ "121 ", "12  ", 4 * 0.01 / 2.01 },
				{ "1 1", " 1 ", 3 * 0.01 / 0.01 },
				{ "10010", "01101", 5 * 5.01 / 5.01 }
		};
	}

	@Test(dataProvider = "data")
	public void distance_Valid_Success(String i, String j, double result) {
		assertEquals(new PairDelete().distance(new Profile(null, i), new Profile(null, j)), result, DELTA);
	}

}
