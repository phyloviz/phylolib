package net.phyloviz.phylolib.command.distance;

import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import net.phyloviz.phylolib.data.dataset.Profile;

import static org.testng.Assert.assertEquals;

public class MissingAsDifferenceTest {

	@DataProvider
	public Object[][] data() {
		return new Object[][] {
				{ "000", "000", 0 },
				{ "0 0000", "0 0000", 1 },
				{ "0 0000", "000000", 1 },
				{ "010000", "0 0000", 1 },
				{ "00100", "01000", 2 },
				{ "010 1", "011 1", 2 },
				{ "10010", "01101", 5 },
				// Section 5 of the missing-data models document: d(ST1, ST3) and d(ST1, ST4)
				{ "1111", "121 ", 2 },
				{ "1111", "12  ", 3 }
		};
	}

	@Test(dataProvider = "data")
	public void distance_Valid_Success(String i, String j, double result) {
		assertEquals(new MissingAsDifference().distance(new Profile(null, i), new Profile(null, j)), result);
	}

}
