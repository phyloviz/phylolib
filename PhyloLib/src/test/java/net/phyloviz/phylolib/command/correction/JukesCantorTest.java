package net.phyloviz.phylolib.command.correction;

import net.phyloviz.phylolib.exception.UndefinedDistanceException;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import static org.testng.Assert.assertEquals;

public class JukesCantorTest {

	@DataProvider
	public Object[][] data() {
		return new Object[][] {
				{ 0, 0 },
				{ 0.64875, -0.75 * Math.log(0.135) }
		};
	}

	@Test(dataProvider = "data")
	public void correct_Valid_Success(double distance, double expected) {
		assertEquals(new JukesCantor().correct(distance), expected);
	}

	@DataProvider
	public Object[][] undefined() {
		return new Object[][] { { 0.75 }, { 0.76 }, { 1 }, { 3 }, { -0.1 }, { Double.NaN } };
	}

	@Test(dataProvider = "undefined", expectedExceptions = UndefinedDistanceException.class)
	public void correct_Undefined_Fails(double distance) {
		new JukesCantor().correct(distance);
	}

}
