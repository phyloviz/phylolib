package net.phyloviz.phylolib.command.filter;

import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import net.phyloviz.phylolib.data.dataset.Dataset;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertNull;
import static org.testng.Assert.fail;
import static net.phyloviz.phylolib.command.filter.FilterTestSupport.dataset;
import static net.phyloviz.phylolib.command.filter.FilterTestSupport.filter;

public class LociTest {

	// Example of section 5 of the missing-data models document: n = [4, 4, 3, 2] over N = 4 profiles.
	private static final String[] EXAMPLE = { "1111", "1111", "121 ", "12  " };

	@DataProvider
	public Object[][] thresholds() {
		return new Object[][] {
				{ "1", 2 },
				{ "0.75", 3 },
				{ "0.5", 4 },
				{ "0", 4 }
		};
	}

	@Test(dataProvider = "thresholds")
	public void process_Threshold_KeepsLociCalledInEnoughProfiles(String threshold, int loci) {
		Dataset filtered = filter(new Loci(), threshold).process(dataset(EXAMPLE));

		assertEquals(filtered.size(), 4);
		assertEquals(filtered.profile(0).size(), loci);
	}

	@Test
	public void process_Threshold075_KeepsFirstThreeLociInOrder() {
		Dataset filtered = filter(new Loci(), "0.75").process(dataset(EXAMPLE));

		assertEquals(filtered.profile(2).locus(1), Integer.valueOf('2'));
		assertEquals(filtered.profile(2).locus(2), Integer.valueOf('1'));
		assertNull(filtered.profile(3).locus(2));
		assertEquals(filtered.profile(0).id(), "1111");
	}

	@Test
	public void process_DefaultThreshold_IsPointNinetyFive() {
		Dataset filtered = filter(new Loci(), null).process(dataset(EXAMPLE));

		assertEquals(filtered.profile(0).size(), 2);
	}

	@Test
	public void process_RoundingAtBoundary_Kept() {
		String[] profiles = new String[20];
		for (int i = 0; i < 20; i++)
			profiles[i] = i == 0 ? " 1" : "11";

		Dataset filtered = filter(new Loci(), "0.95").process(dataset(profiles));

		assertEquals(filtered.profile(0).size(), 2);
	}

	@Test
	public void process_NoLocusKept_Fails() {
		try {
			filter(new Loci(), "1").process(dataset("1 ", " 1"));
			fail("expected an exception");
		} catch (IllegalStateException expected) {
		}
	}

}
