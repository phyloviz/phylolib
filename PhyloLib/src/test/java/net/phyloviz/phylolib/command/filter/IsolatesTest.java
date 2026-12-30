package net.phyloviz.phylolib.command.filter;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.data.dataset.Dataset;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.fail;
import static net.phyloviz.phylolib.command.filter.FilterTestSupport.dataset;
import static net.phyloviz.phylolib.command.filter.FilterTestSupport.filter;

public class IsolatesTest {

	private static final String[] EXAMPLE = { "1111", "1111", "121 ", "12  " };

	@Test
	public void process_Threshold075_DropsProfileWithHalfTheLoci() {
		Dataset filtered = filter(new Isolates(), "0.75").process(dataset(EXAMPLE));

		assertEquals(filtered.size(), 3);
		assertEquals(filtered.profile(2).id(), "121 ");
		assertEquals(filtered.profile(0).size(), 4);
	}

	@Test
	public void process_Threshold1_KeepsCompleteProfiles() {
		Dataset filtered = filter(new Isolates(), "1").process(dataset(EXAMPLE));

		assertEquals(filtered.size(), 2);
	}

	@Test
	public void process_FewerThanTwoKept_Fails() {
		try {
			filter(new Isolates(), "1").process(dataset("1111", "1 11", "11 1"));
			fail("expected an exception");
		} catch (IllegalStateException expected) {
		}
	}

}
