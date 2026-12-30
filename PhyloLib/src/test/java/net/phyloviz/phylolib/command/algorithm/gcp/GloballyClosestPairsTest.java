package net.phyloviz.phylolib.command.algorithm.gcp;

import net.phyloviz.phylolib.data.matrix.Matrix;
import org.testng.annotations.Test;

import java.util.Arrays;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.expectThrows;

public class GloballyClosestPairsTest {

	@Test
	public void process_MorePairsThanOneTableHolds_Refused() {
		// the distances are computed as they are read, so no matrix of this size is kept; none of them is read, as
		// the pairs of 65 537 profiles are more than one array holds
		String[] ids = new String[65_537];
		Arrays.fill(ids, "");
		Matrix matrix = new Matrix(true, ids, (i, j) -> 1);

		IllegalArgumentException exception = expectThrows(IllegalArgumentException.class,
				() -> new SL().process(matrix));

		assertEquals(exception.getMessage(),
				"The hierarchical clusterings handle at most 65 536 profiles, but got 65537");
	}

}
