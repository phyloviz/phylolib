package net.phyloviz.phylolib.data.clustering;

import org.testng.annotations.Test;

import java.util.LinkedHashMap;

import static org.testng.Assert.assertEquals;

public class TSVTest {

	@Test
	public void parse_Clustering_HeaderAndOneLinePerProfile() {
		LinkedHashMap<String, int[]> columns = new LinkedHashMap<>();
		columns.put("certain", new int[] { 1, 2 });
		columns.put("possible", new int[] { 1, 1 });

		String text = new TSV().parse(new Clustering(new String[] { "ST1", "ST3" }, columns));

		assertEquals(text, String.join(System.lineSeparator(), "id\tcertain\tpossible", "ST1\t1\t1", "ST3\t2\t1", ""));
	}

	@Test(expectedExceptions = IllegalArgumentException.class)
	public void new_ColumnOfWrongLength_Fails() {
		LinkedHashMap<String, int[]> columns = new LinkedHashMap<>();
		columns.put("certain", new int[] { 1 });

		new Clustering(new String[] { "ST1", "ST3" }, columns);
	}

}
