package net.phyloviz.phylolib.reflection;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.command.algorithm.Algorithm;
import net.phyloviz.phylolib.command.algorithm.nj.StudierKepler;
import net.phyloviz.phylolib.command.distance.Asymmetric;
import net.phyloviz.phylolib.command.distance.Distance;

import java.lang.reflect.Constructor;
import java.util.Map;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertFalse;
import static org.testng.Assert.assertTrue;

public class TypesTest {

	@Test
	public void get_ClassName_Found() {
		Map<String, Constructor<?>> types = Types.get(Distance.class);

		assertEquals(types.get("asymmetric").getDeclaringClass(), Asymmetric.class);
		assertFalse(types.containsKey("grapetreedistance"));
		for (String name : new String[] { "hamming", "asymmetric", "wgmlst", "missingasdifference", "asallele", "pairdelete", "kimura" })
			assertTrue(types.containsKey(name), name);
	}

	@Test
	public void get_Alias_SameType() {
		Map<String, Constructor<?>> distances = Types.get(Distance.class);
		Map<String, Constructor<?>> algorithms = Types.get(Algorithm.class);

		assertEquals(distances.get("grapetree"), distances.get("asymmetric"));
		assertEquals(algorithms.get("studierkeppler").getDeclaringClass(), StudierKepler.class);
		assertEquals(algorithms.get("studierkeppler"), algorithms.get("studierkepler"));
	}

}
