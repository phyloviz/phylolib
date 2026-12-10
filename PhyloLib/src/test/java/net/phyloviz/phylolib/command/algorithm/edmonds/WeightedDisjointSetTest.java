package net.phyloviz.phylolib.command.algorithm.edmonds;

import org.testng.annotations.Test;

import java.util.Random;

import static org.testng.Assert.assertEquals;

public class WeightedDisjointSetTest {

	@Test
	public void findWeight_RandomUnionsAndWeights_EveryElementKeepsItsWeight() {
		Random random = new Random(3);
		for (int trial = 0; trial < 50; trial++) {
			int n = 20;
			WeightedDisjointSet sets = new WeightedDisjointSet(n);
			// the model: the set of each element and the weight of each element
			int[] set = new int[n];
			double[] weight = new double[n];
			for (int i = 0; i < n; i++)
				set[i] = i;
			for (int step = 0; step < 60; step++) {
				int i = random.nextInt(n), j = random.nextInt(n);
				if (random.nextBoolean()) {
					double w = random.nextInt(10) - 3;
					sets.addWeight(i, w);
					for (int k = 0; k < n; k++)
						if (set[k] == set[i])
							weight[k] += w;
				} else {
					sets.unionSet(i, j);
					int from = set[j], to = set[i];
					for (int k = 0; k < n; k++)
						if (set[k] == from)
							set[k] = to;
				}
				for (int k = 0; k < n; k++)
					assertEquals(sets.findWeight(k), weight[k], 1e-9, "trial " + trial + ", step " + step);
			}
		}
	}

}
