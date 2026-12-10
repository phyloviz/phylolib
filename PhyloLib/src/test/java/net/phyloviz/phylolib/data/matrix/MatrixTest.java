package net.phyloviz.phylolib.data.matrix;

import org.testng.annotations.Test;

import java.util.concurrent.atomic.AtomicInteger;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertFalse;
import static org.testng.Assert.assertSame;
import static org.testng.Assert.assertTrue;
import static org.testng.Assert.expectThrows;

public class MatrixTest {

	private static final String[] IDS = { "a", "b", "c", "d" };

	@Test
	public void store_ComputesEachDistanceOnceAndKeepsTheValues() {
		AtomicInteger calls = new AtomicInteger();
		Matrix lazy = new Matrix(true, IDS, (i, j) -> {
			calls.incrementAndGet();
			return 10 * i + j;
		}).describedAs(new MatrixKind(Scale.COUNT, net.phyloviz.phylolib.data.Origin.ALLELIC));

		Matrix stored = lazy.store();

		assertFalse(lazy.stored());
		assertTrue(stored.stored());
		assertEquals(calls.get(), 6);
		for (int i = 0; i < IDS.length; i++)
			for (int j = 0; j < IDS.length; j++)
				assertEquals(stored.distance(i, j), lazy.distance(i, j));
		assertEquals(calls.get(), 6 + 12); // the lazy matrix computes again; the stored one does not
		assertEquals(stored.kind(), lazy.kind());
		assertSame(stored.store(), stored);
	}

	@Test
	public void store_Asymmetric_KeepsBothDirections() {
		Matrix stored = new Matrix(false, IDS, (i, j) -> 10 * i + j).store();

		assertEquals(stored.distance(1, 2), 12.0);
		assertEquals(stored.distance(2, 1), 21.0);
		assertEquals(stored.distance(3, 3), 0.0);
	}

	@Test
	public void bounded_KeepsOnlyTheDistancesUpToTheThresholdAndChecksEvery() {
		AtomicInteger checked = new AtomicInteger();
		MatrixUse use = new MatrixUse() {
			@Override
			public void check(String[] ids, int i, int j, double distance) {
				checked.incrementAndGet();
			}
		};
		Matrix lazy = new Matrix(true, IDS, (i, j) -> i - j);

		Matrix bounded = lazy.bounded(1, use, Long.MAX_VALUE);

		assertEquals(checked.get(), 6);
		assertEquals(bounded.distance(1, 0), 1.0);
		assertEquals(bounded.distance(3, 2), 1.0);
		assertEquals(bounded.distance(2, 0), Double.POSITIVE_INFINITY);
		assertEquals(bounded.distanceScope(), new DistanceScope.Bounded(1));
	}

	@Test
	public void bounded_TheCheckStopsIt() {
		MatrixUse use = new MatrixUse() {
			@Override
			public void check(String[] ids, int i, int j, double distance) {
				if (distance > 2)
					throw new IllegalArgumentException("too far");
			}
		};

		expectThrows(IllegalArgumentException.class,
				() -> new Matrix(true, IDS, (i, j) -> i - j).bounded(1, use, Long.MAX_VALUE));
	}

	@Test
	public void bounded_AboveTheBudget_Stops() {
		IllegalStateException exception = expectThrows(IllegalStateException.class,
				() -> new Matrix(true, IDS, (i, j) -> 0).bounded(1, new MatrixUse() { }, 40));

		assertTrue(exception.getMessage().contains("-Xmx"));
	}

	private static String[] ids(int size) {
		String[] ids = new String[size];
		for (int i = 0; i < size; i++)
			ids[i] = "p" + i;
		return ids;
	}

	@Test
	public void store_InThreads_SameDistances() {
		int size = 400; // enough pairs to use the threads
		Matrix lazy = new Matrix(true, ids(size), (i, j) -> Math.sqrt(i * 31.0 + j) / (i + 1));
		Matrix one = lazy.store(1);
		Matrix four = lazy.store(4);
		for (int i = 0; i < size; i++)
			for (int j = 0; j < size; j++)
				assertEquals(Double.doubleToRawLongBits(four.distance(i, j)), Double.doubleToRawLongBits(one.distance(i, j)));
	}

	@Test
	public void store_InThreads_ThrowsTheFirstFailureInOrder() {
		int size = 400;
		Matrix lazy = new Matrix(true, ids(size), (i, j) -> {
			if ((i == 250 && j == 3) || (i == 390 && j == 1) || (i == 251 && j == 0))
				throw new IllegalArgumentException(i + "," + j);
			return 1;
		});
		for (int threads : new int[] { 1, 2, 4, 8 })
			for (int run = 0; run < 5; run++)
				assertEquals(expectThrows(IllegalArgumentException.class, () -> lazy.store(threads)).getMessage(), "250,3");
	}

	@Test
	public void bounded_InThreads_SameDistancesAndMemory() {
		int size = 300;
		Matrix lazy = new Matrix(true, ids(size), (i, j) -> (i * 7 + j * 3) % 11);
		Matrix one = lazy.bounded(4, new MatrixUse() { }, Long.MAX_VALUE, 1);
		Matrix three = lazy.bounded(4, new MatrixUse() { }, Long.MAX_VALUE, 3);
		for (int i = 0; i < size; i++)
			for (int j = 0; j < size; j++)
				assertEquals(three.distance(i, j), one.distance(i, j));
		long budget = 100_000;
		String message = expectThrows(IllegalStateException.class, () -> lazy.bounded(4, new MatrixUse() { }, budget, 1))
				.getMessage();
		assertEquals(expectThrows(IllegalStateException.class, () -> lazy.bounded(4, new MatrixUse() { }, budget, 3))
				.getMessage(), message);
	}

}
