package pt.ist.phylolib.data.matrix;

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
		}).describedAs(new MatrixKind(Scale.COUNT, pt.ist.phylolib.data.Origin.ALLELIC));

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

}
