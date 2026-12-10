package net.phyloviz.phylolib.data.matrix;

import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.function.IntConsumer;

/**
 * Computes the rows of a matrix, in several threads if asked, with the same results as in one: each row is computed
 * by one thread, in order, and the rows are taken in blocks, after each of which they are accounted for in order, as
 * in one thread. So an exception is the one the first failing row throws, and work done after each row, such as
 * counting the memory kept, happens in the order of the rows.
 */
final class Rows {

	/** Below this number of pairs, threads would cost more than they save. */
	private static final long FEW_PAIRS = 20_000;

	private Rows() {
	}

	/**
	 * Computes every row, then does the work after it, in the order of the rows.
	 *
	 * @param size    the number of rows
	 * @param threads the number of threads, 1 for the calling thread only
	 * @param row     computes a row, possibly in another thread
	 * @param after   the work after a row, in the calling thread and in the order of the rows
	 * @throws RuntimeException the exception of the first row that throws one
	 */
	static void compute(int size, int threads, IntConsumer row, IntConsumer after) {
		if (threads <= 1 || (long) size * (size - 1) / 2 < FEW_PAIRS) {
			for (int i = 0; i < size; i++) {
				row.accept(i);
				after.accept(i);
			}
			return;
		}
		int workers = Math.min(threads, size);
		int block = 16 * workers;
		ExecutorService pool = Executors.newFixedThreadPool(workers, runnable -> {
			Thread thread = new Thread(runnable, "phylolib-distances");
			thread.setDaemon(true);
			return thread;
		});
		try {
			RuntimeException[] failures = new RuntimeException[block];
			for (int start = 0; start < size; start += block) {
				int first = start;
				int end = Math.min(size, start + block);
				AtomicInteger next = new AtomicInteger(first);
				java.util.Arrays.fill(failures, null);
				List<Future<?>> tasks = new ArrayList<>(workers);
				for (int w = 0; w < workers; w++)
					tasks.add(pool.submit(() -> {
						for (int i = next.getAndIncrement(); i < end; i = next.getAndIncrement())
							try {
								row.accept(i);
							} catch (RuntimeException exception) {
								failures[i - first] = exception;
							}
					}));
				for (Future<?> task : tasks)
					await(task);
				for (int i = first; i < end; i++) {
					if (failures[i - first] != null)
						throw failures[i - first];
					after.accept(i);
				}
			}
		} finally {
			pool.shutdownNow();
		}
	}

	private static void await(Future<?> task) {
		try {
			task.get();
		} catch (InterruptedException exception) {
			Thread.currentThread().interrupt();
			throw new IllegalStateException("Interrupted while computing the distances", exception);
		} catch (ExecutionException exception) {
			if (exception.getCause() instanceof Error error)
				throw error;
			throw new IllegalStateException(exception.getCause());
		}
	}

}
