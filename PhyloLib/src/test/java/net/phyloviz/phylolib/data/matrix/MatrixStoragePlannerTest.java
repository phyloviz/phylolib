package net.phyloviz.phylolib.data.matrix;

import org.testng.annotations.Test;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.expectThrows;

public class MatrixStoragePlannerTest {

    private final MatrixStoragePlanner planner = new MatrixStoragePlanner(80);

    @Test
    public void plan_SelectsDenseForSmallMatricesRegardlessOfRequirement() {
        assertEquals(planner.choose(5, true, new DistanceScope.Bounded(3), false),
                MatrixStoragePlanner.Storage.DENSE);
        assertEquals(planner.choose(5, true, DistanceScope.Complete.INSTANCE, false),
                MatrixStoragePlanner.Storage.DENSE);
    }

    @Test
    public void plan_SelectsThresholdSparseForLargeBoundedRequirement() {
        assertEquals(planner.choose(6, true, new DistanceScope.Bounded(3), false),
                MatrixStoragePlanner.Storage.THRESHOLD_SPARSE);
    }

    @Test
    public void plan_ForceDenseOverridesOnlyStorage() {
        assertEquals(planner.choose(6, true, new DistanceScope.Bounded(3), true),
                MatrixStoragePlanner.Storage.DENSE);
        assertEquals(planner.choose(6, true, DistanceScope.Complete.INSTANCE, true),
                MatrixStoragePlanner.Storage.DENSE);
    }

    @Test
    public void plan_FailsClosedForLargeCompleteRequirementWithoutForceDense() {
        IllegalStateException exception = expectThrows(IllegalStateException.class,
                () -> planner.choose(6, true, DistanceScope.Complete.INSTANCE, false));

        assertEquals(exception.getMessage().contains("--force-dense"), true);
    }

    @Test
    public void estimateDenseBytes_UsesTriangularStorageAndSaturates() {
        assertEquals(MatrixStoragePlanner.estimateDenseBytes(3, true), 24L);
        assertEquals(MatrixStoragePlanner.estimateDenseBytes(3, false), 72L);
        assertEquals(MatrixStoragePlanner.estimateDenseBytes(10_000, true), 399_960_000L);
        assertEquals(MatrixStoragePlanner.estimateDenseBytes(Integer.MAX_VALUE, true), Long.MAX_VALUE);
    }

    @Test
    public void plan_CountsTheMemoryOfTheCommand() {
        // 5 profiles: 80 bytes of distances, which fit alone but not with 8 more
        assertEquals(planner.choose(5, true, DistanceScope.Complete.INSTANCE, true, 0, false, true),
                MatrixStoragePlanner.Storage.DENSE);
        expectThrows(IllegalStateException.class,
                () -> planner.choose(5, true, DistanceScope.Complete.INSTANCE, true, 8, false, true));
    }

    @Test
    public void plan_ComputesOnDemandOnlyWhenTheCommandDoesNotStoreAndTheDistancesCanBeComputed() {
        assertEquals(planner.choose(6, true, DistanceScope.Complete.INSTANCE, false, 40, false, true),
                MatrixStoragePlanner.Storage.ON_DEMAND);
        // read from a file, the distances cannot be computed again
        expectThrows(IllegalStateException.class,
                () -> planner.choose(6, true, DistanceScope.Complete.INSTANCE, false, 40, false, false));
        // a command that needs them stored
        expectThrows(IllegalStateException.class,
                () -> planner.choose(6, true, DistanceScope.Complete.INSTANCE, true, 40, false, true));
    }

    @Test
    public void plan_StopsWhenTheCommandAloneDoesNotFit() {
        IllegalStateException exception = expectThrows(IllegalStateException.class,
                () -> planner.choose(6, true, DistanceScope.Complete.INSTANCE, false, 81, false, true));

        assertEquals(exception.getMessage().contains("-Xmx"), true);
        assertEquals(exception.getMessage().contains("--force-dense"), true);
    }

    @Test
    public void plan_BoundedScope_IsSparseWhateverTheMemoryOfTheCommand() {
        assertEquals(planner.choose(6, true, new DistanceScope.Bounded(3), true, 1000, false, true),
                MatrixStoragePlanner.Storage.THRESHOLD_SPARSE);
    }

    @Test
    public void heapBudget_IsAFractionOfTheMaximumHeap() {
        long max = Runtime.getRuntime().maxMemory();
        if (System.getProperty(MatrixStoragePlanner.BUDGET_PROPERTY) == null && max != Long.MAX_VALUE)
            assertEquals(MatrixStoragePlanner.heapBudget(), (long) (max * MatrixStoragePlanner.HEAP_FRACTION));
    }

    @Test
    public void square_And_Add_Saturate() {
        assertEquals(MatrixStoragePlanner.square(1000, 8), 8_000_000L);
        assertEquals(MatrixStoragePlanner.square(Integer.MAX_VALUE, 1L << 40), Long.MAX_VALUE);
        assertEquals(MatrixStoragePlanner.add(Long.MAX_VALUE, 1), Long.MAX_VALUE);
        assertEquals(MatrixStoragePlanner.add(2, 3), 5L);
    }
}
