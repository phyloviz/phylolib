package net.phyloviz.phylolib.command.algorithm;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.command.algorithm.edmonds.Edmonds;
import net.phyloviz.phylolib.command.algorithm.goeburst.GoeBURST;
import net.phyloviz.phylolib.command.algorithm.goeburst.GoeBURSTFullMST;
import net.phyloviz.phylolib.data.matrix.DistanceScope;

import static org.testng.Assert.assertEquals;

public class AlgorithmDistanceScopeTest {

    @Test
    public void requiredScopes_DefaultToCompleteAndGoeBurstReadsItsConfiguredBound() {
        assertEquals(new Edmonds().requiredDistanceScope(), DistanceScope.Complete.INSTANCE);
        assertEquals(new GoeBURSTFullMST().requiredDistanceScope(), DistanceScope.Complete.INSTANCE);
        // variants are counted up to triple-locus ones, so below level 3 the scope is still 3
        assertEquals(configuredGoeBurst(1).requiredDistanceScope(), new DistanceScope.Bounded(3));
        assertEquals(configuredGoeBurst(3).requiredDistanceScope(), new DistanceScope.Bounded(3));
        assertEquals(configuredGoeBurst(5).requiredDistanceScope(), new DistanceScope.Bounded(5));
    }

    private GoeBURST configuredGoeBurst(int lvs) {
        GoeBURST algorithm = new GoeBURST();
        Options options = new Options();
        options.put(Option.LVS, String.valueOf(lvs));
        algorithm.configureRequiredDistanceScope(options);
        return algorithm;
    }
}
