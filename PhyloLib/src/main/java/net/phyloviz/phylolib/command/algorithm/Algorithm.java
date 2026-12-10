package net.phyloviz.phylolib.command.algorithm;

import net.phyloviz.phylolib.command.ICommand;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.data.matrix.DistanceScope;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.MatrixUse;
import net.phyloviz.phylolib.data.tree.Tree;

/**
 * Responsible for calculating a {@link Tree phylogenetic tree} from a
 * {@link Matrix distance matrix}.
 */
public abstract class Algorithm implements ICommand<Matrix, Tree>, MatrixUse {

    /**
     * Declares the distance scope this algorithm needs. Complete is the
     * conservative default until an algorithm proves a bounded scope.
     */
    @Override
    public DistanceScope requiredDistanceScope() {
        return DistanceScope.Complete.INSTANCE;
    }

    /**
     * Configures a scope that depends on user input before the matrix is
     * loaded. Most algorithms have a fixed requirement and do nothing here.
     */
    public void configureRequiredDistanceScope(Options options) {
    }

    @Override
    public Tree process(Matrix matrix) {
        if (!matrix.distanceScope().covers(requiredDistanceScope()))
            throw new IllegalArgumentException("Algorithm " + getClass().getSimpleName() + " requires "
                    + requiredDistanceScope() + " distance scope but matrix provides " + matrix.distanceScope() + ".");

        return processImpl(matrix);
    }

    /**
     * Processes the matrix to create a phylogenetic tree.
     * Subclasses should implement their specific algorithm logic here.
     * 
     * @param matrix the distance matrix
     * @return the computed phylogenetic tree
     */
    protected abstract Tree processImpl(Matrix matrix);

}
