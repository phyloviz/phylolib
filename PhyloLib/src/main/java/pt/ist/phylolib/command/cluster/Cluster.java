package pt.ist.phylolib.command.cluster;

import pt.ist.phylolib.command.ICommand;
import pt.ist.phylolib.data.clustering.Clustering;
import pt.ist.phylolib.data.dataset.Dataset;

/**
 * Responsible for clustering the profiles of a {@link Dataset phylogenetic dataset} into a {@link Clustering}.
 * <p>
 * Clustering runs after any filter and is independent of the distance, algorithm and optimization steps. A new kind of
 * clustering only needs to extend this class: it is found by the lower-case name of its class.
 */
public abstract class Cluster implements ICommand<Dataset, Clustering> {
}
