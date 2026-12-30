package net.phyloviz.phylolib.data.clustering;

import net.phyloviz.phylolib.data.IWriter;

/**
 * Responsible for writing a {@link Clustering clustering} in a specific format. A new format only needs to extend
 * this class: it is found by the lower-case name of its class.
 */
public abstract class ClusteringWriter implements IWriter<Clustering> {
}
