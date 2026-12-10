package net.phyloviz.phylolib.data.tree;

import net.phyloviz.phylolib.data.IReader;
import net.phyloviz.phylolib.data.IWriter;

/**
 * Responsible for parsing {@link Tree phylogenetic trees} from and to Strings.
 * Supports both traditional and streaming write operations.
 */
public abstract class TreeParser implements IReader<Tree>, IWriter<Tree> {

}
