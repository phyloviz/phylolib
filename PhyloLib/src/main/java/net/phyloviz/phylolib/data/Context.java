package net.phyloviz.phylolib.data;

import net.phyloviz.phylolib.cli.Data;
import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.command.ICommand;
import net.phyloviz.phylolib.data.clustering.Clustering;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.matrix.DistanceScope;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.MatrixStoragePlanner;
import net.phyloviz.phylolib.data.matrix.MatrixUse;
import net.phyloviz.phylolib.data.tree.Tree;
import net.phyloviz.phylolib.exception.MissingInputException;

/**
 * Maintains the shared data context for the program, storing references
 * to the current {@link Dataset}, {@link Matrix}, and {@link Tree}.
 * <p>
 * Each getter performs a lazy read: if the corresponding input option is
 * present, the value is reloaded; otherwise, the previous value is reused.
 * If no previous value exists and the required option is missing, a
 * {@link MissingInputException} is thrown.
 */
public final class Context {

	private static final MatrixStoragePlanner STORAGE = new MatrixStoragePlanner();

	private int threads = 1;

	/**
	 * Sets the number of threads that compute the distances and compare the pairs of profiles, if the options give
	 * one, for this command and the ones that follow. The results are the same whatever the number; only the time
	 * changes.
	 *
	 * @param options the options of a command
	 * @throws IllegalArgumentException if the number is not positive
	 */
	public void threads(Options options) {
		String value = options.remove(Option.THREADS);
		if (value == null)
			return;
		int number = Integer.parseInt(value);
		if (number < 1)
			throw new IllegalArgumentException("--threads must be at least 1");
		threads = number;
	}

	/**
	 * Gets the number of threads the commands are to use, for a command that does its own work in them rather than
	 * through a {@link Matrix}.
	 *
	 * @return the number of threads, 1 unless {@code --threads} gave another number
	 */
	public int threads() {
		return threads;
	}

	private Dataset dataset;
	private Matrix matrix;
	private Tree tree;
	private ICommand<?, ?> currentCommand;

	/**
	 * Returns the dataset, updating it if a dataset option is provided.
	 *
	 * @param options the command-line options used to look up input files
	 * @return the existing dataset or a newly loaded one
	 * @throws MissingInputException if no dataset option is present and no
	 *                               previous dataset exists
	 */
	public Dataset getDataset(Options options) throws MissingInputException {
		return dataset = IReader.read(options, dataset, Data.DATASET);
	}

	/**
	 * Returns the matrix, updating it if a matrix option is provided.
	 *
	 * @param options the command-line options used to look up input files
	 * @return the existing matrix or a newly loaded one
	 * @throws MissingInputException if no matrix option is present and no
	 *                               previous matrix exists
	 */
	public Matrix getMatrix(Options options) throws MissingInputException {
		return getMatrix(options, currentCommand instanceof MatrixUse use ? use : null);
	}

	/**
	 * Returns the matrix for a command that uses it, updating it if a matrix option is provided. The matrix is planned
	 * for that command before any distance is read or computed (see {@link MatrixStoragePlanner}): a matrix read from
	 * a file keeps every distance or, if they do not fit and the command needs only those up to a distance, only
	 * those; a matrix whose distances are computed from the profiles has each of them computed once and kept if they
	 * fit, keeps only those up to a distance, or is left to be computed as the command reads it. The planned matrix
	 * replaces the previous one, so that the commands that follow do not compute the distances again.
	 *
	 * @param options the command-line options used to look up input files
	 * @param use     how the command uses the matrix, or {@code null} to take the matrix as it is
	 * @return the existing matrix or a newly loaded one, planned for the command
	 * @throws MissingInputException if no matrix option is present and no previous matrix exists
	 * @throws IllegalStateException if the command cannot fit in memory
	 */
	public Matrix getMatrix(Options options, MatrixUse use) throws MissingInputException {
		DistanceScope requiredScope = use != null ? use.requiredDistanceScope() : DistanceScope.Complete.INSTANCE;
		boolean forceDense = Boolean.parseBoolean(options.remove(Option.FORCE_DENSE));
		int loci = loci();
		Matrix read = IReader.readMatrix(options, matrix, requiredScope, forceDense,
				size -> use != null ? use.memory(size, loci) : 0);
		if (read == matrix && use != null)
			read = plan(read, use, forceDense, loci);
		return matrix = read;
	}

	private Matrix plan(Matrix matrix, MatrixUse use, boolean forceDense, int loci) {
		int size = matrix.size();
		long extra = use.memory(size, loci);
		DistanceScope scope = use.requiredDistanceScope();
		MatrixStoragePlanner.Storage storage = STORAGE.choose(size, matrix.symmetric(), scope, use.storesDistances(),
				extra, forceDense, !matrix.stored());
		if (matrix.stored())
			return matrix;
		return switch (storage) {
			case DENSE -> matrix.store(threads);
			case THRESHOLD_SPARSE -> matrix.bounded(((DistanceScope.Bounded) scope).maxDistance(), use,
					Math.max(0, STORAGE.budget() - extra), threads);
			case ON_DEMAND -> matrix;
		};
	}

	private int loci() {
		return dataset == null || dataset.size() == 0 ? 0 : dataset.profile(0).size();
	}

	/**
	 * Sets the current command being executed.
	 * Used to obtain the active algorithm's typed matrix scope.
	 *
	 * @param command the command instance
	 */
	public void setCurrentCommand(ICommand<?, ?> command) {
		this.currentCommand = command;
	}

	/**
	 * Gets the current command being executed.
	 *
	 * @return the current command instance, or null if no command is set
	 */
	public ICommand<?, ?> getCurrentCommand() {
		return currentCommand;
	}

	/**
	 * Returns the tree, updating it if a tree option is provided.
	 *
	 * @param options the command-line options used to look up input files
	 * @return the existing tree or a newly loaded one
	 * @throws MissingInputException if no tree option is present and no
	 *                               previous tree exists
	 */
	public Tree getTree(Options options) throws MissingInputException {
		return tree = IReader.read(options, tree, Data.TREE);
	}

	/**
	 * Stores the given dataset in the context, for example the result of a filter, so that later commands use it.
	 *
	 * @param options the command-line options of the command that produced the dataset
	 * @param value   the dataset to store
	 */
	public void setDataset(Options options, Dataset value) {
		dataset = value;
	}

	/**
	 * Writes the given clustering using the provided options.
	 *
	 * @param options the command-line options of the command that produced the clustering
	 * @param value   the clustering to write
	 */
	public void setClustering(Options options, Clustering value) {
		IWriter.write(options, value, Data.CLUSTERING);
	}

	/**
	 * Writes the given matrix using the provided options and updates the context.
	 *
	 * @param options the command-line options used to find the output location
	 * @param value   the matrix to write and store
	 */
	public void setMatrix(Options options, Matrix value) {
		if (!value.stored() && options.get(Option.OUT) != null) {
			// every distance is read before the file is opened, so that an undefined distance stops PhyloLib before it
			// writes anything; kept when they fit, so that the commands that follow do not compute them again
			if (STORAGE.fits(MatrixStoragePlanner.estimateDenseBytes(value.size(), value.symmetric())))
				value = value.store(threads);
			else
				value.check(threads);
		}
		matrix = value;
		IWriter.write(options, matrix, Data.MATRIX);
	}

	/**
	 * Writes the given tree using the provided options and updates the context.
	 *
	 * @param options the command-line options used to find the output location
	 * @param value   the tree to write and store
	 */
	public void setTree(Options options, Tree value) {
		tree = value;
		IWriter.write(options, tree, Data.TREE);
	}
}
