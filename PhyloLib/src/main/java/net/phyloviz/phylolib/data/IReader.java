package net.phyloviz.phylolib.data;

import org.slf4j.Logger;
import org.slf4j.LoggerFactory;
import net.phyloviz.phylolib.cli.Data;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.exception.FileException;
import net.phyloviz.phylolib.exception.MissingInputException;
import net.phyloviz.phylolib.logging.Log;
import net.phyloviz.phylolib.data.matrix.DistanceScope;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.MatrixParser;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.stream.Stream;

/**
 * Responsible for the reading of data from files.
 *
 * @param <T> the type of the data to read
 */
@FunctionalInterface
public interface IReader<T> {

    String READ = "%s reading file '%s'";
    String STARTED = "Started";
    String FINISHED = "Finished";
    Logger log = LoggerFactory.getLogger(IReader.class);

    /**
     * Reads data from an option of the given data type in the given options.
     * <p>
     * If there is no option of that data type, then returns the given previous
     * value for this data type.
     * <p>
     * If the previous value is null, then throws a MissingInputException.
     * <p>
     * If the option names a file that cannot be read, or that holds no valid
     * data of this type, then throws a {@link FileException}, so that PhyloLib
     * stops instead of going on without the input it was given.
     *
     * @param options  the options to search for the specific option
     * @param previous the previous value for this data type
     * @param data     the data type to read
     * @param <T>      the input data type
     * @return the input read from the option for the data type or the previous
     *         value for that data type
     * @throws MissingInputException if the input is not provided in the given
     *                               options and the previous value for this data
     *                               type is null
     * @throws FileException         if the file given cannot be read, or holds no
     *                               valid data of this type
     */
    @SuppressWarnings("unchecked")
    static <T> T read(Options options, T previous, Data data)
            throws MissingInputException {
        String input = options.remove(data.option());
        if (input != null) {
            File file = File.get(input, data);
            if (file != null) {
                Path path = file.path();
                Log.info(READ, STARTED, path);
                T result;
                try (Stream<String> lines = Files.lines(path)) {
                    result = ((IReader<T>) file.processor()).parse(lines, options);
                } catch (IOException | UncheckedIOException exception) {
                    throw FileException.reading(path, exception);
                }
                if (result == null)
                    throw FileException.invalid(path, data);
                Log.info(READ, FINISHED, path);
                return result;
            }
        }

        if (previous == null)
            throw new MissingInputException(data.toString());
        return previous;
    }

    /**
     * Reads a matrix using an explicit distance scope without overloading the
     * generic reader API with matrix-only state. It fails as {@link #read}
     * does: a {@link FileException} for a file that cannot be read or holds
     * no valid matrix.
     */
    static Matrix readMatrix(Options options, Matrix previous, DistanceScope requiredScope, boolean forceDense,
                             java.util.function.IntToLongFunction extra)
            throws MissingInputException {
        String input = options.remove(Data.MATRIX.option());
        if (input != null) {
            File file = File.get(input, Data.MATRIX);
            if (file != null) {
                Path path = file.path();
                Log.info(READ, STARTED, path);
                Matrix result;
                try (Stream<String> lines = Files.lines(path)) {
                    result = ((MatrixParser) file.processor()).parse(lines, requiredScope, forceDense, extra);
                } catch (IOException | UncheckedIOException exception) {
                    throw FileException.reading(path, exception);
                }
                if (result == null)
                    throw FileException.invalid(path, Data.MATRIX);
                Log.info(READ, FINISHED, path);
                return result;
            }
        }

        if (previous == null)
            throw new MissingInputException(Data.MATRIX.toString());
        return previous;
    }

    /**
     * Parses the input data into an object.
     *
     * @param data the input data to parse
     * @return the object resultant from parsing the input data
     */
    T parse(Stream<String> data, Options options);
}
