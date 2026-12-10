package net.phyloviz.phylolib;

import net.phyloviz.phylolib.cli.Arguments;
import net.phyloviz.phylolib.cli.Command;
import net.phyloviz.phylolib.command.ICommand;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.exception.ArgumentException;
import net.phyloviz.phylolib.exception.FileException;
import net.phyloviz.phylolib.exception.UndefinedDistanceException;
import net.phyloviz.phylolib.logging.Log;

import java.io.InputStream;

public class Main {

	public static void main(String[] args) {
		System.exit(run(args));
	}

	static int run(String[] args) {
		long programStart = System.nanoTime();
		try {
			Arguments arguments = Arguments.parse(args);
			if (arguments != null) {
				Context context = new Context();
				ICommand.run(arguments, context, Command.FILTER, context::getDataset, context::setDataset);
				ICommand.run(arguments, context, Command.CLUSTER, context::getDataset, context::setClustering);
				ICommand.run(arguments, context, Command.DISTANCE, context::getDataset, context::setMatrix);
				ICommand.run(arguments, context, Command.CORRECTION, context::getMatrix, context::setMatrix);
				ICommand.run(arguments, context, Command.ALGORITHM, context::getMatrix, context::setTree);
				ICommand.run(arguments, context, Command.OPTIMIZATION, context::getTree, context::setTree);
				ICommand.run(arguments, context, Command.LENGTHS, context::getTree, context::setTree);

				long programEnd = System.nanoTime();
				double totalSeconds = (programEnd - programStart) / 1_000_000_000.0;
				Log.info("=== Total execution time: %.3f seconds ===", totalSeconds);
			} else
				try (InputStream usage = Main.class.getClassLoader().getResourceAsStream("usage.txt")) {
                    assert usage != null;
					System.out.write(usage.readAllBytes());
					System.out.flush();
				}
			return 0;
		} catch (ArgumentException | UndefinedDistanceException | FileException exception) {
			Log.error(exception.getMessage());
		} catch (Exception exception) {
			Log.exception(exception);
		}
		return 1;
	}

}
