package pt.ist.phylolib.command.correction;

import pt.ist.phylolib.command.Expectations;
import pt.ist.phylolib.data.Origin;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.matrix.Scale;

import java.util.List;

/**
 * Responsible for correcting a {@link Matrix distance matrix} into another using the Jukes-Cantor correction formula.
 */
public final class JukesCantor extends Correction {

	private static final String ASSUMPTION = "assumes four equally frequent nucleotide states";

	@Override
	public List<String> warnings(Matrix matrix) {
		String name = Expectations.name(this);
		return Expectations.all(
				Expectations.scale(name, matrix, Scale.PROPORTION),
				Expectations.notFrom(name, matrix, Origin.ALLELIC, ASSUMPTION));
	}

	@Override
	protected Scale scale() {
		return Scale.SUBSTITUTIONS;
	}

	@Override
	protected double correct(double distance) {
		return -3.0 / 4.0 * Math.log(1 - 4.0 / 3.0 * distance);
	}

}
