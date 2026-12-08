package pt.ist.phylolib.command.correction;

import pt.ist.phylolib.command.Expectations;
import pt.ist.phylolib.data.Origin;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.matrix.Scale;
import pt.ist.phylolib.exception.UndefinedDistanceException;

import java.util.List;

/**
 * Responsible for correcting a {@link Matrix distance matrix} into another using the Jukes-Cantor correction formula.
 */
public final class JukesCantor extends Correction {

	private static final String ASSUMPTION = "assumes four equally frequent nucleotide states";
	private static final String UNDEFINED = "jukescantor is undefined for distance %s: it needs a proportion of "
			+ "differing sites from 0 to below 3/4";

	@Override
	public List<String> warnings(Matrix matrix) {
		String name = Expectations.name(this);
		return Expectations.all(
				Expectations.scale(name, matrix, Scale.PROPORTION),
				Expectations.notFrom(name, matrix, Origin.ALLELIC, ASSUMPTION),
				Expectations.notFrom(name, matrix, Origin.BINARY, ASSUMPTION));
	}

	@Override
	protected boolean undefinable() {
		return true;
	}

	@Override
	protected Scale scale() {
		return Scale.SUBSTITUTIONS;
	}

	@Override
	protected double correct(double distance) {
		// -3/4 · ln(1 - 4/3 · p) is only defined for 0 ≤ p < 3/4
		if (!(distance >= 0 && distance < 0.75))
			throw new UndefinedDistanceException(String.format(UNDEFINED, distance));
		return -3.0 / 4.0 * Math.log(1 - 4.0 / 3.0 * distance);
	}

}
