package pt.ist.phylolib.command.correction;

import pt.ist.phylolib.cli.Options;
import pt.ist.phylolib.command.Expectations;
import pt.ist.phylolib.command.distance.Gamma;
import pt.ist.phylolib.data.Context;
import pt.ist.phylolib.data.Origin;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.matrix.Scale;
import pt.ist.phylolib.exception.UndefinedDistanceException;

import java.util.List;

/**
 * Responsible for correcting a {@link Matrix distance matrix} into another using the Jukes-Cantor correction formula,
 * {@code d = −¾ ln(1 − 4p/3)}, or, with {@code --gamma=α}, its {@link Gamma gamma} form
 * {@code d = ¾α((1 − 4p/3)^(−1/α) − 1)} (Jin and Nei 1990).
 */
public final class JukesCantor extends Correction {

	private static final String ASSUMPTION = "assumes four equally frequent nucleotide states";
	private static final String UNDEFINED = "jukescantor is undefined for distance %s: it needs a proportion of "
			+ "differing sites from 0 to below 3/4";

	private Gamma gamma = Gamma.none();

	@Override
	public void init(Context context, Options options) {
		gamma = Gamma.of(options, Expectations.name(this));
	}

	/**
	 * Sets the gamma correction, as with {@code --gamma}.
	 *
	 * @param gamma the gamma correction
	 */
	public void gamma(Gamma gamma) {
		this.gamma = gamma;
	}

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
		return gamma.log(3.0 / 4.0, 1 - 4.0 / 3.0 * distance);
	}

}
