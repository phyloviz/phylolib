package net.phyloviz.phylolib.data.dataset;

import net.phyloviz.phylolib.data.Origin;
import net.phyloviz.phylolib.logging.Log;

import java.util.Iterator;

/**
 * Responsible for parsing {@link Dataset phylogenetic datasets} from Strings in FASTA format.
 * <p>
 * Each sequence is a header line starting with {@code >}, holding the id, followed by one or more lines of an aligned
 * nucleotide sequence. Each site is read without regard to case:
 * <ul>
 *     <li>{@code A}, {@code C}, {@code G} and {@code T} are called bases;</li>
 *     <li>a gap ({@code -} or a space) is a missing site;</li>
 *     <li>an {@link #AMBIGUOUS ambiguous base}, that is, {@code N}, {@code ?} or an IUPAC code such as {@code R} (A or
 *     G), is also a missing site, and the number of such sites is reported;</li>
 *     <li>any other character makes the sequence invalid, and the sequence is ignored.</li>
 * </ul>
 * Treating ambiguous bases as missing sites is what distance tools such as FastME and ape do by default. To change
 * which characters are ambiguous, change {@link #AMBIGUOUS}.
 */
public final class FASTA extends DatasetParser {

	/**
	 * Characters, in upper case, that denote an ambiguous base: the IUPAC codes for two or more bases, plus {@code N}
	 * and {@code ?} for an unknown base.
	 */
	public static final String AMBIGUOUS = "RYSWKMBDHVN?";

	private static final String BASES = "ACGT";
	private static final String GAPS = "- ";
	private static final String READ_AS_MISSING = "Treated %d ambiguous base(s) (%s) as missing sites";

	private String id;
	private int ambiguous;

	@Override
	public void init(Iterator<String> iterator) {
		id = iterator.hasNext() ? iterator.next() : null;
		ambiguous = 0;
	}

	@Override
	public Profile parse(Iterator<String> iterator) {
		String id = this.id;
		StringBuilder sequence = new StringBuilder();
		String next = "";
		while (iterator.hasNext() && !(next = iterator.next()).startsWith(">"))
			sequence.append(next);
		this.id = next;
		return id.startsWith(">") ? new Profile(id.substring(1), sites(sequence)) : new Profile(id, "");
	}

	/**
	 * Normalises the given sequence: bases in upper case and every missing site as a gap. Returns an empty sequence,
	 * which is then ignored as invalid, when the sequence has any other character.
	 */
	private String sites(CharSequence sequence) {
		StringBuilder sites = new StringBuilder(sequence.length());
		int ambiguous = 0;
		for (int i = 0; i < sequence.length(); i++) {
			char site = Character.toUpperCase(sequence.charAt(i));
			if (BASES.indexOf(site) >= 0 || GAPS.indexOf(site) >= 0)
				sites.append(site);
			else if (AMBIGUOUS.indexOf(site) >= 0) {
				sites.append('-');
				ambiguous++;
			} else
				return "";
		}
		this.ambiguous += ambiguous;
		return sites.toString();
	}

	@Override
	protected void finish() {
		if (ambiguous > 0)
			Log.info(READ_AS_MISSING, ambiguous, String.join(", ", AMBIGUOUS.split("")));
	}

	@Override
	protected Origin origin() {
		return Origin.SEQUENCE;
	}

}
