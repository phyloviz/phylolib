package net.phyloviz.phylolib.data.dataset;

import net.phyloviz.phylolib.data.Origin;
import net.phyloviz.phylolib.logging.Log;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * Responsible for parsing {@link Dataset phylogenetic datasets} from Strings in MLST or MLVA format.
 * <p>
 * Each line is a profile id followed by one allele call per locus, separated by tabs. A first line without any
 * numbered allele is a header naming the loci and is skipped; the line skipped is reported, and if no call in the
 * file is a number it is warned about, since a profile of hashed alleles cannot be told from a header and a file of
 * them with no header line loses its first profile. Calls are read with {@link AlleleCalls}: missing codes
 * are missing calls, numbers are numbered alleles, and any other value is an allele label, such as a hashed allele,
 * kept exactly as written. How many calls are labels rather than numbers is reported, with examples, so that a typing
 * mistake in numbered data can be seen. Allele labels are mapped to integer identifiers per locus, so labels of any
 * size are supported; only equality between labels is kept.
 */
public final class ML extends DatasetParser {

	private static final String LABELS = "Read %d allele call(s) that are not numbers as allele labels, compared exactly"
			+ " as written, for example: %s";
	private static final String HEADER = "Skipped the first line '%s' as a header naming the loci, since it holds no"
			+ " numbered allele";
	private static final String UNNUMBERED = "No allele call in this file is a number, so the line skipped as a header"
			+ " may be a profile of hashed alleles instead, and lost: check that it names the loci";
	private static final int EXAMPLES = 5;

	private final List<Map<String, Integer>> alleles = new ArrayList<>();
	private final Set<String> examples = new LinkedHashSet<>();
	private boolean first;
	private boolean skipped;
	private boolean numbers;
	private int labels;

	@Override
	protected void init(Iterator<String> iterator) {
		alleles.clear();
		examples.clear();
		first = true;
		skipped = false;
		numbers = false;
		labels = 0;
	}

	@Override
	public Profile parse(Iterator<String> iterator) {
		String line = iterator.next();
		String[] fields = line.split("\\t", -1);
		AlleleCalls.Call[] calls = new AlleleCalls.Call[fields.length - 1];
		boolean numbered = false;
		for (int l = 0; l < calls.length; l++) {
			calls[l] = AlleleCalls.parse(fields[l + 1]);
			numbered |= calls[l].numbered();
		}
		boolean header = first && !numbered;
		first = false;
		if (header) {
			// a profile whose alleles are all labels cannot be told from a header, so the line skipped is reported
			// instead of dropped in silence, and warned about in finish if the file holds no number at all
			Log.info(HEADER, Log.shorten(line));
			skipped = true;
			return null;
		}
		numbers |= numbered;
		Integer[] loci = new Integer[calls.length];
		for (int l = 0; l < calls.length; l++) {
			if (calls[l].kind() != AlleleCalls.Kind.ALLELE)
				continue;
			loci[l] = identifier(l, calls[l].allele());
			if (!calls[l].numbered()) {
				labels++;
				if (examples.size() < EXAMPLES)
					examples.add(calls[l].allele());
			}
		}
		return new Profile(fields[0], loci);
	}

	@Override
	protected void finish() {
		if (labels > 0)
			Log.info(LABELS, labels, String.join(", ", examples));
		if (skipped && !numbers)
			Log.warning(UNNUMBERED);
	}

	private Integer identifier(int locus, String allele) {
		while (alleles.size() <= locus)
			alleles.add(new HashMap<>());
		Map<String, Integer> labels = alleles.get(locus);
		Integer identifier = labels.get(allele);
		if (identifier == null) {
			identifier = labels.size() + 1;
			labels.put(allele, identifier);
		}
		return identifier;
	}

	@Override
	protected Origin origin() {
		return Origin.ALLELIC;
	}

}
