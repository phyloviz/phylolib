package net.phyloviz.phylolib.data.dataset;

import net.phyloviz.phylolib.data.Origin;

import java.util.Iterator;

/**
 * Responsible for parsing {@link Dataset phylogenetic datasets} from Strings in SNP format: one line per profile, its
 * id, a tab, and a {@code 0} (absent) or {@code 1} (present) for each SNP, with a space or {@code -} where it is
 * missing. These are {@link Origin#BINARY binary} data. An alignment of SNP sites written with bases is read as
 * {@link FASTA}.
 */
public final class SNP extends DatasetParser {

	@Override
	public Profile parse(Iterator<String> iterator) {
		String[] profile = iterator.next().split("\\t", 2);
		return new Profile(profile[0], profile.length == 2 && profile[1].matches("^[01 -]+$") ? profile[1] : "");
	}

	@Override
	protected Origin origin() {
		return Origin.BINARY;
	}

}
