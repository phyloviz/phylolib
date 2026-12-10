package net.phyloviz.phylolib.data.clustering;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.StringWriter;
import java.io.UncheckedIOException;
import java.util.Map;

/**
 * Writes a {@link Clustering clustering} as tab-separated values: a header line with {@code id} and the column names,
 * then one line per profile.
 */
public final class TSV extends ClusteringWriter {

	@Override
	public String parse(Clustering clustering) {
		StringWriter text = new StringWriter();
		try (BufferedWriter writer = new BufferedWriter(text)) {
			streamParse(clustering, writer);
		} catch (IOException exception) {
			throw new UncheckedIOException(exception);
		}
		return text.toString();
	}

	@Override
	public void streamParse(Clustering clustering, BufferedWriter writer) throws IOException {
		writer.write("id");
		for (String name : clustering.columns().keySet())
			writer.write("\t" + name);
		writer.newLine();
		for (int i = 0; i < clustering.size(); i++) {
			writer.write(clustering.ids()[i]);
			for (Map.Entry<String, int[]> column : clustering.columns().entrySet())
				writer.write("\t" + column.getValue()[i]);
			writer.newLine();
		}
	}

}
