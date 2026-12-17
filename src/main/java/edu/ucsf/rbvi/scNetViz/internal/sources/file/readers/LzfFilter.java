package edu.ucsf.rbvi.scNetViz.internal.sources.file.readers;

import java.util.Arrays;

import io.jhdf.filter.Filter;

/**
 * Decompresses LZF data, which AnnData files can have.  The filter that comes with jHDF needs the size of the
 * uncompressed data, but h5py doesn't store it for text.
 */
class LzfFilter implements Filter {
	@Override
	public int getId() { return 32000; }

	@Override
	public String getName() { return "lzf"; }

	/** @param settings the third one is the size of the uncompressed data, but there may not be any */
	@Override
	public byte[] decode(byte[] data, int[] settings) {
		return settings.length > 2 && settings[2] == data.length ? data : decode(data);
	}

	/** @return the uncompressed data, or the same data if it isn't compressed */
	static byte[] decode(byte[] data) {
		byte[] result = new byte[Math.max(64, 4*data.length)];
		int count = 0;
		for (int i = 0; i < data.length;) {
			int control = data[i++] & 0xff;
			boolean literal = control < 32;
			int length = literal ? control+1 : control >> 5;
			int offset = 0;
			if (!literal) {
				// It repeats earlier data
				if (length == 7 && i < data.length) length += data[i++] & 0xff;
				length += 2;
				if (i == data.length) return data;
				offset = ((control & 0x1f) << 8) + (data[i++] & 0xff) + 1;
			}
			if (literal ? i+length > data.length : offset > count) return data;

			if (count+length > result.length) result = Arrays.copyOf(result, 2*(count+length));
			for (int j = 0; j < length; j++, count++)
				result[count] = literal ? data[i++] : result[count-offset];
		}
		return Arrays.copyOf(result, count);
	}
}
