package edu.ucsf.rbvi.scNetViz.internal.utils;

/**
 * Helpers for quickly reading large files of numbers.
 */
public class NumberUtils {
	// These, and whole numbers up to 2^53, don't need to be rounded, so dividing them gives the closest double
	private static final double[] POWERS_OF_TEN = {
		1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15,
		1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22
	};
	private static final long MAX_EXACT = 1L << 53;

	/**
	 * Read a number.  This is the same as Double.parseDouble, but much faster for numbers without an exponent.
	 *
	 * @param text the text that contains the number
	 * @param start where the number (or spaces before it) starts
	 * @param end where the number (or spaces after it) ends
	 * @return the number
	 * @throws NumberFormatException if it isn't a number
	 */
	public static double parseDouble(String text, int start, int end) {
		int i = start;
		boolean negative = i < end && text.charAt(i) == '-';
		if (negative) i++;
		long number = 0;
		int digits = 0;
		int decimals = -1;
		for (; i < end; i++) {
			char c = text.charAt(i);
			if (c >= '0' && c <= '9') {
				number = number*10 + (c-'0');
				digits++;
				if (decimals >= 0) decimals++;
				if (number > MAX_EXACT) break;
			} else if (c == '.' && decimals < 0) {
				decimals = 0;
			} else {
				break;
			}
		}
		if (i < end || digits == 0 || decimals >= POWERS_OF_TEN.length)
			return Double.parseDouble(text.substring(start, end));
		double value = decimals > 0 ? number/POWERS_OF_TEN[decimals] : number;
		return negative ? -value : value;
	}

	/** @return the position of the first character that isn't a space or a tab */
	public static int skipSpaces(String text, int position) {
		while (position < text.length() && isSpace(text.charAt(position))) position++;
		return position;
	}

	/** @return the position of the next space or tab, or the end of the text */
	public static int skipToSpace(String text, int position) {
		while (position < text.length() && !isSpace(text.charAt(position))) position++;
		return position;
	}

	private static boolean isSpace(char c) {
		return c == ' ' || c == '\t';
	}

	/**
	 * @param size the size of an array that is full
	 * @return a larger size
	 */
	public static int grow(int size) {
		if (size >= Integer.MAX_VALUE-8)
			throw new OutOfMemoryError("The matrix has too many values");
		return (int)Math.min(Integer.MAX_VALUE-8, (long)size + (size >> 1) + 16);
	}
}
