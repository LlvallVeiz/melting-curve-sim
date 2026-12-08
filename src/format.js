/**
 * Output formatting helpers: number rounding, CSV, and text tables.
 * Kept separate from computation so CLI output is easy to test.
 */

/**
 * Round a number to a fixed number of decimals, returning a number.
 * @param {number} value Value to round.
 * @param {number} [decimals=2] Decimal places.
 * @returns {number} Rounded value (null passes through as null).
 */
export function round(value, decimals = 2) {
  if (value === null || value === undefined) return null;
  const factor = 10 ** decimals;
  return Math.round(value * factor) / factor;
}

/**
 * Format a number with fixed decimals for text output.
 * @param {number|null} value Value to format.
 * @param {number} [decimals=2] Decimal places.
 * @returns {string} Formatted string, "n/a" for null.
 */
export function fmt(value, decimals = 2) {
  return value === null || value === undefined ? 'n/a' : value.toFixed(decimals);
}

/**
 * Escape one CSV field.
 * @param {unknown} value Field value.
 * @returns {string} CSV-safe field.
 */
function csvField(value) {
  const text = value === null || value === undefined ? '' : String(value);
  return /[",\n]/.test(text) ? `"${text.replace(/"/g, '""')}"` : text;
}

/**
 * Serialize rows (arrays of values) to CSV text with a header row.
 * @param {string[]} header Column names.
 * @param {Array<Array<unknown>>} rows Data rows.
 * @returns {string} CSV text ending with a newline.
 */
export function toCsv(header, rows) {
  const lines = [header.map(csvField).join(',')];
  for (const row of rows) lines.push(row.map(csvField).join(','));
  return `${lines.join('\n')}\n`;
}

/**
 * Render a simple aligned text table.
 * @param {string[]} header Column names.
 * @param {Array<Array<unknown>>} rows Data rows.
 * @returns {string} Table text (no trailing newline).
 */
export function toTextTable(header, rows) {
  const textRows = rows.map((row) => row.map((v) => (v === null || v === undefined ? 'n/a' : String(v))));
  const widths = header.map((h, i) => Math.max(h.length, ...textRows.map((r) => r[i].length)));
  const render = (cells) => cells.map((c, i) => c.padEnd(widths[i])).join('  ').trimEnd();
  const separator = widths.map((w) => '-'.repeat(w)).join('  ');
  return [render(header), separator, ...textRows.map(render)].join('\n');
}
