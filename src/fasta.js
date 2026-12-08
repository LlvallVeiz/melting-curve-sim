/**
 * Minimal strict FASTA parser for batch analysis.
 * Records start with ">" headers; sequence lines are concatenated and
 * validated by the sequence module. No external dependencies.
 */

import { normalizeSequence } from './sequence.js';

/**
 * Parse FASTA text into records.
 * @param {string} text FASTA file content.
 * @returns {Array<{id: string, description: string, sequence: string}>}
 *   Records with normalized sequences.
 * @throws {RangeError} On missing headers, empty records, or invalid bases.
 */
export function parseFasta(text) {
  if (typeof text !== 'string') {
    throw new TypeError(`FASTA input must be a string, got ${typeof text}`);
  }
  const records = [];
  let current = null;
  const lines = text.split(/\r?\n/);
  for (let i = 0; i < lines.length; i += 1) {
    const line = lines[i].trim();
    if (line === '') continue;
    if (line.startsWith('>')) {
      const header = line.slice(1).trim();
      if (header === '') {
        throw new RangeError(`FASTA header on line ${i + 1} is empty`);
      }
      const [id, ...rest] = header.split(/\s+/);
      current = { id, description: rest.join(' '), rawSequence: '' };
      records.push(current);
    } else {
      if (current === null) {
        throw new RangeError(`FASTA sequence data before first header (line ${i + 1})`);
      }
      current.rawSequence += line;
    }
  }
  if (records.length === 0) {
    throw new RangeError('FASTA input contains no records');
  }
  return records.map((record) => {
    if (record.rawSequence === '') {
      throw new RangeError(`FASTA record "${record.id}" has no sequence`);
    }
    let sequence;
    try {
      sequence = normalizeSequence(record.rawSequence);
    } catch (error) {
      throw new RangeError(`FASTA record "${record.id}": ${error.message}`);
    }
    return { id: record.id, description: record.description, sequence };
  });
}
