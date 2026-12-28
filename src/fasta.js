// fasta.js - reads a genome assembly and checks it.
//
// A genome becomes one array of small numbers: A=0 C=1 G=2 T=3, 4 = unknown letter (N, R, Y ...),
// 5 = wall. There is a wall before, between and after the contigs, so no match can run across
// two contigs. With this code the complement of base c is 3-c.

const UNKNOWN = 4, WALL = 5;
const MAX_GENOME = S.maxGenome, MIN_GENOME = S.minGenome;
const BASES = 'ACGTN|';

const BASE_CODE = (() => {               // letter -> code, or a reason to refuse it
  const t = new Uint8Array(256).fill(255);
  'ACGT'.split('').forEach((c, i) => { t[c.charCodeAt(0)] = t[c.toLowerCase().charCodeAt(0)] = i; });
  'NRYSWKMBDHV'.split('').forEach(c => { t[c.charCodeAt(0)] = t[c.toLowerCase().charCodeAt(0)] = UNKNOWN; });
  t[85] = t[117] = 6;                    // U (RNA)
  for (const c of 'EFILPQZJOX*') t[c.charCodeAt(0)] = t[c.toLowerCase().charCodeAt(0)] = 7;   // only in proteins
  for (const c of ' \t\n\r') t[c.charCodeAt(0)] = 8;
  t[45] = t[46] = 9;                     // - and . are alignment gaps
  return t;
})();

// A byte in an error message: the letter itself, or its number if it cannot be shown.
const showByte = c => (c > 32 && c < 127 ? `"${String.fromCharCode(c)}"` : `byte number ${c}`);

// Looks at the first bytes and explains the most common wrong files.
function checkFileKind(name, head, wanted) {
  const text = String.fromCharCode(...head.subarray(0, 400)), start = text.replace(/^\u00ef\u00bb\u00bf/, '').trimStart();
  const fail = why => { throw new InputError(`${name}: ${why}`); };
  if (head[0] === 0x1f && head[1] === 0x8b) fail('this file is compressed twice (gzip inside gzip). Please unzip it once and try again.');
  if (start.startsWith('PK\x03\x04')) fail('this is a ZIP file. Please unzip it first and choose the .fna file inside.');
  if (/^(\u00ff\u00fe|\u00fe\u00ff)/.test(text) || head.subarray(0, 400).includes(0))
    fail('this is not a plain text file (it may be UTF-16 or a binary file). Please save it as plain text.');
  if (/^<(!doctype|html|\?xml)/i.test(start)) fail('this is a web page, not sequence data. The download probably failed.');
  if (/^LOCUS\s/.test(start)) fail('this is a GenBank file. Please download the FASTA file (.fna) of the same genome.');
  if (/^##gff/i.test(start)) fail('this is a GFF annotation file. Please choose the FASTA file (.fna).');
  if (wanted === 'fasta' && start[0] === '@')
    fail('these are sequencing reads (FASTQ), not an assembly. 3GZ needs an assembled genome (FASTA) first. Reads are optional extra evidence.');
  if (wanted === 'fastq' && start[0] === '>') fail('this is a FASTA file. Please put reads (FASTQ) here.');
  if (!start.length) fail('the file has no text in it.');
  if (start[0] !== (wanted === 'fasta' ? '>' : '@'))
    fail(wanted === 'fasta' ? 'a FASTA file must start with a ">" line. This file does not.' : 'a FASTQ file must start with an "@" line. This file does not.');
}

async function readGenome(source, label, warn) {
  let seq = new Uint8Array(1 << 22), n = 0;
  const contigs = [];
  let inHeader = false, header = [], current = null, line = 1, first = true, rna = 0, previous = 0, lineLength = 0, midLine = 0;
  const push = code => {
    if (n === seq.length) { const bigger = new Uint8Array(seq.length * 2); bigger.set(seq); seq = bigger; }
    seq[n++] = code;
  };
  const endHeader = () => {
    const text = new TextDecoder().decode(Uint8Array.from(header)).trim();
    push(WALL);
    current = { name: text.split(/\s+/)[0] || `contig_${contigs.length + 1}`, title: text, start: n, length: 0 };
    contigs.push(current);
    inHeader = false; header = [];
  };
  await readPlain(source, bytes => {
    let i = 0;
    if (first) {
      checkFileKind(source.name, bytes, 'fasta');
      if (bytes[0] === 0xef && bytes[1] === 0xbb) i = 3;                       // UTF-8 byte order mark
      first = false;
    }
    for (; i < bytes.length; i++) {
      const c = bytes[i], newline = c === 10 || c === 13;
      if (c === 10 && previous === 13) { previous = c; continue; }             // CRLF is one line end
      previous = c;
      if (newline) { line++; lineLength = 0; if (inHeader) endHeader(); continue; }
      if (inHeader) { header.push(c); continue; }
      if (c === 62) { if (lineLength) midLine++; inHeader = true; continue; }    // ">"
      lineLength++;
      const code = BASE_CODE[c];
      if (code <= UNKNOWN) { push(code); current.length++; }
      else if (code === 6) { push(3); current.length++; rna++; }
      else if (code === 7) throw new InputError(`${source.name}: line ${line} has the letter "${String.fromCharCode(c)}". This looks like a protein file. Please choose the genome file (.fna).`);
      else if (code === 9) throw new InputError(`${source.name}: line ${line} has a gap character ("${String.fromCharCode(c)}"). Please use the original genome, not an alignment.`);
      else if (code === 255) throw new InputError(`${source.name}: line ${line} has a character that is not a DNA letter (${showByte(c)}).`);
      if (n > MAX_GENOME) throw new InputError(`${source.name}: this genome is larger than ${MAX_GENOME / 1e6} million bases. 3GZ is made for bacteria and archaea.`);
    }
  });
  if (inHeader) endHeader();
  push(WALL);
  const genome = finishGenome(source, label, contigs, seq.slice(0, n), warn);
  if (midLine) warn('header_in_line', `${source.name}: ${midLine} ">" ${midLine === 1 ? 'is' : 'are'} in the middle of a line, probably because two files were joined without a line end. We started a new contig there.`);
  if (rna) warn('rna', `${source.name}: the file has the RNA letter U. We read U as T.`);
  return genome;
}

function finishGenome(source, label, contigs, seq, warn) {
  const kept = contigs.filter(c => c.length > 0), name = source.name;
  if (!kept.length) throw new InputError(`${name}: the file has a header line but no sequence.`);
  if (kept.length < contigs.length) warn('empty_contig', `${name}: ${contigs.length - kept.length} ${contigs.length - kept.length === 1 ? 'record has' : 'records have'} no sequence. We skipped ${contigs.length - kept.length === 1 ? 'it' : 'them'}.`);
  const seen = new Set(), next = new Map();              // next: the first number to try for a name that is used again
  let duplicates = 0;
  for (const c of kept) {
    if (seen.has(c.name)) { duplicates++; let i = next.get(c.name) || 2; while (seen.has(`${c.name}_${i}`)) i++; next.set(c.name, i + 1); c.name = `${c.name}_${i}`; }
    seen.add(c.name);
  }
  if (duplicates) warn('duplicate_name', `${name}: ${duplicates} ${duplicates === 1 ? 'contig has' : 'contigs have'} a name that is already used. We added a number to the name.`);

  const count = [0, 0, 0, 0, 0, 0];
  for (const c of kept) {
    const own = [0, 0, 0, 0, 0, 0];
    for (let i = c.start; i < c.start + c.length; i++) own[seq[i]]++;
    c.gc = own[1] + own[2]; c.known = own[0] + own[1] + own[2] + own[3]; c.unknown = own[UNKNOWN];
    own.forEach((v, i) => { count[i] += v; });
  }
  const known = count[0] + count[1] + count[2] + count[3];
  if (known === 0) throw new InputError(`${name}: the sequence has only unknown letters (N).`);
  if (known < MIN_GENOME) throw new InputError(`${name}: the sequence has only ${known} known bases. We need at least ${MIN_GENOME}.`);

  const length = kept.reduce((sum, c) => sum + c.length, 0);
  const sorted = kept.map(c => c.length).sort((a, b) => b - a);
  let n50 = 0;
  for (let i = 0, sum = 0; i < sorted.length && !n50; i++) { sum += sorted[i]; if (sum * 2 >= length) n50 = sorted[i]; }
  const genome = { label, file: name, title: kept[0].title, contigs: kept, seq, length, known, unknown: length - known, count: count.slice(0, 4), n50 };
  if (looksLikeGenes(genome)) warn('genes_only', `${name}: this looks like a list of genes, not a genome. Most records start with a start codon and end with a stop codon. Please use the .fna file of the whole genome.`);
  if (genome.unknown > length / 20) warn('many_n', `${name}: ${(100 * genome.unknown / length).toFixed(1)}% of the letters are unknown (N). An unknown letter is never counted as a match or as a SNP.`);
  if (kept.length > 1000) warn('many_contigs', `${name}: the assembly has ${kept.length} contigs. It is very fragmented.`);
  return genome;
}

function looksLikeGenes(g) {
  if (g.contigs.length < 100) return false;
  let hits = 0;
  for (const { start, length } of g.contigs) {
    const s = g.seq, e = start + length;
    const startCodon = s[start] !== 1 && s[start + 1] === 3 && s[start + 2] === 2;                    // ATG GTG TTG
    const stopCodon = s[e - 3] === 3 && ((s[e - 2] === 0 && (s[e - 1] === 0 || s[e - 1] === 2)) || (s[e - 2] === 2 && s[e - 1] === 0));
    if (startCodon && stopCodon && length % 3 === 0) hits++;
  }
  return hits > g.contigs.length * 0.7;
}

// Reverse complement of the whole array. Position p on one strand is seq.length-1-p on the other.
function reverseComplement(seq) {
  const out = new Uint8Array(seq.length);
  for (let i = 0, j = seq.length - 1; j >= 0; i++, j--) out[i] = seq[j] < 4 ? 3 - seq[j] : seq[j];
  return out;
}

const letters = (seq, from, to) => { let s = ''; for (let i = from; i < to; i++) s += BASES[seq[i]]; return s; };

// The contig that holds array position p (binary search).
function contigAt(genome, p) {
  let lo = 0, hi = genome.contigs.length - 1;
  while (lo < hi) { const mid = lo + hi + 1 >> 1; if (genome.contigs[mid].start <= p) lo = mid; else hi = mid - 1; }
  return lo;
}

// Checksum that does not change with the start point, strand or order of the contigs. Each contig is
// written from its lexicographically smallest rotation, on the smaller of the two strands.
function canonicalChecksum(genome) {
  const least = s => {                                   // least rotation, two-pointer method, O(n)
    const n = s.length;
    let i = 0, j = 1, k = 0;
    while (i < n && j < n && k < n) {
      const a = s[i + k >= n ? i + k - n : i + k], b = s[j + k >= n ? j + k - n : j + k];
      if (a === b) { k++; continue; }
      if (a > b) i += k + 1; else j += k + 1;
      if (i === j) j++;
      k = 0;
    }
    const p = Math.min(i, j), out = new Uint8Array(n);
    out.set(s.subarray(p)); out.set(s.subarray(0, p), n - p);
    return out;
  };
  const sums = genome.contigs.map(c => {
    const s = genome.seq.subarray(c.start, c.start + c.length);
    return [sha256(least(s)), sha256(least(reverseComplement(s)))].sort()[0];
  });
  return sha256(new TextEncoder().encode(sums.sort().join('\n')));
}
