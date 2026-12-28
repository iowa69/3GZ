// base.js - the constants and small functions that the report needs from the engine.
// The settings, limits and sources are written into the report by C++. They are not repeated here.

const readData = id => JSON.parse(document.getElementById(id).textContent);
const { program: PROGRAM, fullName: FULL_NAME, version: VERSION, settings: settingList, limits: limitList, sources: sourceList } = readData('data-settings');
const AUTHOR = 'Giovanni Lorenzin, IOWA-BioTech';
const byName = (list, shape) => Object.fromEntries(list.map(entry => [entry.name, shape(entry)]));
const SETTINGS = byName(settingList, e => e);              // { k: { value, origin, why, source }, ... }
const S = byName(settingList, e => e.value);               // { k: 21, ... }
const LIMITS = byName(limitList, e => e);                  // { speciesAni: { value, text, source, critic }, ... }
const SOURCES = byName(sourceList, e => [e.citation, e.doi]);

// The codes of the engine. The order is the same as in engine.hpp.
const SNP = 0, INS = 1, DEL = 2;
const TYPE_NAME = ['SNP', 'INS', 'DEL'];
const ZONE = { repeat: 1, contig_end: 2, homopolymer: 4, cluster: 8, assembly_gap: 16 };
const EFFECT = ['outside ORFs', 'synonymous', 'missense', 'stop gained', 'stop lost', 'start codon', 'frameshift', 'in-frame indel', 'gene cut or lost', 'unknown'];
const VERDICT = ['not tested', 'supported', 'contradicted', 'mixed', 'unclear'];
const AMINO = 'ARNDCQEGHILKMFPSTWYV*X';
const AMINO3 = { A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly', H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser', T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', '*': 'stop', X: 'unknown' };
const aminoName = code => (code >= 0 ? AMINO3[AMINO[code]] : '-');       // the number that the engine writes for an amino acid; -1 = there is no codon
const BASES = 'ACGTN|';                                    // N = unknown letter, | = wall between two contigs

const zoneText = zone => Object.keys(ZONE).filter(name => zone & ZONE[name]).join(',') || 'clear';

// "2026-12-28 12:03" -> "28 December 2026 at 12:03". Written by hand, so every computer prints the same text.
const MONTHS = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December'];
const longDate = made => { const m = /^(\d+)-(\d+)-(\d+) (.+)$/.exec(made); return m ? `${Number(m[3])} ${MONTHS[m[2] - 1]} ${m[1]} at ${m[4]}` : made; };

// ----- numbers: the same functions as in core.cpp, because browsers differ in the last digits of Math.log and Math.exp

// Natural logarithm. x = m * 2^e with m in [0.7, 1.4], then ln(m) = 2 * atanh((m-1)/(m+1)).
function ln(x) {
  if (!(x > 0)) return x === 0 ? -Infinity : NaN;
  if (x === Infinity) return Infinity;
  let e = 0;
  while (x > 1.4142135623730951) { x /= 2; e++; }
  while (x < 0.7071067811865476) { x *= 2; e--; }
  const t = (x - 1) / (x + 1), t2 = t * t;
  let sum = 0;
  for (let n = 41; n >= 1; n -= 2) sum = sum * t2 + 1 / n;
  return 2 * t * sum + e * 0.6931471805599453;
}

// Exponential function: halve x until it is small, use the Taylor series, square the result back.
function exp(x) {
  if (x < -700) return 0;
  let halvings = 0;
  while (x > 0.5 || x < -0.5) { x /= 2; halvings++; }
  let term = 1, sum = 1;
  for (let n = 1; n <= 20; n++) { term = term * x / n; sum += term; }
  while (halvings-- > 0) sum *= sum;
  return sum;
}
const log10 = x => ln(x) / 2.302585092994046;
const power = (x, y) => (x === 0 ? 0 : exp(y * ln(x)));

// ----- sequence and positions

const letters = (seq, from, to) => { let s = ''; for (let i = from; i < to; i++) s += BASES[seq[i]]; return s; };

function reverseComplement(seq) {
  const out = new Uint8Array(seq.length);
  for (let i = 0, j = seq.length - 1; j >= 0; i++, j--) out[i] = seq[j] < 4 ? 3 - seq[j] : seq[j];
  return out;
}

// Sequences as FASTA, 60 letters in each line. records = [[name, letters], ...]. No "|" in a name: some tools read it as a sign of their own.
const fastaText = records => records.map(([name, s]) => `>${name.replace(/[|\s]+/g, ' ').trim()}\n${s.replace(/.{1,60}/g, '$&\n')}`).join('');

// The contig that holds array position p (binary search).
function contigAt(genome, p) {
  let lo = 0, hi = genome.contigs.length - 1;
  while (lo < hi) { const mid = lo + hi + 1 >> 1; if (genome.contigs[mid].start <= p) lo = mid; else hi = mid - 1; }
  return lo;
}

// Array position -> [contig name, position in the contig, counted from 1]
const place = (genome, p) => { const c = genome.contigs[contigAt(genome, Math.max(p, genome.contigs[0].start))]; return [c.name, p - c.start + 1]; };

// ----- the lists as tab-separated text (TSV), for the "Save" buttons. The same text as tables.cpp writes.

// The two alleles on the strand of the first genome, for example ['A', 'G'] or ['-', 'ACC'].
function variantAlleles(v, genomeA, genomeB, strand) {
  if (v.type === SNP) return [BASES[v.ref], BASES[v.alt]];
  if (v.type === DEL) return [letters(genomeA.seq, v.a, v.a + v.length), '-'];
  const inserted = genomeB.seq.slice(v.b, v.b + v.length);
  return ['-', letters(strand ? reverseComplement(inserted) : inserted, 0, v.length)];
}

// genesA = the predicted genes of the first genome
function variantsTsv(name, pair, genomeA, genomeB, genesA) {
  const rows = ['pair\ta_contig\ta_pos\ttype\tref\talt\tlength\tb_contig\tb_pos\tstrand\tzone\ta_pos_last\torf\teffect\treads_a\treads_b'
    + '\tcodon\taa_from\taa_to\tprotein_length\treads_a_own\treads_a_other\treads_b_own\treads_b_other'];
  const reads = n => (n === undefined || n < 0 ? '-' : n);
  for (const v of pair.variants) {
    const strand = pair.blocks[v.block].strand, [contigA, posA] = place(genomeA, v.a), [contigB, posB] = place(genomeB, v.b);
    rows.push([name, contigA, posA, TYPE_NAME[v.type], ...variantAlleles(v, genomeA, genomeB, strand), v.length, contigB, posB, strand ? '-' : '+', zoneText(v.zone),
      posA + v.last - v.a, v.orf >= 0 ? v.orf + 1 : '-', EFFECT[v.effect], VERDICT[v.readA > 0 ? v.readA : 0], VERDICT[v.readB > 0 ? v.readB : 0],
      v.codon > 0 ? v.codon : '-', aminoName(v.aaFrom), aminoName(v.aaTo), v.orf >= 0 ? (genesA[v.orf].end - genesA[v.orf].start) / 3 - 1 : '-', reads(v.readAOwn), reads(v.readAOther), reads(v.readBOwn), reads(v.readBOther)].join('\t'));
  }
  return rows.join('\n') + '\n';
}

function blocksTsv(name, pair, genomeA, genomeB) {
  const other = !pair.blocks.length || pair.blocks[0].otherContig !== undefined;        // moved to another contig
  const rows = [`pair\tblock\ta_contig\ta_start\ta_end\tb_contig\tb_start\tb_end\tstrand\tmatches\tmismatches\tinverted\tmoved${other ? '\tother_contig' : ''}`];
  pair.blocks.forEach((x, i) => {
    const [contigA, startA] = place(genomeA, x.a), [contigB, startB] = place(genomeB, x.forwardB);
    rows.push([name, i + 1, contigA, startA, startA + x.lengthA - 1, contigB, startB, startB + x.lengthB - 1, x.strand ? '-' : '+', x.matches, x.mismatches, x.inverted ? 'yes' : 'no', x.moved ? 'yes' : 'no', ...(other ? [x.otherContig ? 'yes' : 'no'] : [])].join('\t'));
  });
  return rows.join('\n') + '\n';
}

function segmentsTsv(name, pair, genomeA, genomeB) {
  const rows = ['pair\tgenome\tcontig\tstart\tend\tlength\tkind\tkmers_in_other_genome\trepeated'];
  pair.segments.forEach((list, side) => {
    const genome = side ? genomeB : genomeA;
    for (const s of list) {
      const [contig, start] = place(genome, s.start);
      rows.push([name, genome.label, contig, start, start + s.length - 1, s.length, s.kind, s.elsewhere === null ? '-' : s.elsewhere.toFixed(3), s.repeated.toFixed(3)].join('\t'));
    }
  });
  return rows.join('\n') + '\n';
}
