// pack.js - stores the lists inside the saved report, and reads them back.
// Bases need 2 bits each. Unknown letters and walls are stored as separate lists of runs.

function toBase64(bytes) {
  let s = '';
  for (let i = 0; i < bytes.length; i += 32766) s += btoa(String.fromCharCode(...bytes.subarray(i, i + 32766)));
  return s;
}
function fromBase64(text) {
  const s = atob(text), out = new Uint8Array(s.length);
  for (let i = 0; i < s.length; i++) out[i] = s.charCodeAt(i);
  return out;
}

const packInts = values => toBase64(new Uint8Array(Int32Array.from(values, v => v ?? -1).buffer));
const unpackInts = text => new Int32Array(fromBase64(text).buffer);

function packSequence(seq) {
  const bits = new Uint8Array(Math.ceil(seq.length / 4)), runs = [];
  for (let i = 0; i < seq.length; i++) {
    if (seq[i] < 4) { bits[i >> 2] |= seq[i] << (i & 3) * 2; continue; }
    let j = i;
    while (j < seq.length && seq[j] === seq[i]) j++;
    runs.push(i, j - i, seq[i]);
    i = j - 1;
  }
  return { length: seq.length, bits: toBase64(bits), runs };
}
function unpackSequence({ length, bits, runs }) {
  const packed = fromBase64(bits), seq = new Uint8Array(length);
  for (let i = 0; i < length; i++) seq[i] = packed[i >> 2] >> (i & 3) * 2 & 3;
  for (let r = 0; r < runs.length; r += 3) seq.fill(runs[r + 2], runs[r], runs[r] + runs[r + 1]);
  return seq;
}

const VARIANT_FIELDS = ['type', 'block', 'a', 'b', 'length', 'ref', 'alt', 'last', 'zone', 'orf', 'effect', 'aaFrom', 'aaTo', 'codon', 'readA', 'readB', 'readAOwn', 'readAOther', 'readBOwn', 'readBOther'];
const BLOCK_FIELDS = ['strand', 'a', 'b', 'lengthA', 'lengthB', 'forwardB', 'contigA', 'contigB', 'matches', 'mismatches', 'inverted', 'moved'];

function packDetail(detail) {
  const columns = (list, fields) => Object.fromEntries(fields.filter(f => list.some(v => v[f] !== undefined && v[f] !== null)).map(f => [f, packInts(list.map(v => (v[f] === undefined ? null : Number(v[f]))))]));
  return {
    genomes: detail.genomes.map(g => ({ label: g.label, contigs: g.contigs.map(c => ({ name: c.name, start: c.start, length: c.length })), sequence: packSequence(g.seq) })),
    orfs: detail.orfs.map(list => columns(list, ['strand', 'start', 'end'])),
    pairs: Object.fromEntries(Object.entries(detail.pairs).map(([name, p]) => [name, {
      count: p.variants.length, variants: columns(p.variants, VARIANT_FIELDS), blockCount: p.blocks.length, blocks: columns(p.blocks, BLOCK_FIELDS),
      segments: p.segments, proteins: p.proteins.map(q => [q.a, q.b, Math.round(q.identity * 100) / 100, Math.round(q.coverage * 10) / 10]) }])),
  };
}

function unpackDetail(packed) {
  const rows = (columns, count) => {
    const arrays = Object.entries(columns).map(([f, t]) => [f, unpackInts(t)]);
    return Array.from({ length: count }, (_, i) => { const v = {}; for (const [f, a] of arrays) v[f] = a[i]; return v; });
  };
  const lengthOf = columns => { const first = Object.values(columns)[0]; return first ? unpackInts(first).length : 0; };
  return {
    genomes: packed.genomes.map(g => ({ ...g, seq: unpackSequence(g.sequence) })),
    orfs: packed.orfs.map(c => rows(c, lengthOf(c))),
    pairs: Object.fromEntries(Object.entries(packed.pairs).map(([name, p]) => [name, {
      variants: rows(p.variants, p.count), blocks: rows(p.blocks, p.blockCount), segments: p.segments,
      proteins: p.proteins.map(([a, b, identity, coverage]) => ({ a, b, identity, coverage })) }])),
  };
}
