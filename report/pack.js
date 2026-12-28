// pack.js - reads the long lists back that report.cpp wrote into the report ("data-detail").
//
// A column of numbers is stored as base64 of 32-bit integers, low byte first; -1 = no value.
// Bases need 2 bits each. Unknown letters and walls are stored as a list of runs: start, length, code, start, ...

function fromBase64(text) {
  const s = atob(text), out = new Uint8Array(s.length);
  for (let i = 0; i < s.length; i++) out[i] = s.charCodeAt(i);
  return out;
}
const unpackInts = text => new Int32Array(fromBase64(text).buffer);

function unpackSequence({ length, bits, runs }) {
  const packed = fromBase64(bits), seq = new Uint8Array(length);
  for (let i = 0; i < length; i++) seq[i] = packed[i >> 2] >> (i & 3) * 2 & 3;
  for (let r = 0; r < runs.length; r += 3) seq.fill(runs[r + 2], runs[r], runs[r] + runs[r + 1]);
  return seq;
}

// These numbers of reads are medians. They can end in .5, so they are stored doubled.
const DOUBLED = ['readAOwn', 'readAOther', 'readBOwn', 'readBOther'];

// Columns -> a list of objects. A column that has no value at all is not stored, and then the objects do not have it.
function unpackRows(columns, count) {
  const arrays = Object.entries(columns).map(([field, text]) => {
    const values = unpackInts(text);
    return [field, DOUBLED.includes(field) ? Array.from(values, v => (v < 0 ? v : v / 2)) : values];
  });
  return Array.from({ length: count }, (_, i) => { const row = {}; for (const [field, values] of arrays) row[field] = values[i]; return row; });
}

function unpackDetail(packed) {
  return {
    three: packed.three ? Object.fromEntries(['A', 'B', 'C', 'all'].map(name => [name, unpackInts(packed.three[name] ?? '')])) : null,   // see trio() in core.js
    genomes: packed.genomes.map(g => ({ label: g.label, contigs: g.contigs, seq: unpackSequence(g.sequence) })),
    orfs: packed.orfs.map(columns => unpackRows(columns, columns.start ? unpackInts(columns.start).length : 0)),
    pairs: Object.fromEntries(Object.entries(packed.pairs).map(([name, p]) => [name, {
      variants: unpackRows(p.variants, p.count), blocks: unpackRows(p.blocks, p.blockCount), segments: p.segments,
      proteins: p.proteins.map(([a, b, identity, coverage]) => ({ a, b, identity, coverage })) }])),
  };
}
