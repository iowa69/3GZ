// report.js - builds the report from the results.
//
// Part 1 (this part): summaries that the report calculates itself from the sequences and the lists.
// Each formula is also written in a Method box of the report. Part 2 (renderReport) shows them.

const sumOf = list => { let s = 0; for (const v of list) s += v; return s; };
const middle = sorted => { const n = sorted.length; return n ? (sorted[(n - 1) >> 1] + sorted[n >> 1]) / 2 : null; };   // median of a sorted list

// GC skew of the longest contig. The cumulative skew adds 1 for each G and takes away 1 for each C. We also take away
// the mean slope of this line. Then it ends where it began, and it does not matter at which base a circular genome starts.
const SKEW = { shortest: 500000, chance: 5, apart: 0.35 };    // when we trust the skew: contig length, range against chance, distance of the two points (our choice)
function skewOf(genome, size) {
  const c = genome.contigs.reduce((m, q) => (q.length > m.length ? q : m)), seq = genome.seq, n = c.length, windows = [];
  let g = 0, total = 0;
  for (let p = c.start; p < c.start + n; p++) { if (seq[p] === 2) g++; else if (seq[p] === 1) total++; }
  const gc = g + total, slope = g - total;                 // G - C of the whole contig
  let walk = 0, low = { p: c.start, v: Infinity }, high = { p: c.start, v: -Infinity };
  for (let from = 0; from < n; from += size) {
    const to = Math.min(n, from + size);
    let up = 0, down = 0;
    for (let i = from; i < to; i++) {
      const x = seq[c.start + i];
      if (x === 2) { walk++; up++; } else if (x === 1) { walk--; down++; }
      const v = walk * n - slope * (i + 1);                // n times the value, so that all numbers are whole
      if (v < low.v) low = { p: c.start + i, v }; if (v > high.v) high = { p: c.start + i, v };
    }
    windows.push({ from: c.start + from, to: c.start + to, skew: up + down ? (up - down) / (up + down) : 0, sum: walk - slope * to / n });
  }
  low.v /= n; high.v /= n;
  const apart = Math.abs(high.p - low.p) / n, range = high.v - low.v;
  // If chance alone placed G and C, the range would be about 1.25 x sqrt(G + C) (the range of a random walk that returns to 0).
  return { contig: c, windows, low, high, gc, range, chance: range / (1.2533 * Math.sqrt(gc)), apart: Math.min(apart, 1 - apart),
    long: n >= SKEW.shortest, clear: n >= SKEW.shortest && range >= SKEW.chance * 1.2533 * Math.sqrt(gc) && Math.min(apart, 1 - apart) >= SKEW.apart };
}

// Genes: part of the genome that they cover, their lengths, and their direction against the replication fork.
function geneStats(genome, orfs, skew) {
  const inGene = new Uint8Array(genome.seq.length), lengths = orfs.map(o => (o.end - o.start) / 3 - 1).sort((a, b) => a - b);
  for (const o of orfs) inGene.fill(1, o.start, o.end);
  let leading = 0, counted = 0;
  if (skew.clear) {
    const { start, length } = skew.contig, turn = p => (p - skew.low.p + length) % length, half = turn(skew.high.p);
    for (const o of orfs) {
      if (o.start < start || o.start >= start + length) continue;
      counted++;
      if ((turn(o.start) < half) === (o.strand === 0)) leading++;       // right arm and + strand, or left arm and - strand
    }
  }
  return { inGene, covered: sumOf(inGene), lengths, mean: lengths.length ? sumOf(lengths) / lengths.length : null, median: middle(lengths), longest: lengths.length ? lengths[lengths.length - 1] : null,
    forward: orfs.filter(o => o.strand === 0).length, leading, counted };
}

// Contigs from long to short. nx(50) = N50: contigs of this length or longer hold 50% of the assembly.
function contigStats(genome) {
  const lengths = genome.contigs.map(c => c.length).sort((a, b) => b - a), total = sumOf(lengths), steps = [];
  let sum = 0;
  lengths.forEach((v, i) => { sum += v; steps.push({ share: sum / total, length: v, count: i + 1 }); });
  return { lengths, total, steps, at: x => steps.find(q => q.share * 100 >= x - 1e-9) };
}

// z-scores of the 256 words of 4 bases, on both strands (Teeling et al. 2004). The same formula as in the engine.
function tetraScores(seq) {
  const n4 = new Float64Array(256), n3 = new Float64Array(64), n2 = new Float64Array(16), flip = (w, n) => { let r = 0; for (let i = 0; i < n; i++) { r = r << 2 | 3 - (w & 3); w >>= 2; } return r; };
  let word = 0, run = 0;
  for (let i = 0; i < seq.length; i++) {
    if (seq[i] > 3) { run = 0; continue; }
    word = (word << 2 | seq[i]) & 255;
    if (++run >= 4) n4[word]++;
    if (run >= 3) n3[word & 63]++;
    if (run >= 2) n2[word & 15]++;
  }
  const both = (n, size) => n.map((v, w) => v + n[flip(w, size)]), b4 = both(n4, 4), b3 = both(n3, 3), b2 = both(n2, 2);
  return Array.from(b4, (seen, w) => {
    const l = b3[w >> 2], r = b3[w & 63], m = b2[w >> 2 & 15], expected = m ? l * r / m : 0, variance = m ? expected * (m - l) * (m - r) / (m * m) : 0;
    return { w, twin: flip(w, 4), z: variance > 0 ? (seen - expected) / Math.sqrt(variance) : 0 };
  }).filter(q => q.w <= q.twin);                          // a word and its reverse complement have the same score
}
const tetraName = w => [6, 4, 2, 0].map(k => 'ACGT'[w >> k & 3]).join('');

// Visits all columns of the alignment that have a base in both genomes, as runs without a gap.
// b counts along the strand of the block. indels = the insertions and deletions of each block, in order.
function eachRun(d, indels, visit) {
  d.blocks.forEach((block, index) => {
    let a = block.a, b = block.b;
    for (const v of indels.get(index) || []) {
      const stop = v.type === INS ? v.a + 1 : v.a;
      if (stop > a) visit(a, b, stop - a, block);
      b += stop - a; a = stop;
      if (v.type === INS) b += v.length; else a += v.length;
    }
    const end = block.a + block.lengthA;
    if (end > a) visit(a, b, end - a, block);
  });
}
// 1 = this base has a partner, 3 = a partner, but one of the two letters is unknown (N), 0 = no partner
function alignedMasks(A, B, d, indels) {
  const a = new Uint8Array(A.seq.length), b = new Uint8Array(B.seq.length), last = B.seq.length - 1;
  eachRun(d, indels, (pa, pb, n, block) => {
    a.fill(1, pa, pa + n);
    const from = block.strand ? last - pb - n + 1 : pb;
    b.fill(1, from, from + n);
    for (let i = 0; i < n; i++) { const q = block.strand ? last - pb - i : pb + i; if (A.seq[pa + i] > 3 || B.seq[q] > 3) a[pa + i] = b[q] = 3; }
  });
  return { a, b };
}

// Are the SNPs spread by chance? windows: SNPs and aligned bases of each window (500 aligned bases or more).
function spreadOf(windows) {
  const x = [], n = [];
  windows.aligned.forEach((v, i) => { if (v >= 500) { x.push(windows.snps[i]); n.push(v); } });
  const total = sumOf(x), bases = sumOf(n), rate = bases ? total / bases : 0;
  if (!x.length) return { count: 0, total: 0, rate: 0, testable: false };
  let chi = 0;
  if (rate) x.forEach((v, i) => { const e = rate * n[i]; chi += (v - e) * (v - e) / e; });
  const sorted = [...x].sort((a, b) => b - a), half = (() => { let s = 0, k = 0; while (s * 2 < total) s += sorted[k++]; return k; })();
  const testable = total >= 20 && x.length >= 20;          // fewer SNPs or windows cannot show a pattern (our choice)
  return { count: x.length, total, rate, mean: total / x.length, none: x.filter(v => v === 0).length, half, sorted, n, testable, most: sorted[0],
    index: x.length > 1 && rate ? chi / (x.length - 1) : null, noise: x.length > 1 && total ? 2 * Math.sqrt(2 / (x.length - 1)) + 2 / total : null };
}
// How many windows would have 0, 1, 2 ... SNPs if chance alone placed them (Poisson)? The last number is "limit or more".
function poissonWindows(spread, limit) {
  const out = new Array(limit + 1).fill(0), sizes = new Map();
  for (const v of spread.n) sizes.set(v, (sizes.get(v) || 0) + 1);
  for (const [bases, windows] of sizes) {
    const mean = spread.rate * bases;
    let term = exp(-mean), rest = 1;
    for (let k = 0; k < limit; k++) { out[k] += windows * term; rest -= term; term *= mean / (k + 1); }
    out[limit] += windows * Math.max(0, rest);
  }
  return out;
}

// Distance from each SNP to the next one in the same block, and the longest stretch without any difference.
function gapsOf(d) {
  const gaps = [], free = { length: 0, a: null };
  let block = -1, snp = -1, from = 0;
  const stretch = to => { if (to - from > free.length) { free.length = to - from; free.a = from; } };
  const close = () => { if (block >= 0) stretch(d.blocks[block].a + d.blocks[block].lengthA); };
  const seen = new Set();
  for (const v of d.variants) {
    if (v.block !== block) { close(); block = v.block; seen.add(block); snp = -1; from = d.blocks[block].a; }
    stretch(v.type === INS ? v.a + 1 : v.a);
    from = v.type === DEL ? v.a + v.length : v.a + 1;
    if (v.type === SNP) { if (snp >= 0) gaps.push(v.a - snp); snp = v.a; }
  }
  close();
  d.blocks.forEach((x, i) => { if (!seen.has(i)) { from = x.a; stretch(x.a + x.lengthA); } });
  return { gaps: gaps.sort((a, b) => a - b), free };
}

// Blocks from long to short: how many of them hold 50% and 90% of the aligned bases of the first genome?
function blockStats(blocks) {
  const lengths = blocks.map(v => v.lengthA).sort((a, b) => b - a), total = sumOf(lengths), sums = [];
  let sum = 0;
  for (const v of lengths) sums.push(sum += v);
  const need = share => sums.findIndex(v => v >= share * total - 1e-6) + 1;
  return { lengths, total, sums, half: need(0.5), most: need(0.9) };
}

// The part of the 21-mers of each piece that occurs in a genome this many times or more. pieces = [{ seq, start, length }]
function foundIn(pieces, seq, times = 1) {
  const M = 1 << 2 * S.k - 32, bits = Math.max(8, Math.ceil(Math.log2(2 * sumOf(pieces.map(q => q.length)) + 2))), size = 1 << bits;
  const hi = new Uint16Array(size), lo = new Uint32Array(size), state = new Uint8Array(size);        // state: 1 = word of a piece, 1 + n = seen n times in seq
  const words = (s, from, to, visit) => {
    let fh = 0, fl = 0, rh = 0, rl = 0, run = 0;
    for (let i = from; i < to; i++) {
      const c = s[i];
      if (c > 3) { run = 0; continue; }
      fh = (fh << 2 | fl >>> 30) & M - 1; fl = (fl << 2 | c) >>> 0;
      rl = (rl >>> 2 | (rh & 3) << 30) >>> 0; rh = rh >>> 2 | 3 - c << 2 * S.k - 34;
      if (++run >= S.k) { if (fh < rh || (fh === rh && fl <= rl)) visit(fh, fl); else visit(rh, rl); }
    }
  };
  const slot = (h, l) => { let x = Math.imul(l ^ Math.imul(h, 0x9E3779B1), 0x85EBCA6B); x ^= x >>> 15; x = Math.imul(x, 0xC2B2AE35); x = (x ^ x >>> 13) & size - 1; while (state[x] && (hi[x] !== h || lo[x] !== l)) x = x + 1 & size - 1; return x; };
  for (const q of pieces) words(q.seq, q.start, q.start + q.length, (h, l) => { const x = slot(h, l); state[x] = 1; hi[x] = h; lo[x] = l; });
  words(seq, 0, seq.length, (h, l) => { const x = slot(h, l); if (state[x] && state[x] <= times) state[x]++; });
  return pieces.map(q => { let n = 0, found = 0; words(q.seq, q.start, q.start + q.length, (h, l) => { n++; if (state[slot(h, l)] > times) found++; }); return n ? found / n : null; });
}

// The six kinds of SNP that do not depend on the strand: a C on one strand is a G on the other.
const CLASSES = [['C', 'T'], ['T', 'C'], ['C', 'A'], ['C', 'G'], ['T', 'A'], ['T', 'G']].map(([from, to]) => {
  const at = (x, y) => 'ACGT'.indexOf(x) * 4 + 'ACGT'.indexOf(y), pairOf = { A: 'T', C: 'G', G: 'C', T: 'A' };
  return { from: `${from}:${pairOf[from]}`, to: `${to}:${pairOf[to]}`, cells: [at(from, to), at(pairOf[from], pairOf[to])], transition: (from === 'C' && to === 'T') || (from === 'T' && to === 'C') };
});

// Genetic code 11, codons in the order AAA AAC AAG AAT ACA ... TTT
const CODE = 'KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF';
// If each of the 9 possible changes of a codon were equally likely: which part keeps the amino acid?
function silentShare(seq, orfs) {
  const count = new Float64Array(64);
  for (const o of orfs) for (let p = o.start + (o.strand ? 0 : 3); p < o.end - (o.strand ? 3 : 0); p += 3) {      // without the start codon
    const x = seq[p], y = seq[p + 1], z = seq[p + 2];
    if (x < 4 && y < 4 && z < 4) count[o.strand ? 3 - z << 4 | 3 - y << 2 | 3 - x : x << 4 | y << 2 | z]++;
  }
  let silent = 0, all = 0;
  count.forEach((n, w) => { for (const shift of [0, 2, 4]) for (let q = 1; q < 4; q++) { all += n; if (CODE[w ^ q << shift] === CODE[w]) silent += n; } });
  return all ? silent / all : null;
}

// Three genomes: groups of proteins that are linked by reciprocal best hits, and the genomes that each group is in.
function familiesOf(counts, pairs) {
  const start = counts.map((n, i) => sumOf(counts.slice(0, i))), total = sumOf(counts), parent = Int32Array.from({ length: total }, (_, i) => i);
  const root = i => { while (parent[i] !== i) { parent[i] = parent[parent[i]]; i = parent[i]; } return i; };
  for (const [name, list] of Object.entries(pairs)) for (const q of list) {
    const x = root(start['ABC'.indexOf(name[0])] + q.a), y = root(start['ABC'.indexOf(name[1])] + q.b);
    if (x !== y) parent[Math.max(x, y)] = Math.min(x, y);
  }
  const member = new Uint8Array(total), out = {};
  counts.forEach((n, g) => { for (let i = 0; i < n; i++) member[root(start[g] + i)] |= 1 << g; });
  for (const key of ['A', 'B', 'C', 'AB', 'AC', 'BC', 'ABC']) out[key] = 0;
  for (const m of member) if (m) out['ABC'.split('').filter((_, g) => m >> g & 1).join('')]++;
  return out;
}

// Three genomes: at which bases of A is one genome alone different? The same rule as in the engine.
function privateSites(dAB, dAC, maskAB, maskAC) {
  const other = new Map(), out = { A: [], B: [], C: [], all: [] };
  for (const v of dAC.variants) if (v.type === SNP) other.set(v.a, v.alt);
  for (const v of dAB.variants) {
    if (v.type !== SNP || maskAB[v.a] !== 1 || maskAC[v.a] !== 1) continue;
    const c = other.get(v.a);
    (c === undefined ? out.B : c === v.alt ? out.A : out.all).push(v.a);
    other.delete(v.a);
  }
  for (const p of other.keys()) if (maskAB[p] === 1 && maskAC[p] === 1) out.C.push(p);
  return out;
}

const IS_SIZE = [700, 2500];                               // usual size of an insertion sequence (Mahillon & Chandler 1998)
const cutText = (t, n) => (t.length > n ? t.slice(0, n - 1) + '…' : t);   // names come from the files and can be very long

// ===== Part 2: the report itself =====

function renderReport(root, results, detail) {
  const G = results.genomes, pairNames = Object.keys(results.pairs), three = G.length === 3;
  const state = { pair: pairNames[0], focus: 0, open: false };
  const genome = label => G['ABC'.indexOf(label)], seqOf = label => detail.genomes['ABC'.indexOf(label)], orfsOf = label => detail.orfs['ABC'.indexOf(label)];
  const badge = label => `<b class="badge g${label}">${label}</b>`;
  const shortName = label => { const t = genome(label).title.replace(/^\S+\s+/, '').replace(/,?\s*(complete (genome|sequence)|whole genome shotgun sequence|chromosome)\b/gi, '').replace(/,\s*$/, '').trim(); return cutText(t || genome(label).file, 90); };
  const P = () => results.pairs[state.pair], D = () => detail.pairs[state.pair];
  const context = more => ({ A: P().first, B: P().second, p: P(), n3: three, bpPerPixel: num(genome(P().first).length / 1000), ...more });

  // ----- summaries, each one calculated once, when a part of the report needs it -----
  const memo = new Map();
  const once = (key, make) => { if (!memo.has(key)) memo.set(key, make()); return memo.get(key); };
  const skew = l => once('skew ' + l, () => skewOf(seqOf(l), genome(l).gcWindow));
  const genes = l => once('genes ' + l, () => geneStats(seqOf(l), orfsOf(l), skew(l)));
  const contigs = l => once('contigs ' + l, () => contigStats(seqOf(l)));
  const tetra = l => once('tetra ' + l, () => tetraScores(seqOf(l).seq));
  const silent = l => once('silent ' + l, () => silentShare(seqOf(l).seq, orfsOf(l)));
  const byStart = l => once('order ' + l, () => orfsOf(l).map((o, i) => ({ i, start: o.start, end: o.end })).sort((x, y) => x.start - y.start));
  const longestGene = l => once('longest ' + l, () => orfsOf(l).reduce((m, o) => Math.max(m, o.end - o.start), 0));
  const spread = (k = state.pair) => once('spread ' + k, () => spreadOf(results.pairs[k].windows));
  const gaps = (k = state.pair) => once('gaps ' + k, () => gapsOf(detail.pairs[k]));
  const blocks = (k = state.pair) => once('blocks ' + k, () => blockStats(detail.pairs[k].blocks));
  const indelsOf = (k = state.pair) => once('indels ' + k, () => { const m = new Map(); for (const v of detail.pairs[k].variants) if (v.type !== SNP) { if (!m.has(v.block)) m.set(v.block, []); m.get(v.block).push(v); } return m; });
  const masks = (k = state.pair) => once('masks ' + k, () => alignedMasks(seqOf(k[0]), seqOf(k[1]), detail.pairs[k], indelsOf(k)));
  const trio = () => once('trio', () => privateSites(detail.pairs.AB, detail.pairs.AC, masks('AB').a, masks('AC').a));
  const families = () => once('families', () => familiesOf(detail.orfs.map(o => o.length), Object.fromEntries(pairNames.map(k => [k, detail.pairs[k].proteins]))));
  // Genes of genome l that overlap [from, to). part = the smallest part of the gene that must be inside.
  function genesIn(l, from, to, part = 0) {
    const list = byStart(l), out = [];
    let lo = 0, hi = list.length;
    while (lo < hi) { const mid = lo + hi >> 1; if (list[mid].start < from - longestGene(l)) lo = mid + 1; else hi = mid; }
    for (; lo < list.length && list[lo].start < to; lo++) { const g = list[lo], inside = Math.min(to, g.end) - Math.max(from, g.start); if (inside > 0 && inside >= part * (g.end - g.start)) out.push(g.i); }
    return out;
  }
  const geneNames = list => (list.length ? `${list.slice(0, 3).map(i => num(i + 1)).join(', ')}${list.length > 3 ? ` and ${num(list.length - 3)} more` : ''}` : 'none');
  const gcOf = (l, from, length) => { const s = seqOf(l).seq; let gc = 0, n = 0; for (let p = from; p < from + length; p++) if (s[p] < 4) { n++; if (s[p] === 1 || s[p] === 2) gc++; } return n ? 100 * gc / n : null; };

  // SNPs and indels of each predicted gene of the first genome, the codon positions, and the reading frame.
  const changes = (k = state.pair) => once('changes ' + k, () => {
    const orfs = orfsOf(k[0]), per = new Map(), codon = [0, 0, 0], frame = { inside: [0, 0], outside: [0, 0] }, broken = [], brokenIn = new Set();
    for (const v of detail.pairs[k].variants) {
      if (v.type !== SNP && v.effect !== 8 && (v.orf >= 0 || v.effect === 0)) frame[v.orf >= 0 ? 'inside' : 'outside'][v.length % 3 ? 1 : 0]++;
      if (v.orf < 0) continue;
      if (!per.has(v.orf)) per.set(v.orf, { i: v.orf, snps: 0, missense: 0, silent: 0, indels: 0 });
      const g = per.get(v.orf), o = orfs[v.orf];
      if (v.type === SNP) { g.snps++; codon[(o.strand ? o.end - 1 - v.a : v.a - o.start) % 3]++; if (v.effect === 2) g.missense++; if (v.effect === 1) g.silent++; } else g.indels++;
      if (v.effect === 3 || v.effect === 4 || v.effect === 6 || v.effect === 8) { broken.push(v); if (v.effect !== 4) brokenIn.add(v.orf); }
    }
    return { per, codon, frame, broken, brokenGenes: brokenIn.size };
  });
  const changedGenes = (k = state.pair) => once('changed ' + k, () => [...changes(k).per.values()].map(g => { const o = orfsOf(k[0])[g.i], length = o.end - o.start; return { ...g, start: o.start, strand: o.strand, length, rate: 1000 * (g.snps + g.indels) / length }; }).sort((x, y) => y.rate - x.rate || x.i - y.i));
  // SNPs for 1,000 aligned bases, inside and outside of predicted genes of the first genome
  const inside = (k = state.pair) => once('inside ' + k, () => {
    const mask = masks(k).a, gene = genes(k[0]).inGene, snps = sumOf(changes(k).codon);
    let inBases = 0, outBases = 0;
    for (let p = 0; p < mask.length; p++) if (mask[p] === 1) { if (gene[p]) inBases++; else outBases++; }
    const outSnps = results.pairs[k].snps - snps;
    const inRate = inBases ? 1000 * snps / inBases : 0, outRate = outBases ? 1000 * outSnps / outBases : 0, s = spread(k);
    // SNPs in clusters are not independent, so the standard error grows with the square root of the index of dispersion
    const error = inBases && outBases ? 1000 * Math.sqrt(Math.max(1, s.index || 1) * (snps / (inBases * inBases) + outSnps / (outBases * outBases))) : 0;
    return { inBases, outBases, inSnps: snps, outSnps, inRate, outRate, error, clear: s.testable && Math.abs(inRate - outRate) > 2 * error, digits: Math.max(inRate, outRate) < 0.1 ? 4 : 2 };
  });
  // Predicted proteins without a partner. lost = the DNA of the gene does not align either (less than half of it).
  const alone = (side, k = state.pair) => once(`alone ${side} ${k}`, () => {
    const used = new Set(detail.pairs[k].proteins.map(q => (side ? q.b : q.a))), mask = side ? masks(k).b : masks(k).a, list = [];
    orfsOf(k[side]).forEach((o, i) => { if (used.has(i)) return; let n = 0; for (let p = o.start; p < o.end; p++) if (mask[p]) n++; list.push({ i, ...o, aa: (o.end - o.start) / 3 - 1, aligned: n / (o.end - o.start) }); });
    return { list: list.sort((x, y) => y.aa - x.aa || x.i - y.i), lost: list.filter(o => o.aligned < 0.5).length };
  });
  // The six classes of SNPs, with the number of aligned base pairs of this type in the first genome
  const classes = (k = state.pair) => once('classes ' + k, () => {
    const mask = masks(k).a, seq = seqOf(k[0]).seq, sites = [0, 0, 0, 0];
    for (let p = 0; p < mask.length; p++) if (mask[p] === 1) sites[seq[p]]++;
    return CLASSES.map(q => { const n = q.from === 'C:G' ? sites[1] + sites[2] : sites[0] + sites[3], count = q.cells.reduce((s, i) => s + results.pairs[k].snpsByChange[i], 0); return { ...q, count, sites: n, rate: n ? 1000 * count / n : 0 }; });
  });
  const windowPlace = (k, i) => { const w = results.pairs[k].windows, g = seqOf(k[0]); let c = 0; while (c + 1 < w.offsets.length && w.offsets[c + 1] <= i) c++; const from = g.contigs[c].start + (i - w.offsets[c]) * results.pairs[k].windowSize; return { from, to: Math.min(from + results.pairs[k].windowSize, g.contigs[c].start + g.contigs[c].length) }; };
  const topWindows = (k = state.pair) => once('top ' + k, () => {
    const w = results.pairs[k].windows, list = [];
    w.snps.forEach((v, i) => { if (v > 0 && w.aligned[i] >= 500) list.push(i); });
    return list.sort((x, y) => w.snps[y] - w.snps[x] || w.indels[y] - w.indels[x] || x - y).slice(0, 10).map((i, r) => ({ rank: r + 1, snps: w.snps[i], indels: w.indels[i], aligned: w.aligned[i], ...windowPlace(k, i) }));
  });
  // Longest part of the first genome without a partner: outside of the blocks, or a deletion inside a block
  const longestGap = () => once('longest gap ' + state.pair, () => { let best = null; for (const q of D().segments[0]) if (!best || q.length > best.length) best = q; for (const v of D().variants) if (v.type === DEL && (!best || v.length > best.length)) best = { start: v.a, length: v.length }; return best; });

  // ----- small building blocks -----
  let panels = 0;                                        // every panel needs its own id: one graph type can occur twice
  const toggle = (name, close, cls, inner) => { const id = `panel-${++panels}`; return [`<button class="ask ${cls}" aria-expanded="false" aria-controls="${id}" data-name="${name}" data-close="${close}">${name}</button>`, `<div class="${cls}" id="${id}" hidden>${inner}</div>`]; };
  const explain = (key, more) => {
    const e = EXPLAIN[key](context(more));
    return toggle('Explain this', 'Close the explanation', 'explain', `<h4>What it shows</h4><p>${esc(e.shows)}</p><h4>How to read it</h4><ul>${e.read.map(([a, b]) => `<li><b>${esc(a)}:</b> ${esc(b)}</li>`).join('')}</ul>
      <h4>What it cannot tell you</h4><p>${esc(e.cannot)}</p><h4>Be careful</h4><p>${esc(e.careful)}</p>`);
  };
  const table = (head, rows, cls = '') => `<div class="scroll"><table class="${cls}"><thead><tr>${head.map(h => `<th scope="col">${h}</th>`).join('')}</tr></thead><tbody>${rows.map(r => `<tr${r.go !== undefined ? ` data-go="${r.go}" tabindex="0"` : ''}>${(r.cells || r).map((c, i) => (i ? `<td>${c}</td>` : `<th scope="row">${c}</th>`)).join('')}</tr>`).join('')}</tbody></table></div>`;
  const saveTable = name => `<button class="save" data-table="${name}">Save this table (TSV)</button>`;
  // One graph: a title with the finding, two sentences, the graph, "Explain this", and the numbers behind the graph.
  // data = [head, rows]
  const figure = (id, title, words, body, key, data, more) => {
    const parts = [explain(key, more)].concat(data ? [toggle('The exact numbers', 'Close the numbers', 'numbers', table(...data) + saveTable(id.replace(/^fig-/, '')))] : []);
    return `<figure id="${id}"><figcaption>${title}</figcaption>${words ? `<p class="words">${words}</p>` : ''}${body}<div class="under">${parts.map(q => q[0]).join('')}</div>${parts.map(q => q[1]).join('')}</figure>`;
  };
  const tableBlock = (id, title, words, head, rows, cls) => `<div class="tableblock" id="${id}"><h3>${title}</h3>${words ? `<p class="words">${words}</p>` : ''}${table(head, rows, cls)}${saveTable(id.replace(/^tab-/, ''))}</div>`;
  const noGraph = (id, title, why) => `<div class="tableblock" id="${id}"><h3>${title}</h3><p class="none">${why}</p></div>`;
  const cite = key => { const [citation, doi] = SOURCES[key] || EXTRA_SOURCES[key]; return `<a href="https://doi.org/${doi}">${esc(citation)}</a>`; };
  const setting = name => `<li><b>${name} = ${SETTINGS[name].value}</b> (${{ published: 'published', tool: 'tool default', ours: 'our choice' }[SETTINGS[name].origin]}). ${esc(SETTINGS[name].why)}${SETTINGS[name].source ? ' ' + cite(SETTINGS[name].source) : ''}</li>`;
  const method = (words, formulas, settings, linux, differs) => `<details class="method"><summary>Method, settings and Linux commands</summary><div>
    ${words.map(t => `<p>${t}</p>`).join('')}${formulas.length ? `<ul class="formula">${formulas.map(f => `<li>${f}</li>`).join('')}</ul>` : ''}
    ${settings.length ? `<h4>Settings</h4><ul>${settings.map(setting).join('')}</ul>` : ''}
    ${linux.length ? `<h4>Do it yourself in Linux</h4><pre>${linux.map(esc).join('\n')}</pre>` : ''}
    ${differs.length ? `<h4>Your number may differ, because</h4><ul>${differs.map(d => `<li>${d}</li>`).join('')}</ul>` : ''}</div></details>`;
  const download = (kind, words) => `<button class="save" data-download="${kind}">${words}</button>`;
  const LEVEL = { size: 1, kmers: 2, synteny: 3, landscape: 4, events: 5, letters: 6, proteins: 7 };
  const TITLE = { size: 'How big are they, and what are they made of?', kmers: 'How much sequence do they share?', synteny: 'Are the same pieces in the same order?', landscape: 'Where are the differences?', events: 'Which larger pieces are extra, missing or moved?', letters: 'Which bases changed, and into what?', proteins: 'What happens to the proteins?', reads: 'Do the reads agree?', three: 'Which genome is the odd one out?' };
  const questions = id => QUESTIONS[id](facts());
  const answerList = (list, long) => `<dl class="answers">${list.map(x => `<div><dt>${x.q}</dt><dd>${x.a}${long && x.more ? ` <span class="more">${x.more}</span>` : ''} <a class="see" href="#${x.at}">${x.see}</a></dd></div>`).join('')}</dl>`;
  const section = (id, resolution, body) => `<section id="${id}"><header>${LEVEL[id] ? `<p class="level">Level ${LEVEL[id]} of 7</p>` : ''}<h2>${TITLE[id]}</h2><p class="resolution">${resolution}</p></header><div class="ask-list"><h3>Questions and answers of this ${LEVEL[id] ? 'level' : 'part'}</h3>${answerList(questions(id), true)}</div>${body}</section>`;
  const locked = why => `<div class="locked"><b>This level is closed for this pair.</b> ${why}</div>`;
  const tooFar = () => (P().copies ? 'One file contains the same sequence more than once, so 3GZ cannot align the genomes. Please check the file.' : `Only ${pct(P().afA, 1)} of genome ${P().first} and ${pct(P().afB, 1)} of genome ${P().second} can be aligned${P().alignedIdentity !== null && P().alignedIdentity < LIMITS.minAni.value ? `, and the identity of this part is only ${identityText(P().alignedIdentity)}` : ''}. A list of SNPs would describe only that small part. It would mislead you. Please read level 7 (proteins).`);
  const closed = () => [
    { q: 'Why is this level closed for this pair?', a: tooFar(), more: `3GZ needs an ANI of ${LIMITS.minAni.value}% or more, and ${100 * LIMITS.minAf.value}% or more of one genome must align.`, at: 'fig-dotplot', see: 'Graph: dot plot' },
    { q: 'What can I use for this pair?', a: P().copies ? 'Remove the second copy of the sequence from the file, and start 3GZ again.' : `The proteins. ${P().aai === null ? 'But we found no matching proteins.' : `Their mean identity (AAI) is ${strong(identityText(P().aai))}, from ${many(P().proteinPairs, 'pair')}.`} The words of 21 bases (level 2) and the composition (level 1) work for every pair, too.`, more: '', at: 'fig-proteins', see: 'Level 7: proteins' },
    { q: 'Which genomes can I compare base by base?', a: `Genomes of the same species, or of close species. Their ANI is usually above ${LIMITS.lettersAni.value}%.`, more: `Between ${LIMITS.minAni.value}% and ${LIMITS.lettersAni.value}% 3GZ gives a list, with a warning.`, at: 'about', see: 'Limits and sources' }];
  const effectWords = v => EFFECT[v.effect].replace('outside ORFs', 'outside predicted proteins');
  const TYPE_WORDS = ['SNP', 'insertion', 'deletion'];     // the TSV files use the short codes
  const ZONE_WORDS = { repeat: 'in a repeat', contig_end: 'near a contig end', homopolymer: 'in a homopolymer', cluster: 'close to another difference' };
  const zoneWords = zone => (zone ? zoneText(zone).split(',').map(z => ZONE_WORDS[z]).join(', ') : 'clear');
  const amino = code => AMINO3[AMINO[code]];

  // ----- position <-> x on a graph; contigs are drawn one after the other -----
  const span = label => seqOf(label).seq.length - 2;
  const xOf = (label, p, width, left = 0) => left + width * (p - 1) / span(label);
  const where = (label, p) => { const g = seqOf(label), i = contigAt(g, p), c = g.contigs[i]; return (g.contigs.length > 1 ? cutText(c.name, 40) + ':' : '') + num(p - c.start + 1); };
  const cell = (label, p) => esc(where(label, p));        // contig names come from the file: never trust them as HTML
  const strandSign = strand => (strand ? '-' : '+');
  const pairBadges = k => `<span class="nowrap">${badge(k[0])} ${badge(k[1])}</span>`;
  // the numbers that explain.js needs for the questions and answers
  const facts = () => ({ mobile, G, three, results, pairNames, p: P(), a: P().first, b: P().second, detail: D(), genome, place: cell, skew, genes, silent, spread, gaps, blocks, topWindows, longestGap, pieces, changes, classes, changedGenes, inside, alone, families, oddOne, closed });

  // ----- verdict -----
  function verdict(pair = state.pair) {
    const p = results.pairs[pair], a = `genome ${p.first}`, b = `genome ${p.second}`;
    if (p.sameLetters) return ['Identical', `Every base of ${a} and ${b} is the same.`];
    if (p.sameCircle) return ['Identical, but written differently', `${cap(a)} and ${b} are the same sequence. Only the start point, the strand or the order of the contigs is different.`];
    const [low, high] = p.afA <= p.afB ? [a, b] : [b, a], afLow = Math.min(p.afA, p.afB), afHigh = Math.max(p.afA, p.afB);
    if (p.copies) return ['Shared sequence, but in several copies', `The genomes share ${pct(Math.max(p.containA, p.containB), 1)} of their 21-mers. But one file contains the same sequence more than once. Then no 21-mer is unique, and 3GZ cannot align the genomes. Please check the file.`];
    if (p.mode === 'proteins') return ['Too different to compare base by base', `Only ${pct(Math.min(p.afA, p.afB), 1)} of the sequence can be aligned. We compare the predicted proteins instead: ${p.aai === null ? 'no matching proteins were found' : `their mean identity (AAI) is ${identityText(p.aai)}`}.`];
    const ani = identityText(p.ani), small = detail.pairs[pair].variants.filter(v => v.type !== SNP && v.length < S.largeEvent).length;
    const counts = `We count ${many(p.snps, 'SNP')}, ${many(small, 'indel')} below ${S.largeEvent} bases and ${many(events(pair).length, 'structural difference')} of ${S.largeEvent} bases or more.`, part = `The aligned part is ${pct(p.afA, 1)} of ${a}.`;
    if (afHigh >= 0.9 && afLow < 0.5) return ['One genome is inside the other', `${pct(afHigh, 1)} of ${high} aligns with ${low}, with an ANI of ${ani}. But only ${pct(afLow, 1)} of ${low} aligns. ${cap(high)} can be a part of a genome, a plasmid or an incomplete assembly. ${counts}`];
    if (afHigh < 0.6 && p.mode === 'letters') return ['Similar, but only in part', `ANI is ${ani}, but only ${pct(p.afA, 1)} of ${a} and ${pct(p.afB, 1)} of ${b} align. The ANI does not describe the rest. ${counts}`];
    if (p.mode === 'caution') return ['Distantly related', `ANI is ${ani}. ${part} Below 90% this method gives an ANI that is too high.`];
    if (p.ani >= LIMITS.strainAni.value) return [afLow >= 0.9 ? 'Almost identical' : 'Almost identical where they align', `ANI is ${ani}. ${part} ${counts}`];
    if (p.ani >= 96) return ['Very similar', `ANI is ${ani}. This is above the usual limit for one species (95-96%). ${part} ${counts}`];
    if (p.ani >= LIMITS.speciesAni.value) return ['Similar, at the species limit', `ANI is ${ani}. The usual limit for one species is 95-96%. ${part} ${counts}`];
    return ['Related, but probably two species', `ANI is ${ani}. This is below the usual limit for one species (95-96%). ${part} ${counts}`];
  }

  function notSure() {
    const p = P(), out = [];
    const withReads = [p.first, p.second].filter(l => genome(l).reads);
    const same = p.sameLetters || p.sameCircle, none = `No reads were given for genome ${p.first} and genome ${p.second}.`;
    if (withReads.length === 0) out.push(same ? `<b>Are the assemblies correct?</b> ${none} The two files agree, but both could contain the same error. FASTQ files of the same samples would help.`
      : `<b>Real differences or assembly errors?</b> ${none} We compare two assemblies. Some differences may be errors. Add the FASTQ files of the same samples to test them.`);
    else if (withReads.length === 1) out.push(`<b>Only genome ${withReads[0]} has reads.</b> We cannot check the bases of genome ${withReads[0] === p.first ? p.second : p.first}.`);
    for (const l of withReads) {
      const r = p.reads[l];
      if (r && r.contradicted) out.push(`<b>${num(r.contradicted)} of the ${num(r.supported + r.contradicted + r.mixed + r.unclear)} SNPs and indels may be assembly errors in genome ${l}.</b> At these places, the reads of genome ${l} do not agree with its own assembly.`);
      if (r && r.mixed + r.unclear) out.push(`<b>${many(r.mixed + r.unclear, 'SNP or indel is', 'SNPs and indels are')} not decided by the reads of genome ${l}.</b> The reads show both bases, or we cannot test the place.`);
    }
    for (const l of [p.first, p.second]) if (genome(l).contigs.length > 1) out.push(`<b>Genome ${l} has ${num(genome(l).contigs.length)} contigs.</b> A FASTA file does not say how they are connected, or if one is a plasmid.`);
    if (p.mode === 'caution') out.push(`<b>The rest of the genomes.</b> The SNPs and indels come only from the aligned part (${pct(p.afA, 1)} of genome ${p.first}). The other part has more differences, but we cannot list them.`);
    const hard = D().variants.filter(v => v.zone & ~ZONE.cluster).length;
    if (p.mode !== 'proteins' && hard) out.push(`<b>Difficult places: ${num(hard)} of ${many(D().variants.length, 'difference')}.</b> They are in repeats, near contig ends or in homopolymers. They are less certain.`);
    if (p.sameLetters && genome(p.first).file === genome(p.second).file) out.push('<b>Two different files?</b> Both files have the same name. Did you choose the same file twice?');
    if (!p.sameLetters) out.push('<b>The cause.</b> Two FASTA files show what differs. They do not show why, or which genome changed.');
    return out;
  }

  // ----- structural events of 50 bases or more -----
  const events = (pair = state.pair) => once('events ' + pair, () => {
    const p = results.pairs[pair], d = detail.pairs[pair], list = [];
    for (const v of d.variants) if (v.type !== SNP && v.length >= S.largeEvent) list.push({ kind: v.type === DEL ? `only ${p.first}` : `only ${p.second}`, label: v.type === DEL ? p.first : p.second, start: v.type === DEL ? v.a : v.b, length: v.length, focus: v.a, note: 'inside a block', indel: true });
    d.segments.forEach((segments, side) => {
      const label = side ? p.second : p.first;
      for (const s of segments) if (s.length >= S.largeEvent) {
        const divergent = s.kind === 'divergent';
        if (divergent && side) continue;                  // the partner in the first genome is already listed
        list.push({ kind: divergent ? 'divergent' : `only ${label}`, label, start: s.start, length: s.length, focus: side ? null : s.start, share: s.elsewhere, partner: divergent ? s.partner : 0,
          note: divergent ? `faces ${num(s.partner)} bases in genome ${p.second}` : s.kind === 'whole_contig' ? 'a whole contig' : s.kind === 'contig_edge' ? 'at the end of a contig' : 'between two blocks', whole: s.kind === 'whole_contig' });
      }
    });
    for (const x of d.blocks) {
      if (x.lengthA < S.largeEvent) continue;
      if (x.inverted) list.push({ kind: 'inverted', label: p.first, start: x.a, length: x.lengthA, focus: x.a, note: x.moved ? 'and in another place' : 'same place' });
      else if (x.moved) list.push({ kind: 'moved', label: p.first, start: x.a, length: x.lengthA, focus: x.a, note: `at ${where(p.second, x.forwardB)} in genome ${p.second}` });
    }
    return list.sort((x, y) => y.length - x.length || x.start - y.start);
  });
  // The same list, with the genes and the GC content of each piece, and the part of its 21-mers that the other genome has.
  // Part of each indel piece of genome l that the other genome also has. The engine gives this number for segments only.
  const elsewhere = (l, pair = state.pair) => once(`elsewhere ${l} ${pair}`, () => {
    const own = events(pair).filter(e => e.indel && e.label === l), other = pair[0] === l ? pair[1] : pair[0];
    return own.length ? foundIn(own.map(e => ({ seq: seqOf(l).seq, start: e.start, length: e.length })), seqOf(other).seq) : [];
  });
  // Extra pieces of genome l with the size of an insertion sequence, and the part of each one that occurs again in genome l itself.
  const mobile = (l, pair = state.pair) => once(`mobile ${l} ${pair}`, () => {
    const own = events(pair).filter(e => e.kind === `only ${l}` && e.length >= IS_SIZE[0] && e.length <= IS_SIZE[1]), seq = seqOf(l).seq;
    const share = own.length ? foundIn(own.map(e => ({ seq, start: e.start, length: e.length })), seq, 2) : [];
    return { all: own.length, again: share.filter(v => v !== null && v >= S.copyShare).length };
  });
  const pieces = (pair = state.pair) => once('pieces ' + pair, () => {
    const list = events(pair).map(e => ({ ...e, genes: genesIn(e.label, e.start, e.start + e.length, 0.5).length, gc: gcOf(e.label, e.start, e.length) }));
    for (const l of pair) { const share = elsewhere(l, pair); list.filter(e => e.indel && e.label === l).forEach((e, i) => { e.share = share[i]; }); }
    for (const e of list) e.copy = e.kind.startsWith('only ') && e.share !== null && e.share >= S.copyShare;
    return list;
  });

  // ----- the ledger: every base counted once -----
  function ledger() {
    const p = P(), max = Math.max(genome(p.first).length, genome(p.second).length), room = 960;
    let s = '';
    [[p.first, p.ledgerA], [p.second, p.ledgerB]].forEach(([l, L], i) => {
      const y = 8 + i * 104, length = genome(l).length;
      let x = 40;
      s += text(4, y + 38, l, 'start', 'genome', `fill="${COLOR[l]}"`);
      for (const [v, fill, name] of [[L.same, COLOR.same, 'the same'], [L.snp, COLOR.diff, p.mode === 'proteins' ? 'mismatches' : 'SNPs'], [L.indel + L.unaligned, fillOf(l), `no partner in genome ${i ? p.first : p.second}`], [L.unknown, '#fff', 'unknown (N)']]) {
        const w = room * v / max;
        if (!v) continue;
        if (x > 40 && w > 4) s += line(x, y, x, y + 56, '#fff', 3);
        s += rect(x + (x > 40 && w > 4 ? 1.5 : 0), y, Math.max(1, w), 56, fill, `${num(v)} bases: ${name} (${pct(v / length)})`, fill === '#fff' ? `stroke="${COLOR.soft}"` : '');
        x += w;
      }
      const parts = [`${num(L.same)} same`, many(L.snp, p.mode === 'proteins' ? 'mismatch' : 'SNP', p.mode === 'proteins' ? 'mismatches' : 'SNPs'), `${num(L.indel + L.unaligned)} without a partner`].concat(L.unknown ? [`${num(L.unknown)} unknown`] : []);
      s += text(40, y + 80, `${parts.join(' + ')} = ${num(length)} bases`, 'start', 'value');
    });
    return svg(1000, 206, `All bases of genome ${p.first} and genome ${p.second}, counted once`, s);
  }

  // ----- level 1 -----
  function sizeFigure() {
    const max = Math.max(...G.map(g => g.length));
    let low = Infinity, high = -Infinity, s = '', y = 8;
    for (const g of G) for (const v of g.gcTrack) if (v !== null) { if (v < low) low = v; if (v > high) high = v; }
    low = Math.floor(low / 5) * 5; high = Math.max(low + 10, Math.ceil(high / 5) * 5);
    for (const g of G) {
      const d = seqOf(g.label), w = 950 * g.length / max;
      s += text(4, y + 27, g.label, 'start', 'genome', `fill="${COLOR[g.label]}"`) + rect(36, y, w, 36, fillOf(g.label), `Genome ${g.label}: ${num(g.length)} bases`);
      for (const c of d.contigs.slice(1)) { const x = xOf(g.label, c.start, w, 36); s += line(x, y, x, y + 36, '#fff', 2); }
      const track = g.gcTrack, top = y + 46, h = 96, yy = v => top + h * (1 - (v - low) / (high - low));
      for (const t of [low, high]) s += line(36, yy(t), 36 + w, yy(t)) + text(30, yy(t) + 5, `${t}%`, 'end', 'tick');
      const points = track.map((v, i) => (v === null ? null : [36 + w * (i + 0.5) / track.length, yy(v)])).filter(Boolean);
      s += line(36, yy(g.gc), 36 + w, yy(g.gc), COLOR.soft, 1, 'stroke-dasharray="5 4"') + (points.length > 1 ? curve(points, COLOR[g.label], 1.6) : points.map(q => `<circle cx="${q[0]}" cy="${q[1]}" r="4" fill="${COLOR[g.label]}"/>`).join(''));
      s += text(Math.min(996, Math.max(500, 36 + w)), top + h + 20, `${num(g.length)} bases, mean GC ${fix(g.gc)}%, windows of ${num(g.gcWindow)} bases`, 'end', 'value');
      y += 180;
    }
    const long = G.reduce((m, g) => (g.length > m.length ? g : m)), short = G.reduce((m, g) => (g.length < m.length ? g : m));
    return figure('fig-size', long.length === short.length ? `Size and GC content: all genomes have ${num(long.length)} bases` : `Size and GC content: genome ${long.label} is ${num(long.length - short.length)} bases longer than genome ${short.label}`,
      'Each bar is one genome at true scale, and each white line in it is the end of a contig. The line below the bar is the GC content in windows, and the dashed line is the mean.', svg(1000, y, 'Size and GC content of each genome', s), 'size');
  }

  function skewFigure() {
    const shown = G.filter(g => skew(g.label).long);
    if (!shown.length) return noGraph('fig-skew', 'GC skew', `Each contig is shorter than ${num(SKEW.shortest)} bases. Such a short sequence cannot show where replication starts and ends.`);
    let s = '', y = 14;
    for (const g of shown) {
      const l = g.label, k = skew(l), n = k.contig.length, X = p => 60 + 930 * (p - k.contig.start) / n, top = Math.max(0.02, ...k.windows.map(w => Math.abs(w.skew))), mid = y + 62, h = v => 42 * v / top;
      s += text(4, y + 14, l, 'start', 'genome', `fill="${COLOR[l]}"`) + text(60, y + 12, `GC skew in windows of ${num(g.gcWindow)} bases (highest value ${fix(top, 3)})`, 'start', 'axis');
      for (const w of k.windows) { const v = h(w.skew); if (v) s += rect(X(w.from), v > 0 ? mid - v : mid, Math.max(0.8, X(w.to) - X(w.from) - 0.4), Math.abs(v), v > 0 ? COLOR[l] : '#8F9BAE'); }
      s += line(60, mid, 990, mid, COLOR.soft, 1) + text(52, mid - 26, 'more G', 'end', 'tick') + text(52, mid + 36, 'more C', 'end', 'tick');
      const t0 = y + 128, H = 110, lowest = Math.min(0, ...k.windows.map(w => w.sum), k.low.v), highest = Math.max(0, ...k.windows.map(w => w.sum), k.high.v), Y = v => t0 + 8 + (H - 16) * (1 - (v - lowest) / Math.max(1e-9, highest - lowest));
      s += text(60, t0 - 4, `Cumulative GC skew`, 'start', 'axis') + line(60, Y(0), 990, Y(0));
      s += curve([[X(k.contig.start), Y(0)], ...k.windows.map(w => [X(w.to), Y(w.sum)])], COLOR[l], 2.5);
      for (const w of k.windows) s += rect(X(w.from), y + 18, X(w.to) - X(w.from), t0 + H - y - 18, 'transparent', `${where(l, w.from)} to ${num(w.to - k.contig.start)}: GC skew ${fix(w.skew, 3)}, cumulative ${num(w.sum)}`);
      if (k.clear) for (const [q, name, up] of [[k.low, 'lowest: origin?', false], [k.high, 'highest: terminus?', true]]) {
        const x = X(q.p), yy = Y(q.v), side = x < 330 ? 'start' : x > 800 ? 'end' : 'middle';
        s += (up ? rect(x - 7, yy - 7, 14, 14, COLOR.diff) : `<circle cx="${x.toFixed(1)}" cy="${yy.toFixed(1)}" r="8" fill="${COLOR.diff}"/>`) + text(up && x < 330 ? Math.max(210, x - 8) : side === 'middle' ? x : side === 'start' ? x - 8 : x + 8, yy + (up ? -12 : 23), `${name} ${where(l, q.p)}`, side, 'halo');
      }
      for (const t of niceTicks(n, 8)) if (t && t < 0.98 * n) s += text(X(k.contig.start + t), t0 + H + 34, bp(t), 'middle', 'tick');
      y = t0 + H + 64;
    }
    const clear = shown.filter(g => skew(g.label).clear), a = clear[0];
    const reason = k => (k.clear ? 'yes' : !k.long ? 'no: the longest contig is too short' : k.chance < SKEW.chance ? 'no: the signal is weak' : 'no: the two points are not half a genome apart');
    return figure('fig-skew', a ? `GC skew: in genome ${a.label} the origin of replication is probably near base ${cell(a.label, skew(a.label).low.p)}, and the terminus near ${cell(a.label, skew(a.label).high.p)}` : 'GC skew: no clear signal for the origin of replication',
      'On the leading strand, most bacteria have more G than C. So the skew changes its sign where replication starts, and where it ends.', svg(1000, y - 14, 'GC skew and cumulative GC skew', s), 'skew',
      [['Genome', 'Contig', 'Lowest point (origin?)', 'Highest point (terminus?)', 'Distance of the two points', 'Range against chance', 'Clear signal?'], G.map(g => { const k = skew(g.label); return [badge(g.label), esc(cutText(k.contig.name, 40)), ...(k.long ? [num(k.low.p - k.contig.start + 1), num(k.high.p - k.contig.start + 1), `${num(k.apart * k.contig.length)} bases (${pct(k.apart, 1)})`, fix(k.chance, 1) + ' times'] : ['-', '-', '-', '-']), reason(k)]; })]);
  }

  function contigFigure() {
    if (G.every(g => g.contigs.length === 1)) return noGraph('fig-nx', 'Contig lengths', 'Every genome has one contig only. So the N50 is the length of the genome, and there is nothing to sort.');
    const longest = Math.max(...G.map(g => contigs(g.label).lengths[0])), shortest = Math.min(...G.map(g => contigs(g.label).lengths[g.contigs.length - 1])), y = [Math.floor(log10(shortest)), Math.max(Math.floor(log10(shortest)) + 1, Math.ceil(log10(longest) - 1e-9))], ticks = [];
    for (let e = y[0]; e <= y[1]; e++) ticks.push([e, bp(Math.pow(10, e))]);
    const f = frame({ height: 360, right: 26, x: [0, 100], y, xTicks: [0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100].map(v => [v, v + '%']), yTicks: ticks, xTitle: 'Part of the assembly, from the longest contig to the shortest', yTitle: 'Contig length (logarithmic)' });
    let s = line(f.X(50), 26, f.X(50), 302, COLOR.soft, 1.5, 'stroke-dasharray="5 4"');
    G.forEach((g, i) => {
      const c = contigs(g.label), points = [];
      c.steps.forEach((q, j) => { const v = f.Y(log10(q.length)); points.push([f.X(j ? c.steps[j - 1].share * 100 : 0), v], [f.X(q.share * 100), v]); });
      s += curve(points, COLOR[g.label], 3, ['', 'stroke-dasharray="12 5"', 'stroke-dasharray="3 5"'][i]);
      const yy = f.Y(log10(g.n50));
      s += `<circle cx="${f.X(50)}" cy="${yy.toFixed(1)}" r="6" fill="${COLOR[g.label]}" data-tip="${esc(`Genome ${g.label}: N50 = ${num(g.n50)} bases`)}"/>`;
    });
    // names of the lines at 50%, moved apart if they are too close
    const names = G.map(g => ({ g, y: f.Y(log10(g.n50)) - 10 })).sort((u, v) => u.y - v.y);
    names.forEach((q, i) => { if (i && q.y - names[i - 1].y < 20) q.y = names[i - 1].y + 20; });
    if (names[0].y < 40) { const down = 40 - names[0].y; names.forEach(q => { q.y += down; }); }
    s += names.map(q => text(f.X(50) + 12, q.y + 4, `${q.g.label}: N50 = ${num(q.g.n50)}`, 'start', 'halo')).join('');
    const most = G.reduce((m, g) => (g.contigs.length > m.contigs.length ? g : m)), rows = [10, 20, 30, 40, 50, 60, 70, 80, 90].map(x => [`N${x}`, ...G.map(g => { const q = contigs(g.label).at(x); return `${num(q.length)} (${many(q.count, 'contig')})`; })]);
    const list = G.filter(g => g.contigs.length > 1);
    return figure('fig-nx', `Contig lengths: genome ${most.label} has ${num(most.contigs.length)} contigs, and half of its bases are in contigs of ${num(most.n50)} bases or more`,
      'This is called an Nx curve. The value at 50% is the N50. A higher line means longer contigs.', f.end(s), 'nx', [['Value', ...G.map(g => `Genome ${g.label}: contig length`)], rows])
      + tableBlock('tab-contigs', `The longest contigs${list.length === 1 ? ` of genome ${list[0].label}` : ''}`, 'A short contig with another GC content can be a plasmid. The FASTA file does not say this.', ['Genome', 'Contig', 'Length', 'Part of the genome', 'GC content', 'Unknown letters (N)'],
        list.flatMap(g => [...g.contigs].sort((u, v) => v.length - u.length).slice(0, list.length > 1 ? 6 : 10).map(c => [badge(g.label), esc(cutText(c.name, 40)), num(c.length), pct(c.length / g.length), c.gc === null ? 'not available' : fix(c.gc) + '%', num(c.unknown)])));
  }

  function genesFigure() {
    if (G.every(g => !g.orfs)) return noGraph('fig-genes', 'Predicted proteins', 'We found no open reading frame of 100 amino acids or more.');
    const groups = Array.from({ length: 10 }, (_, i) => ({ label: i === 9 ? '1,000 or more' : `${100 * (i + 1)}-${100 * (i + 1) + 99}`, bars: G.map(g => { const n = genes(g.label).lengths.filter(v => Math.min(9, Math.floor(v / 100) - 1) === i).length; return { value: n, fill: fillOf(g.label), tip: `Genome ${g.label}: ${many(n, 'protein')} with ${i === 9 ? '1,000 amino acids or more' : `${100 * (i + 1)} to ${100 * (i + 1) + 99} amino acids`}` }; }) }));
    const row = (name, f) => [name, ...G.map(g => f(g, genes(g.label)))], mean = q => (q.mean === null ? 'none' : `${fix(q.mean, 0)}`);
    return figure('fig-genes', `Length of the predicted proteins: the mean is ${listOf(G.map(g => `${mean(genes(g.label))} in ${g.label}`))} (amino acids)`,
      'Each group of bars is one range of lengths. Genomes with the same genes have bars of the same height.', groupChart({ groups, xTitle: 'Length of the protein (amino acids)', yTitle: 'Predicted proteins', label: 'Length of the predicted proteins' }), 'genes',
      [['', ...G.map(g => `Genome ${g.label}`)], [row('Predicted proteins', g => num(g.orfs)), row('Part of the genome inside predicted genes', (g, q) => pct(q.covered / g.length)), row('Mean length (amino acids)', (g, q) => (q.mean === null ? '-' : fix(q.mean, 1))), row('Median length (amino acids)', (g, q) => (q.median === null ? '-' : fix(q.median, 1))), row('Longest protein (amino acids)', (g, q) => (q.longest === null ? '-' : num(q.longest))),
        row('Genes on the + strand', (g, q) => (g.orfs ? `${num(q.forward)} (${pct(q.forward / g.orfs, 1)})` : '-')), row('Genes on the leading strand (from the GC skew)', (g, q) => (q.counted ? `${num(q.leading)} of ${num(q.counted)} (${pct(q.leading / q.counted, 1)})` : 'not known'))]]);
  }

  function tetraFigure() {
    const p = P(), a = p.first, b = p.second, x = tetra(a), y = tetra(b);
    if (p.tetra === null) return noGraph('fig-tetra', 'Tetranucleotides', 'We cannot calculate the correlation for these sequences.');
    const all = [...x, ...y].map(q => q.z), low = Math.min(...all), high = Math.max(...all), pad = (high - low) * 0.06, range = [low - pad, high + pad], step = niceTicks(Math.max(high, -low), 4)[1], ticks = [];
    for (let v = Math.ceil(range[0] / step) * step; v <= range[1]; v += step) ticks.push([v, String(Number(v.toPrecision(6)))]);
    const f = frame({ width: 1000, height: 520, x: range, y: range, xTicks: ticks, yTicks: ticks, xTitle: `z-score in genome ${a}`, yTitle: `z-score in genome ${b}` });
    let s = line(f.X(range[0]), f.Y(range[0]), f.X(range[1]), f.Y(range[1]), COLOR.soft, 1.5, 'stroke-dasharray="5 4"');
    const order = x.map((q, i) => ({ name: tetraName(q.w), twin: tetraName(q.twin), x: q.z, y: y[i].z })), byX = [...order].sort((u, v) => v.x - u.x || (u.name < v.name ? -1 : 1));
    for (const q of order) s += `<circle cx="${f.X(q.x).toFixed(1)}" cy="${f.Y(q.y).toFixed(1)}" r="5.5" fill="${COLOR.diff}" fill-opacity=".6" stroke="#fff" data-tip="${esc(`${q.name}${q.twin === q.name ? '' : ` / ${q.twin}`}: z-score ${fix(q.x, 1)} in ${a}, ${fix(q.y, 1)} in ${b}`)}"/>`;
    // Names of the three lowest dots above them, of the three highest dots below them: there the graph is usually free. A thin line joins name and dot.
    const placed = [];
    for (const [i, q] of [...byX.slice(-3), ...byX.slice(0, 3).reverse()].entries()) {
      const x0 = f.X(q.x), y0 = f.Y(q.y), wish = i < 3 ? -1 : 1, way = y0 + wish * 80 < 40 || y0 + wish * 80 > 450 ? -wish : wish, side = i < 3 ? 1 : -1;
      let yy = y0 + way * 34;
      while (placed.some(v => Math.abs(v[0] - x0) < 60 && Math.abs(v[1] - yy) < 18)) yy += way * 18;
      placed.push([x0, yy]);
      s += line(x0, y0 + way * 6, x0, yy - (way > 0 ? 0 : 10), COLOR.soft, 1.5) + text(x0 + side * 5, yy, q.name, side > 0 ? 'start' : 'end', 'halo');
    }
    const most = byX[0], least = byX[byX.length - 1];
    return figure('fig-tetra', `Words of four bases: the correlation between ${a} and ${b} is ${correlationText(p.tetra)}`,
      `Each dot is one word and its reverse complement (${order.length} dots). In genome ${a}, ${most.name} is the most over-used word, and ${least.name} is the most avoided one.`, f.end(s), 'tetra',
      [['Word', 'Reverse complement', `z-score in ${a}`, `z-score in ${b}`, 'Difference'], byX.map(q => [`<code>${q.name}</code>`, `<code>${q.twin}</code>`, fix(q.x, 2), fix(q.y, 2), fix(q.y - q.x, 2)])]);
  }

  function levelSize() {
    const row = (name, f) => [name, ...G.map(f)], base = i => g => `${num(g.count[i])} (${pct(g.count[i] / g.known)})`;
    return section('size', 'You see: the whole genome. You do not see: any single base.',
      sizeFigure()
      + tableBlock('tab-size', 'Size and composition of each genome', '', ['', ...G.map(g => `${badge(g.label)} ${esc(shortName(g.label))}`)], [
        row('Length (bases)', g => num(g.length)), row('Contigs', g => num(g.contigs.length)), row('N50 (bases)', g => num(g.n50)), row('Longest contig (bases)', g => num(contigs(g.label).lengths[0])), row('Shortest contig (bases)', g => num(contigs(g.label).lengths[g.contigs.length - 1])),
        row('GC content', g => fix(g.gc) + '%'), row('A', base(0)), row('C', base(1)), row('G', base(2)), row('T', base(3)), row('Unknown letters (N)', g => num(g.unknown)),
        row('Repeated sequence', g => pct(g.repeated)), row('Predicted proteins (100 amino acids or more)', g => num(g.orfs)), row('Part inside predicted genes', g => pct(genes(g.label).covered / g.length)),
        row('SHA-256 of the sequence', g => `<code>${g.sha256.slice(0, 16)}</code>`)])
      + tableBlock('tab-composition', 'Composition of each pair', '', ['Pair', 'Difference in length', 'Difference in GC', 'Tetranucleotide correlation'], pairNames.map(k => { const p = results.pairs[k], a = genome(p.first), b = genome(p.second); return [pairBadges(k), many(Math.abs(a.length - b.length), 'base'), fix(Math.abs(a.gc - b.gc)) + ' points', correlationText(p.tetra)]; }))
      + skewFigure() + contigFigure() + genesFigure() + tetraFigure()
      + method(['We count the letters of each file. N50 is the contig length such that half of the assembly is in contigs of this length or longer. "Repeated sequence" is the part of the bases where no 21-mer is unique in its own genome.',
        `${LIMITS.gcSpecies.text} ${cite('meier2014')}. ${LIMITS.tetra.text} ${cite('richter2009')}.`,
        `The strands of bacterial DNA have different amounts of G and C, and the pattern changes at the origin and the terminus of replication (${cite('lobry1996')}). The cumulative skew makes these two points visible (${cite('grigoriev1998')}). We use the longest contig, if it has ${num(SKEW.shortest)} bases or more. We call the signal clear if the range of the line is at least ${SKEW.chance} times larger than chance gives, and if the two points are at least ${100 * SKEW.apart}% of the contig apart (our choice).`,
        `In many bacteria most genes lie on the leading strand (${cite('rocha2004')}). A gene is on the leading strand if it is read in the direction in which the replication fork moves.`],
        ['GC = (G + C) / (A + C + G + T)', 'GC skew of a window = (G - C) / (G + C)', 'Cumulative GC skew at base i = (number of G) - (number of C) from base 1 to i, minus i x (G - C of the whole contig) / length. The last part takes away the mean slope, so the start point of a circular genome does not matter',
          'Range by chance = 1.25 x square root of (G + C)', 'Part inside predicted genes = bases in at least one predicted gene / genome length',
          `Tetranucleotide z-score = (observed - expected) / standard deviation, with expected(n1n2n3n4) = N(n1n2n3) x N(n2n3n4) / N(n2n3). We report the Pearson correlation of the 256 z-scores. ${cite('teeling2004')}`], ['minOrf', 'orfOverlap'],
        LINUX.size, ['some tools divide GC by all letters, and include N', 'gene finders such as Prodigal also find short genes, so they report more proteins', 'many tools do not take away the mean slope of the cumulative GC skew. Their lowest point can move if the file starts at another base']));
  }

  // ----- level 2 -----
  function wordBars() {
    let s = '', y = 6;
    const max = Math.max(...G.map(g => g.distinctKmers));
    for (const g of G) {
      let x = 36;
      s += text(4, y + 28, g.label, 'start', 'genome', `fill="${COLOR[g.label]}"`);
      const groups = Object.entries(results.sharing).filter(([k, v]) => v && k.includes(g.label)).sort((a, b) => b[0].length - a[0].length || (a[0] < b[0] ? -1 : 1));
      for (const [k, v] of groups) {
        const all = k.length === G.length, own = k.length === 1, w = 950 * v / max;
        s += rect(x, y, Math.max(0.8, w), 40, all ? COLOR.same : own ? fillOf(k) : '#8F9BAE', `${num(v)} k-mers: ${all ? 'in all genomes' : own ? `only in genome ${k}` : `in genomes ${k.split('').join(' and ')}`} (${pct(v / g.distinctKmers)})`);
        if (w > 150) s += text(x + w / 2, y + 26, all ? (three ? 'in all three' : 'in both') : own ? `only ${k}` : `${k.split('').join(' and ')}`, 'middle', own ? 'onfill' : 'value');
        x += w;
      }
      y += 58;
    }
    return svg(1000, y, 'Shared and own k-mers', s);
  }
  function jaccardFigure() {
    const W = 1000, H = 380, L = 74, R = 40, lowest = Math.min(90, ...pairNames.map(k => Math.floor((results.pairs[k].ani ?? results.pairs[k].mashIdentity ?? 90) - 2))), low = Math.max(60, lowest);
    const cx = v => L + (W - L - R) * (v - low) / (100 - low), cy = v => 14 + (H - 74) * (1 - v), line2 = [];
    for (let i = 0; i <= 200; i++) { const id = low + (100 - low) * i / 200, keep = power(id / 100, S.k); line2.push([cx(id), cy(keep / (2 - keep))]); }
    let s = '';
    for (const t of [0, 0.25, 0.5, 0.75, 1]) s += line(L, cy(t), W - R, cy(t)) + text(L - 8, cy(t) + 5, t.toFixed(2), 'end', 'tick');
    for (let t = Math.ceil(low); t <= 100; t += Math.max(1, Math.round((100 - low) / 10))) s += text(cx(t), H - 38, t + '%', 'middle', 'tick');
    s += curve(line2, COLOR.soft, 2.5);
    const placed = [], theory = [];
    for (const k of pairNames) {
      const p = results.pairs[k], id = p.ani ?? p.mashIdentity, x = cx(Math.max(low, id ?? low)), yy = cy(p.jaccard), keep = p.ani === null ? null : power(p.ani / 100, S.k);
      const close = placed.filter(q => Math.abs(q[0] - x) < 260 && Math.abs(q[1] - yy) < 24).length; placed.push([x, yy]);
      theory.push([pairBadges(k), p.ani === null ? 'not given' : identityText(p.ani), keep === null ? 'not available' : fix(keep / (2 - keep), 4), fix(p.jaccard, 4), keep === null ? 'not available' : fix(p.jaccard - keep / (2 - keep), 4)]);
      s += `<circle cx="${x.toFixed(1)}" cy="${yy.toFixed(1)}" r="8" fill="${p.ani === null ? '#fff' : COLOR.diff}" stroke="${COLOR.diff}" stroke-width="3" data-tip="${esc(`${p.first} and ${p.second}: Jaccard ${fix(p.jaccard, 4)}, ${p.ani === null ? 'no ANI, Mash estimate' : 'ANI'} ${identityText(id)}`)}"/>` + (x < W - 190 ? text(x + 14, yy + (p.jaccard < 0.05 ? -14 : 6) + close * 22, `${p.first} and ${p.second}`, 'start', 'halo') : text(x - 16, yy + 6 + close * 22, `${p.first} and ${p.second}`, 'end', 'halo'));
    }
    s += text((L + W) / 2, H - 8, 'Identity (ANI, measured by alignment)', 'middle', 'axis');
    return figure('fig-mash', `Shared k-mers against identity: genomes ${P().first} and ${P().second} have a Jaccard index of ${P().jaccard ? fix(P().jaccard, 4) : 0}`,
      'The curve is the theory if SNPs are the only difference. A point below the curve means that a genome has DNA that the other one does not have.', svg(W, H, 'Jaccard index against identity', s), 'mash', [['Pair', 'ANI', 'Jaccard index in theory', 'Jaccard index measured', 'Measured minus theory'], theory]);
  }
  function methodsFigure() {
    const values = pairNames.map(k => { const p = results.pairs[k]; return [k, [['ANI', p.ani], ['Mash', p.mash === null ? null : p.mashIdentity], ['Containment', p.containIdentity]]]; }), known = values.flatMap(v => v[1].map(q => q[1])).filter(v => v !== null);
    if (!known.length) return noGraph('fig-methods', 'Identity by three methods', 'The genomes share no 21-mer, and they do not align. So there is no value to show.');
    const least = Math.min(...known), low = least > 99.9 ? 99.8 : least > 99 ? 98.5 : Math.floor(least) - 1, H = values.length * 66 + 100, X = v => 130 + 820 * (v - low) / (100 - low), step = niceTicks(100 - low, 6)[1];
    let s = '';
    for (let t = 100; t >= low - 1e-9; t -= step) s += line(X(t), 34, X(t), H - 54) + text(X(t), H - 34, `${Number(t.toFixed(3))}%`, 'middle', 'tick');
    const mark = { ANI: (x, y) => `<circle cx="${x}" cy="${y}" r="9" fill="${COLOR.diff}"`, Mash: (x, y) => `<rect x="${x - 8}" y="${y - 8}" width="16" height="16" fill="#fff" stroke="${COLOR.ink}" stroke-width="3"`, Containment: (x, y) => `<path d="M${x} ${y - 10}l10 18h-20z" fill="#8F9BAE" stroke="${COLOR.ink}" stroke-width="2"` };
    values.forEach(([k, list], i) => {
      const y = 70 + i * 66;
      s += text(8, y + 6, `${k[0]} and ${k[1]}`, 'start', 'value') + line(130, y, 950, y);
      list.forEach(([name, v], j) => { if (v !== null) s += mark[name](Number(X(v).toFixed(1)), y + (j - 1) * 13) + ` data-tip="${esc(`${k[0]} and ${k[1]}, ${name}: ${identityText(v)}`)}"/>`; });
    });
    [['ANI', 'ANI (alignment)'], ['Mash', 'Mash (shared 21-mers)'], ['Containment', 'Containment (shared 21-mers)']].forEach(([name, label], i) => { s += mark[name](140 + i * 270, 14) + '/>' + text(158 + i * 270, 20, label, 'start', 'value'); });
    s += text(540, H - 8, 'Identity', 'middle', 'axis');
    const p = P(), gap = p.ani === null || p.mash === null ? null : Math.abs(p.ani - p.mashIdentity);
    return figure('fig-methods', gap === null ? 'Identity by three methods: there is no ANI for this pair' : `Identity by three methods: for ${p.first} and ${p.second}, Mash and ANI differ by ${gap < 0.005 ? 'less than 0.01' : fix(gap)} percentage points`,
      'Two different ways lead to the identity: the alignment, and the shared words. If they agree, you can trust the value more.', svg(1000, H, 'Identity by three methods', s), 'methods', [['Pair', 'ANI (alignment)', 'Mash', 'Containment'], values.map(([k, list]) => [pairBadges(k), ...list.map(q => (q[1] === null ? 'not given' : identityText(q[1])))])]);
  }
  function levelKmers() {
    const all = Object.values(results.sharing).reduce((q, v) => q + v, 0), core = results.sharing[three ? 'ABC' : 'AB'] || 0, keys = three ? ['A', 'B', 'C', 'AB', 'AC', 'BC', 'ABC'] : ['A', 'B', 'AB'], totals = Object.fromEntries(G.map(g => [g.label, g.distinctKmers]));
    return section('kmers', 'You see: words of 21 bases. You do not see: where they are.',
      figure('fig-kmers', `All different 21-mers of each genome: ${pct(core / Math.max(1, all), 1)} of all words are in ${three ? 'all three genomes' : 'both genomes'}`, 'Each bar is one genome, and its length is the number of different words. The grey part is shared, and the coloured part is only in this genome.', wordBars(), 'kmers')
      + figure('fig-upset', `Groups of 21-mers: ${num(core)} are in ${three ? 'all three genomes' : 'both genomes'}`, 'The same words, sorted into groups. The filled dots show which genomes have the group.', upsetChart({ items: keys.map(key => ({ key, value: results.sharing[key] || 0 })), labels: G.map(g => g.label), totals, noun: '21-mers' }), 'upset', [['Found in', '21-mers', 'Part of all'], keys.map(k => [k.length === G.length ? (three ? 'all three genomes' : 'both genomes') : k.length === 1 ? `genome ${k} only` : `genomes ${k[0]} and ${k[1]} only`, num(results.sharing[k] || 0), pct((results.sharing[k] || 0) / Math.max(1, all))])])
      + methodsFigure() + jaccardFigure()
      + tableBlock('tab-kmers', 'The k-mers of each pair', '"Contained" is the part of the words of one genome that the other genome has, too.', ['Pair', 'Shared 21-mers', 'Contained: first in second', 'Contained: second in first', 'Jaccard index', 'Mash distance', 'Identity (Mash)', 'Identity (containment)', 'ANI (level 4)'], pairNames.map(k => { const p = results.pairs[k]; return [pairBadges(k), num(p.sharedKmers), pct(p.containA), pct(p.containB), fix(p.jaccard, 5), p.mash === null ? 'not defined' : fix(p.mash, 6), p.mash === null ? 'not defined' : identityText(p.mashIdentity) + (p.jaccard < 0.01 ? ' (unreliable)' : ''), identityText(p.containIdentity), identityText(p.ani)]; }))
      + method(['A k-mer and its reverse complement count as one word (canonical k-mer). We compare the complete sets. Mash and sourmash compare a small sample of the set (a sketch), so they have a sampling error. We do not.',
        'If the Jaccard index is below 0.01, the identity from k-mers is not reliable: a few shared repeats or rRNA genes can dominate it.', `The graph with the filled dots is called an UpSet graph (${cite('lex2014')}).`],
        [`J = shared / (A + B - shared)`, `Mash distance D = -(1/k) x ln(2J / (1 + J)) ${cite('ondov2016')}`, 'Identity (Mash) = 1 - D', 'Identity (containment) = (shared / smaller set)^(1/k)', 'Curve: J = c / (2 - c), with c = identity^k'], ['k'], LINUX.kmers,
        ['Mash uses 1,000 k-mers by default. Use a larger sketch (<code>-s 100000</code>) to come closer to the exact value']));
  }

  // ----- level 3 -----
  function dotFigure() {
    const p = P(), d = D(), W = 1000, L = 84, side = 640, H = side + 70, a = p.first, b = p.second;
    const x = v => xOf(a, v, W - L - 20, L), y = v => 14 + side - xOf(b, v, side), ga = seqOf(a), gb = seqOf(b);
    if (!d.blocks.length) return noGraph('fig-dotplot', `Dot plot of genomes ${a} and ${b}`, 'No block aligns, so there is nothing to draw.');
    let s = rect(L, 14, W - L - 20, side, '#fff', '', `stroke="${COLOR.soft}"`);
    for (const t of niceTicks(genome(a).length, 6)) if (t <= genome(a).length) s += line(x(t + 1), 14, x(t + 1), 14 + side) + text(x(t + 1), side + 34, bp(t), 'middle', 'tick');
    for (const t of niceTicks(genome(b).length, 6)) if (t <= genome(b).length) s += line(L, y(t + 1), W - 20, y(t + 1)) + text(L - 8, y(t + 1) + 5, bp(t), 'end', 'tick');
    for (const c of ga.contigs.slice(1)) s += line(x(c.start), 14, x(c.start), 14 + side, COLOR.soft, 1, 'stroke-dasharray="2 4"');
    for (const c of gb.contigs.slice(1)) s += line(L, y(c.start), W - 20, y(c.start), COLOR.soft, 1, 'stroke-dasharray="2 4"');
    if (p.mode !== 'proteins') s += `<rect class="lens" data-lens="dot" y="14" height="${side}" x="${x(state.focus).toFixed(1)}" width="3"/>`;
    for (const v of d.blocks) {
      const odd = v.inverted || v.moved, x1 = x(v.a), x2 = x(v.a + v.lengthA), y1 = y(v.forwardB), y2 = y(v.forwardB + v.lengthB);
      s += line(x1, v.strand ? y2 : y1, x2, v.strand ? y1 : y2, odd ? COLOR.diff : COLOR.path, odd ? 5 : 4, `stroke-linecap="round" data-go="${v.a}" data-tip="${esc(`${num(v.lengthA)} bases at ${where(a, v.a)} in ${a}, ${where(b, v.forwardB)} in ${b}, strand ${strandSign(v.strand)}${v.inverted ? ', inverted' : ''}${v.moved ? ', moved' : ''}`)}"`);
      if (odd) s += `<circle cx="${((x1 + x2) / 2).toFixed(1)}" cy="${((y1 + y2) / 2).toFixed(1)}" r="10" fill="none" stroke="${COLOR.diff}" stroke-width="2.5" pointer-events="none"/>`;
    }
    s += text((L + W) / 2, H - 6, `Position in genome ${a}`, 'middle', 'axis') + `<text transform="translate(16 ${14 + side / 2}) rotate(-90)" text-anchor="middle" class="axis">Position in genome ${b}</text>`;
    return figure('fig-dotplot', `Dot plot of genomes ${a} and ${b}: ${many(d.blocks.length, 'block')}, ${num(p.inverted)} inverted, ${num(p.moved)} moved. <span class="key"><i style="background:${COLOR.path}"></i>same order and direction</span> <span class="key"><i class="ring"></i>inverted or moved</span>`,
      'Each line is a region that aligns between the two genomes. Click a place to see it in level 4.', svg(W, H, `Dot plot of genome ${a} and genome ${b}`, s, 'data-click="dot"'), 'dotplot');
  }
  function mapFigure() {
    const p = P(), d = D(), a = p.first, b = p.second, max = Math.max(genome(a).length, genome(b).length), wide = l => 950 * genome(l).length / max, X = (l, v) => xOf(l, v, wide(l), 40), top = 44, low = 250;
    if (!d.blocks.length) return noGraph('fig-map', 'Map of the blocks', 'No block aligns, so there is nothing to draw.');
    let s = '';
    for (const odd of [false, true]) for (const v of d.blocks) {
      if (Boolean(v.inverted || v.moved) !== odd) continue;
      let u1 = X(b, v.forwardB), u2 = X(b, v.forwardB + v.lengthB);
      const x1 = X(a, v.a), x2 = Math.max(x1 + 0.6, X(a, v.a + v.lengthA));
      if (u2 - u1 < 0.6) u2 = u1 + 0.6;
      if (v.strand) [u1, u2] = [u2, u1];
      s += `<path d="M${x1.toFixed(1)} ${top + 34}L${x2.toFixed(1)} ${top + 34}L${u2.toFixed(1)} ${low}L${u1.toFixed(1)} ${low}Z" fill="${odd ? COLOR.diff : COLOR.path}" fill-opacity="${odd ? 0.75 : 0.38}" ${odd ? `stroke="${COLOR.diff}" stroke-width="1.5"` : ''} data-go="${v.a}" data-tip="${esc(`${num(v.lengthA)} bases: ${where(a, v.a)} in ${a}, ${where(b, v.forwardB)} in ${b}${v.inverted ? ', inverted' : ''}${v.moved ? ', moved' : ''}`)}"/>`;
    }
    [[a, top], [b, low]].forEach(([l, y]) => {
      s += text(4, y + 27, l, 'start', 'genome', `fill="${COLOR[l]}"`) + rect(40, y, wide(l), 34, fillOf(l), `Genome ${l}: ${num(genome(l).length)} bases`);
      for (const c of seqOf(l).contigs.slice(1)) s += line(X(l, c.start), y, X(l, c.start), y + 34, '#fff', 2);
      for (const t of niceTicks(genome(l).length, 8)) if (t < genome(l).length * 0.985) s += text(X(l, t + 1), y === top ? top - 10 : low + 54, t ? bp(t) : '1', t ? 'middle' : 'start', 'tick');
    });
    const odd = d.blocks.filter(v => v.inverted || v.moved).length;
    return figure('fig-map', odd ? `Map of the blocks: ${many(odd, 'block')} ${isAre(odd)} inverted or moved (plum)` : 'Map of the blocks: all of them have the same order and direction',
      `Each band joins a region of genome ${a} (top) with its partner in genome ${b} (bottom). White gaps have no partner.`, svg(1000, 312, `Map of the blocks of genome ${a} and genome ${b}`, s), 'map');
  }
  function blockFigure() {
    const d = D(), s = blocks();
    if (d.blocks.length < 2) return '';
    const edges = [0, 100, 1000, 10000, 100000, 1000000, Infinity], names = ['below 100 bases', '100 to 999 bases', '1,000 to 9,999 bases', '10,000 to 99,999 bases', '100,000 to 999,999 bases', '1 million bases or more'];
    const rows = names.map((name, i) => { const list = s.lengths.filter(v => v >= edges[i] && v < edges[i + 1]); return { label: cap(name), count: list.length, value: sumOf(list), fill: COLOR.path, tip: `${many(list.length, 'block')} with ${num(sumOf(list))} bases` }; }).filter((q, i, all) => all.slice(i).some(v => v.count) && all.slice(0, i + 1).some(v => v.count));
    return figure('fig-blocks', `Length of the blocks: half of the aligned bases are in ${many(s.half, 'block')}, and 90% are in ${many(s.most, 'block')}`, 'Each bar is the number of aligned bases in blocks of this length. The text gives their part of all aligned bases, and the number of blocks.',
      rowChart({ items: rows, labelWidth: 250, label: 'Aligned bases by block length', show: q => (q.count ? `${pct(q.value / s.total, 1)} in ${many(q.count, 'block')}` : 'no block') }), 'blocks', [['Length of the block', 'Blocks', 'Aligned bases', 'Part of the aligned bases'], rows.map(q => [q.label, num(q.count), num(q.value), pct(q.value / s.total)])]);
  }
  function levelSynteny() {
    const p = P(), d = D(), a = p.first, b = p.second, both = d.blocks.filter(v => v.inverted && v.moved).length;
    const notes = p.notes.map(n => (n.code === 'reverse_strand' ? `Genome ${b} (${esc(cutText(n.contigB, 40))}) is written from the opposite strand. This is not an inversion. It is not biology.`
      : `The two files start at different points of the circle. Base 1 of ${esc(cutText(n.contigA, 40))} is at base ${num(n.firstBaseOfAInB)} of ${esc(cutText(n.contigB, 40))}. This is not a rearrangement.`));
    const longest = [...d.blocks].sort((u, v) => v.lengthA - u.lengthA).slice(0, 12), base = v => 100 * v.matches / Math.max(1, v.matches + v.mismatches);
    return section('synteny', `You see: one pixel is about ${num(genome(a).length / 1000)} bases. You do not see: single SNPs.`,
      (notes.length ? `<div class="note">${notes.slice(0, 20).map(n => `<p>${n}</p>`).join('')}${notes.length > 20 ? `<p>There are ${num(notes.length - 20)} more notes of this kind, for other contigs.</p>` : ''}</div>` : '')
      + dotFigure() + mapFigure()
      + tableBlock('tab-synteny', 'The alignment in numbers', '', ['Blocks', 'Aligned part', 'Inverted blocks', 'Moved blocks'], [[num(p.blocks), `${pct(p.afA)} of ${a}, ${pct(p.afB)} of ${b}`, num(p.inverted), num(p.moved) + (both ? ` (${num(both)} of them also inverted)` : '')]])
      + blockFigure()
      + (longest.length ? tableBlock(d.blocks.length < 2 ? 'fig-blocks' : 'tab-blocks', longest.length === 1 ? 'The block' : `The ${num(longest.length)} longest blocks`, 'Click a row to see its first base in level 4.', [`Position in ${a}`, `Position in ${b}`, 'Length', 'Strand', p.mode === 'proteins' ? 'Mismatches' : 'SNPs', 'Identity'], longest.map(v => ({ go: v.a, cells: [cell(a, v.a), cell(b, v.forwardB), num(v.lengthA), strandSign(v.strand), num(v.mismatches), identityText(base(v))] }))) : '')
      + download('blocks', 'Save all blocks (TSV)')
      + method(['1. We find 21-mers that occur exactly once in each genome (anchors). 2. Each anchor grows to a maximal exact match. 3. Matches in the same order are joined into chains by dynamic programming. 4. The best chains are kept, so that each base is used at most once (one-to-one). 5. We search again inside the gaps of a chain. This finds, for example, a short inversion.',
        'A block is "inverted" if its strand differs from the main strand of its contig pair. A block is "moved" if it is not in the longest common order. Circular genomes are handled: the start point does not matter.'],
        ['chain score = matched bases - (1 + shift/10) for each change of diagonal', 'aligned part (AF) = bases in aligned columns (with N) / genome length', 'half of the aligned bases: we add up the blocks from long to short, until the sum is 50% of all bases of the first genome that are in blocks'], ['k', 'chainGap', 'lookBack', 'minBlock', 'stitchGap'], LINUX.synteny,
        ['nucmer reports overlapping alignments. We use each base only once', 'tools that keep repeats show many more short lines']));
  }

  // ----- level 4: three linked views -----
  const REGION = 40000, LETTERS = 64;
  // SNPs for 1,000 aligned bases, and the aligned part, in equal pieces of the first genome
  const density = (k, bins) => once(`density ${k} ${bins}`, () => {
    const p = results.pairs[k], w = p.windows, g = seqOf(p.first), rate = [], part = [];
    for (let i = 0; i < bins; i++) {
      const from = 1 + span(p.first) * i / bins, to = 1 + span(p.first) * (i + 1) / bins;
      let snps = 0, aligned = 0, n = 0;
      const c = contigAt(g, Math.floor((from + to) / 2)), first = w.offsets[c], count = Math.ceil(g.contigs[c].length / p.windowSize);
      const k0 = Math.max(0, Math.floor((from - g.contigs[c].start) / p.windowSize)), k1 = Math.min(count - 1, Math.max(k0, Math.ceil((to - g.contigs[c].start) / p.windowSize) - 1));
      for (let j = k0; j <= k1; j++) { snps += w.snps[first + j]; aligned += w.aligned[first + j]; n += Math.min(p.windowSize, g.contigs[c].length - j * p.windowSize); }
      rate.push(aligned > 100 ? 1000 * snps / aligned : null); part.push(n ? aligned / n : 0);
    }
    return { rate, part };
  });
  // One graph of a rate along genome l. A bar for each piece; tip(i) = the hover text.
  function track(l, rate, { top, base, color = COLOR.diff, tip, high }) {
    const ticks = niceTicks(high, 4), W = 1000, w = W / rate.length, y = v => base - (base - top) * Math.min(1, v / Math.max(high, ticks[ticks.length - 1]));
    let s = ticks.map(t => line(0, y(t), W, y(t))).join('');
    rate.forEach((v, i) => { if (v) s += rect(i * w, Math.min(y(v), base - 1), w * 0.85, Math.max(1, base - y(v)), color); });
    s += ticks.filter(t => t).map(t => text(2, y(t) - 4, String(t), 'start', 'tick halo')).join('');
    if (tip) rate.forEach((v, i) => { s += rect(i * w, top, w, base - top, 'transparent', tip(i)); });
    return { s, y };
  }
  const placeTicks = (l, y, left = 0) => niceTicks(genome(l).length, 8).filter(t => t < genome(l).length * 0.985).map(t => { const x = xOf(l, t + 1, 1000 - left, left), end = x > 970; return text(end ? 1000 : Math.max(1, x), y, t ? bp(t) : '1', end ? 'end' : t ? 'middle' : 'start', 'tick'); }).join('');
  const binPlace = (l, i, bins) => where(l, Math.min(span(l), 1 + Math.floor(span(l) * i / bins)));
  const rateTip = (l, rate, what) => i => `${binPlace(l, i, rate.length)}: ${rate[i] === null ? 'not aligned' : fix(rate[i], 1) + what}`;
  const highest = rate => { let m = 1; for (const v of rate) if (v > m) m = v; return m; };

  function wholeView() {
    const p = P(), a = p.first, bins = 500, { rate, part } = density(state.pair, bins), base = 102;
    let s = track(a, rate, { top: 20, base, high: highest(rate) }).s;
    part.forEach((v, i) => { s += rect(i * 2, base + 4, 2, 20, COLOR.same); if (v < 0.995) s += rect(i * 2, base + 4, 2, 20 * (1 - v), COLOR[a]); });
    s += placeTicks(a, base + 42);
    const tip = rateTip(a, rate, ' SNPs per 1,000 aligned bases');
    for (let i = 0; i < bins; i++) s += rect(i * 2, 0, 2, base + 24, 'transparent', tip(i));
    s += `<rect class="lens" data-lens="whole" y="2" height="${base + 24}" x="0" width="9"/>`;
    return `<p class="viewname">Whole genome ${a}: SNPs per 1,000 aligned bases. Grey band: aligned with ${p.second}.</p>` + svg(1000, 150, `SNP density along genome ${a}`, s, 'data-click="whole"');
  }
  const funnel = (x1, x2) => `<svg class="funnel" viewBox="0 0 1000 20" preserveAspectRatio="none" aria-hidden="true"><polygon points="${x1},0 ${x2},0 1000,20 0,20"/></svg>`;
  function regionBounds() {
    const g = seqOf(P().first), c = g.contigs[contigAt(g, state.focus)], size = Math.min(REGION, c.length);
    const from = Math.max(c.start, Math.min(c.start + c.length - size, state.focus - (size >> 1)));
    return [from, from + size];
  }
  function regionView() {
    const p = P(), d = D(), a = p.first, [from, to] = regionBounds(), W = 1000, x = v => W * (v - from) / (to - from);
    let s = rect(0, 62, W, 22, COLOR[a]);
    for (const v of d.blocks) if (v.a < to && v.a + v.lengthA > from) s += rect(x(Math.max(from, v.a)), 62, x(Math.min(to, v.a + v.lengthA)) - x(Math.max(from, v.a)), 22, COLOR.same);
    let snps = 0, indels = 0;
    for (const v of d.variants) {
      if (v.a < from || v.a >= to) continue;
      if (v.type === SNP) { snps++; s += rect(x(v.a) - 0.6, 24, 1.3, 36, COLOR.diff); }
      else { indels++; const q = x(v.a), up = v.type === INS; if (v.type === DEL && v.length > 200) s += rect(q, 62, x(Math.min(to, v.a + v.length)) - q, 22, COLOR[a]); s += `<path d="M${q - 5} ${up ? 20 : 8}h10l-5 ${up ? -12 : 12}z" fill="${COLOR[up ? p.second : a]}"/>`; }
    }
    for (const i of genesIn(a, from, to)) {
      const o = orfsOf(a)[i], x1 = x(Math.max(from, o.start)), x2 = x(Math.min(to, o.end)), y = o.strand ? 118 : 94, tip = Math.min(8, (x2 - x1) / 2);
      s += `<path d="${o.strand ? `M${x2} ${y}V${y + 18}H${x1 + tip}L${x1} ${y + 9}L${x1 + tip} ${y}Z` : `M${x1} ${y}V${y + 18}H${x2 - tip}L${x2} ${y + 9}L${x2 - tip} ${y}Z`}" fill="#EDF0F5" stroke="${COLOR.soft}" data-go="${Math.floor((o.start + o.end) / 2)}" data-tip="Predicted protein ${i + 1}, ${num((o.end - o.start) / 3 - 1)} amino acids, strand ${strandSign(o.strand)}"/>`;
    }
    s += text(0, 160, where(a, from), 'start', 'tick') + text(W, 160, where(a, to - 1), 'end', 'tick');
    s += `<rect class="lens" x="${Math.max(0, x(state.focus) - 4)}" y="2" width="8" height="136"/>`;
    return `<p class="viewname">${num(to - from)} bases: ${many(snps, 'SNP')} (lines), ${many(indels, 'indel')} (triangles) and predicted proteins (arrows).</p>` + svg(W, 168, 'One region of the genome', s, 'data-click="region"');
  }

  // Alignment columns around a position of the first genome, rebuilt from the block and its variants.
  function columnsAt(position, wide) {
    const d = D(), index = d.blocks.findIndex(v => position >= v.a && position < v.a + v.lengthA), a = P().first, A = seqOf(a).seq, out = [];
    if (index < 0) {
      const c = seqOf(a).contigs[contigAt(seqOf(a), position)], from = Math.max(c.start, position - (wide >> 1));
      for (let q = from; q < Math.min(c.start + c.length, from + wide); q++) out.push({ a: q, x: A[q], b: -1, y: -1, lone: true });
      return { columns: out, block: null };
    }
    const block = d.blocks[index], B = seqOf(P().second).seq, last = B.length - 1;
    const base = q => (block.strand ? (B[last - q] < 4 ? 3 - B[last - q] : B[last - q]) : B[q]);
    let qa = block.a, qb = block.b;
    const end = block.a + block.lengthA, wanted = position - (wide >> 1);
    const push = (ca, cb) => { if (out.length < wide && (ca >= wanted || (ca < 0 && qa >= wanted))) out.push({ a: ca, x: ca < 0 ? -1 : A[ca], b: cb < 0 ? -1 : block.strand ? last - cb : cb, y: cb < 0 ? -1 : base(cb) }); };
    const indels = indelsOf().get(index) || [];
    for (let i = 0; out.length < wide && qa < end;) {
      const v = indels[i], stop = v ? (v.type === INS ? v.a + 1 : v.a) : end;
      if (stop < wanted) { qb += stop - qa; qa = stop; }
      while (qa < stop && out.length < wide) { if (qa < wanted) { const jump = Math.min(stop, wanted) - qa; qa += jump; qb += jump; continue; } push(qa, qb); qa++; qb++; }
      if (!v || out.length >= wide) break;
      if (v.type === INS) for (let k = 0; k < v.length; k++, qb++) push(-1, qb); else for (let k = 0; k < v.length; k++, qa++) push(qa, -1);
      i++;
    }
    return { columns: out, block };
  }
  function letterView() {
    const p = P(), { columns, block } = columnsAt(state.focus, LETTERS), tile = (here, code, diff, label) => (code < 0 ? `<i class="gap${here ? ' here' : ''}">-</i>` : `<i class="${here ? 'here ' : ''}${code === 0 || code === 2 ? 'pu' : code < 4 ? 'py' : 'n'}${diff ? ' diff' : label ? ' lone' + label : ''}">${BASES[code]}</i>`);
    const row = (key, other, label) => `<div class="row"><b class="badge g${label}">${label}</b>${columns.map(c => tile(c.a === state.focus, c[key], !c.lone && c[key] >= 0 && c[other] >= 0 && c[key] !== c[other], c[key] >= 0 && c[other] < 0 ? label : '')).join('')}</div>`;
    const here = new Set(columns.map(c => c.a)), index = D().blocks.indexOf(block), all = D().variants.filter(v => v.block === index && here.has(v.a)), chosen = all.find(v => v.a === state.focus);
    const first = columns.find(c => c.a >= 0), last = [...columns].reverse().find(c => c.a >= 0);
    return `<p class="viewname">${columns.length} columns, ${cell(p.first, first.a)} to ${cell(p.first, last.a)}. Square: purine (A, G). Round: pyrimidine (C, T).</p>
      <div class="letters">${row('x', 'y', p.first)}${block ? row('y', 'x', p.second) : ''}</div>
      ${block ? '' : `<p>This place of genome ${p.first} is not aligned with genome ${p.second}.</p>`}
      ${block ? `<p class="calls">${chosen ? describe(chosen) : 'No difference at the selected base.'}${all.length - (chosen ? 1 : 0) > 0 ? ` This view has ${many(all.length - (chosen ? 1 : 0), chosen ? 'more difference' : 'difference')}. Level 6 lists them.` : ''}</p>` : ''}`;
  }
  function describe(v) {
    const p = P(), a = cell(p.first, v.a), effect = v.orf >= 0 ? ` Protein ${num(v.orf + 1)}${v.type === SNP && v.codon ? `, codon ${num(v.codon)}: ${amino(v.aaFrom)} to ${amino(v.aaTo)}` : ''} (${effectWords(v)}).` : ' Outside predicted proteins.';
    const what = v.type === SNP ? `SNP at ${a}: base ${BASES[v.ref]} in genome ${p.first}, base ${BASES[v.alt]} in genome ${p.second}.` : `${v.type === INS ? 'Insertion' : 'Deletion'} at ${a}: ${many(v.length, 'base')} only in genome ${v.type === INS ? p.second : p.first}.${v.last > v.a ? ` The same change can also be written up to ${many(v.last - v.a, 'base')} to the right.` : ''}`;
    const reads = [['readA', p.first], ['readB', p.second]].filter(([k]) => v[k]).map(([k, l]) => ` Reads of ${l}: ${VERDICT[v[k]]}${(v[k + 'Own'] ?? -1) >= 0 && (v[k + 'Other'] ?? -1) >= 0 ? ` (${v[k + 'Own']} show the own allele, ${v[k + 'Other']} the other)` : ''}.`).join('');
    return what + effect + (v.zone ? ` Note: ${zoneWords(v.zone)}.` : '') + reads;
  }

  function densityFigure() {
    const p = P(), a = p.first, top = topWindows(), bins = 500, { rate } = density(state.pair, bins);
    if (!top.length) return noGraph('fig-density', 'The windows with most SNPs', `There is no SNP between ${a} and ${p.second}. So no window is in the list.`);
    // the numbers 1 to 10 stand in rows above the graph, so that they never cover each other
    const rows = [], marks = [...top].sort((u, v) => u.from - v.from).map(w => { const x = Math.min(988, Math.max(12, xOf(a, (w.from + w.to) / 2, 1000))); let r = 0; while (rows[r] !== undefined && x - rows[r] < 26) r++; rows[r] = x; return { ...w, x, r }; });
    const above = rows.length * 24 + 12, t = track(a, rate, { top: above, base: above + 170, high: highest(rate), tip: rateTip(a, rate, ' SNPs per 1,000 aligned bases') });
    let s = t.s;
    for (const m of marks) s += line(m.x, m.r * 24 + 22, m.x, above + 168, COLOR.ink, 1, 'stroke-dasharray="2 4" pointer-events="none"') + `<g data-go="${m.from}" data-tip="${esc(`Number ${m.rank}: ${many(m.snps, 'SNP')} in the window from ${where(a, m.from)}`)}"><circle cx="${m.x.toFixed(1)}" cy="${m.r * 24 + 12}" r="11" fill="${COLOR.ink}"/><text x="${m.x.toFixed(1)}" y="${m.r * 24 + 17}" text-anchor="middle" class="onfill">${m.rank}</text></g>`;
    s += line(0, above + 170, 1000, above + 170, COLOR.soft, 1.5) + placeTicks(a, above + 190) + text(500, above + 214, `Position in genome ${a}`, 'middle', 'axis');
    const mean = 1000 * p.snps / (p.matches + p.snps), best = top[0];
    return figure('fig-density', `SNPs per 1,000 aligned bases along genome ${a}: the highest window has ${num(best.snps)}, the mean is ${fix(mean, mean < 0.1 ? 3 : 1)}`,
      `Each bar is 1/${bins} of the genome (about ${num(genome(a).length / bins)} bases), so it can be lower than the best window in it. The numbers mark the ${top.length === 1 ? 'only window' : `${top.length} windows`} with ${top.length < 10 ? 'SNPs' : 'most SNPs'}. The table below lists them. A high bar without a number has only few aligned bases.`, svg(1000, above + 222, `SNP density along genome ${a}, with the windows that have most SNPs`, s), 'density')
      + tableBlock('tab-windows', top.length < 10 ? `${allOf(top.length, 'window')} with SNPs` : 'The ten windows of 1,000 bases with most SNPs', 'Click a row to see its first base above. The genes are the numbers of the predicted proteins.', ['No.', `Position in ${a}`, 'SNPs', 'Indels', 'Aligned bases', 'Identity', `Genes of ${a}`],
        top.map(w => ({ go: w.from, cells: [w.rank, `${cell(a, w.from)} to ${cell(a, w.to - 1)}`, num(w.snps), num(w.indels), num(w.aligned), identityText(100 - 100 * w.snps / w.aligned), geneNames(genesIn(a, w.from, w.to))] })));
  }
  function identityFigure() {
    const w = P().windows, low = 80, bins = Array.from({ length: 41 }, (_, i) => ({ from: low + i * 0.5, value: 0 }));
    let used = 0, perfect = 0;
    w.aligned.forEach((n, i) => { if (n < 500) return; used++; const id = 100 - 100 * w.snps[i] / n; if (w.snps[i] === 0) perfect++; bins[Math.max(0, Math.min(40, Math.floor((id - low) * 2)))].value++; });
    if (!used) return noGraph('fig-identity', 'Identity of the windows', 'No window of 1,000 bases has 500 aligned bases or more.');
    const name = i => (i === 40 ? '100%' : i === 0 ? 'below 80.5%' : `${bins[i].from}% to ${bins[i].from + 0.5}%`);
    const items = bins.map((b, i) => ({ value: b.value, label: i % 4 === 0 ? b.from + '%' : '', fill: i === 40 ? COLOR.same : COLOR.diff, tip: `${many(b.value, 'window')}: ${name(i)}` }));
    return figure('fig-identity', `Identity of ${many(used, 'window')} of 1,000 bases: ${num(perfect)} (${pct(perfect / used, 1)}) ${perfect === 1 ? 'has' : 'have'} no SNP (grey bar)`,
      'Each bar is the number of windows with this identity. A long tail to the left means that some regions are much more different than others.', barChart({ items, xTitle: 'Identity of the window', yTitle: 'Windows', label: 'Identity of windows' }), 'identity', [['Identity', 'Windows', 'Part of all windows'], bins.map((b, i) => [name(i), num(b.value), pct(b.value / used)]).filter((q, i) => bins[i].value)]);
  }
  // Windows in groups by their number of SNPs: seen, and expected by chance
  const poissonRows = () => once('poisson rows ' + state.pair, () => {
    const s = spread(), most = Math.max(5, Math.min(s.most, Math.ceil(s.mean + 8 * Math.sqrt(s.mean)))), step = Math.max(1, Math.ceil(most / 30)), limit = step * Math.ceil((most + 1) / step), expected = poissonWindows(s, limit), rows = [];
    for (let k = 0; k <= limit; k += step) {
      const last = k >= limit, to = last ? Infinity : k + step - 1, seen = s.sorted.filter(v => v >= k && v <= to).length;
      rows.push({ name: last ? `${k} or more` : step === 1 ? String(k) : `${k} to ${to}`, value: seen, mark: last ? expected[limit] : sumOf(expected.slice(k, k + step)), first: k, last });
    }
    return { rows, none: expected[0] };
  });
  function poissonFigure() {
    const s = spread(), p = P();
    if (!s.testable) return noGraph('fig-poisson', 'Are the SNPs clustered?', p.snps ? `There ${p.snps === 1 ? 'is' : 'are'} only ${many(s.total, 'SNP')} in ${many(s.count, 'window')} with 500 aligned bases or more. We need at least 20 SNPs and 20 windows for this test.` : 'There is no SNP. So there is nothing to test.');
    const { rows, none } = poissonRows();
    const every = Math.ceil(rows.length / 14), small = v => (v < 0.05 ? '<0.1' : v < 100 ? fix(v, 1) : num(v));
    const items = rows.map((r, i) => ({ value: r.value, mark: r.mark, label: r.last ? `${r.first}+` : i % every === 0 && i < rows.length - 2 ? String(r.first) : '', fill: COLOR.diff, tip: `${r.name} SNPs: ${many(r.value, 'window')}, ${small(r.mark)} expected by chance` }));
    const verdictWords = s.index > 1 + s.noise ? 'the SNPs are clustered' : s.index < 1 - s.noise ? 'the SNPs are spread more evenly than by chance' : 'chance alone can explain the pattern';
    return figure('fig-poisson', `Are the SNPs clustered? The index of dispersion is ${fix(s.index, 1)}: ${verdictWords}`,
      `Bars: windows that we see. <span class="key"><i class="ring dark"></i>windows that we expect if chance alone places the SNPs</span> By chance, ${small(none)} windows would have no SNP. We see ${num(s.none)}.`,
      barChart({ items, xTitle: 'SNPs in a window of 1,000 bases', yTitle: 'Windows', label: 'Windows by number of SNPs, observed and expected' }), 'poisson', [['SNPs in the window', 'Windows observed', 'Windows expected by chance'], rows.map(r => [r.name, num(r.value), small(r.mark)])]);
  }
  function spacingFigure() {
    const g = gaps().gaps;
    if (g.length < 20) return noGraph('fig-spacing', 'Distance to the next SNP', g.length ? `There ${g.length === 1 ? 'is' : 'are'} only ${many(g.length, 'pair')} of neighbouring SNPs in one block. We need at least 20 for this graph.` : 'There are no neighbouring SNPs in one block.');
    const rate = g.length / sumOf(g), edges = [1, 2, 3], rows = [];
    for (let v = 4; v <= g[g.length - 1]; v = (v - 1) * 2 + 1) edges.push(v);
    const beyond = d => (rate >= 1 ? (d < 1 ? 1 : 0) : power(1 - rate, d));       // part of the distances above d, if chance alone places the SNPs
    edges.forEach((from, i) => { const to = i + 1 < edges.length ? edges[i + 1] - 1 : from < 4 ? from : (from - 1) * 2; rows.push({ from, to, value: g.filter(v => v >= from && v <= to).length, mark: g.length * (beyond(from - 1) - beyond(to)) }); });
    const near = middle(g), mean = sumOf(g) / g.length, close = rows.slice(0, 5), seen = sumOf(close.map(r => r.value)), chance = sumOf(close.map(r => r.mark)), label = r => (r.from === r.to ? String(r.from) : `${num(r.from)}-${num(r.to)}`);
    return figure('fig-spacing', `Distance to the next SNP: the median is ${many(near, 'base')}, the mean is ${fix(mean, 0)}`,
      `<span class="key"><i class="ring dark"></i>expected if chance alone places the SNPs</span> ${num(seen)} pairs are ${close[close.length - 1].to} bases apart or closer. By chance it would be ${num(chance)}.`,
      barChart({ items: rows.map((r, i) => ({ value: r.value, mark: r.mark, label: rows.length > 14 && i % 2 ? '' : num(r.from), fill: COLOR.diff, tip: `${label(r)} bases: ${many(r.value, 'pair')}, ${fix(r.mark, 1)} expected by chance` })), xTitle: 'Distance to the next SNP (bases). The number is the start of each group.', yTitle: 'Pairs of neighbouring SNPs', label: 'Distances between neighbouring SNPs' }), 'spacing', [['Distance (bases)', 'Pairs observed', 'Pairs expected by chance'], rows.map(r => [label(r), num(r.value), r.mark < 0.05 ? '<0.1' : fix(r.mark, 1)])]);
  }
  function levelLandscape() {
    const p = P();
    if (p.mode === 'proteins') return section('landscape', 'You see: windows of 1,000 bases.', locked(tooFar()));
    const [button, panel] = explain('zoom');
    return section('landscape', 'You see: from the whole genome down to one base. Click a view, or use the arrow buttons.',
      `<figure class="zoomer" id="fig-zoom"><figcaption>One place, three scales</figcaption><div class="steps"><button data-step="-1">Previous difference</button><button data-step="1">Next difference</button><label>Go to position <input id="goto" size="16" autocomplete="off"></label><button data-goto>Go</button><span id="goto-note" role="status"></span></div><div id="zoomer"></div><div class="under">${button}</div>${panel}</figure>`
      + densityFigure() + poissonFigure() + spacingFigure() + identityFigure()
      + tableBlock('tab-landscape', 'The distance between the two genomes', '', ['Measure', 'Value'], [['ANI (our method)', identityText(p.ani)], ['Aligned part', `${pct(p.afA)} of ${p.first}, ${pct(p.afB)} of ${p.second}`], ['SNPs per 1,000 aligned bases', fix(1000 * p.snps / (p.matches + p.snps), 3)], ['Distance corrected for repeated changes (Jukes-Cantor)', p.distanceJC === null ? 'not available' : fix(p.distanceJC, 6)], ['Longest stretch without a difference', gaps().free.length ? `${many(gaps().free.length, 'base')} at ${cell(p.first, gaps().free.a)}` : 'none']])
      + method(['Between two anchors we align every base with dynamic programming (affine gaps). A stretch below 80% identity is not used for SNPs. It becomes a "divergent" segment (level 5). At the ends of a block we continue base by base with a stricter score. If a contig ends there, we also try its other end, because the genome may be a circle.',
        `${LIMITS.speciesAni.text} ${cite('richter2009')}, ${cite('goris2007')}. ${LIMITS.gapLow.text} ${cite('jain2018')}. This limit is debated: ${cite('murray2021')}. ${LIMITS.strainAni.text} ${cite('rodriguez2024')}. ${LIMITS.lettersAni.text} ${cite('yoon2017')}. ${LIMITS.minAf.text} ${cite('shaw2023')}.`,
        `The index of dispersion compares the variation between windows with the variation that chance gives (${cite('fisher1922')}). We use windows with 500 aligned bases or more. If more than about 5% of the bases are SNPs, chance gives an index a little below 1.`],
        ['ANI = 100 x matches / (matches + SNPs). Indels are not in this number', 'Jukes-Cantor distance = -3/4 x ln(1 - 4/3 x p), p = SNPs / aligned bases', `Gap alignment: ${cite('gotoh1982')}`,
          'Index of dispersion = sum of (x - e)^2 / e over all windows, divided by (windows - 1). x = SNPs in the window, e = r x aligned bases of the window, r = all SNPs / all aligned bases', 'Range by chance: 1 plus or minus (2 x square root of 2 / (windows - 1) + 2 / SNPs). The last part corrects for small numbers: one single pair of SNPs in one window is no cluster', 'Expected windows with k SNPs = sum over all windows of the Poisson probability of k, with the mean e',
          'Expected pairs with a distance above d = pairs x (1 - r)^d, with r = 1 / mean distance'], ['match', 'mismatch', 'gapOpen', 'gapExtend', 'endMismatch', 'endGapOpen', 'endWindow', 'splitCells', 'maxCells', 'breakIdentity', 'breakScore'], LINUX.landscape,
        ['dnadiff counts every indel base as an error in its AvgIdentity, so its value is lower', 'FastANI and skani use fragments or k-mers, and skani corrects its value with a trained model', 'each tool decides in its own way which divergent regions still align', 'another window size gives another index of dispersion']));
  }

  // ----- level 5 -----
  const KINDS = () => [`only ${P().first}`, `only ${P().second}`, 'divergent', 'inverted', 'moved'];
  const kindColor = kind => (kind.startsWith('only ') ? COLOR[kind.slice(5)] : COLOR.diff);
  const pin = (e, x, y, r) => { // circle = extra piece, hollow circle = divergent, diamond = inverted or moved
    const tip = `${num(e.length)} bases at ${where(e.label, e.start)} in genome ${e.label}: ${e.kind}, ${e.note}. ${many(e.genes, 'predicted gene')}`, go = e.focus === null ? '' : ` data-go="${e.focus}"`, color = kindColor(e.kind);
    return e.kind === 'inverted' || e.kind === 'moved' ? `<path d="M${x.toFixed(1)} ${(y - r - 1).toFixed(1)}l${r + 1} ${r + 1}l${-r - 1} ${r + 1}l${-r - 1} ${-r - 1}z" fill="${color}" fill-opacity=".75" stroke="#fff" data-tip="${esc(tip)}"${go}/>`
      : `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${r}" fill="${e.kind === 'divergent' ? '#fff' : color}" fill-opacity=".75" stroke="${e.kind === 'divergent' ? COLOR.diff : '#fff'}" stroke-width="${e.kind === 'divergent' ? 2.5 : 1}" data-tip="${esc(tip)}"${go}/>`;
  };
  function eventFigure() {
    const list = pieces(), rows = KINDS(), W = 1000, L = 190, top = 10, H = rows.length * 58 + 60;
    const max = Math.max(1000, ...list.slice(0, 1).map(e => e.length)), decades = Math.ceil(log10(max) - 0.0001), x = v => L + (W - L - 110) * (log10(v) - log10(50)) / (decades - log10(50));
    let s = '';
    for (const t of [50, 100, 1000, 10000, 100000, 1000000, 10000000]) if (t <= Math.pow(10, decades) * 1.01) s += line(x(t), top, x(t), H - 50) + text(x(t), H - 30, bp(t), 'middle', 'tick');
    rows.forEach((r, i) => {
      const own = list.filter(e => e.kind === r), y = top + 29 + i * 58;
      s += text(L - 14, y + 6, cap(r), 'end', 'value') + line(L, y, W - 110, y);
      own.forEach((e, k) => { s += pin(e, x(Math.max(50, e.length)), y + ((k * 7) % 5 - 2) * 7, 7); });
      s += text(W - 100, y - 2, num(own.length), 'start', 'value') + text(W - 100, y + 16, bp(sumOf(own.map(e => e.length))), 'start', 'tick');
    });
    s += text((L + W - 110) / 2, H - 6, 'Size (logarithmic)', 'middle', 'axis');
    return figure('fig-events', `${many(list.length, 'structural difference')} of 50 bases or more: the largest has ${many(list[0].length, 'base')}`, `Each mark is one piece. The numbers on the right are the count and the sum of the bases. For divergent, inverted and moved pieces, this is the length in genome ${P().first}.`, svg(W, H, 'Structural differences by size', s), 'events',
      [['Kind', 'Pieces', 'Bases', 'Longest', 'Also found elsewhere', 'Predicted genes in them'], rows.map(r => { const own = list.filter(e => e.kind === r); return [cap(r), num(own.length), num(sumOf(own.map(e => e.length))), own.length ? num(own[0].length) : '-', r.startsWith('only ') ? num(own.filter(e => e.copy).length) : '-', num(sumOf(own.map(e => e.genes)))]; })]);
  }
  function placesFigure() {
    const list = pieces(), p = P(), max = Math.max(1000, list[0].length), decades = Math.ceil(log10(max) - 0.0001), H = 150, L = 74;
    let s = '', y0 = 46;
    for (const l of [p.first, p.second]) {
      const own = list.filter(e => e.label === l), y = v => y0 + H * (1 - (log10(Math.max(50, v)) - log10(50)) / (decades - log10(50)));
      s += text(0, y0 - 28, `Genome ${l}: ${many(own.length, 'piece')}`, 'start', 'axis');
      for (const t of [100, 1000, 10000, 100000, 1000000, 10000000]) if (t <= Math.pow(10, decades) * 1.01) s += line(L, y(t), 1000, y(t)) + text(L - 8, y(t) + 5, bp(t), 'end', 'tick');
      for (const e of own) { const x = xOf(l, e.start + e.length / 2, 1000 - L, L); s += line(x, y0 + H, x, y(e.length), kindColor(e.kind), 1.2, 'stroke-opacity=".55"'); }
      for (const e of own) s += pin(e, Math.min(995, xOf(l, e.start + e.length / 2, 1000 - L, L)), y(e.length), 5);
      s += line(L, y0 + H, 1000, y0 + H, COLOR.soft, 1.5) + placeTicks(l, y0 + H + 20, L);
      y0 += H + 88;
    }
    const spots = 20, count = l => { const c = new Array(spots).fill(0); for (const e of list) if (e.label === l) c[Math.min(spots - 1, Math.floor(spots * (e.start - 1) / span(l)))]++; return c; }, c = count(p.first), empty = c.filter(v => v === 0).length;
    return figure('fig-places', `Where the pieces are: ${empty ? `${20 - empty} of 20 equal parts` : 'all 20 equal parts'} of genome ${p.first} have at least one piece`, `The pieces of genome ${p.second} have their own graph, because their positions belong to genome ${p.second}. Filled circle: extra piece. Hollow circle: divergent. Diamond: inverted or moved.`, svg(1000, y0 - 62, 'Position of the structural differences', s), 'places',
      [[`Part of the genome`, `Pieces of ${p.first}`, `Pieces of ${p.second}`], c.map((v, i) => [`${5 * i}% to ${5 * i + 5}%`, num(v), num(count(p.second)[i])])]);
  }
  function sizesFigure() {
    const p = P(), list = pieces().filter(e => e.kind === `only ${p.first}` || e.kind === `only ${p.second}` || e.kind === 'divergent'), edges = [50, 200, IS_SIZE[0], IS_SIZE[1] + 1, 10000, 50000, Infinity];
    if (!list.length) return noGraph('fig-sizes', 'Size groups', 'No piece is extra or divergent.');
    const names = ['50 to 199', '200 to 699', '700 to 2,500 (IS size)', '2,501 to 9,999', '10,000 to 49,999', '50,000 or more'], kinds = [`only ${p.first}`, `only ${p.second}`, 'divergent'], fills = [fillOf(p.first), fillOf(p.second), COLOR.diff];
    const cells = names.map((_, i) => kinds.map(k => list.filter(e => e.kind === k && e.length >= edges[i] && e.length < edges[i + 1]))), is = list.filter(e => e.kind !== 'divergent' && e.length >= IS_SIZE[0] && e.length <= IS_SIZE[1]), again = mobile(p.first).again + mobile(p.second).again;
    return figure('fig-sizes', is.length ? `Size groups: ${many(is.length, 'extra piece')} ${is.length === 1 ? 'has' : 'have'} the size of an insertion sequence, and ${num(again)} ${again === 1 ? 'occurs' : 'occur'} again in the same genome` : 'Size groups: no extra piece has the size of an insertion sequence', `<span class="key"><i style="background:${COLOR[p.first]}"></i>only ${p.first}</span><span class="key"><i style="background:${COLOR[p.second]}"></i>only ${p.second}</span><span class="key"><i style="background:${COLOR.diff}"></i>divergent</span>`,
      groupChart({ groups: names.map((label, i) => ({ label, bars: kinds.map((k, j) => ({ value: cells[i][j].length, fill: fills[j], tip: `${many(cells[i][j].length, 'piece')} (${k}) with ${label} bases, ${num(sumOf(cells[i][j].map(e => e.length)))} bases in all` })) })), xTitle: 'Size of the piece (bases)', yTitle: 'Pieces', label: 'Size of the pieces' }), 'sizes',
      [['Size (bases)', ...kinds.map(k => `${cap(k)}: pieces`), ...kinds.map(k => `${cap(k)}: bases`)], names.map((n, i) => [n, ...cells[i].map(q => num(q.length)), ...cells[i].map(q => num(sumOf(q.map(e => e.length))))])]);
  }
  function levelEvents() {
    const p = P(), list = pieces(), see = 'You see: differences of 50 bases or more. You do not see: SNPs.';
    if (!list.length) return section('events', see, '<p>There is no structural difference of 50 bases or more.</p>');
    const warnFar = p.mode === 'proteins' && !p.copies ? `<div class="note"><p>These genomes are very different. Most segments are listed because they do not align, not because a piece was gained or lost.</p></div>` : '';
    const share = e => (e.share === undefined ? '-' : e.share === null ? 'not known' : `${pct(e.share, 0)}${e.copy ? ' (a copy)' : ''}`);
    return section('events', see, warnFar + eventFigure() + placesFigure() + sizesFigure()
      + tableBlock('tab-events', list.length > 15 ? `The 15 largest of ${num(list.length)} pieces` : allOf(list.length, 'piece'), '"Found elsewhere" is the part of the 21-mers of this piece that the other genome has. With 80% or more, the piece is an extra copy.', ['Kind', 'Genome', 'Position', 'Length', 'GC content', 'Predicted genes', 'Found elsewhere', 'Note'], list.slice(0, 15).map(e => ({ go: e.focus ?? undefined, cells: [`<span class="nowrap">${e.kind}</span>`, badge(e.label), cell(e.label, e.start), num(e.length), e.gc === null ? '-' : fix(e.gc, 1) + '%', num(e.genes), share(e), esc(e.note)] })))
      + download('segments', 'Save all unaligned segments (TSV)') + '<p class="small">This file has the unaligned segments only. Indels of 50 bases or more are in the file of level 6. Inverted and moved blocks are in the file of level 3.</p>'
      + method(['We list indels of 50 bases or more inside blocks, and all segments outside the blocks. Blocks and segments together contain every base exactly once.', '"Also found elsewhere" means: at least 80% of the 21-mers of this piece occur in the other genome. Then the piece is probably an extra copy of a repeat.', '"Divergent": both genomes have a piece here, of similar size (the shorter is at least half of the longer), but the pieces do not align at 80% identity.',
        `Most insertion sequences have 700 to 2,500 bases (${cite('mahillon1998')}).`], ['Predicted genes in a piece = genes with at least half of their bases inside the piece', 'A piece occurs again in the same genome if at least 80% of its 21-mers occur two times or more in this genome (both strands)', 'GC content of a piece = (G + C) / (A + C + G + T) of the piece'], ['largeEvent', 'copyShare', 'pairedSize', 'breakIdentity', 'breakScore'], LINUX.events,
        ['other tools use other smallest sizes for a structural variant', 'the exact ends of a piece can move if its two ends are the same (a repeat)']));
  }

  // ----- level 6 -----
  function matrixFigure() {
    const p = P(), max = Math.max(1, ...p.snpsByChange), size = 92, L = 210;
    let s = '';
    for (let r = 0; r < 4; r++) {
      s += text(L - 18, 64 + r * size + size / 2 + 8, 'ACGT'[r], 'end', 'big') + text(L + r * size + size / 2, 50, 'ACGT'[r], 'middle', 'big');
      for (let c = 0; c < 4; c++) {
        const v = p.snpsByChange[r * 4 + c], x = L + c * size, y = 64 + r * size;
        if (r === c) { s += rect(x + 1, y + 1, size - 2, size - 2, '#F3F5F8') + text(x + size / 2, y + size / 2 + 6, 'same', 'middle', 'tick'); continue; }
        const share = v / max, shade = ['#F7E3EC', '#E2A9C3', '#C25E8B', '#8B0F50'][Math.min(3, Math.floor(share * 3.999))], transition = (r + c) % 2 === 0;
        s += rect(x + 1, y + 1, size - 2, size - 2, shade, `Base ${'ACGT'[r]} in genome ${p.first}, base ${'ACGT'[c]} in genome ${p.second}: ${many(v, 'SNP')} (${transition ? 'transition' : 'transversion'})`, transition ? `stroke="${COLOR.ink}" stroke-width="3"` : '');
        s += `<text x="${x + size / 2}" y="${y + size / 2 + 7}" text-anchor="middle" class="cell" style="fill:${share >= 0.5 ? '#fff' : COLOR.ink}" pointer-events="none">${num(v)}</text>`;
      }
    }
    s += text(L + 2 * size, 20, `Genome ${p.second}`, 'middle', 'axis') + text(6, 64 + 2 * size, `Genome ${p.first}`, 'start', 'axis');
    const total = p.snps, tx = 640;
    s += text(tx, 90, 'Transitions (thick frame)', 'start', 'value') + rect(tx, 102, 330 * (total ? p.transitions / total : 0), 30, COLOR.diff) + text(tx, 156, `${num(p.transitions)} (${total ? pct(p.transitions / total, 1) : '0%'})`, 'start', 'value');
    s += text(tx, 206, 'Transversions', 'start', 'value') + rect(tx, 218, 330 * (total ? p.transversions / total : 0), 30, '#C25E8B') + text(tx, 272, `${num(p.transversions)} (${total ? pct(p.transversions / total, 1) : '0%'})`, 'start', 'value');
    s += text(tx, 330, `Ts/Tv ratio: ${p.transversions ? fix(p.transitions / p.transversions) : 'not available'}`, 'start', 'big') + text(tx, 356, 'If all changes were equally likely: 0.50', 'start', 'tick');
    return figure('fig-matrix', `${many(p.snps, 'SNP')} by type of change: ${num(p.transitions)} ${p.transitions === 1 ? 'is a transition' : 'are transitions'}, ${num(p.transversions)} ${p.transversions === 1 ? 'is a transversion' : 'are transversions'}`,
      `The row is the base in genome ${p.first}, and the column is the base in genome ${p.second}. Dark fields have the most SNPs.`, svg(1000, 448, 'SNPs by type of change', s), 'matrix');
  }
  function classesFigure() {
    const p = P(), list = classes(), name = q => `${q.from} to ${q.to}`, best = [...list].sort((u, v) => v.rate - u.rate)[0];
    return figure('fig-classes', `Six classes of SNPs: the highest rate is ${name(best)}, with ${fix(best.rate, best.rate < 0.1 ? 4 : 2)} SNPs per 1,000 ${best.from} pairs`, `The first pair is in genome ${p.first}, and the second pair is in genome ${p.second}. The thick frame marks transitions.`,
      rowChart({ items: list.map(q => ({ label: name(q), value: q.rate, count: q.count, fill: q.transition ? COLOR.diff : '#C25E8B', tip: `${name(q)}: ${many(q.count, 'SNP')} at ${num(q.sites)} aligned ${q.from} pairs` })), labelWidth: 170, valueWidth: 260, label: 'Rate of the six classes of SNPs', show: q => `${fix(q.value, q.value && q.value < 0.1 ? 4 : 2)} per 1,000 (${many(q.count, 'SNP')})` }), 'classes',
      [['Class', 'Type', 'SNPs', 'Part of all SNPs', `Aligned pairs of this type in ${p.first}`, 'SNPs per 1,000 pairs'], list.map(q => [name(q), q.transition ? 'transition' : 'transversion', num(q.count), pct(q.count / p.snps, 1), num(q.sites), fix(q.rate, 4)])]);
  }
  function codonFigure() {
    const c = changes().codon, sum = sumOf(c), p = P();
    if (!sum) return noGraph('fig-codon', 'SNPs by position in the codon', 'No SNP is inside a predicted gene.');
    const names = ['First position', 'Second position', 'Third position'];
    return figure('fig-codon', `Position in the codon: ${pct(c[2] / sum, 1)} of ${many(sum, 'SNP')} in predicted genes ${sum === 1 ? 'is' : 'are'} at the third position`, `Without selection, each position would have about one third of the SNPs. These are the genes of genome ${p.first}.`,
      rowChart({ items: names.map((label, i) => ({ label, value: c[i], fill: i === 2 ? COLOR.same : COLOR.diff, tip: `${label}: ${many(c[i], 'SNP')}` })), label: 'SNPs by position in the codon', total: sum }), 'codon', [['Position in the codon', 'SNPs', 'Part', 'Expected without selection'], names.map((n, i) => [n, num(c[i]), pct(c[i] / sum, 1), '33.3%'])]);
  }
  function indelFigure() {
    const p = P(), N = 30, W = 1000, H = 372, mid = 160, ins = n => p.indelLengths['+' + n] || 0, del = n => p.indelLengths['-' + n] || 0, lengths = Array.from({ length: N }, (_, i) => i + 1);
    if (!(p.ins + p.del)) return noGraph('fig-indels', 'Indels by length', 'There is no insertion and no deletion.');
    const longer = sign => Object.entries(p.indelLengths).filter(([k]) => k[0] === sign && Number(k.slice(1)) > N).reduce((q, [, v]) => q + v, 0), high = Math.max(1, ...lengths.map(ins), ...lengths.map(del), longer('+'), longer('-'));
    let t = '';
    const ones = ins(1) + del(1);
    [...lengths, 0].forEach((n, i) => {
      const x = 60 + i * 30, up = n ? ins(n) : longer('+'), down = n ? del(n) : longer('-'), h = v => (v ? Math.max(2, 118 * v / high) : 0), name = n ? many(n, 'base') : `more than ${N} bases`;
      t += rect(x, mid - h(up), 26, h(up), fillOf(p.second)) + rect(x, mid + 26, 26, h(down), fillOf(p.first)) + rect(x, 20, 28, 290, 'transparent', `${name}: ${many(up, 'insertion')}, ${many(down, 'deletion')}`);
      t += text(x + 13, mid + 19, n || '>30', 'middle', n % 3 === 0 && n ? 'tick strong' : 'tick');
      if (up && (up === high || n === 1 || !n)) t += text(x + 13, mid - h(up) - 5, num(up), 'middle', 'tick');
      if (down && (down === high || n === 1 || !n)) t += text(x + 13, mid + 42 + h(down), num(down), 'middle', 'tick');
    });
    t += text(60, 16, `Extra bases in ${p.second} (${many(p.ins, 'insertion')}, ${many(p.insBases, 'base')})`, 'start', 'axis') + text(60, H - 6, `Extra bases in ${p.first} (${many(p.del, 'deletion')}, ${many(p.delBases, 'base')}). Bold lengths keep the reading frame.`, 'start', 'axis');
    return figure('fig-indels', `${many(p.ins + p.del, 'indel')} by length: ${num(ones)} (${pct(ones / (p.ins + p.del), 1)}) ${ones === 1 ? 'has' : 'have'} one base only`, 'Bars above the line are insertions, and bars below the line are deletions. The numbers in the middle are the length in bases.', svg(W, H, 'Indels by length', t), 'indels',
      [['Length (bases)', `Insertions (extra in ${p.second})`, `Deletions (extra in ${p.first})`], [...lengths.filter(n => ins(n) + del(n)).map(n => [n, num(ins(n)), num(del(n))]), ['more than 30', num(longer('+')), num(longer('-'))]]]);
  }
  function readingFigure() {
    const f = changes().frame, rows = [['Inside predicted genes', f.inside], ['Between genes', f.outside]], all = sumOf(f.inside) + sumOf(f.outside);
    if (!all) return noGraph('fig-reading', 'Reading frame', 'There is no indel to test.');
    let s = '';
    rows.forEach(([name, [keep, shift]], i) => {
      const y = 8 + i * 62, sum = keep + shift, w = sum ? 560 * keep / sum : 0;
      s += text(238, y + 26, name, 'end', 'value');
      if (!sum) { s += text(250, y + 26, 'no indel', 'start', 'value'); return; }
      s += rect(250, y, w, 40, COLOR.same, `${name}: ${many(keep, 'indel')} with a length of 3, 6, 9 ... bases`) + rect(250 + w + (keep && shift ? 2 : 0), y, 560 - w - (keep && shift ? 2 : 0), 40, COLOR.diff, `${name}: ${many(shift, 'indel')} with another length`);
      s += text(822, y + 26, `${pct(keep / sum, 1)} of ${num(sum)}`, 'start', 'value');
    });
    s += line(250 + 560 / 3, 0, 250 + 560 / 3, 116, COLOR.ink, 1.5, 'stroke-dasharray="5 4"') + text(250 + 560 / 3, 136, 'if all lengths were equally frequent: one third', 'middle', 'tick');
    const inside2 = sumOf(f.inside), out = sumOf(f.outside);
    return figure('fig-reading', `Reading frame: ${inside2 ? `${pct(f.inside[0] / inside2, 1)} of the indels in genes keep it` : 'no indel is completely inside a gene'}${out ? `, between genes ${pct(f.outside[0] / out, 1)} have such a length` : ''}`, '<span class="key"><i style="background:' + COLOR.same + '"></i>length 3, 6, 9 ... (keeps the frame)</span><span class="key"><i style="background:' + COLOR.diff + '"></i>other length (shifts the frame)</span>',
      svg(1000, 146, 'Indels that keep the reading frame', s), 'reading', [['Place', 'Length 3, 6, 9 ...', 'Other length', 'Part with 3, 6, 9 ...'], rows.map(([n, [k, o]]) => [n, num(k), num(o), k + o ? pct(k / (k + o), 1) : '-'])]);
  }
  function zoneFigure() {
    const d = D(), zones = {}, all = d.variants.length;
    for (const v of d.variants) for (const z of zoneText(v.zone).split(',')) { zones[z] = zones[z] || [0, 0]; zones[z][v.type === SNP ? 0 : 1]++; }
    const zoneName = { clear: 'Clear: no warning', repeat: 'In a repeat', contig_end: 'Near a contig end', homopolymer: 'Indel in a homopolymer', cluster: 'In a cluster' }, long = { clear: 'No warning', repeat: 'In a repeat, or the allele also exists elsewhere', contig_end: 'Within 100 bases of a contig end', homopolymer: 'Indel in a run of 6 or more equal bases', cluster: 'Less than 21 bases from another difference' };
    const keys = Object.keys(zoneName), of = z => zones[z] || [0, 0], clear = sumOf(of('clear'));
    return figure('fig-zones', `How certain is each call? ${num(clear)} of ${many(all, 'difference')} (${pct(clear / all, 1)}) ${isAre(clear)} in a clear place`, 'We flag places where alignments and assemblies often make errors. One difference can be in more than one such place, so the sum can be larger than 100%.',
      rowChart({ items: keys.map(z => ({ label: zoneName[z], value: sumOf(of(z)), fill: z === 'clear' ? COLOR.same : COLOR.diff, tip: `${long[z]}: ${many(of(z)[0], 'SNP')}, ${many(of(z)[1], 'indel')}` })), label: 'SNPs and indels by zone', total: all }), 'zones', [['Zone', 'SNPs', 'Indels', 'Part of all'], keys.map(z => [long[z], num(of(z)[0]), num(of(z)[1]), pct(sumOf(of(z)) / all, 1)])]);
  }
  function levelLetters() {
    const p = P(), see = 'You see: every SNP and every indel.';
    if (p.mode === 'proteins') return section('letters', 'You see: single bases.', locked(tooFar()));
    return section('letters', see, `<div id="tab-calls"><div id="calllist"></div>${D().variants.length ? download('variants', 'Save all SNPs and indels (TSV)') : ''}</div>`
      + (D().variants.length ? (p.snps ? matrixFigure() + classesFigure() : noGraph('fig-matrix', 'SNPs by type of change', 'There is no SNP.') + noGraph('fig-classes', 'Six classes of SNPs', 'There is no SNP.')) + codonFigure() + indelFigure() + readingFigure() + zoneFigure() : '')
      + method([`Each column of the alignment with two different known bases is one SNP. Neighbouring SNPs are counted one by one. Indels are moved as far left as possible (${cite('tan2015')}). An unknown letter (N) is never a match and never a SNP.`,
        `In bacteria, new mutations go more often from C:G to T:A than back (${cite('hershberg2010')}). Our classes compare two living genomes, so they mix both directions.`],
        ['Ts/Tv = (A-G + C-T changes) / all other changes', 'SNPs per 1,000 pairs = 1,000 x SNPs of this class / aligned base pairs of the first type in the first genome', 'Position in the codon = (distance from the start of the gene, along its strand) modulo 3', 'Reading frame: only indels that are completely inside one predicted gene, or completely between genes'], ['endZone', 'homopolymer', 'k'], LINUX.letters,
        ['dnadiff counts each indel base: a deletion of 10 bases counts as 10', 'MUMmer does not move indels to the left. Its position can differ inside a repeat', 'the preset of minimap2 matters. Example: <i>B. subtilis</i> 168 and natto. asm5 finds 41,124 SNPs, asm10 43,912 and asm20 47,240. MUMmer finds 46,745 and we find 46,617. Most SNPs that asm5 misses are in regions with many differences: asm5 does not align these regions', 'paftools ignores alignments shorter than 50,000 bases unless you change <code>-L</code>']));
  }
  function callList() {
    const p = P(), list = D().variants;
    if (!list.length) return `<p class="none">No SNPs and no indels. We compared ${num(p.matches)} bases, one by one.</p>`;
    const at = list.findIndex(v => v.a >= state.focus), from = Math.max(0, Math.min(list.length - 12, (at < 0 ? list.length : at) - 5)), read = ['readA', 'readB'].some(k => list[0][k]);
    return `<h3>Differences near the selected place (${num(from + 1)} to ${num(Math.min(list.length, from + 12))} of ${num(list.length)})</h3>` + table([`Position in ${p.first}`, 'Type', p.first, p.second, `Position in ${p.second}`, 'Effect on the protein', 'Zone'].concat(read ? ['Reads'] : []),
      list.slice(from, from + 12).map(v => {
        const [ref, alt] = variantAlleles(v, seqOf(p.first), seqOf(p.second), D().blocks[v.block].strand), cut = q => (q.length > 14 ? `${q.slice(0, 12)}... (${num(q.length)})` : q);
        return { go: v.a, cells: [cell(p.first, v.a), TYPE_WORDS[v.type], `<code>${cut(ref)}</code>`, `<code>${cut(alt)}</code>`, cell(p.second, v.b), effectWords(v) + (v.type === SNP && v.orf >= 0 ? ` (${amino(v.aaFrom)} to ${amino(v.aaTo)})` : ''), zoneWords(v.zone)].concat(read ? [[['readA', p.first], ['readB', p.second]].filter(([k]) => v[k]).map(([k, l]) => `${l}: ${VERDICT[v[k]]}`).join('; ')] : []) };
      }), 'calls-table');
  }

  // ----- level 7 -----
  function proteinFigure() {
    const p = P(), d = D(), bins = Array.from({ length: 36 }, (_, i) => ({ from: 30 + 2 * i, value: 0 }));
    if (!p.proteinPairs) return noGraph('fig-proteins', 'Identity of the protein pairs', 'We found no pair of matching proteins.');
    for (const q of d.proteins) bins[q.identity === 100 ? 35 : Math.min(34, Math.floor((q.identity - 30) / 2))].value++;
    const name = i => (i === 35 ? 'exactly 100%' : `${bins[i].from}% to ${bins[i].from + 2}%`);
    const items = bins.map((b, i) => ({ value: b.value, label: i % 5 === 0 ? b.from + '%' : '', fill: i === 35 ? COLOR.same : COLOR.diff, tip: `${many(b.value, 'pair')}: ${name(i)}` }));
    return figure('fig-proteins', `Identity of ${many(p.proteinPairs, 'protein pair')}: the mean (AAI) is ${identityText(p.aai)}, and ${num(p.proteinsIdentical)} ${p.proteinsIdentical === 1 ? 'pair is' : 'pairs are'} exactly the same (grey bar)`, 'Each bar is the number of protein pairs with this identity.', barChart({ items, xTitle: 'Identity of the protein pair', yTitle: 'Pairs', label: 'Identity of protein pairs' }), 'proteins',
      [['Identity', 'Protein pairs', 'Part'], bins.map((b, i) => [name(i), num(b.value), pct(b.value / p.proteinPairs, 1)]).filter((q, i) => bins[i].value)]);
  }
  function trackFigure() {
    const p = P(), d = D(), a = p.first;
    if (!d.proteins.length) return noGraph('fig-track', 'Protein identity along the genome', 'There is no pair of matching proteins.');
    const orfs = orfsOf(a), centre = o => xOf(a, (o.start + o.end) / 2, 910, 74), low = Math.floor(Math.min(100, d.proteins.reduce((m, q) => Math.min(m, q.identity), 100)) / 10) * 10, y0 = Math.min(90, low), Y = v => 26 + 200 * (1 - (v - y0) / (100 - y0));
    let s = '', dots = '', bars = '';
    for (let t = y0; t <= 100; t += y0 < 60 ? 10 : 5) s += line(74, Y(t), 984, Y(t)) + text(66, Y(t) + 5, t + '%', 'end', 'tick');
    for (const q of d.proteins) dots += `M${centre(orfs[q.a]).toFixed(1)} ${Y(q.identity).toFixed(1)}h0`;
    for (const o of alone(0).list) bars += `M${centre(o).toFixed(1)} 246v26`;
    s += `<path d="${dots}" stroke="${COLOR.diff}" stroke-opacity=".5" stroke-width="5" stroke-linecap="round"/><path d="${bars}" stroke="${COLOR[a]}" stroke-width="1.6"/>`;
    // hover text for 70 equal parts of the genome
    const parts = 70, sum = Array.from({ length: parts }, () => ({ n: 0, id: 0, alone: 0 })), part = o => Math.max(0, Math.min(parts - 1, Math.floor((centre(o) - 74) / 910 * parts)));
    for (const q of d.proteins) { const c = sum[part(orfs[q.a])]; c.n++; c.id += q.identity; }
    for (const o of alone(0).list) sum[part(o)].alone++;
    sum.forEach((c, i) => { s += rect(74 + i * 13, 20, 13, 254, 'transparent', `From ${binPlace(a, i, parts)}: ${many(c.n, 'pair')}${c.n ? `, mean identity ${identityText(c.id / c.n)}` : ''}, ${many(c.alone, 'gene')} without a partner`); });
    s += text(66, 264, 'no partner', 'end', 'tick') + text(74, 17, 'Identity of the protein pair', 'start', 'axis') + niceTicks(genome(a).length, 8).filter(t => t < genome(a).length * 0.985).map(t => text(xOf(a, t + 1, 910, 74), 292, t ? bp(t) : '1', 'middle', 'tick')).join('') + text(529, 316, `Position in genome ${a}`, 'middle', 'axis');
    const least = sum.map((c, i) => [c, i]).sort((u, v) => v[0].alone - u[0].alone || u[1] - v[1])[0];
    return figure('fig-track', `Protein identity along genome ${a}: ${many(alone(0).list.length, 'predicted protein')} ${alone(0).list.length === 1 ? 'has' : 'have'} no partner in genome ${p.second}`, `Each dot is one pair of proteins, and each line at the bottom is a gene without a partner.${least[0].alone > 1 ? ` The part with most of them (${num(least[0].alone)}) begins near base ${esc(binPlace(a, least[1], parts))}.` : ''}`, svg(1000, 322, `Identity of the protein pairs along genome ${a}`, s), 'track');
  }
  function effectFigure() {
    const p = P(), all = p.snps + p.ins + p.del, e = p.byEffect;
    if (!all) return noGraph('fig-effects', 'Effect of the differences on the proteins', 'There is no SNP and no indel. So no predicted protein has changed.');
    const names = EFFECT.map(label => cap(label.replace('outside ORFs', 'outside predicted proteins'))), rows = names.map((label, i) => ({ label, value: e[i], fill: i === 0 || i === 1 ? COLOR.same : i === 9 ? '#8F9BAE' : COLOR.diff, tip: `${label}: ${num(e[i])}` }));
    return figure('fig-effects', `Effects of ${many(all, 'difference')} on the predicted proteins of ${p.first}: ${num(e[1])} synonymous, ${num(e[2])} missense, ${num(e[3] + e[6] + e[8])} that may break a gene`, 'Grey bars do not change a protein. Plum bars change a protein, or may change it.', rowChart({ items: rows, label: 'Effects on proteins', total: all }), 'effects', [['Effect', 'Differences', 'Part of all'], rows.map(r => [r.label, num(r.value), pct(r.value / all, 1)])]);
  }
  function insideFigure() {
    const p = P(), q = inside();
    if (!p.snps || !q.inBases || !q.outBases) return noGraph('fig-inside', 'SNPs inside and outside of genes', p.snps ? 'All aligned bases are on one side only: inside genes, or outside of genes.' : 'There is no SNP.');
    const digits = q.digits;
    return figure('fig-inside', `SNPs per 1,000 aligned bases: ${fix(q.inRate, digits)} inside predicted genes, ${fix(q.outRate, digits)} outside${q.clear ? '' : ' (no clear difference)'}`, `The difference is ${fix(Math.abs(q.inRate - q.outRate), digits + 1)}, and its standard error is ${fix(q.error, digits + 1)}. ${!q.clear ? 'So chance and clusters of SNPs can explain it.' : q.inRate < q.outRate ? 'A lower value inside genes is expected, because many changes in a gene are harmful.' : 'Often this value is lower inside genes. Here it is not. The part outside also has RNA genes, promoters and genes with fewer than 100 amino acids, and they can change slowly, too.'}`, rowChart({ items: [['Inside predicted genes', q.inRate, q.inSnps, q.inBases, COLOR.diff], ['Outside', q.outRate, q.outSnps, q.outBases, '#8F9BAE']].map(([label, value, snps, bases, fill]) => ({ label, value, snps, bases, fill, tip: `${label}: ${many(snps, 'SNP')} in ${num(bases)} aligned bases` })), label: 'SNP rate inside and outside of genes', show: r => fix(r.value, digits) }), 'inside',
      [['Place', 'SNPs', 'Aligned bases', 'SNPs per 1,000 bases'], [['Inside predicted genes', num(q.inSnps), num(q.inBases), fix(q.inRate, 4)], ['Outside', num(q.outSnps), num(q.outBases), fix(q.outRate, 4)]]]);
  }
  function geneTables() {
    const p = P(), a = p.first, orfs = orfsOf(a), top = changedGenes().slice(0, 10), partner = new Map(D().proteins.map(q => [q.a, q])), c = changes(), broken = [...c.broken].sort((u, v) => u.a - v.a || u.type - v.type);
    const at = (v, o) => { const n = Math.floor((o.strand ? o.end - 1 - v.a : v.a - o.start) / 3) + 1, all = (o.end - o.start) / 3; return v.a < o.start || v.a >= o.end ? 'before the gene' : `codon ${num(n)} of ${num(all)} (${pct(n / all, 0)})`; };
    return (top.length ? tableBlock('tab-changed', top.length < 10 ? `${allOf(top.length, 'gene')} with a difference` : 'The ten genes with most changes for their length', 'We divide the number of SNPs and indels by the length of the gene. Click a row to see the gene in level 4.', ['Protein', 'Position', 'Strand', 'Length (amino acids)', 'SNPs', 'Missense', 'Synonymous', 'Indels', 'Changes per 1,000 bases', 'Identity of the pair'],
      top.map(g => ({ go: g.start + (g.length >> 1), cells: [num(g.i + 1), cell(a, g.start), strandSign(g.strand), num(g.length / 3 - 1), num(g.snps), num(g.missense), num(g.silent), num(g.indels), fix(g.rate, 1), partner.has(g.i) ? identityText(partner.get(g.i).identity) : 'no partner'] }))) : noGraph('tab-changed', 'Genes with most changes', 'No predicted gene has a SNP or an indel.'))
      + (broken.length ? tableBlock('tab-broken', `Genes that may be broken or changed at the end: ${listOf([[3, 'new stop codon'], [4, 'lost stop codon'], [6, 'frameshift'], [8, 'deletion that cuts a gene', 'deletions that cut a gene']].filter(q => p.byEffect[q[0]]).map(([k, one, more]) => many(p.byEffect[k], one, more)))}`, `${broken.length > 15 ? `The first 15 of ${num(broken.length)}, in the order of the genome. The TSV file of level 6 has all of them (column "effect").` : 'All of them, in the order of the genome.'} A change near the end of a gene often does less harm. A stop codon near the start can also mean that the real gene begins later.`, ['Position', 'Effect', 'Difference', 'Protein', 'Place in the gene', 'Zone'],
        broken.slice(0, 15).map(v => ({ go: v.a, cells: [cell(a, v.a), EFFECT[v.effect], v.type === SNP ? `${BASES[v.ref]} to ${BASES[v.alt]} (${amino(v.aaFrom)} to ${amino(v.aaTo)})` : `${TYPE_WORDS[v.type]} of ${many(v.length, 'base')}`, `${num(v.orf + 1)} (${num((orfs[v.orf].end - orfs[v.orf].start) / 3 - 1)} amino acids)`, at(v, orfs[v.orf]), zoneWords(v.zone)] }))) : noGraph('tab-broken', 'Genes that may be broken', 'There is no new stop codon, no lost stop codon, no frameshift, and no deletion that cuts a gene.'));
  }
  function aloneTable() {
    const p = P(), both = [alone(0), alone(1)], count = both[0].list.length + both[1].list.length;
    if (!count) return noGraph('tab-alone', 'Proteins without a partner', p.proteinPairs ? 'There are none. Every predicted protein has a partner in the other genome.' : 'There are no predicted proteins.');
    return tableBlock('tab-alone', `Proteins without a partner: ${num(both[0].list.length)} in genome ${p.first}, ${num(both[1].list.length)} in genome ${p.second}`, `${both.some(q => q.list.length > 8) ? 'The table shows the 8 longest ones of each genome.' : 'The table shows all of them.'} The last two columns help you to find the reason.`, ['Genome', 'Protein', 'Position', 'Strand', 'Length (amino acids)', 'Aligned part of the gene', 'What this means'],
      both.flatMap((q, side) => q.list.slice(0, 8).map(o => { const l = side ? p.second : p.first; return { go: side ? undefined : o.start, cells: [badge(l), num(o.i + 1), cell(l, o.start), strandSign(o.strand), num(o.aa), pct(o.aligned, 0), o.aligned < 0.5 ? 'DNA missing or very different' : 'DNA is there: gene broken, shorter or predicted in another way'] }; })));
  }
  function levelProteins() {
    const p = P(), far = p.mode === 'proteins';
    return section('proteins', 'You see: predicted proteins. You do not see: their function.', proteinFigure()
      + tableBlock('tab-proteins', 'The proteins in numbers', '', ['Measure', 'Value'], [['Mean amino acid identity (AAI)', p.aai === null ? 'not available' : identityText(p.aai)], ['Protein pairs (reciprocal best hits)', num(p.proteinPairs)], ['Pairs that are exactly the same', `${num(p.proteinsIdentical)} (${p.proteinPairs ? pct(p.proteinsIdentical / p.proteinPairs, 1) : '0%'})`],
        [`Proteins of ${p.first} with a partner`, `${num(p.proteinPairs)} of ${num(p.proteinsA)} (${pct(p.proteinPairs / Math.max(1, p.proteinsA), 1)})`], [`Proteins of ${p.second} with a partner`, `${num(p.proteinPairs)} of ${num(p.proteinsB)} (${pct(p.proteinPairs / Math.max(1, p.proteinsB), 1)})`]])
      + (p.proteinShare < 0.25 && p.proteinsA + p.proteinsB ? '<div class="note"><p>Less than 25% of the proteins have a partner. The AAI describes only a small part of these genomes.</p></div>' : '')
      + trackFigure() + aloneTable() + (far ? '' : effectFigure() + insideFigure() + geneTables())
      + method([`An ORF starts at ATG, GTG or TTG and ends at a stop codon (genetic code 11). Longer ORFs win. For each protein we take at most 4 candidates: those with most shared words of 4 amino acids. We align them (Smith-Waterman, BLOSUM62, gap costs 11 and 1). A pair is kept if each protein is the best hit of the other one.`,
        `${LIMITS.genusAai.text} ${cite('riesco2024')}. SNPs in one codon are read together. If a codon has an N, its effect is unknown.`, `We do not calculate dN/dS. For closely related genomes this ratio depends on the time since they separated, so it can mislead (${cite('rocha2006')}). We only compare the part of synonymous SNPs with the part that random changes would give.`],
        ['AAI = mean identity of all pairs', 'identity of a pair = identical amino acids / alignment columns', 'part of synonymous SNPs = synonymous / (synonymous + missense + stop gained + stop lost)',
          `Synonymous part by chance: we try all 9 single changes of each codon in all predicted genes of the first genome, and count the changes that keep the amino acid. This follows the idea of ${cite('nei1986')}`, 'Changes per 1,000 bases of a gene = 1,000 x (SNPs + indels) / length of the gene', 'Inside against outside of genes: the difference is clear if it is larger than 2 standard errors. Standard error = 1,000 x square root of (index of dispersion x (SNPs inside / bases inside^2 + SNPs outside / bases outside^2)). The index is the one of level 4, but at least 1'], ['minOrf', 'orfOverlap', 'protCandidates', 'protGapOpen', 'protGapExtend', 'protIdentity', 'protCoverage', 'protBand'], LINUX.proteins,
        ['other tools use Prodigal genes and BLAST or DIAMOND. The AAI can differ by one or two points for distant genomes', 'a different gene prediction changes the number of genes without a partner']));
  }

  // ----- reads -----
  function levelReads() {
    const p = P();
    return section('reads', 'You see: how often each 21-mer of the assembly occurs in the reads.', G.filter(g => g.reads).map(g => {
      const r = g.reads, l = g.label, every = Math.max(1, Math.ceil(r.histogram.length / 12)), judged = p.reads[l], sum = judged ? judged.supported + judged.contradicted + judged.mixed + judged.unclear : 0;
      const items = r.histogram.map((v, i) => ({ value: v, label: i % every === 0 ? String(i) : '', fill: i < r.threshold ? COLOR.diff : fillOf(l), tip: `${num(v)} k-mers occur ${i}${i === r.histogram.length - 1 ? ' times or more' : i === 1 ? ' time' : ' times'}` }));
      const W = 1000, H = 250, q = r.quality, x = i => 60 + 925 * i / Math.max(1, q.length - 1), y = v => 14 + 180 * (1 - Math.min(45, v) / 45), mean = q.length ? sumOf(q) / q.length : 0;
      const quality = [0, 10, 20, 30, 40].map(t => line(60, y(t), 985, y(t)) + text(52, y(t) + 5, String(t), 'end', 'tick')).join('') + curve(q.map((v, i) => [x(i), y(v)]), COLOR[l]) + text(60, 214, '1', 'start', 'tick') + text(985, 214, q.length === 500 ? '500 and more' : String(q.length), 'end', 'tick') + text(520, H - 8, 'Position in the read (base)', 'middle', 'axis') + text(60, 17, 'Mean quality score (Phred)', 'start', 'axis');
      const low = r.kmerDepth < 10 ? ' (low: weak evidence)' : r.baseDepth < LIMITS.goodDepth.value ? ' (below the recommended 50x)' : '', key = l === p.first ? 'readA' : 'readB', kind = (t, v) => D().variants.filter(u => u.type === t && u[key] === v).length;
      return `<h3>${badge(l)} Reads of genome ${l}</h3>`
        + (judged ? (sum ? figure(`fig-evidence-${l}`, `Do the reads show the bases of genome ${l}? ${num(judged.supported)} of ${many(sum, 'difference')} ${isAre(judged.supported)} supported, ${num(judged.contradicted)} contradicted`, `We test each difference between ${p.first} and ${p.second} with the reads of genome ${l}.`, rowChart({ items: [['Supported', judged.supported, COLOR.same], ['Contradicted', judged.contradicted, COLOR.diff], ['Mixed', judged.mixed, '#C25E8B'], ['Unclear', judged.unclear, '#8F9BAE']].map(([label, value, fill]) => ({ label, value, fill })), label: 'Read evidence', total: sum }), 'evidence',
          [['Kind of difference', 'Supported', 'Contradicted', 'Mixed', 'Unclear'], TYPE_WORDS.map((n, t) => [cap(n), ...[1, 2, 3, 4].map(v => num(kind(t, v)))])]) : noGraph(`fig-evidence-${l}`, 'Do the reads support the differences?', 'There is no difference between the two genomes, so there is nothing to test.')) : `<p>The selected pair does not use these reads.</p>`)
        + figure(`fig-depth-${l}`, `Depth: a single-copy 21-mer of the assembly occurs ${many(r.kmerDepth, 'time')} in the reads (median)`, `Plum bars are below the support limit of ${many(r.threshold, 'read')}. The last bar holds all higher values.`, barChart({ items, xTitle: 'Times seen in the reads', yTitle: 'k-mers', label: 'k-mer depth' }), 'depth', [['Times seen', 'k-mers'], r.histogram.map((v, i) => [i === r.histogram.length - 1 ? `${i} or more` : i, num(v)])])
        + figure(`fig-quality-${l}`, `Read quality: the mean of all positions is ${fix(mean, 1)}, from ${fix(q[0], 1)} at the first base to ${fix(q[q.length - 1], 1)} at the last one`, `The line is the mean score at each position of the reads. The scores predict one error in ${num(1 / Math.max(1e-9, r.meanError))} bases.`, svg(W, H, 'Read quality', quality), 'quality', [['Position in the read', 'Mean quality score'], q.map((v, i) => [i + 1, fix(v, 2)]).filter((v, i) => i % Math.ceil(q.length / 50) === 0 || i === q.length - 1)])
        + tableBlock(`tab-reads-${l}`, `The reads of genome ${l} in numbers`, '', ['Measure', 'Value'], [['Reads used', num(r.reads) + (r.capped ? ` (we stopped at ${S.readDepthCap}x)` : '')], ['Bases used', num(r.bases)], ['Read length: shortest, mean, longest', `${num(r.minLength)}, ${fix(r.meanLength, 1)}, ${num(r.maxLength)}`], ['Mean error, from the quality scores', pct(r.meanError, 3)], ['Depth (bases / genome length)', fix(r.baseDepth, 1) + 'x' + low], ['Median k-mer depth', num(r.kmerDepth) + 'x'], ['Assembly k-mers found in the reads', pct(r.seen, 3)], ['Read k-mers found in the assembly', pct(r.foundShare, 2)], ['Assembly quality value (QV)', r.qv === null ? 'no missing k-mer, so QV has no upper limit' : fix(r.qv, 1) + (r.kmerDepth < 20 ? ' (depth too low for a good estimate)' : '')], ['Reads needed to support an allele', num(r.threshold)]]);
    }).join('') + method(['We do not map the reads. For each difference we take the 21-mers that show one allele only: they cover the place, occur once in their own assembly, and do not occur in the other one. Then we count them in the reads.', `Recommended depth for an assembly: 50x or more (${cite('riesco2024')}).`], ['depth = bases in reads / genome length', `QV = -10 x log10(E), E = 1 - (1 - missing / all)^(1/k) ${cite('rhie2020')}`, 'wrong bases in the assembly = genome length x 10^(-QV / 10)', '21-mers without a sequencing error = (1 - mean error)^21'], ['readDepthCap', 'minReadSupport', 'k'], LINUX.reads, ['mapping tools count reads per base. We count k-mers, so our depth is a little lower', `we stop reading at ${S.readDepthCap}x`, 'we count each different k-mer once for the QV. Another tool may count a repeated k-mer several times']));
  }

  // ----- three genomes -----
  // One sentence for the top of the report. "Odd one out": one genome alone has more than half of the positions.
  const noTrio = () => (pairNames.some(k => results.pairs[k].copies) ? 'One file contains the same sequence more than once. So 3GZ cannot say which genome is the odd one out.'
    : `${pairNames.filter(k => results.pairs[k].mode === 'proteins').map(k => `${k[0]} and ${k[1]}`).join(', ')}: too different to align base by base. So 3GZ cannot count which genome is the odd one out. Compare the three pairs with each other instead.`);
  function oddOne() {
    const t = results.three;
    if (!t) return noTrio();
    const all = t.oddA + t.oddB + t.oddC + t.allDiffer, [l, v] = [['A', t.oddA], ['B', t.oddB], ['C', t.oddC]].sort((x, y) => y[1] - x[1])[0];
    if (!all) return `The three genomes have the same base at all ${num(t.core)} positions that align in all of them.`;
    if (v <= all / 2) return `No genome is the odd one out. The ${num(all)} positions where the genomes do not agree are spread over all three.`;
    return `<b>Genome ${l} is the odd one out.</b> The genomes do not agree at ${many(all, 'position')}. At ${num(v)} of them, only genome ${l} differs.`;
  }
  function privateFigure() {
    const t = results.three, sites = trio(), bins = 500, maskB = masks('AB').a, maskC = masks('AC').a, core = new Float64Array(bins), last = span('A');
    for (let p = 1; p <= last; p++) if (maskB[p] === 1 && maskC[p] === 1) core[Math.floor((p - 1) * bins / last)]++;
    const rates = ['A', 'B', 'C'].map(l => { const n = new Float64Array(bins); for (const p of sites[l]) n[Math.floor((p - 1) * bins / last)]++; return Array.from(n, (v, i) => (core[i] >= Math.min(100, last / bins / 2) ? 1000 * v / core[i] : null)); }), high = Math.max(...rates.map(highest));
    let s = '';
    rates.forEach((rate, i) => { const l = 'ABC'[i], y = 38 + i * 140; const few = sites[l].length <= 200; s += text(0, y - 20, `Only genome ${l} differs: ${many(sites[l].length, 'SNP')}${few && sites[l].length ? '. Each line is one SNP.' : ''}`, 'start', 'axis') + (few ? Array.from(sites[l], q => { const x = xOf('A', q, 1000); return line(x, y + 40, x, y + 90, COLOR[l], 2) + rect(x - 5, y + 20, 10, 70, 'transparent', `${where('A', q)}: only genome ${l} differs`); }).join('') : track('A', rate, { top: y, base: y + 90, high, color: COLOR[l], tip: rateTip('A', rate, ` SNPs per 1,000 bases where only ${l} differs`) }).s) + line(0, y + 90, 1000, y + 90, COLOR.soft, 1.5); });
    s += placeTicks('A', 38 + 2 * 140 + 110) + text(500, 38 + 2 * 140 + 134, 'Position in genome A', 'middle', 'axis');
    const count = [['A', t.oddA], ['B', t.oddB], ['C', t.oddC]], parts = 20, per = l => { const c = new Array(parts).fill(0); for (const p of sites[l]) c[Math.floor((p - 1) * parts / last)]++; return c; }, all = ['A', 'B', 'C'].map(per);
    return figure('fig-private', `Private SNPs along genome A: ${listOf(count.map(([l, v]) => `${num(v)} for ${l}`))}`, 'Each graph shows where one genome alone has another base than the other two. The bars are SNPs per 1,000 bases that align in all three genomes, and all bars have the same scale.', svg(1000, 460, 'Private SNPs of each genome along genome A', s), 'private', [['Part of genome A', 'Only A differs', 'Only B differs', 'Only C differs'], all[0].map((v, i) => [`${5 * i}% to ${5 * i + 5}%`, num(v), num(all[1][i]), num(all[2][i])])]);
  }
  function levelThree() {
    const t = results.three, f = families(), totals = Object.fromEntries(G.map(g => [g.label, sumOf(Object.entries(f).filter(([k]) => k.includes(g.label)).map(q => q[1]))])), groups = sumOf(Object.values(f)), keys = ['ABC', 'AB', 'AC', 'BC', 'A', 'B', 'C'];
    const pairsTable = tableBlock('tab-triangle', 'The three pairs side by side', '', ['Pair', 'ANI', 'Aligned part', 'SNPs', 'SNPs per 1,000 aligned bases', 'AAI', 'Protein pairs', 'Shared 21-mers (Jaccard)'], pairNames.map(k => { const p = results.pairs[k], none = p.ani === null; return [pairBadges(k), none ? 'not given' : identityText(p.ani), `${pct(p.afA, 1)} of ${p.first}, ${pct(p.afB, 1)} of ${p.second}`, none ? 'not given' : num(p.snps), none ? 'not given' : fix(1000 * p.snps / (p.matches + p.snps), 3), p.aai === null ? 'not available' : identityText(p.aai), num(p.proteinPairs), fix(p.jaccard, 4)]; }));
    const proteins = groups ? figure('fig-families', `Shared proteins: ${num(f.ABC)} of ${many(groups, 'group')} of matching proteins (${pct(f.ABC / groups, 1)}) are in all three genomes`, 'We link proteins that are the best hit of each other. All linked proteins make one group.', upsetChart({ items: keys.map(key => ({ key, value: f[key] })), labels: ['A', 'B', 'C'], totals, noun: 'protein groups' }), 'upset', [['Found in', 'Groups of proteins', 'Part of all'], keys.map(k => [k.length === 3 ? 'all three genomes' : k.length === 1 ? `genome ${k} only` : `genomes ${k[0]} and ${k[1]} only`, num(f[k]), pct(f[k] / groups, 1)])], { noun: 'protein groups' }) : noGraph('fig-families', 'Shared proteins', 'There are no predicted proteins.');
    const words = [`Protein groups: two proteins are linked if they are a pair in level 7. A group is everything that is linked, directly or over a third protein.`];
    if (!t) return section('three', 'You see: the three pairs together.', `<div class="locked"><b>We cannot count single bases for this trio.</b> ${noTrio()}</div>` + pairsTable + proteins + method(words, [], [], [], ['other tools, for example Roary or Panaroo, use gene annotation and other limits for the identity']));
    const all = t.oddA + t.oddB + t.oddC + t.allDiffer, items = [['A', t.oddA], ['B', t.oddB], ['C', t.oddC]].map(([l, v]) => ({ label: `Only genome ${l} differs`, value: v, fill: fillOf(l) })).concat({ label: 'All three differ', value: t.allDiffer, fill: COLOR.diff });
    const b = t.branch, longest = b ? Math.max(b.A, b.B, b.C) : 0;
    let star = '';
    if (longest > 0) {
      const size = l => Math.max(0, b[l]) * 330 / longest, up = 0.42 * size('A') + 40, high = up + 0.42 * size('B') + 40, percent = v => `${(100 * v).toFixed(4)}%`, arm = l => (b[l] < 0 ? 'about 0%' : percent(b[l]));
      const arms = [['A', -0.9, -0.42], ['B', -0.9, 0.42], ['C', 1, 0]].map(([l, dx, dy]) => ({ l, x: 480 + dx * size(l), y: up + dy * size(l), left: dx < 0, down: dy }));
      star = figure('fig-branch', `Distance of each genome from the common point: ${listOf(arms.map(q => `${arm(q.l)} for ${q.l}`))}`, 'The length of each line is the part of the bases that changed on this branch. A very short branch is hidden behind its dot.' + (Math.min(b.A, b.B, b.C) < 0 ? ' "About 0%" is a branch that is too short to measure. The calculation gives a value a little below zero.' : ''), svg(1000, high, 'Branch lengths of the three genomes',
        arms.map(q => line(480, up, q.x, q.y, COLOR[q.l], 6, 'stroke-linecap="round"')).join('') + arms.map(q => `<circle cx="${q.x.toFixed(1)}" cy="${q.y.toFixed(1)}" r="9" fill="${COLOR[q.l]}" stroke="#fff" stroke-width="2" data-tip="Genome ${q.l}: ${arm(q.l)}"/>` + text(q.x + (q.left ? -18 : 18), q.y + (q.down < 0 ? -8 : q.down > 0 ? 20 : 6), `${q.l}: ${arm(q.l)}`, q.left ? 'end' : 'start', 'big')).join('')), 'branch',
        [['Genome', 'Branch length', 'Changes per 1,000 bases'], arms.map(q => [badge(q.l), percent(b[q.l]), fix(1000 * b[q.l], 4)])]);
    }
    return section('three', `You see: ${num(t.core)} bases that are aligned in all three genomes.`,
      (all ? figure('fig-three', `${many(all, 'position')} where the three genomes do not agree`, 'At each of these positions, we ask which genome has another base than the other two.', rowChart({ items, label: 'Odd one out', total: all }), 'three', [['Position', 'Count', 'Part'], items.map(q => [q.label, num(q.value), pct(q.value / all, 1)])]) + privateFigure() : noGraph('fig-three', 'Positions where the genomes do not agree', `There are none. All ${num(t.core)} shared positions are the same.`) + noGraph('fig-private', 'Private SNPs', 'No genome has a private SNP.'))
      + star + pairsTable + proteins
      + method([`We use only bases of genome A that are aligned (not in a gap) in both other genomes. Branch lengths are exact arithmetic from the three distances (${cite('fitch1967')}).`].concat(words), ['branch of A = (d(AB) + d(AC) - d(BC)) / 2, with d = 1 - ANI/100', 'private SNPs per 1,000 bases = 1,000 x private SNPs / bases that align in all three genomes'], [], [], ['the three ANI values do not use exactly the same bases, so a very short branch can be slightly negative', 'other tools, for example Roary or Panaroo, use gene annotation and other limits for the groups of proteins']));
  }

  // ----- clues: possible reasons -----
  function clues() {
    const p = P(), d = D(), list = pieces(), rows = [], add = (seen, one, other, check) => rows.push([seen, one, other, check]);
    if (p.notes.length) add('The files start at different points or on different strands', 'a choice made during assembly', 'none: this is not biology', 'rotate one genome to the same start, for example dnaA');
    const lone = list.filter(e => e.whole);
    if (lone.length) add(`${many(lone.length, 'whole contig')} without a partner (${bp(sumOf(lone.map(e => e.length)))})`, 'a plasmid', 'contamination, or a piece that was not assembled in the other genome', 'search the contig with BLAST; look for plasmid genes; compare its read depth');
    const copies = list.filter(e => e.copy && !e.whole);
    if (copies.length) add(`${many(copies.length, 'piece')} with a copy elsewhere in the other genome`, 'another number of copies of a repeat, for example an insertion sequence or an rRNA operon', 'a collapsed repeat in one assembly', 'compare the read depth of the repeat');
    const large = list.filter(e => e.kind.startsWith('only ') && !e.whole && !e.copy && e.length >= 5000);
    if (large.length && p.mode !== 'proteins') add(`${many(large.length, 'piece')} of 5,000 bases or more in one genome only, with ${many(sumOf(large.map(e => e.genes)), 'predicted gene')}`, p.mode === 'caution' ? 'the piece is too different to align' : 'a prophage, a genomic island or another mobile element', p.mode === 'caution' ? 'a prophage or a genomic island' : 'a real loss of genes in the other genome', 'annotate the piece; look for integrase and phage genes');
    if (p.mode !== 'proteins') {
      const w = p.windows, bases = sumOf(w.aligned), rate = p.snps / Math.max(1, bases) * 1000, n = w.aligned.filter(v => v >= 500).length;
      if (p.snps >= 20 && n) {                            // smallest count whose Poisson tail is below 0.01 / number of windows
        let term = exp(-rate), tail = 1, c = 0;
        while (tail >= 0.01 / n && c < 1000) { tail -= term; c++; term = term * rate / c; }
        const hot = w.snps.filter((v, i) => v >= c && w.aligned[i] >= 500).length;
        if (hot) add(`${many(hot, 'window')} with ${c} or more SNPs per 1,000 bases (chance alone: fewer than 0.01 windows expected)`, 'recombination with another strain', 'a gene under fast change, or a wrong alignment in a repeat', 'use a recombination tool (for example Gubbins or ClonalFrameML) with more genomes');
      }
      const homo = d.variants.filter(v => v.zone & ZONE.homopolymer).length;
      if (homo) add(`${many(homo, 'indel')} in runs of 6 or more equal bases`, 'sequencing or assembly errors', 'real slippage during DNA replication', 'check these places with accurate reads');
      const broken = p.byEffect[3] + p.byEffect[6];
      if (broken) add(`${many(broken, 'new stop codon or frameshift', 'new stop codons or frameshifts')} in predicted proteins`, 'broken genes (pseudogenes)', 'assembly errors, or ORFs that are not real genes', 'check the reads; compare with the annotation');
    }
    if (list.some(e => e.kind === 'inverted' || e.kind === 'moved')) add('Inverted or moved blocks', 'a genome rearrangement', 'a wrong join in one assembly', 'look for long reads that cross both ends');
    return `<section id="clues"><header><h2>Why do they differ? Clues, not proof</h2><p class="resolution">Each clue has more than one possible reason.</p></header>${rows.length ? table(['What we see', 'Possible reason', 'Another possible reason', 'How to check'], rows, 'clues') : '<p>We found no difference that needs a reason.</p>'}</section>`;
  }

  function about() {
    const limit = l => `<li>${esc(l.text)} ${l.source ? cite(l.source) : ''}${l.critic ? `. Criticism: ${cite(l.critic)}` : ''}</li>`;
    return `<section id="about"><header><h2>Limits, sources and how to repeat this</h2><p class="resolution">Read this before you trust a number.</p></header>
      <h3>Known limits of 3GZ</h3><ul>${KNOWN_LIMITS.map(t => `<li>${t}</li>`).join('')}</ul><h3>Published limits used in this report</h3><ul>${Object.values(LIMITS).map(limit).join('')}</ul>
      <h3>Published methods used in this report</h3><ul>${Object.keys(EXTRA_SOURCES).map(k => `<li>${cap(EXTRA_SOURCES[k][2])}: ${cite(k)}</li>`).join('')}</ul>
      <h3>Warnings about your files</h3><p>${results.warnings.length ? 'See the box at the top of this report.' : 'None.'}</p>
      <h3>Hand in a PDF</h3><p>Choose the pair of genomes. Open the explanations and the tables of numbers that you want to keep. Then print this page and choose "Save as PDF". The PDF shows one pair.</p>
      <h3>Use the keyboard</h3><p>Press Tab to go from one graph or button to the next. Inside a graph, the arrow keys show the values one by one. In level 4, Enter shows the selected place.</p>
      <h3>Repeat this result</h3><p>${FULL_NAME}, version ${esc(results.version)}. It compares two or three assemblies, and no more. Result checksum: <code class="wrap">${results.digest}</code></p><p>The same files and the same version give the same checksum. File names do not change it.</p>
      <ul>${G.map(g => `<li>Genome ${g.label}: ${esc(cutText(g.file, 120))}, sequence SHA-256 <code class="wrap">${g.sha256}</code></li>`).join('')}</ul></section>`;
  }

  // ----- "What this report shows": all questions and answers, with a small graph for each level -----
  const small = (h, name, s) => svg(340, h, name, s);
  // Horizontal bars for a narrow column. items = [label, value, fill, own text]
  function smallBars(name, items, left = 118) {
    const max = Math.max(1e-9, ...items.map(q => q[1]));
    return small(items.length * 30 + 4, name, items.map(([label, v, fill, words], i) => { const y = i * 30 + 3, w = v ? Math.max(2, (340 - left - 92) * v / max) : 0; return text(left - 8, y + 16, label, 'end', 'tick') + rect(left, y, w, 22, fill, `${label}: ${words || num(v)}`) + text(left + w + 6, y + 16, words || num(v), 'start', 'tick'); }).join(''));
  }
  // Columns side by side, as wide as the narrow column. rows = {value, mark?, fill}; ticks = [index, text]
  function smallColumns(name, rows, ticks, xTitle) {
    const max = Math.max(1, ...rows.map(r => Math.max(r.value, r.mark || 0))), w = 340 / rows.length, y = v => 104 - 92 * v / max, X = i => w * (i + 0.5);
    let s = rows.map((r, i) => (r.value ? rect(i * w + 0.4, Math.min(103, y(r.value)), Math.max(0.6, w - 0.8), Math.max(1, 104 - y(r.value)), r.fill) : '')).join('') + line(0, 104, 340, 104, COLOR.soft);
    if (rows[0].mark !== undefined) s += curve(rows.map((r, i) => [X(i), y(r.mark)]), COLOR.ink, 1.5, 'stroke-dasharray="4 3"');
    return small(142, name, s + ticks.map(([i, t]) => (X(i) > 320 ? text(340, 119, t, 'end', 'tick') : text(Math.max(8, X(i)), 119, t, 'middle', 'tick'))).join('') + text(170, 138, xTitle, 'middle', 'tick'));
  }
  // Two parts of a whole for each row: grey and colour. rows = [label, part, all]
  const smallShares = (name, rows, fill) => small(rows.length * 30 + 4, name, rows.map(([label, part, all], i) => { const y = i * 30 + 3, w = all ? 150 * part / all : 0; return text(110, y + 16, label, 'end', 'tick') + (all ? rect(118, y, 150, 22, COLOR.same) + rect(118, y, w, 22, fill(i)) : '') + text(274, y + 16, all ? pct(part / all, 1) : 'none', 'start', 'tick'); }).join(''));
  // The small graphs of the overview: [name, graph], or null if there is nothing to draw
  const SMALL = {
    size: () => {
      const clear = G.filter(g => skew(g.label).long);
      return [['Length of each genome', smallBars('Length of each genome', G.map(g => [`Genome ${g.label}`, g.length, fillOf(g.label), bp(g.length)]), 84)],
        clear.length ? ['Cumulative GC skew along the longest contig', small(clear.length * 62 + 4, 'Cumulative GC skew', clear.map((g, i) => { const k = skew(g.label), v = k.windows.map(w => w.sum), low = Math.min(0, ...v), high = Math.max(0, ...v), y0 = i * 62 + 4; return text(4, y0 + 30, g.label, 'start', 'value') + curve([[24, y0 + 52 * high / Math.max(1e-9, high - low)], ...k.windows.map(w => [24 + 312 * (w.to - k.contig.start) / k.contig.length, y0 + 52 * (high - w.sum) / Math.max(1e-9, high - low)])], COLOR[g.label], 2); }).join(''))] : null,
        ['Part of the bases in predicted genes', smallShares('Part of the bases in predicted genes', G.map(g => [`Genome ${g.label}`, genes(g.label).covered, g.length]), i => fillOf(G[i].label))]];
    },
    kmers: () => {
      const keys = Object.keys(results.sharing).filter(k => results.sharing[k]).sort((x, y) => results.sharing[y] - results.sharing[x]), sum = sumOf(Object.values(results.sharing)), p = P();
      return [['Groups of 21-mers', smallBars('Groups of 21-mers', keys.map(k => [k.length === G.length ? 'in all' : k.length === 1 ? `only ${k}` : k.split('').join(' and '), results.sharing[k], k.length === 1 ? fillOf(k) : k.length === G.length ? COLOR.same : '#8F9BAE', pct(results.sharing[k] / sum, 1)]), 84)],
        [`Words of one genome that the other has, too`, smallShares('Words that the other genome has', [[`${p.first} in ${p.second}`, p.containA, 1], [`${p.second} in ${p.first}`, p.containB, 1]], i => fillOf(i ? p.second : p.first))]];
    },
    synteny: () => {
      const p = P(), a = p.first, b = p.second, x = v => xOf(a, v, 306, 28), y = v => 194 - xOf(b, v, 188);
      let s = rect(28, 6, 306, 188, '#fff', '', `stroke="${COLOR.soft}"`);
      for (const odd of [false, true]) for (const v of D().blocks) if (Boolean(v.inverted || v.moved) === odd) { const y1 = y(v.forwardB), y2 = y(v.forwardB + v.lengthB); s += line(x(v.a), v.strand ? y2 : y1, x(v.a + v.lengthA), v.strand ? y1 : y2, odd ? COLOR.diff : COLOR.path, odd ? 4 : 3, 'stroke-linecap="round"'); }
      return [[`Dot plot: ${many(D().blocks.length, 'block')}`, small(216, `Small dot plot of ${a} and ${b}`, s + text(181, 211, `Genome ${a}`, 'middle', 'tick') + `<text transform="translate(18 100) rotate(-90)" text-anchor="middle" class="tick">Genome ${b}</text>`)],
        ['Part of each genome that aligns', smallShares('Part of each genome that aligns', [[`Genome ${a}`, p.afA, 1], [`Genome ${b}`, p.afB, 1]], () => COLOR.path)]];
    },
    landscape: () => {
      const p = P();
      if (p.mode === 'proteins') return [];
      const { rate } = density(state.pair, 170), high = highest(rate), ticks = niceTicks(high, 3), y = v => 108 - 92 * v / Math.max(high, ticks[ticks.length - 1]);
      const tested = spread().testable ? poissonRows().rows : null, near = gaps().gaps;
      return [['SNPs per 1,000 aligned bases', small(134, `SNP density along genome ${p.first}`, ticks.map(t => line(0, y(t), 340, y(t)) + (t ? text(2, y(t) - 3, String(t), 'start', 'tick halo') : '')).join('') + rate.map((v, i) => (v ? rect(i * 2, y(v), 1.7, 108 - y(v), COLOR.diff) : '')).join('') + line(0, 108, 340, 108, COLOR.soft) + text(170, 128, `Position in genome ${p.first}`, 'middle', 'tick'))],
        tested ? ['Windows by number of SNPs. Dashed: by chance', smallColumns('Windows by number of SNPs', tested.map(r => ({ value: r.value, mark: r.mark, fill: COLOR.diff })), tested.map((r, i) => [i, r.last ? `${r.first}+` : r.first]).filter((q, i, all) => i === all.length - 1 || (i % Math.ceil(all.length / 6) === 0 && i < all.length - 4)), 'SNPs in a window of 1,000 bases')] : null,
        near.length >= 20 ? ['Distance to the next SNP', smallBars('Distance to the next SNP', [['1 to 10 bases', 1, 10], ['11 to 100 bases', 11, 100], ['101 to 1,000', 101, 1000], ['more than 1,000', 1001, Infinity]].map(([label, from, to]) => { const n = near.filter(v => v >= from && v <= to).length; return [label, n, COLOR.diff, pct(n / near.length, 1)]; }), 118)] : null];
    },
    events: () => {
      const list = pieces(), colour = k => (k.startsWith('only ') ? fillOf(k.slice(5)) : COLOR.diff), of = k => list.filter(e => e.kind === k);
      if (!list.length) return [];
      return [['Number of pieces', smallBars('Number of pieces', KINDS().map(k => [cap(k), of(k).length, colour(k)]), 84)], ['Bases in these pieces', smallBars('Bases in these pieces', KINDS().map(k => { const n = sumOf(of(k).map(e => e.length)); return [cap(k), n, colour(k), bp(n)]; }), 84)],
        ['Size of the pieces', smallBars('Size of the pieces', [['50 to 199', 50, 199], ['200 to 699', 200, 699], ['700 to 2,500', 700, 2500], ['2,501 to 9,999', 2501, 9999], ['10,000 or more', 10000, Infinity]].map(([label, from, to]) => [label, list.filter(e => e.length >= from && e.length <= to).length, '#8F9BAE']), 118)]];
    },
    letters: () => {
      const p = P(), c = p.mode === 'proteins' ? null : changes();
      if (!c) return [];
      return [p.snps ? ['SNPs, by the pair of bases', smallBars('SNPs by class', classes().map(q => [`${q.from} to ${q.to}`, q.count, q.transition ? COLOR.diff : '#C25E8B']), 92)] : null,
        sumOf(c.codon) ? ['SNPs in genes, by position in the codon', smallBars('SNPs by position in the codon', ['first', 'second', 'third'].map((n, i) => [n, c.codon[i], i === 2 ? COLOR.same : COLOR.diff, pct(c.codon[i] / sumOf(c.codon), 1)]), 84)] : null,
        sumOf(c.frame.inside) + sumOf(c.frame.outside) ? ['Indels with a length of 3, 6, 9 ... bases', smallShares('Indels that keep the reading frame', [['in genes', c.frame.inside[0], sumOf(c.frame.inside)], ['between genes', c.frame.outside[0], sumOf(c.frame.outside)]], () => COLOR.diff)] : null];
    },
    proteins: () => {
      const list = D().proteins, p = P(), n = (lo, hi) => list.filter(q => q.identity >= lo && q.identity < hi).length, e = p.byEffect;
      if (!(p.proteinsA + p.proteinsB)) return [];
      return [['Predicted proteins, by identity', smallBars('Predicted proteins by identity', [['100%', n(100, 101), COLOR.same], ['95 to 100%', n(95, 100), COLOR.diff], ['80 to 95%', n(80, 95), COLOR.diff], ['30 to 80%', n(0, 80), COLOR.diff], [`only ${p.first}`, alone(0).list.length, fillOf(p.first)], [`only ${p.second}`, alone(1).list.length, fillOf(p.second)]], 92)],
        p.mode !== 'proteins' && p.snps + p.ins + p.del ? ['Differences, by effect on the protein', smallBars('Differences by effect', [['outside genes', e[0], COLOR.same], ['synonymous', e[1], COLOR.same], ['missense', e[2], COLOR.diff], ['frameshift', e[6], COLOR.diff], ['stop codons', e[3] + e[4], COLOR.diff], ['other', e[5] + e[7] + e[8] + e[9], COLOR.diff]], 100)] : null];
    },
    reads: () => G.filter(g => g.reads).flatMap(g => {
      const j = P().reads[g.label], r = g.reads, last = r.histogram.length - 1, step = Math.max(1, Math.ceil(last / 5));
      return [j && j.supported + j.contradicted + j.mixed + j.unclear ? [`Differences, tested with the reads of ${g.label}`, smallBars('Evidence of the reads', [['supported', j.supported, COLOR.same], ['contradicted', j.contradicted, COLOR.diff], ['mixed', j.mixed, '#C25E8B'], ['unclear', j.unclear, '#8F9BAE']], 104)] : null,
        [`Depth of the 21-mers of ${g.label}`, smallColumns('Depth of the 21-mers', r.histogram.map((v, i) => ({ value: v, fill: i < r.threshold ? COLOR.diff : COLOR[g.label] })), r.histogram.map((v, i) => [i, i === last ? `${i}+` : i]).filter(([i]) => i === last || (i % step === 0 && i < last - step / 2)), 'Times seen in the reads')]];
    }),
    three: () => {
      const t = results.three, f = families(), keys = ['ABC', 'AB', 'AC', 'BC', 'A', 'B', 'C'];
      return [t ? ['Positions where the genomes do not agree', smallBars('Odd one out', [['only A differs', t.oddA, fillOf('A')], ['only B differs', t.oddB, fillOf('B')], ['only C differs', t.oddC, fillOf('C')], ['all differ', t.allDiffer, COLOR.diff]], 104)] : null,
        ['Groups of matching proteins', smallBars('Shared proteins', keys.map(k => [k.length === 3 ? 'in all' : k.length === 1 ? `only ${k}` : k.split('').join(' and '), f[k], k.length === 1 ? fillOf(k) : k.length === 3 ? COLOR.same : '#8F9BAE']), 84)]];
    },
  };
  const ABOUT_LEVEL = {
    size: 'The first look: size, contigs, base composition, genes and the likely origin of replication. It needs no alignment.',
    kmers: 'We cut the genomes into words of 21 bases and compare the sets of words. This gives a fast estimate of the identity.',
    synteny: 'We align the genomes and look at the order of the blocks. This shows inversions, moved pieces and different start points.',
    landscape: 'We count the SNPs in windows of 1,000 bases. This shows where the genomes differ, and if the SNPs are in clusters.',
    events: 'We list all pieces of 50 bases or more that are extra, missing, inverted or moved, with their genes.',
    letters: 'We list every SNP and every indel, and look at the kind of change, the codon and the reading frame.',
    proteins: 'We predict the proteins, pair them, and show which differences change a protein.',
    reads: 'We ask the sequencing reads which base they show at each difference. This separates real differences from assembly errors.',
    three: 'We put the three pairs together. Only a third genome can show which one is different.',
  };
  const shownLevels = () => ['size', 'kmers', 'synteny', 'landscape', 'events', 'letters', 'proteins'].concat(G.some(g => g.reads) ? ['reads'] : [], three ? ['three'] : []);
  function keyNumbers() {
    const none = '<span class="none">not given</span>', of = f => pairNames.map(k => f(results.pairs[k], k)), open = f => (p, k) => (p.ani === null ? none : f(p, k)), row = (name, f) => [name, ...of(f)];
    return tableBlock('tab-key', 'The most important numbers', three ? `All three pairs side by side. The rest of the report shows genomes ${P().first} and ${P().second}. You can change the pair at the top of the page.` : '', ['Measure', ...pairNames.map(pairBadges)], [
      row('Answer', (p, k) => esc(verdict(k)[0])), row('ANI', open(p => identityText(p.ani))), row('Aligned part', p => `${pct(p.afA, 1)} of ${p.first}, ${pct(p.afB, 1)} of ${p.second}`), row('SNPs', open(p => num(p.snps))), row('SNPs per 1,000 aligned bases', open(p => fix(1000 * p.snps / (p.matches + p.snps), 3))),
      row('Ts/Tv ratio', open(p => (p.transversions ? fix(p.transitions / p.transversions) : 'not available'))), row('Insertions (extra bases in the second genome)', open(p => `${num(p.ins)} (${many(p.insBases, 'base')})`)), row('Deletions (extra bases in the first genome)', open(p => `${num(p.del)} (${many(p.delBases, 'base')})`)),
      row('Pieces of 50 bases or more', (p, k) => num(events(k).length)), row('Blocks (inverted, moved)', p => `${num(p.blocks)} (${num(p.inverted)}, ${num(p.moved)})`), row('Jaccard index of the 21-mers', p => fix(p.jaccard, 4)), row('Identity from the 21-mers (Mash)', p => (p.mash === null ? 'not defined' : identityText(p.mashIdentity))),
      row('Protein pairs', p => num(p.proteinPairs)), row('Protein identity (AAI)', p => (p.aai === null ? 'not available' : identityText(p.aai)))]);
  }
  function shows() {
    const count = sumOf(shownLevels().map(id => questions(id).length));
    return `<section id="shows"><header><h2>What this report shows</h2><p class="resolution">${count} questions, with the answers for genomes ${P().first} and ${P().second}</p></header>
      <p class="words">3GZ zooms in, from the whole genome to one single base. Each level answers other questions. Here are all questions with short answers. Each answer has a link to the graph or table that shows it.</p>${keyNumbers()}
      ${shownLevels().map(id => { const minis = SMALL[id]().filter(Boolean); return `<article class="finding${minis.length ? '' : ' plain'}"><h3>${LEVEL[id] ? `<span class="level">Level ${LEVEL[id]}</span> ` : ''}<a href="#${id}">${TITLE[id]}</a></h3><p class="words">${ABOUT_LEVEL[id]}</p>${answerList(questions(id), false)}${minis.length ? `<div class="minis">${minis.map(([name, graph]) => `<div class="mini"><p>${name}</p>${graph}</div>`).join('')}</div>` : ''}</article>`; }).join('')}</section>`;
  }

  // ----- page -----
  const PAGE = [['top', 'Answer', 13], ['shows', 'What it shows', 13], ['size', '1 Size', 26], ['kmers', '2 Shared k-mers', 23], ['synteny', '3 Synteny', 20], ['landscape', '4 Where', 17], ['events', '5 Structural differences', 14], ['letters', '6 SNPs and indels', 10], ['proteins', '7 Proteins', 7], ...(G.some(g => g.reads) ? [['reads', 'Reads', 7]] : []), ...(three ? [['three', 'Three genomes', 7]] : []), ['clues', 'Why', 7], ['about', 'Limits and sources', 7]];
  const PARTS = { top: topPart, shows, size: levelSize, kmers: levelKmers, synteny: levelSynteny, landscape: levelLandscape, events: levelEvents, letters: levelLetters, proteins: levelProteins, reads: levelReads, three: levelThree, clues, about };
  function defaultFocus() {
    const p = P(), w = p.windows, g = seqOf(p.first);
    let best = -1;
    w.snps.forEach((v, i) => { if (v > 0 && (best < 0 || v > w.snps[best])) best = i; });
    if (best < 0) { const v = D().variants[0]; return v ? Math.max(1, v.a) : g.contigs[0].start + (g.contigs[0].length >> 1); }
    const start = windowPlace(state.pair, best).from, v = D().variants.find(q => q.type === SNP && q.a >= start);
    return v ? v.a : start;
  }
  function overview() {
    return `<div class="scroll"><table class="overview"><thead><tr>${['Pair', 'Answer', 'ANI', 'Aligned part', 'SNPs', 'Indels (all sizes)'].map(h => `<th scope="col">${h}</th>`).join('')}</tr></thead><tbody>${pairNames.map(k => {
      const p = results.pairs[k], none = p.ani === null;
      return `<tr data-pair="${k}"${k === state.pair ? ' class="now"' : ''}><th scope="row"><button data-pair="${k}" aria-pressed="${k === state.pair}">${badge(p.first)}${badge(p.second)}</button></th><td>${esc(verdict(k)[0])}</td><td>${none ? 'not given' : identityText(p.ani)}</td><td>${pct(p.afA, 1)} of ${p.first}, ${pct(p.afB, 1)} of ${p.second}</td><td>${none ? 'not given' : num(p.snps)}</td><td>${none ? 'not given' : num(p.ins + p.del)}</td></tr>`;
    }).join('')}</tbody></table></div><p class="odd">${oddOne()}</p>`;
  }
  function topPart() {
    const [headline, sentence] = verdict(), p = P(), L = p.ledgerA, M = p.ledgerB;
    return `<section id="top" class="answer"><p class="made">${PROGRAM} ${esc(results.version)}. ${results.made ? `Report made on ${longDate(results.made)}. ` : ''}Result checksum ${results.digest.slice(0, 12)}</p>
        <ul class="names">${G.map(g => `<li>${badge(g.label)} ${esc(shortName(g.label))} <span>${esc(cutText(g.file, 80))}</span></li>`).join('')}</ul>
        ${three ? overview() : ''}<h1>${three ? `<span class="which">Genomes ${p.first} and ${p.second}</span> ` : ''}${esc(headline)}</h1><p class="lead">${esc(sentence)}</p>${results.warnings.length ? `<div class="note"><h2>Check your files first</h2><ul>${results.warnings.map(w => `<li>${esc(cutText(w.text, 400))}</li>`).join('')}</ul></div>` : ''}
        ${figure('fig-ledger', `Every base, counted once: ${pct(L.same / genome(p.first).length, 1)} of genome ${p.first} is the same in genome ${p.second}`, '', ledger(), 'ledger', [['Bases', `Genome ${p.first}`, `Part of ${p.first}`, `Genome ${p.second}`, `Part of ${p.second}`],
          [['The same', 'same'], [p.mode === 'proteins' ? 'Mismatches' : 'SNPs', 'snp'], ['In indels', 'indel'], ['Not aligned', 'unaligned'], ['Aligned with an unknown letter (N)', 'unknown']].map(([name, k]) => [name, num(L[k]), pct(L[k] / genome(p.first).length, 3), num(M[k]), pct(M[k] / genome(p.second).length, 3)]).concat([['Sum', num(genome(p.first).length), '100%', num(genome(p.second).length), '100%']])])}
        <details class="method"><summary>How we choose this answer</summary><div><p>The headline follows fixed rules. 3GZ uses the first rule that fits.</p><ul>
          <li><b>Identical:</b> every base is the same. A different start point, strand or contig order is allowed, and we say so.</li>
          <li><b>Shared sequence, but in several copies:</b> the genomes do not align, but one contains ${100 * S.sharedCopies}% or more of the 21-mers of the other (our choice).</li>
          <li><b>Too different to compare base by base:</b> ANI is below ${LIMITS.minAni.value}%, or less than ${100 * LIMITS.minAf.value}% aligns in both genomes.</li>
          <li><b>One genome is inside the other:</b> 90% or more of one genome aligns, but less than 50% of the other (our choice).</li>
          <li><b>Similar, but only in part:</b> less than 60% aligns in both genomes (our choice).</li>
          <li><b>Distantly related:</b> ANI from ${LIMITS.minAni.value}% to ${LIMITS.lettersAni.value}%. <b>Related, but probably two species:</b> ${LIMITS.lettersAni.value}% to ${LIMITS.speciesAni.value}%. <b>Similar, at the species limit:</b> ${LIMITS.speciesAni.value}% to 96%.</li>
          <li><b>Very similar:</b> ANI of 96% or more. <b>Almost identical:</b> ${LIMITS.strainAni.value}% or more.</li>${three ? '\n          <li><b>Odd one out:</b> one genome alone has the different base at more than half of the positions where the three do not agree (our choice).</li>' : ''}</ul>
          <p>The sources are in "Limits and sources" at the end of the report.</p></div></details>
        <div class="unsure"><h2>What we cannot be sure about</h2><ul>${notSure().map(t => `<li>${t}</li>`).join('')}</ul></div></section>`;
  }

  // The page is drawn part by part, so the browser never stops for long. While a part waits, it has the mark "data-wait".
  let round = 0;
  // The overview needs numbers of all levels. We calculate the slow ones before it, one at a time.
  const summaries = () => [...G.flatMap(g => [() => skew(g.label), () => genes(g.label)]), ...state.pair.split('').flatMap(l => [() => elsewhere(l), () => mobile(l)]), () => pieces(), () => masks(),
    ...(P().mode === 'proteins' ? [] : [() => gaps(), () => classes(), () => silent(state.pair[0]), () => inside()]), ...(three ? [() => families()] : [])];
  function draw(first) {
    const mine = ++round, order = PAGE.map(q => q[0]).filter(id => id !== first);
    if (first) order.unshift(first);
    for (const id of order) root.querySelector('#' + id).setAttribute('data-wait', '');
    const steps = order.flatMap(id => (id === 'shows' ? [...summaries(), () => put(id)] : [() => put(id)]));
    const next = () => {
      if (mine !== round) return;                         // the reader has chosen another pair
      const step = steps.shift();
      if (step) { setTimeout(next, 0); step(); return; }   // the next step is planned first, so an error in one part cannot stop the others
      if (location.hash.length > 1 && !window.scrollY) document.getElementById(decodeURIComponent(location.hash.slice(1)))?.scrollIntoView();
    };
    next();
  }
  // Replaces one part of the page. The text that the reader sees now must not move.
  function put(id) {
    // The graph that the reader sees now stays at the same place of the window: the first one that begins in the upper part, or else a long one that has begun before
    const box = e => e.getBoundingClientRect(), seen = window.scrollY > 0 ? [...root.querySelectorAll('.page > section, .page > section figure[id], .page > section .tableblock[id]')].filter(e => box(e).bottom > 80 && box(e).top < window.innerHeight) : [];
    const graphs = seen.filter(e => e.tagName !== 'SECTION'), anchors = [graphs.find(e => box(e).top > 50 && box(e).top < 0.6 * window.innerHeight), graphs[0], seen[0]].filter(Boolean).map(e => ({ id: e.id, top: box(e).top }));
    let html;
    try { html = PARTS[id](); } catch (error) {           // say it in the page, and still give the error to the browser
      html = `<section id="${id}"><div class="locked"><b>3GZ could not draw this part.</b> This is an error in 3GZ, not in your files. Please tell us this message: ${esc(error.message)}</div></section>`;
      setTimeout(() => { throw error; }, 0);
    }
    root.querySelector('#' + id).outerHTML = html;
    const part = root.querySelector('#' + id);
    part.querySelectorAll('svg:not([aria-hidden])').forEach(s => { if (s.querySelector('[data-tip]')) s.setAttribute('tabindex', '0'); });
    if (state.open) part.querySelectorAll('.ask.explain').forEach(b => b.click());
    if (id === 'synteny' || id === 'landscape' || id === 'letters') focusOn(state.focus);
    if (spy) spy.observe(part);
    const anchor = anchors.find(q => document.getElementById(q.id));
    if (anchor) window.scrollBy({ top: box(document.getElementById(anchor.id)).top - anchor.top, behavior: 'instant' });
  }
  function focusOn(position) {
    const p = P();
    if (p.mode === 'proteins') return;
    const g = seqOf(p.first), c = g.contigs[contigAt(g, Math.max(1, position))];
    state.focus = Math.max(c.start, Math.min(c.start + c.length - 1, Math.round(position)));
    const zoomer = root.querySelector('#zoomer'), dot = root.querySelector('[data-lens="dot"]'), list = root.querySelector('#calllist');
    if (zoomer) {
      if (!zoomer.firstChild) { zoomer.innerHTML = '<div id="v1"></div><div id="f1"></div><div id="v2"></div><div id="f2"></div><div id="v3"></div>'; zoomer.querySelector('#v1').innerHTML = wholeView(); }
      const [from, to] = regionBounds(), x1 = xOf(p.first, from, 1000), x2 = Math.max(x1 + 4, xOf(p.first, to, 1000)), lens = zoomer.querySelector('[data-lens="whole"]'), m = 1000 * (state.focus - from) / (to - from);
      lens.setAttribute('x', x1.toFixed(1)); lens.setAttribute('width', (x2 - x1).toFixed(1));
      zoomer.querySelector('#f1').innerHTML = funnel(x1, x2);
      zoomer.querySelector('#v2').innerHTML = regionView();
      zoomer.querySelector('#f2').innerHTML = funnel(m - 4, m + 4);
      zoomer.querySelector('#v3').innerHTML = letterView();
    }
    if (dot) dot.setAttribute('x', xOf(p.first, state.focus, 896, 84).toFixed(1));
    if (list) list.innerHTML = callList();
  }
  function saveFile(name, content) {
    const link = document.createElement('a');
    link.href = URL.createObjectURL(new Blob([content], { type: 'text/tab-separated-values' }));
    link.download = `${PROGRAM}_${name}.tsv`; document.body.append(link); link.click(); link.remove();
    setTimeout(() => URL.revokeObjectURL(link.href), 60000);
  }
  // A table of the page as TSV: plain numbers, without the commas that make them easy to read
  const tableText = t => [...t.rows].map(r => [...r.cells].map(c => c.textContent.trim().replace(/\s+/g, ' ').replace(/(\d),(?=\d{3}(?!\d))/g, '$1')).join('\t')).join('\n') + '\n';
  const calm = () => (matchMedia('(prefers-reduced-motion: reduce)').matches ? 'auto' : 'smooth');

  root.onclick = event => {
    const t = event.target, button = t.closest('button');
    if (button?.classList.contains('ask')) { const panel = root.querySelector('#' + button.getAttribute('aria-controls')), open = panel.hidden; panel.hidden = !open; button.setAttribute('aria-expanded', open); button.textContent = open ? button.dataset.close : button.dataset.name; return; }
    const pairOf = t.closest('[data-pair]');
    if (pairOf) {
      const inTable = !!pairOf.closest('.overview'), now = [...root.querySelectorAll('.page > section')].find(s => s.getBoundingClientRect().bottom > 80);
      state.pair = pairOf.dataset.pair; state.focus = defaultFocus();
      root.querySelectorAll('.pairs [data-pair]').forEach(b => b.setAttribute('aria-pressed', b.dataset.pair === state.pair));
      draw(inTable ? 'top' : now?.id);
      root.querySelector(`${inTable ? '.overview button' : '.pairs '}[data-pair="${state.pair}"]`).focus({ preventScroll: true }); return;
    }
    if (button?.hasAttribute('data-all')) { state.open = !state.open; button.textContent = state.open ? 'Close all explanations' : 'Open all explanations'; root.querySelectorAll('.ask.explain').forEach(b => { if ((b.getAttribute('aria-expanded') === 'true') !== state.open) b.click(); }); return; }
    if (button?.hasAttribute('data-goto')) { goTo(); return; }
    if (button?.dataset.table) { saveFile(`${state.pair}_${button.dataset.table}`, tableText(button.parentElement.querySelector('table'))); return; }
    if (button?.dataset.download) {
      const make = { variants: variantsTsv, blocks: blocksTsv, segments: segmentsTsv }[button.dataset.download], p = P();
      saveFile(`${state.pair}_${button.dataset.download}`, make(state.pair, D(), seqOf(p.first), seqOf(p.second))); return;
    }
    if (button?.dataset.step) {
      const list = D().variants, step = Number(button.dataset.step);
      const next = step > 0 ? list.find(v => v.a > state.focus) : [...list].reverse().find(v => v.a < state.focus);
      if (next) focusOn(next.a); return;
    }
    const go = t.closest('[data-go]');
    if (go) { focusOn(Number(go.dataset.go)); if (!go.closest('#zoomer')) root.querySelector('#fig-zoom, #landscape').scrollIntoView({ behavior: calm() }); return; }
    const graph = t.closest('svg[data-click]');
    if (graph && P().mode !== 'proteins') {
      const box = graph.getBoundingClientRect(), x = 1000 * (event.clientX - box.left) / box.width, label = P().first;
      if (graph.dataset.click === 'region') { const [from, to] = regionBounds(); focusOn(from + (to - from) * x / 1000); }
      else if (graph.dataset.click === 'whole') focusOn(1 + span(label) * x / 1000);
      else if (x > 84 && x < 980) focusOn(1 + span(label) * (x - 84) / 896);
    }
  };
  // "Go to position": a number, or contig name:number. Wrong input gets an answer, never silence.
  function goTo() {
    const input = root.querySelector('#goto'), note = root.querySelector('#goto-note'), typed = input.value.trim(), g = seqOf(P().first);
    const m = /^(?:(.+):)?\s*(\d[\d, ]*)$/.exec(typed);
    if (!m) { note.textContent = 'Please type a position, for example 120000' + (g.contigs.length > 1 ? ` or ${g.contigs[0].name}:500` : '') + '.'; return; }
    const c = m[1] ? g.contigs.find(q => q.name.toLowerCase() === m[1].trim().toLowerCase()) : g.contigs[0], p = Number(m[2].replace(/[, ]/g, ''));
    if (!c) { note.textContent = `Genome ${P().first} has no contig with the name "${m[1]}".`; return; }
    if (p < 1 || p > c.length) { note.textContent = `${g.contigs.length > 1 ? c.name : 'Genome ' + P().first} has positions 1 to ${num(c.length)}.`; return; }
    note.textContent = '';
    focusOn(c.start + p - 1);
  }

  // ----- hover text. With the keyboard: Tab to a graph, then the arrow keys go from mark to mark -----
  let marked = null;
  function showTip(target, x, y) {
    const tip = root.querySelector('.tip');
    if (marked) marked.classList.remove('marked');
    marked = null; tip.hidden = !target;
    if (!target) return;
    tip.textContent = target.dataset.tip;
    tip.style.left = Math.max(4, Math.min(window.innerWidth - tip.offsetWidth - 12, x + 16)) + 'px';
    tip.style.top = Math.max(4, Math.min(window.innerHeight - tip.offsetHeight - 8, y + 18)) + 'px';
  }
  root.onmousemove = event => showTip(event.target.closest?.('[data-tip]'), event.clientX, event.clientY);
  root.addEventListener('focusout', () => showTip(null));
  root.onkeydown = event => {
    const graph = event.target.closest?.('svg[tabindex]'), step = { ArrowRight: 1, ArrowDown: 1, ArrowLeft: -1, ArrowUp: -1 }[event.key];
    if (graph && step) {
      const marks = [...graph.querySelectorAll('[data-tip]')], at = marks.indexOf(marked), next = marks[at < 0 ? (step > 0 ? 0 : marks.length - 1) : Math.max(0, Math.min(marks.length - 1, at + step))];
      event.preventDefault();
      const box = next.getBoundingClientRect();
      showTip(next, box.left + box.width / 2, Math.min(box.bottom, window.innerHeight - 60));
      marked = next; next.classList.add('marked'); return;
    }
    if (event.key === 'Escape') { showTip(null); return; }
    if (event.key !== 'Enter') return;
    if (graph && marked?.dataset.go) { focusOn(Number(marked.dataset.go)); root.querySelector('#fig-zoom, #landscape').scrollIntoView({ behavior: calm() }); return; }
    if (event.target.id === 'goto') { goTo(); return; }
    if (!event.target.matches('tr[data-go]')) return;
    const rows = [...event.target.parentElement.children], at = rows.indexOf(event.target), inList = !!event.target.closest('#calllist');
    event.target.click();
    if (inList) root.querySelectorAll('#calllist tr[data-go]')[at]?.focus({ preventScroll: true });
  };

  root.innerHTML = `<nav class="rail" aria-label="Levels"><p class="brand"><b>3GZ</b>Trio Genome Zoom</p><ol>${PAGE.map(([id, name, r]) => `<li><a href="#${id}"><span class="dot" style="--w:${r}px;width:${r}px;height:${r}px"></span>${name}</a></li>`).join('')}</ol></nav>
    <div class="page"><div class="bar"><div class="pairs" role="group" aria-label="Pair of genomes">${pairNames.map(k => `<button data-pair="${k}" aria-pressed="${k === state.pair}">${badge(k[0])}${badge(k[1])}</button>`).join('')}</div>
      <div class="legend"><span class="key"><i style="background:${COLOR.same}"></i>same</span><span class="key"><i style="background:${COLOR.diff}"></i>different</span></div><div class="tools"><button data-all>Open all explanations</button></div></div>
    ${PAGE.map(([id]) => `<section id="${id}"></section>`).join('')}</div><div class="tip" role="status" hidden></div>`;
  const links = new Map([...root.querySelectorAll('.rail a')].map(a => [a.getAttribute('href').slice(1), a]));
  const spy = typeof IntersectionObserver === 'undefined' ? null : new IntersectionObserver(entries => { for (const e of entries) if (e.isIntersecting) { links.forEach(a => a.removeAttribute('aria-current')); links.get(e.target.id)?.setAttribute('aria-current', 'true'); } }, { rootMargin: '-20% 0px -70% 0px' });
  state.focus = defaultFocus();
  draw();
}
