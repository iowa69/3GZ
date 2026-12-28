// stats.js - summaries that the report calculates itself from the sequences and the lists.
// Each formula is also written in a Method box of the report. Nothing here knows the page.

const sumOf = list => { let s = 0; for (let i = 0; i < list.length; i++) s += list[i]; return s; };
const middle = sorted => { const n = sorted.length; return n ? (sorted[(n - 1) >> 1] + sorted[n >> 1]) / 2 : null; };   // median of a sorted list

// GC skew of the longest contig. The cumulative skew adds 1 for each G and takes away 1 for each C. We also take away
// the mean slope of this line. Then it ends where it began, and it does not matter at which base a circular genome starts.
const SKEW = { shortest: 500000, chance: 5, apart: 0.35 };    // when we trust the skew: contig length, range against chance, distance of the two points (our choice)
function skewOf(genome, size) {
  const c = genome.contigs.reduce((m, q) => (q.length > m.length ? q : m)), seq = genome.seq, n = c.length, windows = [];
  let g = 0, total = 0;
  for (let p = c.start; p < c.start + n; p++) { if (seq[p] === 2) g++; else if (seq[p] === 1) total++; }
  const gc = g + total, slope = g - total;                 // G - C of the whole contig
  let walk = 0, lowV = Infinity, lowP = c.start, highV = -Infinity, highP = c.start;
  for (let from = 0; from < n; from += size) {
    const to = Math.min(n, from + size);
    let up = 0, down = 0;
    for (let i = from; i < to; i++) {
      const x = seq[c.start + i];
      if (x === 2) { walk++; up++; } else if (x === 1) { walk--; down++; }
      const v = walk * n - slope * (i + 1);                // n times the value, so that all numbers are whole
      if (v < lowV) { lowV = v; lowP = c.start + i; }
      if (v > highV) { highV = v; highP = c.start + i; }
    }
    windows.push({ from: c.start + from, to: c.start + to, skew: up + down ? (up - down) / (up + down) : 0, sum: walk - slope * to / n });
  }
  const low = { p: lowP, v: lowV / n }, high = { p: highP, v: highV / n }, apart = Math.abs(highP - lowP) / n, range = high.v - low.v;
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
// By chance, a window of n bases has a binomial number of SNPs: the mean is e = n x rate, and the variance is e x (1 - rate).
function spreadOf(windows) {
  const x = [], n = [];
  windows.aligned.forEach((v, i) => { if (v >= 500) { x.push(windows.snps[i]); n.push(v); } });
  const total = sumOf(x), bases = sumOf(n), rate = bases ? total / bases : 0;
  if (!x.length) return { count: 0, total: 0, rate: 0, testable: false };
  let chi = 0;
  if (rate && rate < 1) x.forEach((v, i) => { const e = rate * n[i]; chi += (v - e) * (v - e) / (e * (1 - rate)); });
  const sorted = [...x].sort((a, b) => b - a), half = (() => { let s = 0, k = 0; while (s * 2 < total) s += sorted[k++]; return k; })();
  const testable = total >= 20 && x.length >= 20;          // fewer SNPs or windows cannot show a pattern (our choice)
  return { count: x.length, total, rate, mean: total / x.length, none: x.filter(v => v === 0).length, half, sorted, n, testable, most: sorted[0],
    index: x.length > 1 && rate ? chi / (x.length - 1) : null, noise: x.length > 1 && total ? 2 * Math.sqrt(2 / (x.length - 1)) + 2 / total : null };
}
// How many windows would have 0, 1, 2 ... SNPs if chance alone placed them (binomial)? The last number is "limit or more".
function chanceWindows(spread, limit) {
  const out = new Array(limit + 1).fill(0), sizes = new Map();
  for (const v of spread.n) sizes.set(v, (sizes.get(v) || 0) + 1);
  for (const [bases, windows] of sizes) {
    const odds = spread.rate / (1 - spread.rate);
    let term = exp(bases * ln(1 - spread.rate)), rest = 1;
    for (let k = 0; k < limit; k++) { out[k] += windows * term; rest -= term; term *= Math.max(0, bases - k) / (k + 1) * odds; }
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

// Each contig of the two genomes of a pair: how much of it aligns, with which contig of the other genome most, and where there.
// side 0 = contigs of the first genome. aligned = bases with a partner; there = [first, last] base of the main partner; at = place of the longest block; turned = most bases lie on the other strand.
function partnersOf(genomes, d, masks) {
  return genomes.map((genome, side) => {
    const other = genomes[1 - side], mask = side ? masks.b : masks.a, found = genome.contigs.map(() => new Map());
    for (const v of d.blocks) {
      const here = side ? v.forwardB : v.a, there = side ? v.a : v.forwardB, long = side ? v.lengthA : v.lengthB, i = contigAt(genome, here), j = contigAt(other, there), bases = v.matches + v.mismatches;
      if (!found[i].has(j)) found[i].set(j, { contig: j, bases: 0, minus: 0, from: Infinity, to: 0, long: 0, at: 0 });
      const q = found[i].get(j); q.bases += bases; if (v.strand) q.minus += bases; q.from = Math.min(q.from, there); q.to = Math.max(q.to, there + long - 1); if (bases > q.long) { q.long = bases; q.at = there; }
      const all = found[i]; all.blocks = (all.blocks || 0) + 1; all.snps = (all.snps || 0) + v.mismatches;
    }
    return genome.contigs.map((c, i) => {
      let aligned = 0; for (let p = c.start; p < c.start + c.length; p++) if (mask[p]) aligned++;
      const best = [...found[i].values()].sort((x, y) => y.bases - x.bases || x.contig - y.contig)[0];
      return { contig: i, length: c.length, aligned, partners: found[i].size, blocks: found[i].blocks || 0, snps: found[i].snps || 0, main: best ? best.contig : null, mainBases: best ? best.bases : 0, there: best ? [best.from, best.to] : null, at: best ? best.at : null, turned: best ? best.minus * 2 > best.bases : false };
    });
  });
}

// Blocks from long to short: how many of them hold 50% and 90% of the aligned bases of the first genome?
// The length of a block is its number of aligned bases, so deletions inside the block do not count.
function blockStats(blocks, indels) {
  const deleted = i => sumOf((indels.get(i) || []).filter(v => v.type === DEL).map(v => v.length));
  const lengths = blocks.map((v, i) => v.lengthA - deleted(i)).sort((a, b) => b - a), total = sumOf(lengths), sums = [];
  let sum = 0;
  for (const v of lengths) sums.push(sum += v);
  const need = share => sums.findIndex(v => v >= share * total - 1e-6) + 1;
  return { lengths, total, sums, half: need(0.5), most: need(0.9) };
}

// The part of the 21-mers of each piece that occurs in a genome this many times or more. One reading of the genome answers
// all groups: groups = [{ pieces: [{ seq, start, length }], times }]. The answer has one list for each group.
function foundIn(groups, seq) {
  const pieces = groups.flatMap(g => g.pieces), most = Math.max(...groups.map(g => g.times));
  if (!pieces.length) return groups.map(() => []);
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
  const hash = (h, l) => { let x = Math.imul(l ^ Math.imul(h, 0x9E3779B1), 0x85EBCA6B); x ^= x >>> 15; x = Math.imul(x, 0xC2B2AE35); return x ^ x >>> 13; };
  const slot = (h, l, x = hash(h, l) & size - 1) => { while (state[x] && (hi[x] !== h || lo[x] !== l)) x = x + 1 & size - 1; return x; };
  const maybe = new Uint32Array(1 << 18);                  // one bit for each hash: most words of the genome are not in the pieces, and this small table says so at once
  for (const q of pieces) words(q.seq, q.start, q.start + q.length, (h, l) => { const y = hash(h, l), x = slot(h, l, y & size - 1); state[x] = 1; hi[x] = h; lo[x] = l; maybe[y >>> 14] |= 1 << (y >>> 9 & 31); });
  words(seq, 0, seq.length, (h, l) => { const y = hash(h, l); if (!(maybe[y >>> 14] >>> (y >>> 9 & 31) & 1)) return; const x = slot(h, l, y & size - 1); if (state[x] && state[x] <= most) state[x]++; });
  return groups.map(g => g.pieces.map(q => { let n = 0, found = 0; words(q.seq, q.start, q.start + q.length, (h, l) => { n++; if (state[slot(h, l)] > g.times) found++; }); return n ? found / n : null; }));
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
  const silent = [0, 0], all = [0, 0];                     // [1] = transitions: A-G is 0-2, C-T is 1-3
  count.forEach((n, w) => { for (const shift of [0, 2, 4]) for (let q = 1; q < 4; q++) { const kind = q === 2 ? 1 : 0; all[kind] += n; if (CODE[w ^ q << shift] === CODE[w]) silent[kind] += n; } });
  return { transitions: all[1] ? silent[1] / all[1] : 0, transversions: all[0] ? silent[0] / all[0] : 0 };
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

// How many of n things would be of one kind, if each one is of this kind with the probability p? The middle 95% of the binomial counts.
function chanceRange(n, p) {
  if (n > 500) { const half = 1.96 * Math.sqrt(n * p * (1 - p)); return [Math.max(0, Math.round(n * p - half)), Math.min(n, Math.round(n * p + half))]; }
  let term = exp(n * ln(1 - p)), sum = 0, low = -1;
  for (let k = 0; k <= n; k++) { sum += term; if (low < 0 && sum >= 0.025) low = k; if (sum >= 0.975) return [low, k]; term *= (n - k) / (k + 1) * p / (1 - p); }
  return [Math.max(0, low), n];
}

const IS_SIZE = [700, 2500];                               // usual size of an insertion sequence (Mahillon & Chandler 1998)
const cutText = (t, n) => (t.length > n ? t.slice(0, n - 1) + '…' : t);   // names come from the files and can be very long
