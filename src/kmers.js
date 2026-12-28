// kmers.js - k-mer tables and everything that needs no positions: Jaccard, Mash distance, composition.
//
// A k-mer and its reverse complement are the same word on the two strands. We keep the smaller of the
// two (the "canonical" k-mer). A 21-mer needs 42 bits, so we store it as two numbers: hi and lo.

const HI_BITS = 2 * S.k - 32, HI_MASK = (1 << HI_BITS) - 1, TOP = HI_BITS - 2;

// Calls visit(start, strand, hi, lo) for each k-mer without unknown letters. strand 1 = reverse is smaller.
function forEachKmer(seq, from, to, visit) {
  let fh = 0, fl = 0, rh = 0, rl = 0, run = 0;
  for (let i = from; i < to; i++) {
    const c = seq[i];
    if (c > 3) { run = 0; continue; }
    fh = (fh << 2 | fl >>> 30) & HI_MASK; fl = (fl << 2 | c) >>> 0;
    rl = (rl >>> 2 | (rh & 3) << 30) >>> 0; rh = rh >>> 2 | 3 - c << TOP;
    if (++run < S.k) continue;
    if (fh < rh || (fh === rh && fl <= rl)) visit(i - S.k + 1, 0, fh, fl);
    else visit(i - S.k + 1, 1, rh, rl);
  }
}

function hashKmer(hi, lo, mask) {
  let x = Math.imul(lo ^ Math.imul(hi, 0x9E3779B1), 0x85EBCA6B);
  x ^= x >>> 15; x = Math.imul(x, 0xC2B2AE35); x ^= x >>> 13;
  return x & mask;
}

// Hash table with open addressing. count[slot] = copies in the genome, where[slot] = (first start << 1 | strand) + 1.
class KmerTable {
  constructor(seq) {
    let bits = 12;
    while ((1 << bits) < seq.length * 1.6) bits++;
    const size = 1 << bits;
    this.mask = size - 1;
    this.hi = new Uint16Array(size); this.lo = new Uint32Array(size);
    this.where = new Int32Array(size); this.count = new Uint16Array(size);
    this.distinct = 0; this.total = 0;
    forEachKmer(seq, 0, seq.length, (p, strand, hi, lo) => {
      let i = hashKmer(hi, lo, this.mask);
      while (this.count[i] && (this.hi[i] !== hi || this.lo[i] !== lo)) i = i + 1 & this.mask;
      this.total++;
      if (this.count[i] === 0) { this.hi[i] = hi; this.lo[i] = lo; this.where[i] = (p << 1 | strand) + 1; this.count[i] = 1; this.distinct++; }
      else if (this.count[i] < 65535) this.count[i]++;
    });
  }
  // Slot of a k-mer, or -1 if the genome does not have it.
  find(hi, lo) {
    let i = hashKmer(hi, lo, this.mask);
    while (this.count[i]) { if (this.hi[i] === hi && this.lo[i] === lo) return i; i = i + 1 & this.mask; }
    return -1;
  }
}

// covered[p] = 1 if at least one k-mer over position p occurs exactly once in the genome.
function uniqueCoverage(seq, table) {
  const covered = new Uint8Array(seq.length);
  let end = 0;
  forEachKmer(seq, 0, seq.length, (p, strand, hi, lo) => {
    if (table.count[table.find(hi, lo)] !== 1) return;
    for (let i = Math.max(p, end); i < p + S.k; i++) covered[i] = 1;
    end = p + S.k;
  });
  return covered;
}

// Exact set comparison of two genomes. No sampling, so there is no sampling error.
function kmerSimilarity(a, b) {
  let shared = 0;
  for (let i = 0; i <= a.mask; i++) if (a.count[i] && b.find(a.hi[i], a.lo[i]) >= 0) shared++;
  const jaccard = shared / (a.distinct + b.distinct - shared);
  const mash = shared ? Math.max(0, -ln(2 * jaccard / (1 + jaccard)) / S.k) : null;      // Ondov et al. 2016
  const containA = shared / a.distinct, containB = shared / b.distinct;
  return { shared, distinctA: a.distinct, distinctB: b.distinct, jaccard, mash,
    mashIdentity: mash === null ? null : 100 * (1 - mash), containA, containB,
    containIdentity: shared ? 100 * power(Math.max(containA, containB), 1 / S.k) : null };
}

// How many distinct k-mers are in which genomes. Key: for example "A", "AB", "ABC".
function kmerSharing(genomes, tables) {
  const out = {};
  tables.forEach((t, g) => {
    for (let i = 0; i <= t.mask; i++) {
      if (!t.count[i]) continue;
      let key = '', firstOwner = true;
      for (let h = 0; h < tables.length; h++) {
        const has = h === g || tables[h].find(t.hi[i], t.lo[i]) >= 0;
        if (has && h < g) { firstOwner = false; break; }          // already counted
        if (has) key += genomes[h].label;
      }
      if (firstOwner) out[key] = (out[key] || 0) + 1;
    }
  });
  return out;
}

// Tetranucleotide z-scores (Teeling et al. 2004), counted on both strands.
function tetraZ(seq) {
  const n2 = new Float64Array(16), n3 = new Float64Array(64), n4 = new Float64Array(256);
  for (const s of [seq, reverseComplement(seq)]) {
    let word = 0, run = 0;
    for (let i = 0; i < s.length; i++) {
      if (s[i] > 3) { run = 0; continue; }
      word = (word << 2 | s[i]) & 255; run++;
      if (run >= 2) n2[word & 15]++;
      if (run >= 3) n3[word & 63]++;
      if (run >= 4) n4[word]++;
    }
  }
  const z = new Float64Array(256);
  for (let w = 0; w < 256; w++) {
    const left = n3[w >> 2], right = n3[w & 63], middle = n2[w >> 2 & 15];
    if (!middle) continue;
    const expected = left * right / middle;
    const variance = expected * (middle - left) * (middle - right) / (middle * middle);
    z[w] = variance > 0 ? (n4[w] - expected) / Math.sqrt(variance) : 0;
  }
  return z;
}

// GC content in windows along the genome, for the composition graph.
function gcWindows(genome, size) {
  const out = [];
  for (const c of genome.contigs)
    for (let p = 0; p < c.length; p += size) {
      let gc = 0, known = 0;
      for (let i = c.start + p; i < c.start + Math.min(c.length, p + size); i++) { const b = genome.seq[i]; if (b < 4) { known++; if (b === 1 || b === 2) gc++; } }
      out.push(known ? Math.round(10000 * gc / known) / 100 : null);
    }
  return out;
}
