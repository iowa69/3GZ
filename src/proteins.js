// proteins.js - predicted genes, protein comparison (AAI), and the effect of each SNP on a protein.
//
// We predict open reading frames (ORFs), not real genes: from a start codon (ATG, GTG, TTG) to the next
// stop codon, at least 100 amino acids. The start position is uncertain, and small genes are missed.

const AMINO = 'ARNDCQEGHILKMFPSTWYV*X';
// Genetic code 11 (bacteria), codons in the order A C G T: AAA AAC AAG AAT ACA ...
const CODE11 = 'KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF';
const CODON = Uint8Array.from(CODE11, c => AMINO.indexOf(c));
const STOP = 20, AA_UNKNOWN = 21;
const BLOSUM62 = [
  [4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0],[-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3],
  [-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3],[-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3],
  [0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],[-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2],
  [-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2],[0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3],
  [-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3],[-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3],
  [-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1],[-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2],
  [-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1],[-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1],
  [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2],[1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2],
  [0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0],[-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3],
  [-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1],[0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4]];
const AA_SCORE = (() => {                                 // 22 x 22 table; unknown and stop score -4 (-1 for X)
  const t = new Int8Array(22 * 22).fill(-4);
  for (let i = 0; i < 22; i++) for (let j = 0; j < 22; j++) t[i * 22 + j] = i < 20 && j < 20 ? BLOSUM62[i][j] : i === 21 || j === 21 ? -1 : -4;
  return t;
})();
const PROT_OPEN = S.protGapOpen, PROT_EXTEND = S.protGapExtend;

const codonAt = (seq, p) => (seq[p] < 4 && seq[p + 1] < 4 && seq[p + 2] < 4 ? CODON[seq[p] << 4 | seq[p + 1] << 2 | seq[p + 2]] : AA_UNKNOWN);

// Predicted genes. start/end are array positions on the forward strand; end is not included.
function predictOrfs(genome) {
  const forward = genome.seq, reverse = reverseComplement(forward), last = forward.length - 1, found = [];
  for (const strand of [0, 1]) {
    const seq = strand ? reverse : forward;
    for (const c of genome.contigs) {
      const from = strand ? last - (c.start + c.length - 1) : c.start, to = from + c.length;
      for (let frame = 0; frame < 3; frame++) {
        let start = -1;
        for (let p = from + frame; p + 3 <= to; p += 3) {
          const aa = codonAt(seq, p);
          if (aa === STOP) {
            if (start >= 0 && (p - start) / 3 >= S.minOrf) found.push({ strand, start: strand ? last - p - 2 : start, end: strand ? last - start + 1 : p + 3, oriented: start, aa: (p - start) / 3 });
            start = -1;
          } else if (start < 0 && seq[p] !== 1 && seq[p] < 4 && seq[p + 1] === 3 && seq[p + 2] === 2) start = p;     // ATG GTG TTG
        }
      }
    }
  }
  found.sort((x, y) => y.aa - x.aa || x.start - y.start || x.strand - y.strand);
  const owner = new Int32Array(forward.length).fill(-1), kept = [];   // longest first; small overlaps are allowed
  for (const orf of found) {
    let overlap = 0;
    for (let p = orf.start; p < orf.end; p++) if (owner[p] >= 0) overlap++;
    if (overlap > S.orfOverlap && overlap >= 0.1 * (orf.end - orf.start)) continue;
    const seq = orf.strand ? reverse : forward;
    orf.protein = new Uint8Array(orf.aa);
    for (let i = 0; i < orf.aa; i++) orf.protein[i] = i === 0 ? 12 : codonAt(seq, orf.oriented + 3 * i);    // the first amino acid is M
    for (let p = orf.start; p < orf.end; p++) if (owner[p] < 0) owner[p] = kept.length;
    kept.push(orf);
  }
  return { orfs: kept, owner, reverse };
}

const PACK = 20 * 20 * 20 * 20;                           // number of different 4-letter protein words
function proteinWords(p, visit) {
  for (let i = 0; i + 4 <= p.length; i++)
    if (p[i] < 20 && p[i + 1] < 20 && p[i + 2] < 20 && p[i + 3] < 20) visit(((p[i] * 20 + p[i + 1]) * 20 + p[i + 2]) * 20 + p[i + 3], i);
}

// The diagonal (position in y minus position in x) that has most shared 4-letter words.
function bestDiagonal(x, y) {
  const at = new Map(), votes = new Int32Array(x.length + y.length);
  proteinWords(x, (w, i) => { if (!at.has(w)) at.set(w, []); at.get(w).push(i); });
  proteinWords(y, (w, j) => { const list = at.get(w); if (list) for (const i of list) votes[j - i + x.length]++; });
  let best = 0;
  for (let d = 1; d < votes.length; d++) if (votes[d] > votes[best]) best = d;
  return best - x.length;
}

// Smith-Waterman alignment with affine gaps, inside a band around the best diagonal. Returns the score,
// the identical columns, all columns, and the covered part of each protein.
function proteinAlignment(x, y) {
  const n = x.length, m = y.length, shift = bestDiagonal(x, y), band = S.protBand, W = 2 * band + 1;
  const open = PROT_OPEN + PROT_EXTEND, H = new Int32Array(m + 2), F = new Int32Array(m + 2).fill(-1000000), trace = new Uint8Array((n + 1) * W);
  let best = 0, bi = 0, bj = 0;
  for (let i = 1; i <= n; i++) {
    const row = x[i - 1] * 22, lowest = i + shift - band, from = lowest > 1 ? lowest : 1, to = Math.min(m, i + shift + band), t = i * W - lowest;
    let diagonal = H[from - 1], left = 0, E = -1000000;
    for (let j = from; j <= to; j++) {
      const up = H[j];
      let bits = 0, f = F[j] - 1, h = diagonal + AA_SCORE[row + y[j - 1]], choice = 1;    // 1 = pair, 2 = gap in y, 3 = gap in x
      if (up - open >= f) f = up - open; else bits = 4;
      E -= 1;
      if (left - open >= E) E = left - open; else bits |= 8;
      if (f > h) { h = f; choice = 2; }
      if (E > h) { h = E; choice = 3; }
      if (h <= 0) { h = 0; choice = 0; }
      F[j] = f; H[j] = h; diagonal = up; left = h; trace[t + j] = bits | choice;
      if (h > best) { best = h; bi = i; bj = j; }
    }
  }
  let i = bi, j = bj, same = 0, columns = 0, state = 0;
  while (i > 0 && j > 0) {
    const bits = trace[i * W + j - (i + shift - band)];
    if (state === 0) { state = bits & 3; if (state === 0) break; }
    columns++;
    if (state === 1) { if (x[i - 1] === y[j - 1]) same++; i--; j--; state = 0; }
    else if (state === 2) { if (!(bits & 4)) state = 0; i--; }
    else { if (!(bits & 8)) state = 0; j--; }
  }
  return { score: best, same, columns, coverA: (bi - i) / n, coverB: (bj - j) / m };
}

// Reciprocal best hits between two sets of proteins, and their mean identity (AAI).
function compareProteins(a, b, progress) {
  progress('Comparing predicted proteins');
  const textOf = p => String.fromCharCode(...p.map(v => 65 + v));
  const cache = new Map();                                // each pair is aligned once and used in both directions
  const align = (f, t) => {
    const key = f * 100000 + t;
    if (!cache.has(key)) cache.set(key, proteinAlignment(a[f].protein, b[t].protein));
    return cache.get(key);
  };
  const bestHits = (from, to, alignment) => {
    const index = Array.from({ length: PACK }, () => []), exact = new Map(), count = new Int32Array(to.length);
    to.forEach((o, t) => {
      proteinWords(o.protein, w => { const list = index[w]; if (list[list.length - 1] !== t) list.push(t); });
      const text = textOf(o.protein);
      if (!exact.has(text)) exact.set(text, t);
    });
    return from.map((o, f) => {
      const twin = exact.get(textOf(o.protein));          // an identical protein always has the highest score
      if (twin !== undefined) return twin;
      const touched = [], seen = new Set();
      proteinWords(o.protein, w => { if (seen.has(w)) return; seen.add(w); for (const t of index[w]) if (count[t]++ === 0) touched.push(t); });
      // at most 4 candidates, and only those with at least a quarter of the shared words of the first one
      const sorted = touched.filter(t => count[t] >= 2).sort((x, y) => count[y] - count[x] || x - y).slice(0, S.protCandidates);
      const candidates = sorted.filter(t => count[t] * 4 >= count[sorted[0]]);
      for (const t of touched) count[t] = 0;
      let best = -1, bestScore = 0;
      for (const t of candidates) { const { score } = alignment(f, t); if (score > bestScore) { bestScore = score; best = t; } }
      return best;
    });
  };
  const ab = bestHits(a, b, (f, t) => align(f, t)), ba = bestHits(b, a, (f, t) => align(t, f)), pairs = [];
  ab.forEach((t, f) => {
    if (t < 0 || ba[t] !== f) return;                     // the best hit must be the same in both directions
    const r = align(f, t), coverage = a[f].aa <= b[t].aa ? r.coverA : r.coverB;
    if (r.same < S.protIdentity * r.columns || coverage < S.protCoverage) return;
    pairs.push({ a: f, b: t, identity: 100 * r.same / r.columns, coverage: 100 * coverage });
  });
  const aai = pairs.length ? pairs.reduce((sum, p) => sum + p.identity, 0) / pairs.length : null;
  return { pairs, aai, countA: a.length, countB: b.length, identical: pairs.filter(p => p.identity === 100).length,
    shareUsed: a.length + b.length ? 2 * pairs.length / (a.length + b.length) : 0 };
}

// Effect of each variant on the predicted proteins of genome A.
const EFFECT = ['outside ORFs', 'synonymous', 'missense', 'stop gained', 'stop lost', 'start codon', 'frameshift', 'in-frame indel', 'gene cut or lost', 'unknown'];
// aligned = the mask of callVariants: 3 marks a pair with an unknown letter (N).
function variantEffects(variants, genomeA, orfsA, aligned) {
  const A = genomeA.seq, last = A.length - 1, { orfs, owner, reverse } = orfsA;
  const snpAt = new Map();                                // all SNPs of one codon are read together
  for (const v of variants) if (v.type === SNP) snpAt.set(v.a, v.alt);
  for (const v of variants) {
    v.orf = -1; v.effect = 0; v.aaFrom = v.aaTo = -1; v.codon = 0;
    if (v.type === DEL) {                                 // inside one gene, or does it cut or remove genes?
      const touched = new Set();
      for (let p = v.a; p < v.a + v.length; p++) if (owner[p] >= 0) touched.add(owner[p]);
      if (!touched.size) continue;
      const inside = [...touched].find(i => orfs[i].start <= v.a && v.a + v.length <= orfs[i].end);
      v.orf = inside ?? [...touched][0];
      v.effect = inside === undefined ? 8 : v.length % 3 ? 6 : 7;
      continue;
    }
    const id = v.type === INS ? (owner[v.a] === owner[v.a + 1] ? owner[v.a] : -1) : owner[v.a];
    v.orf = id;
    if (id < 0) continue;
    const orf = orfs[id];
    if (v.type !== SNP) { v.effect = v.length % 3 ? 6 : 7; continue; }
    const p = orf.strand ? last - v.a : v.a, number = Math.floor((p - orf.oriented) / 3), start = orf.oriented + 3 * number;
    const seq = orf.strand ? reverse : A, codon = [0, 1, 2].map(i => {
      const q = start + i, onA = orf.strand ? last - q : q, alt = snpAt.get(onA);
      if (aligned[onA] === 3) return 4;                   // N in genome A or in genome B
      return alt === undefined ? seq[q] : orf.strand ? 3 - alt : alt;
    });
    v.aaFrom = codonAt(seq, start); v.aaTo = codonAt(codon, 0); v.codon = number + 1;
    v.effect = codon.some(base => base > 3) ? 9 : number === 0 ? 5 : v.aaFrom === v.aaTo ? 1 : v.aaTo === STOP ? 3 : v.aaFrom === STOP ? 4 : 2;
  }
}
