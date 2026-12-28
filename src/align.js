// align.js - base-by-base alignment between and beyond the anchors.
//
// An alignment is a list of operations [type, length]:
//   M  bases side by side (equal, different, or unknown)      D  bases only in A
//   I  bases only in B                                        X  replaced: [X, lengthA, lengthB]
//
// We minimise a cost instead of maximising the BLASTN score; the best alignment is the same one:
//   score = 2*matches - 3*mismatches - gaps*(5 + 2*length)  and  cost = lengthA + lengthB - score.
// So a match costs 0, a mismatch 5, a gap 5 + 3 per base. An unknown letter costs 2 (score 0).

const COST_UNKNOWN = S.match;
const INSIDE = { mismatch: S.match - S.mismatch, open: S.gapOpen, extend: S.gapExtend + S.match / 2 };
// Past the last anchor we are stricter: match +2, mismatch -8, gap -8 -2 per base. This score only grows
// while the identity is above 80%, the same limit as in cutDivergent.
const BEYOND = { mismatch: S.match + S.endMismatch, open: S.endGapOpen, extend: S.gapExtend + S.match / 2 };

function addOp(ops, type, length, lengthB) {
  if (type === 'X') { ops.push(['X', length, lengthB]); return; }
  if (length <= 0) return;
  const last = ops[ops.length - 1];
  if (last && last[0] === type) last[1] += length; else ops.push([type, length]);
}

// Affine-gap dynamic programming (Gotoh 1982). x and y are copies of the two pieces.
// freeEnd = false: global, both pieces are used completely.
// freeEnd = true:  the alignment may stop anywhere; we take the end with the best score.
// Ties: diagonal first, then a gap in B (D), then a gap in A (I). Shorter alignments win free ends.
function gapAlign(x, y, freeEnd) {
  const n = x.length, m = y.length, W = m + 1, BIG = 1e9, { mismatch, open, extend } = freeEnd ? BEYOND : INSIDE;
  const best = new Int32Array(W), gapD = new Int32Array(W).fill(BIG), trace = new Uint8Array((n + 1) * W);
  // trace bits: 0-1 choice for best (0 diagonal, 1 D, 2 I); 4 = D continues; 8 = I continues
  for (let j = 1; j <= m; j++) { best[j] = open + j * extend; trace[j] = 2 | (j > 1 ? 8 : 0); }
  let endI = 0, endJ = 0, endScore = 0;
  for (let i = 1; i <= n; i++) {
    let diagonal = best[0], gapI = BIG;
    best[0] = open + i * extend; trace[i * W] = 1 | (i > 1 ? 4 : 0);
    const base = x[i - 1];
    for (let j = 1; j <= m; j++) {
      const other = y[j - 1];
      const through = diagonal + (base > 3 || other > 3 ? COST_UNKNOWN : base === other ? 0 : mismatch);
      let bits = 0;
      const openD = best[j] + open, openI = best[j - 1] + open;
      if (gapD[j] < openD) bits |= 4; else gapD[j] = openD;
      gapD[j] += extend;
      if (gapI < openI) bits |= 8; else gapI = openI;
      gapI += extend;
      let cost = through;
      if (gapD[j] < cost) { cost = gapD[j]; bits |= 1; }
      if (gapI < cost) { cost = gapI; bits = bits & 12 | 2; }
      diagonal = best[j]; best[j] = cost; trace[i * W + j] = bits;
      if (freeEnd && i + j - cost > endScore) { endScore = i + j - cost; endI = i; endJ = j; }
    }
  }
  let i = freeEnd ? endI : n, j = freeEnd ? endJ : m;
  const usedX = i, usedY = j, back = [];
  let state = 0;                                        // 0 = best, 1 = inside D, 2 = inside I
  while (i > 0 || j > 0) {
    const bits = trace[i * W + j];
    if (state === 0) state = bits & 3;
    if (state === 0) { addOp(back, 'M', 1); i--; j--; }
    else if (state === 1) { addOp(back, 'D', 1); if (!(bits & 4)) state = 0; i--; }
    else { addOp(back, 'I', 1); if (!(bits & 8)) state = 0; j--; }
  }
  return { ops: back.reverse(), usedX, usedY };
}

// Aligns A[a0,a1) with B[b0,b1) completely and adds the operations to ops.
function fillGap(A, a0, a1, B, b0, b1, ops) {
  let suffix = 0;
  while (a0 < a1 && b0 < b1 && A[a0] < 4 && A[a0] === B[b0]) { addOp(ops, 'M', 1); a0++; b0++; }
  while (a0 < a1 && b0 < b1 && A[a1 - 1] < 4 && A[a1 - 1] === B[b1 - 1]) { suffix++; a1--; b1--; }
  const n = a1 - a0, m = b1 - b0;
  if (n === 0 || m === 0) { addOp(ops, 'D', n); addOp(ops, 'I', m); }
  else if (n === m && diagonalIsBest(A, a0, B, b0, n)) addOp(ops, 'M', n);
  else if (n * m > S.splitCells && splitGap(A, a0, a1, B, b0, b1, ops)) { /* done in smaller parts */ }
  else if (n * m > S.maxCells) addOp(ops, 'X', n, m);
  else for (const [type, length] of gapAlign(A.slice(a0, a1), B.slice(b0, b1), false).ops) addOp(ops, type, length);
  addOp(ops, 'M', suffix);
}

// Two pieces of the same length: any gapped alignment needs two gaps, cost 2 * (5 + 3) = 16 or more.
// If the straight alignment costs no more, it is the best one. A run of only unknown letters is also kept straight.
function diagonalIsBest(A, a, B, b, n) {
  let cost = 0, mismatches = 0;
  for (let i = 0; i < n; i++) {
    if (A[a + i] > 3 || B[b + i] > 3) cost += COST_UNKNOWN;
    else if (A[a + i] !== B[b + i]) { cost += INSIDE.mismatch; mismatches++; }
  }
  return cost <= 2 * (INSIDE.open + INSIDE.extend) || mismatches === 0;
}

// A large gap: look for 21-mers that are unique inside the gap, chain them, and align what is left.
function splitGap(A, a0, a1, B, b0, b1, ops) {
  const tableA = new KmerTable(A.subarray(a0, a1)), tableB = new KmerTable(B.subarray(b0, b1)), mems = [];
  let skipUntil = 0;
  forEachKmer(A, a0, a1, (p, strand, hi, lo) => {
    if (p < skipUntil || tableA.count[tableA.find(hi, lo)] !== 1) return;
    const slot = tableB.find(hi, lo);
    if (slot < 0 || tableB.count[slot] !== 1) return;
    const packed = tableB.where[slot] - 1;
    if ((packed & 1) !== strand) return;                 // same direction only
    const q = b0 + (packed >> 1);
    let left = 0, right = S.k;
    while (p - left > a0 && q - left > b0 && A[p - left - 1] < 4 && A[p - left - 1] === B[q - left - 1]) left++;
    while (p + right < a1 && q + right < b1 && A[p + right] < 4 && A[p + right] === B[q + right]) right++;
    mems.push({ a: p - left, b: q - left, length: left + right, strand: 0 });
    skipUntil = p + right - S.k + 1;
  });
  if (!mems.length) return false;
  mems.sort((x, y) => x.a - y.a || x.b - y.b);
  const best = chainMems(mems, Infinity, () => 0, () => 0)[0];
  if (best.score < 2 * S.k) return false;                // one 21-mer alone may be chance
  let a = a0, b = b0;
  for (const m of removeOverlaps(best.mems)) {
    fillGap(A, a, m.a, B, b, m.b, ops);
    addOp(ops, 'M', m.length);
    a = m.a + m.length; b = m.b + m.length;
  }
  fillGap(A, a, a1, B, b, b1, ops);
  return true;
}

// An alignment also pairs bases that no longer have a clear relation. We look for the worst stretch, with
// match +1 and mismatch -4: a stretch below 80% identity has a negative sum. If the sum is -breakScore or
// lower, and the stretch has bases of both genomes, it becomes "X": a divergent segment, not a list of SNPs.
function cutDivergent(A, a, B, b, ops) {
  const runs = [];                                       // runs of equal score: { type, a, b, score }
  for (const [type, length] of ops) {
    if (type === 'M') {
      for (let i = 0; i < length;) {
        const kind = k => (A[a + k] > 3 || B[b + k] > 3 ? 0 : A[a + k] === B[b + k] ? 1 : -4), k0 = kind(i);
        let j = i + 1;
        while (j < length && kind(j) === k0) j++;
        runs.push({ type, a: j - i, b: j - i, score: k0 * (j - i) });
        i = j;
      }
      a += length; b += length;
    } else {
      runs.push({ type, a: type === 'D' ? length : 0, b: type === 'I' ? length : 0, score: -Math.min(4 + length, 12) });
      if (type === 'D') a += length; else b += length;
    }
  }
  const out = [];
  const emit = (from, to) => { for (let i = from; i < to; i++) addOp(out, runs[i].type, Math.max(runs[i].a, runs[i].b)); };
  const work = [[0, runs.length]];                       // a stack instead of recursion
  while (work.length) {
    const [from, to, cut] = work.pop();
    if (cut) { out.push(['X', cut[0], cut[1]]); continue; }
    let sum = 0, start = from, worst = 0, bestFrom = from, bestTo = from, na = 0, nb = 0;
    for (let i = from; i < to; i++) {                    // the contiguous stretch with the lowest sum
      if (sum >= 0) { sum = 0; start = i; }
      sum += runs[i].score;
      if (sum < worst) { worst = sum; bestFrom = start; bestTo = i + 1; }
    }
    for (let i = bestFrom; i < bestTo; i++) { na += runs[i].a; nb += runs[i].b; }
    if (worst > -S.breakScore || !na || !nb) { emit(from, to); continue; }
    work.push([bestTo, to], [0, 0, [na, nb]], [from, bestFrom]);
  }
  return out;
}

// Continues an alignment past its last anchor, up to the walls or to bases that are already used.
// step = +1 to the right, -1 to the left. Returns operations in the direction of travel.
function extendEnd(A, a, B, b, step, freeA, freeB) {
  const STEP = S.endWindow, ops = [];
  for (;;) {
    const x = [], y = [];
    while (x.length < STEP && freeA(a + step * x.length)) x.push(A[a + step * x.length]);
    while (y.length < STEP && freeB(b + step * y.length)) y.push(B[b + step * y.length]);
    if (!x.length || !y.length) return ops;
    const part = gapAlign(Uint8Array.from(x), Uint8Array.from(y), true);
    if (!part.usedX) return ops;
    for (const [type, length] of part.ops) addOp(ops, type, length);
    a += step * part.usedX; b += step * part.usedY;
    if (part.usedX < STEP / 2) return ops;             // the similarity has ended
  }
}

// Moves every indel as far left on A as possible (Tan et al. 2015).
function leftAlign(A, a, B, b, ops) {
  const out = [];
  for (const op of ops) {
    if (op[0] === 'M') { addOp(out, 'M', op[1]); a += op[1]; b += op[1]; continue; }
    let [type, length] = op, moved = 0, pa = a, pb = b;
    for (;;) {
      const last = out[out.length - 1];
      if (!last) break;
      if (last[0] === type) { length += last[1]; if (type === 'D') pa -= last[1]; else pb -= last[1]; out.pop(); continue; }
      if (last[0] !== 'M' || (out.length === 1 && last[1] === 1)) break;      // keep one pair before the gap
      const incoming = A[pa - 1];
      const outgoing = type === 'D' ? A[pa + length - 1] : B[pb + length - 1];
      if (incoming > 3 || incoming !== B[pb - 1] || incoming !== outgoing) break;
      pa--; pb--; moved++;
      if (--last[1] === 0) out.pop();
    }
    out.push([type, length]);
    if (type === 'D') a += op[1]; else b += op[1];
    addOp(out, 'M', moved);
  }
  return out;
}

// Joins neighbouring pieces: same contigs, same strand, and nothing else between them in A or in B.
function joinNeighbours(pieces, genomeA, genomeB, lastB) {
  const startB = p => (p.strand ? lastB - endOf(p).b + 1 : p.mems[0].b);
  const endOf = p => { const m = p.mems[p.mems.length - 1]; return { a: m.a + m.length, b: m.b + m.length }; };
  const contigB = p => contigAt(genomeB, startB(p));
  const rank = new Map([...pieces].sort((x, y) => startB(x) - startB(y)).map((p, i) => [p, i]));
  const joined = [];
  for (const p of pieces) {
    const before = joined[joined.length - 1];
    if (before && before.strand === p.strand && rank.get(p) - before.rank === (p.strand ? -1 : 1)) {
      const end = endOf(before), gapA = p.mems[0].a - end.a, gapB = p.mems[0].b - end.b;
      if (gapA >= 0 && gapB >= 0 && gapA <= S.stitchGap && gapB <= S.stitchGap
          && contigAt(genomeA, before.mems[0].a) === contigAt(genomeA, p.mems[0].a) && contigB(before) === contigB(p)) {
        before.mems.push(...p.mems); before.rank = rank.get(p);
        continue;
      }
    }
    joined.push({ strand: p.strand, mems: [...p.mems], rank: rank.get(p) });
  }
  return joined;
}

// Cuts a list of operations at every X. Returns the parts between them as blocks.
function splitAtX(ops, strand, a, b) {
  const parts = [];
  let part = { strand, a, b, ops: [] };
  for (const op of ops) {
    if (op[0] !== 'X') { part.ops.push(op); if (op[0] !== 'I') a += op[1]; if (op[0] !== 'D') b += op[1]; continue; }
    if (part.ops.length) parts.push(part);
    a += op[1]; b += op[2];
    part = { strand, a, b, ops: [] };
  }
  if (part.ops.length) parts.push(part);
  return parts;
}

// A block must begin and end with a pair of bases. Gaps at its ends go to the unaligned segments.
function trimGaps(block) {
  const ops = block.ops;
  while (ops.length && ops[0][0] !== 'M') { if (ops[0][0] === 'D') block.a += ops[0][1]; else block.b += ops[0][1]; ops.shift(); }
  while (ops.length && ops[ops.length - 1][0] !== 'M') ops.pop();
  return ops.length ? block : null;
}

// All blocks of one pair of genomes. Returns blocks sorted by position on A:
// { strand, a, b, lengthA, lengthB, ops } with b on oriented B.
function buildBlocks(genomeA, tableA, genomeB, tableB, progress) {
  const A = genomeA.seq, oriented = [genomeB.seq, reverseComplement(genomeB.seq)], lastB = genomeB.seq.length - 1;
  progress('Finding exact matches');
  const mems = findMems(A, tableA, oriented, tableB);
  progress('Joining matches into blocks');
  const chains = chainMems(mems, S.chainGap, a => contigAt(genomeA, a), (b, strand) => contigAt(genomeB, strand ? lastB - b : b));
  const used = { a: new Uint8Array(A.length), b: new Uint8Array(genomeB.seq.length) };
  const pieces = oneToOne(chains, used, genomeB.seq.length).sort((x, y) => x.mems[0].a - y.mems[0].a);

  progress('Aligning base by base');
  const joined = joinNeighbours(pieces, genomeA, genomeB, lastB);
  const alignPiece = ({ strand, mems: list }) => {
    const B = oriented[strand], ops = [], blocks = [];
    let a = list[0].a, b = list[0].b;
    for (const m of list) {
      fillGap(A, a, m.a, B, b, m.b, ops);
      addOp(ops, 'M', m.length);
      a = m.a + m.length; b = m.b + m.length;
    }
    a = list[0].a; b = list[0].b;
    for (const part of splitAtX(ops, strand, a, b))
      for (const good of splitAtX(cutDivergent(A, part.a, B, part.b, part.ops), strand, part.a, part.b)) if (trimGaps(good)) blocks.push(good);
    return blocks;
  };
  let trimmed = joined.flatMap(alignPiece);
  used.a.fill(0); used.b.fill(0);
  const forward = strand => (strand ? b => lastB - b : b => b);
  const measure = block => {
    block.lengthA = block.lengthB = 0;
    for (const [type, length] of block.ops) { if (type !== 'I') block.lengthA += length; if (type !== 'D') block.lengthB += length; }
  };
  const mark = block => {
    measure(block);
    const f = forward(block.strand);
    for (let i = 0; i < block.lengthA; i++) used.a[block.a + i] = 1;
    for (let i = 0; i < block.lengthB; i++) used.b[f(block.b + i)] = 1;
  };
  // Second search, inside what the first search left open: divergent places and long indels. It finds short
  // inversions, and pieces that moved to another place (they look like one deletion plus one insertion).
  const isLong = ([type, length]) => type !== 'M' && length >= S.minBlock;
  const walk = (block, visit) => {                         // visit(op, start on A, start on oriented B)
    let { a, b } = block;
    for (const op of block.ops) { visit(op, a, b); if (op[0] !== 'I') a += op[1]; if (op[0] !== 'D') b += op[1]; }
  };
  const markOp = (block, [type, length], a, b) => {
    const f = forward(block.strand);
    if (type !== 'I') for (let i = 0; i < length; i++) used.a[a + i] = 1;
    if (type !== 'D') for (let i = 0; i < length; i++) used.b[f(b + i)] = 1;
  };
  // We repeat the search until it finds nothing new, because a piece can lie inside the gap of another moved piece.
  for (let round = 0; round < S.searchRounds; round++) {
    used.a.fill(0); used.b.fill(0);
    for (const block of trimmed) walk(block, (op, a, b) => { if (!isLong(op)) markOp(block, op, a, b); });
    const inside = oneToOne(chains, used, genomeB.seq.length).flatMap(alignPiece);
    if (!inside.length) break;
    used.a.fill(0); used.b.fill(0);                        // cut the older blocks where a new piece lies in their long indel
    inside.forEach(mark);
    trimmed = trimmed.flatMap(block => {
      const ops = [], f = forward(block.strand);
      walk(block, (op, a, b) => {
        const [type, length] = op;
        let taken = false;
        if (isLong(op)) for (let i = 0; i < length && !taken; i++) taken = !!(type === 'D' ? used.a[a + i] : used.b[f(b + i)]);
        ops.push(!taken ? op : type === 'D' ? ['X', length, 0] : ['X', 0, length]);
      });
      return splitAtX(ops, block.strand, block.a, block.b).filter(trimGaps);
    }).concat(inside);
  }
  used.a.fill(0); used.b.fill(0);
  trimmed.forEach(mark);
  for (const block of trimmed) {
    const B = oriented[block.strand], f = forward(block.strand);
    const freeA = p => A[p] !== WALL && !used.a[p], freeB = p => B[p] !== WALL && !used.b[f(p)];
    const right = extendEnd(A, block.a + block.lengthA, B, block.b + block.lengthB, 1, freeA, freeB);
    for (const [type, length] of right) addOp(block.ops, type, length);
    const left = extendEnd(A, block.a - 1, B, block.b - 1, -1, freeA, freeB);
    for (const [type, length] of left) { if (type !== 'I') block.a -= length; if (type !== 'D') block.b -= length; }
    const all = left.reverse();
    for (const [type, length] of block.ops) addOp(all, type, length);
    block.ops = all;
    mark(block);
  }
  // Circular genomes: if a block stops only because the contig of B ends, go on at the other end of that contig.
  for (const block of [...trimmed]) {
    const B = oriented[block.strand], f = forward(block.strand);
    const freeA = p => A[p] !== WALL && !used.a[p], freeB = p => B[p] !== WALL && !used.b[f(p)];
    const contig = genomeB.contigs[contigAt(genomeB, f(block.b))];
    const first = block.strand ? lastB - (contig.start + contig.length - 1) : contig.start, last = first + contig.length - 1;
    const wrap = (a, atWall, b, step) => {
      if (!atWall || !freeA(a) || !freeB(b)) return;
      const ops = extendEnd(A, a, B, b, step, freeA, freeB), piece = { strand: block.strand, a, b, ops: step > 0 ? ops : ops.reverse() };
      if (!ops.length) return;
      measure(piece);
      if (step < 0) { piece.a = a - piece.lengthA + 1; piece.b = b - piece.lengthB + 1; }
      const usesAll = !freeA(a + step * piece.lengthA) || !freeB(b + step * piece.lengthB);
      if (!usesAll && piece.lengthA < S.k) return;       // a few equal bases may be chance
      mark(piece); trimmed.push(piece);
    };
    wrap(block.a + block.lengthA, block.b + block.lengthB - 1 === last, first, 1);
    wrap(block.a - 1, block.b === first, last, -1);
  }
  for (const block of trimmed) { block.ops = leftAlign(A, block.a, oriented[block.strand], block.b, block.ops); measure(block); }
  return { blocks: trimmed.sort((x, y) => x.a - y.a), oriented, mems: mems.length };
}
