// anchors.js - finds the regions that two genomes share, before any base-by-base alignment.
//
// Step 1  a 21-mer that occurs once in A and once in B is a safe signpost ("anchor").
// Step 2  each anchor grows left and right while the bases are equal: a maximal exact match (MEM).
// Step 3  MEMs in the same order and close together are joined into chains (dynamic programming).
// Step 4  the best chains are kept so that each base of A and of B is used at most once (one-to-one).
//
// Coordinates: strand 0 uses B as it is; strand 1 uses the reverse complement of B ("oriented B").

function findMems(A, tableA, orientedB, tableB) {
  const mems = [], last = A.length - 1, lastB = orientedB[0].length - 1;
  let skipUntil = 0;
  forEachKmer(A, 0, A.length, (p, strandA, hi, lo) => {
    if (p < skipUntil) return;                           // inside the previous MEM: nothing new here
    if (tableA.count[tableA.find(hi, lo)] !== 1) return;
    const slot = tableB.find(hi, lo);
    if (slot < 0 || tableB.count[slot] !== 1) return;
    const packed = tableB.where[slot] - 1, strand = strandA ^ packed & 1, q = packed >> 1;
    const b0 = strand ? lastB - q - S.k + 1 : q, B = orientedB[strand];
    let left = 0, right = S.k;
    while (A[p - left - 1] < 4 && A[p - left - 1] === B[b0 - left - 1]) left++;
    while (p + right <= last && A[p + right] < 4 && A[p + right] === B[b0 + right]) right++;
    mems.push({ a: p - left, b: b0 - left, length: left + right, strand });
    skipUntil = p + right - S.k + 1;
  });
  return mems.sort((x, y) => x.a - y.a || x.strand - y.strand || x.b - y.b);
}

// Cost of a change of diagonal between two MEMs. Small, so that a real indel does not break a chain.
const diagonalCost = shift => (shift === 0 ? 0 : 1 + Math.floor(shift / 10));

// Best chains by dynamic programming: score(i) = length(i) + max over earlier j of score(j) - overlap - cost.
// wallsA/wallsB give the contig of a position, so that a chain never leaves its contigs.
function chainMems(mems, maxGap, contigOfA, contigOfB) {
  const chains = [];
  for (const strand of [0, 1]) {
    const m = mems.filter(x => x.strand === strand), n = m.length;
    const score = new Float64Array(n), previous = new Int32Array(n).fill(-1);
    const ca = m.map(x => contigOfA(x.a)), cb = m.map(x => contigOfB(x.b, strand));
    for (let i = 0; i < n; i++) {
      score[i] = m[i].length;
      for (let j = i - 1; j >= 0 && j >= i - S.lookBack; j--) {
        if (ca[j] !== ca[i] || cb[j] !== cb[i] || m[j].b >= m[i].b || m[j].a >= m[i].a) continue;
        const gapA = m[i].a - m[j].a - m[j].length, gapB = m[i].b - m[j].b - m[j].length;
        if (gapA > maxGap || gapB > maxGap) continue;
        const overlap = Math.max(0, -gapA, -gapB);
        if (overlap >= m[i].length || overlap >= m[j].length) continue;
        const s = score[j] + m[i].length - overlap - diagonalCost(Math.abs(gapA - gapB));
        if (s > score[i]) { score[i] = s; previous[i] = j; }
      }
    }
    const order = Array.from({ length: n }, (_, i) => i).sort((x, y) => score[y] - score[x] || x - y);
    const taken = new Uint8Array(n);
    for (const end of order) {
      if (taken[end]) continue;
      const list = [];
      let i = end, first = end;
      while (i >= 0 && !taken[i]) { taken[i] = 1; list.push(m[i]); first = i; i = previous[i]; }
      // If the rest belongs to a better chain, this chain starts new here: it does not pay for the jump.
      chains.push({ strand, score: score[end] - score[first] + m[first].length, mems: list.reverse() });
    }
  }
  return chains.sort((x, y) => y.score - x.score || x.mems[0].a - y.mems[0].a || x.strand - y.strand || x.mems[0].b - y.mems[0].b);
}

// Makes the matches of one chain follow each other without overlap.
function removeOverlaps(mems) {
  const out = [];
  let endA = -1, endB = -1;
  for (const m of mems) {
    const cut = Math.max(0, endA - m.a, endB - m.b);
    if (cut >= m.length) continue;
    out.push({ a: m.a + cut, b: m.b + cut, length: m.length - cut });
    endA = m.a + m.length; endB = m.b + m.length;
  }
  return out;
}

// Keeps chains from best to worst. A part that is already used by a better chain is cut away.
// used = { a, b }: one byte per base, b on the forward strand of B.
function oneToOne(chains, used, lengthB) {
  const pieces = [], lastB = lengthB - 1;
  for (const chain of chains) {
    if (chain.score < S.minBlock) continue;
    const forward = chain.strand ? b => lastB - b : b => b;
    const busy = (a, b) => used.a[a] || used.b[forward(b)];
    let piece = [];
    const close = () => {
      if (piece.length && piece.reduce((sum, m) => sum + m.length, 0) >= S.minBlock) {
        const first = piece[0], end = piece[piece.length - 1];
        for (let a = first.a; a < end.a + end.length; a++) used.a[a] = 1;
        for (let b = first.b; b < end.b + end.length; b++) used.b[forward(b)] = 1;
        pieces.push({ strand: chain.strand, mems: piece });
      }
      piece = [];
    };
    for (const m of removeOverlaps(chain.mems)) {
      if (piece.length) {                                          // is the gap before this match still free?
        const p = piece[piece.length - 1];
        let free = true;
        for (let a = p.a + p.length; a < m.a && free; a++) if (used.a[a]) free = false;
        for (let b = p.b + p.length; b < m.b && free; b++) if (used.b[forward(b)]) free = false;
        if (!free) close();
      }
      for (let i = 0; i < m.length;) {                             // the free runs inside this match
        while (i < m.length && busy(m.a + i, m.b + i)) i++;
        let j = i;
        while (j < m.length && !busy(m.a + j, m.b + j)) j++;
        if (j > i) {
          if (i > 0) close();
          piece.push({ a: m.a + i, b: m.b + i, length: j - i });
          if (j < m.length) close();
        }
        i = j;
      }
    }
    close();
  }
  return pieces;
}
