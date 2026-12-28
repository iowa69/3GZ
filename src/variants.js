// variants.js - turns the alignment into a list of SNPs and indels, segments and counts.

const SNP = 0, INS = 1, DEL = 2;
const TYPE_NAME = ['SNP', 'INS', 'DEL'];
const ZONE = { repeat: 1, contig_end: 2, homopolymer: 4, cluster: 8 };

// Walks along all blocks. Every base pair, SNP and indel is counted here, and nowhere else.
function callVariants(genomeA, genomeB, built) {
  const A = genomeA.seq, lastB = genomeB.seq.length - 1, variants = [];
  const alignedA = new Uint8Array(A.length), alignedB = new Uint8Array(genomeB.seq.length);   // 1 = known pair, 2 = indel in a block, 3 = pair with an unknown letter
  const total = { matches: 0, mismatches: 0, unknownPairs: 0, ins: 0, del: 0, insBases: 0, delBases: 0 };
  built.blocks.forEach((block, index) => {
    const B = built.oriented[block.strand], forward = block.strand ? b => lastB - b : b => b;
    let { a, b } = block;
    block.matches = block.mismatches = 0;
    block.ops.forEach(([type, length], opIndex) => {
      const nextM = block.ops[opIndex + 1] && block.ops[opIndex + 1][0] === 'M' ? block.ops[opIndex + 1][1] : 0;
      if (type === 'M') {
        for (let i = 0; i < length; i++, a++, b++) {
          alignedA[a] = 1; alignedB[forward(b)] = 1;
          if (A[a] > 3 || B[b] > 3) { total.unknownPairs++; alignedA[a] = 3; }
          else if (A[a] === B[b]) block.matches++;
          else { block.mismatches++; variants.push({ type: SNP, block: index, a, b: forward(b), length: 1, ref: A[a], alt: B[b], last: a, zone: 0 }); }
        }
      } else if (type === 'D') {
        let shift = 0;
        while (shift < nextM && A[a + shift] === A[a + shift + length] && A[a + shift] === B[b + shift]) shift++;
        variants.push({ type: DEL, block: index, a, b: forward(b - 1), length, last: a + shift, zone: 0 });
        for (let i = 0; i < length; i++) alignedA[a++] = 2;
        total.del++; total.delBases += length;
      } else {
        let shift = 0;
        while (shift < nextM && B[b + shift] === B[b + shift + length] && B[b + shift] === A[a + shift]) shift++;
        const lowest = block.strand ? forward(b + length - 1) : b;
        variants.push({ type: INS, block: index, a: a - 1, b: lowest, orientedB: b, length, last: a - 1 + shift, zone: 0 });
        for (let i = 0; i < length; i++) alignedB[forward(b++)] = 2;
        total.ins++; total.insBases += length;
      }
    });
    total.matches += block.matches; total.mismatches += block.mismatches;
  });
  return { variants, total, alignedA, alignedB };
}

// Flags the places where a variant is less certain. No flag = the "clear" zone.
function flagZones(variants, genomeA, genomeB, built, uniqueA, uniqueB, tableA, tableB) {
  const A = genomeA.seq, lastB = genomeB.seq.length - 1;
  const distanceToEnd = (genome, p) => { const c = genome.contigs[contigAt(genome, p)]; return Math.min(p - c.start, c.start + c.length - 1 - p); };
  const runLength = (seq, p) => {                         // length of the run of equal bases that starts at p
    let n = 1;
    while (seq[p] < 4 && seq[p + n] === seq[p]) n++;
    return n;
  };
  // Does the k-mer centred on this position exist in the other genome? Then the allele is not new:
  // it is probably the other copy of a repeat.
  const half = S.k >> 1;
  const existsIn = (seq, p, table) => {
    let found = false;
    forEachKmer(seq, Math.max(0, p - half), Math.min(seq.length, p - half + S.k), (s, strand, hi, lo) => { found = table.find(hi, lo) >= 0; });
    return found;
  };
  variants.forEach((v, i) => {
    const B = built.oriented[built.blocks[v.block].strand];
    const orientedB = built.blocks[v.block].strand ? lastB - v.b : v.b;
    if (!uniqueA[v.a] || !uniqueB[v.b]) v.zone |= ZONE.repeat;
    if (v.type === SNP && (existsIn(A, v.a, tableB) || existsIn(B, orientedB, tableA))) v.zone |= ZONE.repeat;
    if (distanceToEnd(genomeA, v.a) < S.endZone || distanceToEnd(genomeB, v.b) < S.endZone) v.zone |= ZONE.contig_end;
    if (v.type !== SNP) {
      const run = v.type === DEL ? runLength(A, v.a) : runLength(B, v.orientedB);
      if (run >= S.homopolymer && run >= v.length) v.zone |= ZONE.homopolymer;
    }
    const near = other => other && other.block === v.block && Math.abs(other.a - v.a) - (other.type === DEL ? other.length : 0) - (v.type === DEL ? v.length : 0) < S.k;
    if (near(variants[i - 1]) || near(variants[i + 1])) v.zone |= ZONE.cluster;
  });
}

const zoneText = zone => Object.keys(ZONE).filter(name => zone & ZONE[name]).join(',') || 'clear';

// Everything outside the blocks. With the blocks, this covers every base exactly once.
function findSegments(genome, aligned, unique, otherTable) {
  const out = [];
  genome.contigs.forEach((c, contig) => {
    const end = c.start + c.length;
    for (let p = c.start; p < end;) {
      if (aligned[p]) { p++; continue; }
      let q = p;
      while (q < end && !aligned[q]) q++;
      let words = 0, elsewhere = 0, single = 0;
      forEachKmer(genome.seq, p, q, (s, strand, hi, lo) => { words++; if (otherTable.find(hi, lo) >= 0) elsewhere++; });
      for (let i = p; i < q; i++) single += unique[i];
      out.push({ contig, start: p, length: q - p, kind: q - p === c.length ? 'whole_contig' : p === c.start || q === end ? 'contig_edge' : 'inside',
        elsewhere: words ? elsewhere / words : null, repeated: 1 - single / (q - p) });
      p = q;
    }
  });
  return out;
}

// Two segments that lie between the same two blocks face each other. If their sizes are similar, both
// genomes have DNA here, but it is too different to align: a "divergent" segment.
function pairSegments(segments, blocks, lastB) {
  const startsA = new Map(segments[0].map(s => [s.start, s])), startsB = new Map(segments[1].map(s => [s.start, s])), endsB = new Map(segments[1].map(s => [s.start + s.length, s]));
  for (let i = 0; i + 1 < blocks.length; i++) {
    const x = blocks[i], y = blocks[i + 1];
    if (x.strand !== y.strand) continue;
    const s = startsA.get(x.a + x.lengthA), t = x.strand ? endsB.get(lastB - (x.b + x.lengthB) + 1) : startsB.get(x.b + x.lengthB);
    if (!s || !t || s.start + s.length !== y.a || x.b + x.lengthB + t.length !== y.b) continue;
    s.partner = t.length; t.partner = s.length;
    if (Math.min(s.length, t.length) >= S.pairedSize * Math.max(s.length, t.length)) s.kind = t.kind = 'divergent';
  }
}

// Order and direction of the blocks. For each pair of contigs: the main direction, the start-point
// offset (circular genomes), and which blocks are inverted or moved.
function classifyBlocks(genomeA, genomeB, built) {
  const lastB = genomeB.seq.length - 1, groups = new Map(), notes = [];
  for (const block of built.blocks) {
    block.forwardB = block.strand ? lastB - block.b - block.lengthB + 1 : block.b;
    block.contigA = contigAt(genomeA, block.a); block.contigB = contigAt(genomeB, block.forwardB);
    const key = block.contigA + ':' + block.contigB;
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key).push(block);
  }
  for (const list of groups.values()) {
    const contigA = genomeA.contigs[list[0].contigA], contigB = genomeB.contigs[list[0].contigB];
    const weight = strand => list.filter(x => x.strand === strand).reduce((sum, x) => sum + x.lengthA, 0);
    const main = weight(1) > weight(0) ? 1 : 0;
    // position on B, counted along the main direction
    const along = x => (main ? contigB.start + contigB.length - x.forwardB - x.lengthB : x.forwardB - contigB.start);
    // Try the start point suggested by each of the 20 longest blocks; keep the one that puts most bases in order.
    const longest = [...list].filter(x => x.strand === main).sort((x, y) => y.lengthA - x.lengthA || x.a - y.a).slice(0, 20);
    let best = null;
    for (const seed of [null, ...longest]) {
      const offset = seed ? ((along(seed) - (seed.a - contigA.start)) % contigB.length + contigB.length) % contigB.length : 0;
      for (const o of seed ? [offset, along(seed)] : [0]) {
        const chosen = heaviestIncreasing(list.map(x => ({ x, position: (along(x) - o + contigB.length) % contigB.length, weight: x.lengthA })));
        const sum = chosen.reduce((s, x) => s + x.lengthA, 0);
        if (!best || sum > best.sum) best = { sum, offset: o, chosen: new Set(chosen) };
      }
    }
    for (const x of list) { x.inverted = x.strand !== main; x.moved = !best.chosen.has(x); }
    const first = list.find(x => best.chosen.has(x));
    const big = weight(main) > 0.5 * Math.min(contigA.length, contigB.length);
    if (big && main) notes.push({ code: 'reverse_strand', contigA: contigA.name, contigB: contigB.name });
    if (big && first && best.offset !== 0) notes.push({ code: 'start_point', contigA: contigA.name, contigB: contigB.name, 
      firstBaseOfAInB: (main ? first.forwardB + first.lengthB - 1 + (first.a - contigA.start) : first.forwardB - (first.a - contigA.start)) - contigB.start + 1 });
  }
  return notes;
}

// Heaviest subsequence of blocks (sorted by A) whose position on B increases.
function heaviestIncreasing(items) {
  const order = items.map((_, i) => i).sort((i, j) => items[i].position - items[j].position || i - j), rank = new Int32Array(items.length);
  order.forEach((i, r) => { rank[i] = r + 1; });
  const tree = new Int32Array(items.length + 1).fill(-1), sum = new Float64Array(items.length), previous = new Int32Array(items.length).fill(-1);
  let end = -1;
  items.forEach((item, i) => {                            // tree: best chain end among smaller positions
    let best = -1;
    for (let r = rank[i]; r > 0; r -= r & -r) if (tree[r] >= 0 && (best < 0 || sum[tree[r]] > sum[best])) best = tree[r];
    previous[i] = best; sum[i] = item.weight + (best < 0 ? 0 : sum[best]);
    for (let r = rank[i]; r <= items.length; r += r & -r) if (tree[r] < 0 || sum[i] > sum[tree[r]]) tree[r] = i;
    if (end < 0 || sum[i] > sum[end]) end = i;
  });
  const out = [];
  for (let i = end; i >= 0; i = previous[i]) out.push(items[i].x);
  return out;
}
