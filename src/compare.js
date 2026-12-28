// compare.js - runs all levels in order and collects the numbers. It draws nothing.

const PAIRS = [[0, 1], [0, 2], [1, 2]];
const WINDOW = 1000;                                       // bp, for the landscape along the genome

// How many steps compareGenomes will report. The page adds one step for drawing the report.
const stepCount = inputs => inputs.length + 3 + inputs.filter(g => g.reads && g.reads.length).length + 6 * (inputs.length === 3 ? 3 : 1) + (inputs.length === 3 ? 1 : 0) + 1;

// inputs = [{ fasta: source, reads: [source, ...] }, ...]   progress(text)   Returns { results, detail }.
async function compareGenomes(inputs, progress = () => {}) {
  if (inputs.length < 2) throw new InputError('Please give two or three assemblies. One genome alone cannot be compared.');
  if (inputs.length > 3) throw new InputError(`You gave ${inputs.length} genomes. 3GZ compares two or three assemblies, and no more.`);
  const warnings = [], warn = (code, text) => warnings.push({ code, text });

  const genomes = [];
  for (const [i, input] of inputs.entries()) {
    progress(`Reading genome ${'ABC'[i]}`);
    genomes.push(await readGenome(input.fasta, 'ABC'[i], warn));
  }
  progress('Counting k-mers');
  const tables = genomes.map(g => new KmerTable(g.seq));
  const unique = genomes.map((g, i) => uniqueCoverage(g.seq, tables[i]));
  const tetra = genomes.map(g => tetraZ(g.seq));
  progress('Predicting genes');
  const orfs = genomes.map(predictOrfs);
  progress('Computing checksums');
  const checksums = genomes.map(g => ({ exact: sha256(g.seq), canonical: canonicalChecksum(g) }));

  const reads = [];
  for (const [i, input] of inputs.entries()) {
    if (!input.reads || !input.reads.length) { reads.push(null); continue; }
    progress(`Counting reads of genome ${'ABC'[i]}`);
    const { counts, stats } = await countReads(input.reads, tables, i, genomes[i].length, warn, progress);
    const own = assessAssembly(tables[i], counts[i], stats, genomes[i].length);
    if (own.kmerDepth < 10) warn('low_depth', `Reads of genome ${'ABC'[i]}: the depth is only ${own.kmerDepth}x. The read evidence is weak.`);
    if (own.seen < 0.9) warn('reads_do_not_fit', `Reads of genome ${'ABC'[i]}: ${(100 * (1 - own.seen)).toFixed(1)}% of the assembly is not in the reads. These reads may come from another sample.`);
    reads.push({ counts, own });
  }

  const pairs = {}, detail = { genomes, orfs: orfs.map(o => o.orfs), pairs: {} };
  for (const [x, y] of PAIRS) {
    if (y >= genomes.length) continue;
    const name = 'ABC'[x] + 'ABC'[y], label = text => progress(`${text} (${'ABC'[x]} and ${'ABC'[y]})`);
    label('Comparing k-mers');
    const words = kmerSimilarity(tables[x], tables[y]);
    const built = buildBlocks(genomes[x], tables[x], genomes[y], tables[y], label);
    label('Listing variants');
    const called = callVariants(genomes[x], genomes[y], built);
    flagZones(called.variants, genomes[x], genomes[y], built, unique[x], unique[y], tables[x], tables[y]);
    const notes = classifyBlocks(genomes[x], genomes[y], built);
    const segments = [findSegments(genomes[x], called.alignedA, unique[x], tables[y]), findSegments(genomes[y], called.alignedB, unique[y], tables[x])];
    pairSegments(segments, built.blocks, genomes[y].seq.length - 1);
    variantEffects(called.variants, genomes[x], orfs[x], called.alignedA);
    const proteins = compareProteins(orfs[x].orfs, orfs[y].orfs, label);
    const summary = summarisePair(genomes, x, y, words, called, built, segments, notes, proteins, checksums);
    summary.tetra = pearson(tetra[x], tetra[y]);
    summary.reads = {};
    for (const side of [0, 1]) {
      const g = side ? y : x;
      if (!reads[g] || summary.mode === 'proteins') continue;
      const judged = judgeVariants(called.variants, side, [genomes[x], genomes[y]], [tables[x], tables[y]], [reads[g].counts[x], reads[g].counts[y]], reads[g].own.threshold);
      summary.reads['ABC'[g]] = judged;
      const sure = judged.supported + judged.contradicted;
      if (sure >= 20 && judged.contradicted > sure / 2) warn('swapped_reads', `Reads of genome ${'ABC'[g]}: at most differences they show the bases of genome ${'ABC'[side ? x : y]}. The read files may be swapped.`);
    }
    if (summary.copies) warn('several_copies', `Genomes ${'ABC'[x]} and ${'ABC'[y]} share most of their 21-mers, but 3GZ cannot align them. One file probably contains the same sequence more than once. Check the file.`);
    pairs[name] = summary;
    detail.pairs[name] = { variants: called.variants, blocks: built.blocks, segments, proteins: proteins.pairs, alignedA: called.alignedA };
  }

  if (genomes.length === 3) progress('Comparing the three genomes');
  const results = {
    program: FULL_NAME, version: VERSION, settings: S,
    genomes: genomes.map((g, i) => ({
      label: g.label, file: g.file, title: g.title, length: g.length, known: g.known, unknown: g.unknown,
      gc: 100 * (g.count[1] + g.count[2]) / g.known, count: g.count, n50: g.n50,
      contigs: g.contigs.map(c => ({ name: c.name, title: c.title, length: c.length, gc: c.known ? 100 * c.gc / c.known : null, unknown: c.unknown })),
      sha256: checksums[i].exact, canonical: checksums[i].canonical, distinctKmers: tables[i].distinct, totalKmers: tables[i].total,
      repeated: 1 - unique[i].reduce((s, v) => s + v, 0) / g.known, orfs: orfs[i].orfs.length,
      gcWindow: gcWindowSize(g), gcTrack: gcWindows(g, gcWindowSize(g)), reads: reads[i] && reads[i].own,
    })),
    sharing: kmerSharing(genomes, tables), pairs, three: genomes.length === 3 ? compareThree(genomes, detail.pairs, pairs) : null, warnings,
  };
  results.digest = resultDigest(results, detail);
  return { results, detail };
}

const gcWindowSize = g => Math.max(1000, Math.ceil(g.length / 400000) * 1000);

function summarisePair(genomes, x, y, words, called, built, segments, notes, proteins, checksums) {
  const a = genomes[x], b = genomes[y], t = called.total, compared = t.matches + t.mismatches;
  const identity = compared ? 100 * t.matches / compared : null, pairsOfBases = compared + t.unknownPairs;
  const afA = pairsOfBases / a.length, afB = pairsOfBases / b.length;
  const mode = identity === null || identity < LIMITS.minAni.value || Math.max(afA, afB) < LIMITS.minAf.value ? 'proteins'
    : identity < LIMITS.lettersAni.value ? 'caution' : 'letters';
  // Nearly all 21-mers are shared, but nothing aligns: no 21-mer is unique, so one file holds the sequence more than once.
  const copies = mode === 'proteins' && Math.max(words.containA, words.containB) >= S.sharedCopies;
  const alignable = mode !== 'proteins', sum = list => list.reduce((s, v) => s + v.length, 0);
  const snpsByChange = new Array(16).fill(0), byZone = {}, byEffect = new Array(EFFECT.length).fill(0), indelLengths = {};
  for (const v of called.variants) {
    if (v.type === SNP) { snpsByChange[v.ref * 4 + v.alt]++; } else { const key = (v.type === INS ? '+' : '-') + v.length; indelLengths[key] = (indelLengths[key] || 0) + 1; }
    const z = v.zone === 0 ? 'clear' : 'flagged'; byZone[z] = (byZone[z] || 0) + 1;
    byEffect[v.effect]++;
  }
  const transitions = snpsByChange[2] + snpsByChange[8] + snpsByChange[7] + snpsByChange[13];                 // AG GA CT TC
  const windows = landscape(a, called);
  const p = compared ? t.mismatches / compared : 0;
  return {
    first: a.label, second: b.label, mode, copies,
    sameLetters: checksums[x].exact === checksums[y].exact, sameCircle: checksums[x].canonical === checksums[y].canonical,
    sharedKmers: words.shared, distinctA: words.distinctA, distinctB: words.distinctB, jaccard: words.jaccard, mash: words.mash, mashIdentity: words.mashIdentity,
    containA: words.containA, containB: words.containB, containIdentity: words.containIdentity,
    alignedA: pairsOfBases, alignedB: pairsOfBases, afA, afB, matches: t.matches, unknownPairs: t.unknownPairs,
    ani: alignable ? identity : null, alignedIdentity: identity, distanceJC: alignable && p < 0.75 ? -0.75 * ln(1 - 4 * p / 3) : null,
    snps: alignable ? t.mismatches : null, alignedMismatches: t.mismatches,
    ins: alignable ? t.ins : null, del: alignable ? t.del : null, insBases: alignable ? t.insBases : null, delBases: alignable ? t.delBases : null,
    ledgerA: { same: t.matches, snp: t.mismatches, unknown: t.unknownPairs, indel: t.delBases, unaligned: sum(segments[0]) },
    ledgerB: { same: t.matches, snp: t.mismatches, unknown: t.unknownPairs, indel: t.insBases, unaligned: sum(segments[1]) },
    blocks: built.blocks.length, inverted: built.blocks.filter(v => v.inverted).length, moved: built.blocks.filter(v => v.moved).length, notes,
    snpsByChange, transitions, transversions: t.mismatches - transitions, byZone, byEffect, indelLengths,
    snpClear: called.variants.filter(v => v.type === SNP && v.zone === 0).length,
    windowSize: WINDOW, windows,
    aai: proteins.aai, proteinPairs: proteins.pairs.length, proteinsIdentical: proteins.identical, proteinsA: proteins.countA, proteinsB: proteins.countB, proteinShare: proteins.shareUsed,
  };
}

// SNPs, indels and aligned bases in windows along the first genome.
function landscape(genome, called) {
  const offsets = [];
  let n = 0;
  for (const c of genome.contigs) { offsets.push(n); n += Math.ceil(c.length / WINDOW); }
  const snps = new Array(n).fill(0), indels = new Array(n).fill(0), aligned = new Array(n).fill(0);
  genome.contigs.forEach((c, i) => { for (let p = 0; p < c.length; p++) if (called.alignedA[c.start + p] === 1) aligned[offsets[i] + Math.floor(p / WINDOW)]++; });
  for (const v of called.variants) {
    const i = contigAt(genome, v.a), p = Math.max(0, v.a - genome.contigs[i].start), w = offsets[i] + Math.floor(p / WINDOW);
    if (v.type === SNP) snps[w]++; else indels[w]++;
  }
  return { offsets, snps, indels, aligned };
}

// Three genomes: at each base of A that is aligned in both other genomes, which genome is the odd one out?
function compareThree(genomes, detail, pairs) {
  if (pairs.AB.mode === 'proteins' || pairs.AC.mode === 'proteins') return null;
  const alleles = list => new Map(list.filter(v => v.type === SNP).map(v => [v.a, v.alt]));
  const inB = alleles(detail.AB.variants), inC = alleles(detail.AC.variants), A = genomes[0].seq;
  const maskB = detail.AB.alignedA, maskC = detail.AC.alignedA, out = { core: 0, oddA: 0, oddB: 0, oddC: 0, allDiffer: 0 };
  for (let p = 0; p < A.length; p++) {
    if (maskB[p] !== 1 || maskC[p] !== 1 || A[p] > 3) continue;
    out.core++;
    const b = inB.has(p) ? inB.get(p) : A[p], c = inC.has(p) ? inC.get(p) : A[p];
    if (b === A[p] && c === A[p]) continue;
    if (b === c) out.oddA++; else if (c === A[p]) out.oddB++; else if (b === A[p]) out.oddC++; else out.allDiffer++;
  }
  if (Object.values(pairs).every(p => p.ani !== null)) {   // Fitch & Margoliash 1967
    const d = { AB: 1 - pairs.AB.ani / 100, AC: 1 - pairs.AC.ani / 100, BC: 1 - pairs.BC.ani / 100 };
    out.branch = { A: (d.AB + d.AC - d.BC) / 2, B: (d.AB + d.BC - d.AC) / 2, C: (d.AC + d.BC - d.AB) / 2 };
  }
  return out;
}

// SHA-256 of all numbers. File names, titles and warnings are left out, so only the data can change it.
function resultDigest(results, detail) {
  const plain = { version: results.version, settings: results.settings, sharing: results.sharing, three: results.three,
    genomes: results.genomes.map(({ file, title, contigs, reads, ...rest }) => ({ ...rest, contigs: contigs.map(c => [c.length, c.gc, c.unknown]), reads })),
    pairs: Object.fromEntries(Object.entries(results.pairs).map(([k, { notes, ...rest }]) => [k, rest])) };
  const lists = Object.entries(detail.pairs).map(([name, p]) => name + ':'
    + p.variants.map(v => [v.type, v.a, v.b, v.length, v.alt ?? '', v.zone, v.last, v.effect].join(',')).join(';') + '|'
    + p.blocks.map(v => [v.a, v.lengthA, v.forwardB, v.lengthB, v.strand].join(',')).join(';'));
  return sha256(new TextEncoder().encode(JSON.stringify(plain) + lists.join('\n')));
}
