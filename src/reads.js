// reads.js - uses sequencing reads (FASTQ) as extra evidence. We do not map reads. We count how often
// each assembly k-mer occurs in the reads, and ask at each difference: which allele do the reads show?

// Reads FASTQ files and counts k-mers for all genomes. own = index of the genome these reads belong to.
async function countReads(files, tables, own, genomeLength, warn, progress) {
  const counts = tables.map(t => new Uint16Array(t.mask + 1));
  const stats = { files: files.length, reads: 0, bases: 0, unknown: 0, gc: 0, words: 0, wordsFound: 0, minLength: Infinity, maxLength: 0, capped: false, errorSum: 0 };
  const qualitySum = new Float64Array(500), qualityCount = new Float64Array(500);
  const errorOf = Array.from({ length: 100 }, (_, q) => power(10, -q / 10));
  const maxBases = Math.floor(S.readDepthCap * genomeLength / files.length);

  for (const file of files) {
    const fail = why => { throw new InputError(`${file.name}: ${why}`); };
    let line = 0, column = 0, readLength = 0, fileBases = 0, fileReads = 0, first = true, lineStart = true, lowest = 255, highest = 0, returns = 0, newlines = 0;
    let fh = 0, fl = 0, rh = 0, rl = 0, run = 0;
    await readPlain(file, bytes => {
      if (first) { checkFileKind(file.name, bytes, 'fastq'); first = false; }
      for (let i = 0; i < bytes.length; i++) {
        const c = bytes[i];
        if (c === 13) { returns++; continue; }
        if (c === 10) newlines++;
        if (line === 0) {                                  // header
          if (lineStart) { if (c === 10) continue; if (c !== 64) fail(`read ${fileReads + 1} does not start with "@". The file is damaged, or its reads use more than four lines.`); lineStart = false; }
          if (c === 10) { line = 1; column = 0; run = 0; }
        } else if (line === 1) {                           // sequence
          if (c === 10) { line = 2; readLength = column; lineStart = true; continue; }
          const code = BASE_CODE[c];
          if (code > UNKNOWN) fail(`read ${fileReads + 1} has a character that is not a DNA letter (${showByte(c)}).`);
          column++;
          if (code === UNKNOWN) { stats.unknown++; run = 0; continue; }
          if (code === 1 || code === 2) stats.gc++;
          fh = (fh << 2 | fl >>> 30) & HI_MASK; fl = (fl << 2 | code) >>> 0;
          rl = (rl >>> 2 | (rh & 3) << 30) >>> 0; rh = rh >>> 2 | 3 - code << TOP;
          if (++run < S.k) continue;
          const forward = fh < rh || (fh === rh && fl <= rl), hi = forward ? fh : rh, lo = forward ? fl : rl;
          stats.words++;
          for (let g = 0; g < tables.length; g++) {
            const slot = tables[g].find(hi, lo);
            if (slot < 0) continue;
            if (g === own) stats.wordsFound++;
            if (counts[g][slot] < 65535) counts[g][slot]++;
          }
        } else if (line === 2) {                           // plus line
          if (lineStart) { if (c !== 43) fail(`read ${fileReads + 1} has no "+" line. The file is damaged, or its reads use more than four lines.`); lineStart = false; }
          if (c === 10) { line = 3; column = 0; }
        } else {                                           // qualities
          if (c !== 10) {
            if (c < 33 || c > 126) fail(`read ${fileReads + 1} has a quality character that is not allowed.`);
            if (c < lowest) lowest = c;
            if (c > highest) highest = c;
            const q = c - 33, bin = column < 500 ? column : 499;
            qualitySum[bin] += q; qualityCount[bin]++; stats.errorSum += errorOf[q]; column++;
            continue;
          }
          if (column !== readLength) fail(`read ${fileReads + 1} has ${readLength} bases but ${column} quality values. The file is damaged.`);
          fileReads++; fileBases += readLength;
          if (readLength < stats.minLength) stats.minLength = readLength;
          if (readLength > stats.maxLength) stats.maxLength = readLength;
          line = 0; lineStart = true;
          if (fileReads % 50000 === 0) progress(`Counting reads of genome ${'ABC'[own]}: ${(fileReads / 1e6).toFixed(2)} million`);
          if (fileBases >= maxBases) { stats.capped = true; return false; }
        }
      }
      return true;
    });
    if (!newlines && returns) fail('the line ends are in the format of very old Mac programs. Please save the file with Unix line ends (LF).');
    if (line === 3 && column === readLength) { fileReads++; fileBases += readLength; line = 0; }   // no newline at the end
    if (line !== 0) if (!(stats.capped && fileBases >= maxBases)) fail(`the file ends in the middle of read ${fileReads + 1}. It is cut short. Please download it again.`);
    if (!fileReads) fail('the file has no reads.');
    if (lowest >= 64 && highest > 80 && highest <= 105) warn('phred64', `${file.name}: the quality values look like the old Illumina format (Phred+64). Quality numbers in the report are too high.`);
    stats.reads += fileReads; stats.bases += fileBases;
  }
  let lastBin = qualityCount.length - 1;
  while (lastBin >= 0 && !qualityCount[lastBin]) lastBin--;
  stats.quality = Array.from(qualitySum.subarray(0, lastBin + 1), (v, i) => (qualityCount[i] ? Math.round(100 * v / qualityCount[i]) / 100 : 0));
  return { counts, stats };
}

// Depth, completeness and quality value of one assembly, from its own reads.
function assessAssembly(table, count, stats, genomeLength) {
  const single = [];
  let missing = 0;
  for (let i = 0; i <= table.mask; i++) {
    if (!table.count[i]) continue;
    if (count[i] === 0) missing++;
    if (table.count[i] === 1) single.push(count[i]);
  }
  const depth = median(single);                            // median k-mer depth of single-copy sequence
  const histogram = new Array(Math.max(20, Math.min(400, Math.ceil(depth * 2.5) + 1))).fill(0);
  for (const c of single) histogram[Math.min(c, histogram.length - 1)]++;
  const error = 1 - power(1 - missing / table.distinct, 1 / S.k);                     // Rhie et al. 2020
  return { ...stats, minLength: stats.minLength === Infinity ? 0 : stats.minLength, meanLength: stats.bases / stats.reads,
    baseDepth: stats.bases / genomeLength, kmerDepth: depth, histogram, missing, distinct: table.distinct,
    seen: 1 - missing / table.distinct, qv: missing ? -10 * log10(error) : null, meanError: stats.errorSum / stats.bases,
    foundShare: stats.words ? stats.wordsFound / stats.words : 0, threshold: Math.max(S.minReadSupport, Math.ceil(depth / 10)) };
}

const VERDICT = ['not tested', 'supported', 'contradicted', 'mixed', 'unclear'];

// Median read count of the k-mers that show one allele: they cover the variant, occur once in their own
// assembly, and do not occur in the other assembly. null if there is no such k-mer.
function alleleSupport(seq, from, to, table, count, otherTable) {
  const found = [];
  const start = Math.max(0, from - S.k + 1), end = Math.min(seq.length, Math.min(to, from + 200) + S.k);
  forEachKmer(seq, start, end, (p, strand, hi, lo) => {
    const slot = table.find(hi, lo);
    if (table.count[slot] === 1 && otherTable.find(hi, lo) < 0) found.push(count[slot]);
  });
  return found.length ? median(found) : null;
}

// Adds a verdict to each variant: do the reads of genome "side" (0 = first, 1 = second) show its own allele?
function judgeVariants(variants, side, genomes, tables, counts, threshold) {
  const summary = { supported: 0, contradicted: 0, mixed: 0, unclear: 0 }, key = side ? 'readB' : 'readA';
  for (const v of variants) {
    const shift = v.last - v.a;
    const inA = v.type === DEL ? [v.a, v.a + v.length - 1 + shift] : v.type === INS ? [v.a, v.a + 1 + shift] : [v.a, v.a];
    const inB = v.type === INS ? [v.b, v.b + v.length - 1 + shift] : v.type === DEL ? [v.b - shift, v.b + 1 + shift] : [v.b, v.b];
    const support = [alleleSupport(genomes[0].seq, ...inA, tables[0], counts[0], tables[1]), alleleSupport(genomes[1].seq, ...inB, tables[1], counts[1], tables[0])];
    const own = support[side], other = support[1 - side];
    const ownSeen = own !== null && own >= threshold, otherSeen = other !== null && other >= threshold;
    const verdict = own === null || other === null ? 4 : ownSeen && otherSeen ? 3 : ownSeen ? 1 : otherSeen ? 2 : 4;
    v[key] = verdict; v[key + 'Own'] = own; v[key + 'Other'] = other;
    summary[VERDICT[verdict]]++;
  }
  return summary;
}
