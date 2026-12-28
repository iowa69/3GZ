// core.js - the common part of the report: the data, the summaries, and the building blocks for "all genomes together".
//
// createContext(results, detail) makes the context R. Each part of the page has its own file and gets R:
//
//   PARTS.size = R => ({ draw() { return html; }, after(section) { ... } })      "after" is optional: it runs when the part is in the page
//
// There is no chosen pair. A function that needs a pair gets its name k: "AB", "AC" or "BC". l is the letter of one genome.
// Text from the files (names of files, contigs, titles) must go through esc() or cell() before it becomes HTML.

const PARTS = {};

function createContext(results, detail) {
  // ----- the data -----
  const G = results.genomes, pairNames = Object.keys(results.pairs), three = G.length === 3, labels = G.map(g => g.label);
  const genome = l => G['ABC'.indexOf(l)], seqOf = l => detail.genomes['ABC'.indexOf(l)], orfsOf = l => detail.orfs['ABC'.indexOf(l)];
  const P = k => results.pairs[k], D = k => detail.pairs[k];
  const isOpen = k => P(k).mode !== 'proteins';            // false: too different to align base by base
  const openPairs = pairNames.filter(isOpen);
  // The conclusion is made in the engine (docs/REPORT.md, section 3). The report only shows it.
  const conclusion = { headline: '', certainty: 'open', certaintyWhy: '', sentences: [], groups: [], pairs: {}, chain: [], reasons: [], unsure: [], ...results.conclusion };
  const badge = l => `<b class="badge g${l}">${l}</b>`;
  const pairBadges = k => `<span class="nowrap">${badge(k[0])}${badge(k[1])}</span>`;
  const who = names => `<span class="nowrap">${[...names].map(badge).join('')}</span>`;
  const shortName = label => { const t = genome(label).title.replace(/^\S+\s+/, '').replace(/,?\s*(complete (genome|sequence)|whole genome shotgun sequence|chromosome)\b/gi, '').replace(/,\s*$/, '').trim(); return cutText(t || genome(label).file, 90); };

  // ----- summaries, each one calculated once, when a part of the report needs it -----
  const memo = new Map();
  const once = (key, make) => { if (!memo.has(key)) memo.set(key, make()); return memo.get(key); };
  const skew = l => once('skew ' + l, () => skewOf(seqOf(l), genome(l).gcWindow));
  const genes = l => once('genes ' + l, () => geneStats(seqOf(l), orfsOf(l), skew(l)));
  const contigs = l => once('contigs ' + l, () => contigStats(seqOf(l)));
  const tetra = l => once('tetra ' + l, () => tetraScores(seqOf(l).seq));
  // The part of the SNPs in genes that chance alone would make synonymous, with as many transitions as in the real SNPs. The engine uses the same rule.
  const silent = k => once('silent ' + k, () => {
    const s = once('codons ' + k[0], () => silentShare(seqOf(k[0]).seq, orfsOf(k[0])));
    let n = 0, ts = 0;
    for (const v of D(k).variants) if (v.type === SNP && v.effect >= 1 && v.effect <= 4) { n++; if ((v.ref ^ v.alt) === 2) ts++; }
    return n ? (ts * s.transitions + (n - ts) * s.transversions) / n : null;
  });
  const byStart = l => once('order ' + l, () => orfsOf(l).map((o, i) => ({ i, start: o.start, end: o.end })).sort((x, y) => x.start - y.start));
  const longestGene = l => once('longest ' + l, () => orfsOf(l).reduce((m, o) => Math.max(m, o.end - o.start), 0));
  const spread = (k) => once('spread ' + k, () => spreadOf(results.pairs[k].windows));
  const gaps = (k) => once('gaps ' + k, () => gapsOf(detail.pairs[k]));
  const indelsOf = k => once('indels ' + k, () => { const m = new Map(); for (const v of D(k).variants) if (v.type !== SNP) { if (!m.has(v.block)) m.set(v.block, []); m.get(v.block).push(v); } return m; });
  const blocks = k => once('blocks ' + k, () => blockStats(D(k).blocks, indelsOf(k)));
  const masks = (k) => once('masks ' + k, () => alignedMasks(seqOf(k[0]), seqOf(k[1]), detail.pairs[k], indelsOf(k)));
  const partners = k => once('partners ' + k, () => partnersOf([seqOf(k[0]), seqOf(k[1])], D(k), masks(k)));      // [contigs of the first genome, contigs of the second]
  // Positions in genome A where only A, only B, only C, or all three differ. The engine counts them where the three alignments agree (Three::sites).
  const trio = () => once('trio', () => detail.three ?? privateSites(detail.pairs.AB, detail.pairs.AC, masks('AB').a, masks('AC').a));
  const families = () => once('families', () => (results.proteinGroups ? { A: 0, B: 0, C: 0, AB: 0, AC: 0, BC: 0, ABC: 0, ...results.proteinGroups } : familiesOf(detail.orfs.map(o => o.length), Object.fromEntries(pairNames.map(k => [k, detail.pairs[k].proteins])))));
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
  // An indel or a piece at a run of 10 or more unknown letters (N) is an assembly gap, and not a difference: nobody knows which bases stand there.
  const atGap = v => v.zone & ZONE.assembly_gap;
  const known = k => once('known ' + k, () => D(k).variants.filter(v => !atGap(v)));
  // The engine counts these indels with the others. Here they leave the counts, and they get a row of their own in the tables
  for (const k of pairNames) for (const v of D(k).variants) if (atGap(v)) { const p = P(k), name = v.type === INS ? 'ins' : 'del'; p[name]--; p[`${name}Bases`] -= v.length; p.byEffect[v.effect]--; }
  const gapRows = row => (pairNames.some(k => P(k).gapsA?.count || P(k).gapsB?.count) ? [row('Assembly gaps', (p, k) => [p.gapsA, p.gapsB].map((g, i) => (g.count ? `${num(g.count)} (${many(g.bases, 'base')} of ${k[i]})` : '')).filter(Boolean).join('<br>') || '0', 'unknown letters (N): not counted as differences')] : []);
  // SNPs and indels of each predicted gene of the first genome, the codon positions, and the reading frame.
  const changes = (k) => once('changes ' + k, () => {
    const orfs = orfsOf(k[0]), per = new Map(), codon = [0, 0, 0], frame = { inside: [0, 0], outside: [0, 0] }, broken = [], brokenIn = new Set(), stops = new Set(), ofSnps = new Array(EFFECT.length).fill(0), ofIndels = new Array(EFFECT.length).fill(0);
    for (const v of detail.pairs[k].variants) {
      if (v.type !== SNP && !atGap(v) && v.effect !== 8 && (v.orf >= 0 || v.effect === 0)) frame[v.orf >= 0 ? 'inside' : 'outside'][v.length % 3 ? 1 : 0]++;
      if (!atGap(v)) (v.type === SNP ? ofSnps : ofIndels)[v.effect]++;
      if (v.orf < 0) continue;
      if (v.effect === 3) stops.add(`${v.orf}:${v.codon}`);   // two SNPs of one codon make one stop codon
      if (!per.has(v.orf)) per.set(v.orf, { i: v.orf, snps: 0, missense: 0, silent: 0, indels: 0 });
      const g = per.get(v.orf), o = orfs[v.orf];
      if (v.type === SNP) { g.snps++; codon[(o.strand ? o.end - 1 - v.a : v.a - o.start) % 3]++; if (v.effect === 2) g.missense++; if (v.effect === 1) g.silent++; } else g.indels++;
      if (v.effect === 3 || v.effect === 4 || v.effect === 6 || v.effect === 8) { broken.push(v); if (v.effect !== 4) brokenIn.add(v.orf); }
    }
    return { per, codon, frame, broken, brokenGenes: brokenIn.size, stops: stops.size, ofSnps, ofIndels };
  });
  const changedGenes = (k) => once('changed ' + k, () => [...changes(k).per.values()].map(g => { const o = orfsOf(k[0])[g.i], length = o.end - o.start; return { ...g, start: o.start, strand: o.strand, length, rate: 1000 * (g.snps + g.indels) / length }; }).sort((x, y) => y.rate - x.rate || x.i - y.i));
  // SNPs for 1,000 aligned bases, inside and outside of predicted genes of the first genome
  const inside = (k) => once('inside ' + k, () => {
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
  const alone = (side, k) => once(`alone ${side} ${k}`, () => {
    const used = new Set(detail.pairs[k].proteins.map(q => (side ? q.b : q.a))), mask = side ? masks(k).b : masks(k).a, list = [];
    orfsOf(k[side]).forEach((o, i) => { if (used.has(i)) return; let n = 0; for (let p = o.start; p < o.end; p++) if (mask[p]) n++; list.push({ i, ...o, aa: (o.end - o.start) / 3 - 1, aligned: n / (o.end - o.start) }); });
    return { list: list.sort((x, y) => y.aa - x.aa || x.i - y.i), lost: list.filter(o => o.aligned < 0.5).length };
  });
  // Protein pairs with 100% identity: "whole" = both proteins are the same from the first to the last amino acid.
  // The others are the same in the aligned part only: one protein is longer, or an end is different.
  const sameProteins = k => once('same proteins ' + k, () => {
    const A = seqOf(k[0]).seq, B = seqOf(k[1]).seq, out = { whole: 0, part: 0 }, read = (s, o) => { const n = o.end - o.start, c = i => s[o.strand ? o.end - 1 - i : o.start + i], q = o.strand ? 3 : 0; return { n, at: i => { const x = c(i), y = c(i + 1), z = c(i + 2); return x > 3 || y > 3 || z > 3 ? 'X' : CODE[(x ^ q) << 4 | (y ^ q) << 2 | z ^ q]; } }; };
    for (const q of D(k).proteins) {
      if (q.identity !== 100) continue;
      const x = read(A, orfsOf(k[0])[q.a]), y = read(B, orfsOf(k[1])[q.b]);
      let same = x.n === y.n;
      for (let i = 3; same && i < x.n - 3; i += 3) { const u = x.at(i); same = u !== 'X' && u === y.at(i); }     // the first amino acid is always Met
      out[same ? 'whole' : 'part']++;
    }
    return out;
  });
  // The six classes of SNPs, with the number of aligned base pairs of this type in the first genome
  const classes = (k) => once('classes ' + k, () => {
    const mask = masks(k).a, seq = seqOf(k[0]).seq, sites = [0, 0, 0, 0];
    for (let p = 0; p < mask.length; p++) if (mask[p] === 1) sites[seq[p]]++;
    return CLASSES.map(q => { const n = q.from === 'C:G' ? sites[1] + sites[2] : sites[0] + sites[3], count = q.cells.reduce((s, i) => s + results.pairs[k].snpsByChange[i], 0); return { ...q, count, sites: n, rate: n ? 1000 * count / n : 0 }; });
  });
  const windowPlace = (k, i) => { const w = results.pairs[k].windows, g = seqOf(k[0]); let c = 0; while (c + 1 < w.offsets.length && w.offsets[c + 1] <= i) c++; const from = g.contigs[c].start + (i - w.offsets[c]) * results.pairs[k].windowSize; return { from, to: Math.min(from + results.pairs[k].windowSize, g.contigs[c].start + g.contigs[c].length) }; };
  const topWindows = (k) => once('top ' + k, () => {
    const w = results.pairs[k].windows, list = [];
    w.snps.forEach((v, i) => { if (v > 0 && w.aligned[i] >= 500) list.push(i); });
    return list.sort((x, y) => w.snps[y] - w.snps[x] || w.indels[y] - w.indels[x] || x - y).slice(0, 10).map((i, r) => ({ rank: r + 1, snps: w.snps[i], indels: w.indels[i], aligned: w.aligned[i], ...windowPlace(k, i) }));
  });
  // Longest part of the first genome without a partner: outside of the blocks, or a deletion inside a block
  const longestGap = k => once('longest gap ' + k, () => { let best = null; for (const q of D(k).segments[0]) if (q.kind !== 'assembly_gap' && (!best || q.length > best.length)) best = q; for (const v of known(k)) if (v.type === DEL && (!best || v.length > best.length)) best = { start: v.a, length: v.length }; return best; });
  const snpRate = p => 1000 * p.snps / Math.max(1, p.matches + p.snps);            // SNPs for 1,000 aligned bases
  // GC with three decimals, if two would hide the only difference
  const gcDigits = (v => (v && v < 0.1 ? 3 : 2))(Math.max(...G.map(g => g.gc)) - Math.min(...G.map(g => g.gc))), gcText = g => fix(g.gc, gcDigits) + '%';
  const rateText = v => (v ? fix(v, v < 0.1 ? 4 : v < 1 ? 3 : 2) : '0');

  // ----- positions -----
  const span = label => seqOf(label).seq.length - 2;
  const xOf = (label, p, width, left = 0) => left + width * (p - 1) / span(label);
  const where = (label, p) => { const g = seqOf(label), i = contigAt(g, p), c = g.contigs[i]; return (g.contigs.length > 1 ? cutText(c.name, 40) + ':' : '') + num(p - c.start + 1); };
  const cell = (label, p) => esc(where(label, p));        // contig names come from the file: never trust them as HTML
  const strandSign = strand => (strand ? '-' : '+');
  // A place p of one genome of the pair k, in the other genome. from = the genome of p.
  // Gives { p, strand, block }: p = null if the other genome has no base here (a deletion). Gives null if no block covers the place.
  function across(k, from, p) {
    const d = D(k), back = from !== k[0], last = seqOf(k[1]).seq.length - 1;
    const i = d.blocks.findIndex(v => (back ? p >= v.forwardB && p < v.forwardB + v.lengthB : p >= v.a && p < v.a + v.lengthA));
    if (i < 0) return null;
    const v = d.blocks[i], turn = q => (v.strand ? last - q : q), goal = back ? turn(p) : p, found = q => ({ p: q, strand: v.strand, block: i });
    let qa = v.a, qb = v.b;
    for (const w of indelsOf(k).get(i) || []) {
      const run = (w.type === INS ? w.a + 1 : w.a) - qa;                      // aligned bases before this indel
      if (goal < (back ? qb : qa) + run) break;
      qa += run; qb += run;
      if (w.type === INS) { if (back && goal < qb + w.length) return found(null); qb += w.length; } else { if (!back && goal < qa + w.length) return found(null); qa += w.length; }
    }
    return found(back ? qa + goal - qb : turn(qb + goal - qa));
  }
  // A place that the reader can open in level 4. In a pair that is too different to align, there is no such place.
  const goTo = (k, p) => (isOpen(k) && p !== null && p !== undefined ? `${k}:${p}` : undefined);
  const goMark = (k, p) => { const go = goTo(k, p); return go ? ` data-go="${go}"` : ''; };
  // The same for the place p of any genome l. If l is the second genome of its pairs, or p has no partner, it is the next aligned base in the first genome.
  // after = the first base behind the piece that begins at p.
  function goFrom(l, p, after = p) {
    for (const k of openPairs) if (k[0] === l) return goTo(k, p);
    for (const k of openPairs) if (k[1] === l) for (const q of [p, p - 1, after]) { const to = q > 0 && q < seqOf(l).seq.length ? across(k, l, q) : null; if (to && to.p !== null) return goTo(k, to.p); }
    return undefined;
  }
  // A graph with the positions of genome k[0] from x0 to x0 + width: a click opens this place in level 4, and a yellow mark shows the open place.
  const clickable = (k, x0, width) => (isOpen(k) ? `data-click="${k}" data-x0="${x0}" data-per="${span(k[0]) / width}"` : '');
  const lens = (k, x0, width, y, height) => (isOpen(k) ? `<rect class="lens" data-lens="${k[0]}" data-x0="${x0}" data-per="${span(k[0]) / width}" x="-20" y="${y}" width="3" height="${height}" visibility="hidden"/>` : '');
  const placeTicks = (l, y, left = 0, width = 1000) => niceTicks(genome(l).length, 8).filter(t => t < genome(l).length * 0.985).map(t => { const x = xOf(l, t + 1, width - left, left), end = x > width - 30; return text(end ? width : Math.max(1, x), y, t ? bp(t) : '1', end ? 'end' : t ? 'middle' : 'start', 'tick'); }).join('');
  const binPlace = (l, i, bins) => where(l, Math.min(span(l), 1 + Math.floor(span(l) * i / bins)));

  // ----- words -----
  const effectWords = v => EFFECT[v.effect].replace('outside ORFs', 'outside predicted proteins');
  const TYPE_WORDS = ['SNP', 'insertion', 'deletion'];     // the TSV files use the short codes
  const ZONE_WORDS = { repeat: 'in a repeat', contig_end: 'near a contig end', homopolymer: 'in a homopolymer', cluster: 'close to another difference', assembly_gap: 'at unknown letters (N)' };
  const zoneWords = zone => (zone ? zoneText(zone).split(',').map(z => ZONE_WORDS[z]).join(', ') : 'clear');
  const cite = key => { const [citation, doi] = SOURCES[key] || EXTRA_SOURCES[key]; return `<a href="https://doi.org/${doi}">${esc(citation)}</a>`; };
  // Why a pair has no graph or number in levels 4 to 6: one sentence.
  const tooFar = k => (P(k).copies ? 'One file contains the same sequence more than once, so 3GZ cannot align the genomes. Please check the file.' : `Only ${pct(P(k).afA, 1)} of genome ${P(k).first} and ${pct(P(k).afB, 1)} of genome ${P(k).second} can be aligned${P(k).alignedIdentity !== null && P(k).alignedIdentity < LIMITS.minAni.value ? `, and the identity of this part is only ${identityText(P(k).alignedIdentity)}` : ''}. A list of SNPs would describe only that small part. It would mislead you. Please read level 7 (proteins).`);
  const farWords = k => tooFar(k).replace(' Please read level 7 (proteins).', '');
  // Two or more closed pairs share one line, with the badges of all of them
  const farLine = (id, far) => (far.length ? `<p class="none">${far.map(k => `<span id="${id}-${k}">${pairBadges(k)}</span>`).join(' ')} ${far.length === 1 || far.some(k => P(k).copies) ? [...new Set(far.map(farWords))].join(' ') : 'These genomes are too different to align base by base. A list of SNPs would describe only a very small part. It would mislead you.'}</p>` : '');

  // ----- structural differences of 50 bases or more -----
  const events = (k) => once('events ' + k, () => {
    const p = results.pairs[k], d = detail.pairs[k], list = [];
    for (const v of known(k)) if (v.type !== SNP && v.length >= S.largeEvent) list.push({ kind: v.type === DEL ? `only ${p.first}` : `only ${p.second}`, label: v.type === DEL ? p.first : p.second, start: v.type === DEL ? v.a : v.b, length: v.length, focus: v.a, note: 'inside a block', indel: true });
    d.segments.forEach((segments, side) => {
      const label = side ? p.second : p.first;
      for (const s of segments) if (s.length >= S.largeEvent && s.kind !== 'assembly_gap') {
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
  // Genome l is read once for all pairs: it answers both questions below. This is the slowest step of the page, so report.js does it in advance.
  const isSized = (l, k) => events(k).filter(e => e.kind === `only ${l}` && e.length >= IS_SIZE[0] && e.length <= IS_SIZE[1]);
  const search = l => once('search ' + l, () => {
    const cut = (x, list) => list.map(e => ({ seq: seqOf(x).seq, start: e.start, length: e.length })), asked = pairNames.filter(k => k.includes(l)).flatMap(k => {
      const other = k[0] === l ? k[1] : k[0];
      return [{ key: `elsewhere ${other} ${k}`, times: 1, pieces: cut(other, events(k).filter(e => e.indel && e.label === other)) }, { key: `again ${l} ${k}`, times: 2, pieces: cut(l, isSized(l, k)) }];
    });
    const found = foundIn(asked, seqOf(l).seq);
    return new Map(asked.map((q, i) => [q.key, found[i]]));
  });
  const elsewhere = (l, k) => search(k[0] === l ? k[1] : k[0]).get(`elsewhere ${l} ${k}`);
  // Extra pieces of genome l with the size of an insertion sequence, and the part of each one that occurs again in genome l itself.
  const mobile = (l, k) => once(`mobile ${l} ${k}`, () => {
    const share = search(l).get(`again ${l} ${k}`);
    return { all: share.length, again: share.filter(v => v !== null && v >= S.copyShare).length };
  });
  const pieces = (k) => once('pieces ' + k, () => {
    const list = events(k).map(e => ({ ...e, genes: genesIn(e.label, e.start, e.start + e.length, 0.5).length, gc: gcOf(e.label, e.start, e.length) }));
    for (const l of k) { const share = elsewhere(l, k); list.filter(e => e.indel && e.label === l).forEach((e, i) => { e.share = share[i]; }); }
    for (const e of list) e.copy = e.kind.startsWith('only ') && e.share !== null && e.share >= S.copyShare;
    return list;
  });
  // Do the pieces sit close together? The first genome is cut into n equal parts for its n pieces: chance alone gives one piece for each part.
  // seen = parts with 0, 1, 2, 3, and 4 or more pieces; chance = the same, as a part of all parts (binomial).
  const clumps = k => once('clumps ' + k, () => {
    const at = pieces(k).filter(e => e.label === k[0]).map(e => e.start + e.length / 2), n = at.length, count = new Array(n).fill(0), seen = [0, 0, 0, 0, 0], chance = [0, 0, 0, 0, 0];
    if (!n) return { n, seen, chance, testable: false };
    for (const p of at) count[Math.max(0, Math.min(n - 1, Math.floor(n * (p - 1) / span(k[0]))))]++;
    for (const v of count) seen[Math.min(4, v)]++;
    if (n === 1) chance[1] = 1; else { let term = exp(n * ln(1 - 1 / n)); for (let j = 0; j < 4; j++) { chance[j] = term; term *= (n - j) / (j + 1) / (n - 1); } chance[4] = Math.max(0, 1 - sumOf(chance.slice(0, 4))); }
    const more = seen[0] - n * chance[0], noise = 2 * Math.sqrt(0.0972 * n), testable = n >= 20;     // 0.0972 = (1/e)(1 - 2/e): variance of the number of empty parts
    return { n, seen, chance, testable, close: testable && more > noise, even: testable && more < -noise };
  });
  const KINDS = k => [`only ${P(k).first}`, `only ${P(k).second}`, 'divergent', 'inverted', 'moved'];
  const kindFill = kind => (kind.startsWith('only ') ? fillOf(kind.slice(5)) : COLOR.diff);

  // ----- SNPs along a genome -----
  // SNPs for 1,000 aligned bases, and the aligned part, in equal bars along the first genome. Every window is in exactly one
  // bar: the bar that holds the middle of the window. A bar without a window shows the window that lies under its middle.
  const density = (k, most = 500) => once(`density ${k} ${most}`, () => {
    const p = P(k), w = p.windows, g = seqOf(p.first), size = p.windowSize, bars = Math.max(1, Math.min(most, w.snps.length)), last = span(p.first);
    const sum = Array.from({ length: bars }, () => ({ snps: 0, aligned: 0, bases: 0 })), add = (b, i, n) => { b.snps += w.snps[i]; b.aligned += w.aligned[i]; b.bases += n; };
    const long = (c, j) => Math.min(size, c.length - j * size);
    g.contigs.forEach((c, i) => { for (let j = 0; j * size < c.length; j++) add(sum[Math.min(bars - 1, Math.floor((c.start - 1 + j * size + long(c, j) / 2) * bars / last))], w.offsets[i] + j, long(c, j)); });
    sum.forEach((b, i) => { if (b.bases) return; const q = Math.min(last, 1 + Math.floor((i + 0.5) * last / bars)), n = contigAt(g, q), c = g.contigs[n], j = Math.max(0, Math.min(Math.ceil(c.length / size) - 1, Math.floor((q - c.start) / size))); add(b, w.offsets[n] + j, long(c, j)); });
    return { rate: sum.map(b => (b.aligned > 100 ? 1000 * b.snps / b.aligned : null)), part: sum.map(b => (b.bases ? b.aligned / b.bases : 0)), bars, single: bars === w.snps.length };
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
  const rateTip = (l, rate, what) => i => `${binPlace(l, i, rate.length)}: ${rate[i] === null ? 'not aligned' : fix(rate[i], 1) + what}`;
  const highest = rate => { let m = 1; for (const v of rate) if (v > m) m = v; return m; };
  // Windows in groups by their number of SNPs: seen, and expected by chance
  const poissonRows = k => once('poisson rows ' + k, () => {
    const s = spread(k), most = Math.max(5, Math.min(s.most, Math.ceil(s.mean + 8 * Math.sqrt(s.mean)))), step = Math.max(1, Math.ceil(most / 30)), limit = step * Math.ceil((most + 1) / step), expected = chanceWindows(s, limit), rows = [];
    for (let k = 0; k <= limit; k += step) {
      const last = k >= limit, to = last ? Infinity : k + step - 1, seen = s.sorted.filter(v => v >= k && v <= to).length;
      rows.push({ name: last ? `${k} or more` : step === 1 ? String(k) : `${k} to ${to}`, value: seen, mark: last ? expected[limit] : sumOf(expected.slice(k, k + step)), first: k, last });
    }
    return { rows, none: expected[0] };
  });

  // ----- building blocks: panels that open -----
  let panels = 0;                                        // every panel needs its own id: one graph type can occur many times
  const toggle = (name, close, cls, inner) => { const id = `panel-${++panels}`; return [`<button class="ask ${cls}" aria-expanded="false" aria-controls="${id}" data-name="${name}" data-close="${close}">${name}</button>`, `<div class="${cls}" id="${id}" hidden>${inner}</div>`]; };
  // more.k = the pair that gives the names "genome A" and "genome B" in the words. With three genomes the text says so.
  const explain = (key, more = {}) => {
    const k = more.k || openPairs[0] || pairNames[0], p = P(k), text1 = EXPLAIN[key]({ A: p.first, B: p.second, p, n3: three, bpPerPixel: num(genome(p.first).length / 1000), ...more });
    const example = three && /genomes? (A|B|C)\b/.test(JSON.stringify(text1)) && more.panels ? `<p>There is one panel for each pair of genomes. These words use genomes ${p.first} and ${p.second} as the example. The other panels work in the same way.</p>` : '';
    return toggle('Explain this', 'Close the explanation', 'explain', `${example}<h4>What it shows</h4><p>${esc(text1.shows)}</p><h4>How to read it</h4><ul>${text1.read.map(([a, b]) => `<li><b>${esc(a)}:</b> ${esc(b)}</li>`).join('')}</ul>
      <h4>What it cannot tell you</h4><p>${esc(text1.cannot)}</p><h4>Be careful</h4><p>${esc(text1.careful)}</p>`);
  };
  const table = (head, rows, cls = '') => `<div class="scroll"><table class="${cls}"><thead><tr>${head.map(h => `<th scope="col">${h}</th>`).join('')}</tr></thead><tbody>${rows.map(r => `<tr${r.go !== undefined ? ` data-go="${r.go}" tabindex="0"` : ''}>${(r.cells || r).map((c, i) => (i ? `<td>${c}</td>` : `<th scope="row">${c}</th>`)).join('')}</tr>`).join('')}</tbody></table></div>`;
  // "Save this table". all = { head, count, rows() }: the button saves this longer list, and makes it only at the click.
  const full = new Map();
  const saveTable = (name, all) => { if (all) full.set(name, all); return `<button class="save" data-table="${name}"${all ? ' data-full' : ''}>${all ? `Save all ${num(all.count)} rows (TSV)` : 'Save this table (TSV)'}</button>`; };
  const under = parts => `<div class="under">${parts.map(q => q[0]).join('')}</div>${parts.map(q => q[1]).join('')}`;

  // One graph for all genomes: a title with the finding, a sentence, the graph, "Explain this", and the numbers behind it. data = [head, rows]
  const figure = (id, title, words, body, key, data, more) => `<figure id="${id}"><figcaption>${title}</figcaption>${words ? `<p class="words">${words}</p>` : ''}${body}${under([explain(key, more)].concat(data ? [toggle('The exact numbers', 'Close the numbers', 'numbers', table(...data) + saveTable(id.replace(/^fig-/, '')))] : []))}</figure>`;
  const noGraph = (id, title, why) => `<div class="tableblock" id="${id}"><h3>${title}</h3><p class="none">${why}</p></div>`;
  const tableBlock = (id, title, words, head, rows, { cls = '', all } = {}) => `<div class="tableblock" id="${id}"><h3>${title}</h3>${words ? `<p class="words">${words}</p>` : ''}${table(head, rows, cls)}${saveTable(id.replace(/^tab-/, ''), all)}</div>`;

  // ----- building blocks: all pairs together -----
  // What one pair gives to "together": a panel, or the reason why there is none.
  const panel = (title, words, body, key, data, more) => ({ title, words, body, key, data, more });
  const none = why => ({ none: why });
  // One graph for all pairs. make(k) returns panel(...) or none(...).
  //   { name: 'SNPs by type of change', words, key, side: true, all: true }
  // side = small panels next to each other (draw them 340 units wide), else one panel below the other (1000 units wide).
  // all = also call make(k) for the pairs that are too different to align.
  // Same scale: make(k) must use the same axis for every pair. If it cannot, the words must say it.
  function together(id, { name, words = '', key, side = false, all = false, more = {} }, make) {
    const list = pairNames.map(k => [k, all || isOpen(k) ? make(k) : none(farWords(k))]), drawn = list.filter(([, q]) => q.body);
    if (!drawn.length) return noGraph(id, name, [...new Set(list.map(([, q]) => q.none))].join('<br>'));
    if (!three && !side) { const q = list[0][1]; return figure(id, q.title, q.words || words, q.body, key || q.key, q.data, { k: list[0][0], ...more, ...q.more }); }
    const [first, shown] = drawn[0], data = drawn.filter(([, q]) => q.data);
    const near = list.filter(([k]) => all || isOpen(k)), far = farLine(id, all ? [] : pairNames.filter(k => !isOpen(k)));
    const one = ([k, q]) => `<div class="panel" id="${id}-${k}"><p class="panel-title">${pairBadges(k)} ${q.body ? q.title || '' : ''}</p><div>${q.body ? (q.words ? `<p class="words">${q.words}</p>` : '') + q.body : `<p class="none">${q.none}</p>`}</div></div>`;
    return `<figure id="${id}"><figcaption>${name}</figcaption>${words ? `<p class="words">${words}</p>` : ''}<div class="${side ? 'side' : 'stack'}">${near.map(one).join('')}</div>${far}${under([explain(key || shown.key, { k: first, panels: true, ...more, ...shown.more })]
      .concat(data.length ? [toggle('The exact numbers', 'Close the numbers', 'numbers', data.map(([k, q]) => `<div data-part="${k}"><h4>${pairBadges(k)}</h4>${table(...q.data)}</div>`).join('') + saveTable(id.replace(/^fig-/, '')))] : []))}</figure>`;
  }
  // One value for each pair, for titles. Pairs with the same value stand together: "0 (A and B), 76 (A and C, B and C)"
  const forEqual = (f, list = pairNames) => { const m = new Map(); for (const k of list) { const t = String(f(k)); m.set(t, [...(m.get(t) || []), `${k[0]} and ${k[1]}`]); } return [...m].map(([t, ks]) => (three ? `${t} (${ks.join(', ')})` : t)).join(', '); };
  // One list for each pair, below each other. make(k) returns { title, words, head, rows, all } or none(...).
  function pairTables(id, name, words, make, { all = false } = {}) {
    const list = pairNames.map(k => [k, all || isOpen(k) ? make(k) : none(farWords(k))]), short = id.replace(/^tab-/, '');
    const inner = ([k, q]) => (q.none ? `<p class="none">${q.none}</p>` : `${q.words ? `<p class="words">${q.words}</p>` : ''}${table(q.head, q.rows, q.cls)}${saveTable(three ? `${k}_${short}` : short, q.all)}`);
    if (!three) return `<div class="tableblock rows" id="${id}"><h3>${list[0][1].title || name}</h3>${words ? `<p class="words">${words}</p>` : ''}${inner(list[0])}</div>`;
    return `<div class="tableblock rows" id="${id}"><h3>${name}</h3>${words ? `<p class="words">${words}</p>` : ''}${list.filter(([k]) => all || isOpen(k)).map(([k, q]) => `<div class="panel" id="${id}-${k}"><p class="panel-title">${pairBadges(k)} ${q.title || ''}</p>${inner([k, q])}</div>`).join('')}${farLine(id, all ? [] : pairNames.filter(k => !isOpen(k)))}</div>`;
  }
  // One table with all genomes and all pairs as columns.
  // rows = [{ group: html }, or { name, note, of(g), pair(p, k), closed: true }]. "closed" = also ask for pairs that are too different to align.
  function wideTable(id, title, words, rows, { caption = 'h3', first = 'Measure' } = {}) {
    const ofGenomes = rows.some(r => r.of), ofPairs = rows.some(r => r.pair), columns = (ofGenomes ? G.length : 0) + (ofPairs ? pairNames.length : 0);
    const td = (v, start) => `<td class="${v === undefined || v === null || v === '' ? 'empty' : ''}${start ? ' start' : ''}">${v ?? ''}</td>`;
    const html = rows.map(r => (r.group ? `<tr class="group"><th scope="rowgroup" colspan="${columns + 1}">${r.group}</th></tr>`
      : `<tr><th scope="row">${r.name}${r.note ? `<span class="note-of">${r.note}</span>` : ''}</th>${ofGenomes ? G.map(g => td(r.of?.(g))).join('') : ''}${ofPairs ? pairNames.map((k, i) => td(r.pair ? (r.closed || isOpen(k) ? r.pair(P(k), k) : '<span class="none">not given</span>') : undefined, i === 0 && ofGenomes)).join('') : ''}</tr>`)).join('');
    return `<div class="tableblock wide" id="${id}">${title ? `<${caption}>${title}</${caption}>` : ''}${words ? `<p class="words">${words}</p>` : ''}<div class="scroll"><table class="matrix"><thead><tr><th scope="col">${first}</th>${ofGenomes ? G.map(g => `<th scope="col" style="width:${Math.min(45, 74 / columns)}%">${badge(g.label)}</th>`).join('') : ''}${ofPairs ? pairNames.map((k, i) => `<th scope="col" style="width:${Math.min(45, 74 / columns)}%"${i === 0 && ofGenomes ? ' class="start"' : ''}>${pairBadges(k)}</th>`).join('') : ''}</tr></thead><tbody>${html}</tbody></table></div>${saveTable(id.replace(/^tab-/, ''))}</div>`;
  }

  // ----- building blocks: the pattern of a level -----
  const LEVEL = { ...Object.fromEntries(['size', 'kmers', 'synteny', 'landscape', 'events', 'letters', 'proteins'].map((id, i) => [id, `Level ${i + 1} of 7`])), reads: 'The reads', three: 'All three genomes' };
  const TITLE = { size: 'How big are they, and what are they made of?', kmers: 'How much sequence do they share?', synteny: 'Are the same pieces in the same order?', landscape: 'Where are the differences?', events: 'Which larger pieces are extra, missing or moved?', letters: 'Which bases changed, and into what?', proteins: 'What happens to the proteins?', reads: 'Do the reads agree?', three: 'Which genome is the odd one out?' };
  const SEE = {
    size: 'You see: the whole genome. You do not see: any single base.', kmers: 'You see: words of 21 bases. You do not see: where they are.',
    synteny: 'You see: blocks of the genomes, and their order. You do not see: single SNPs.', landscape: 'You see: from the whole genome down to one base.',
    events: 'You see: differences of 50 bases or more. You do not see: SNPs.', letters: 'You see: every SNP and every indel.',
    proteins: 'You see: predicted proteins. You do not see: their function.', reads: 'You see: how often each 21-mer of an assembly occurs in the reads.',
    three: results.three ? `You see: ${num(results.three.core)} bases that are aligned in all three genomes.` : 'You see: the three pairs together.',
  };
  // A text of the engine can speak about several pairs: "A and B: ... A and C, B and C: ...". Each part gets its own line, with badges.
  // voices: [[pairs or genomes, text], ...]. sameOnce: sentences that several pairs share are written one time, with all their badges.
  function voices(words) {
    const out = [];
    for (const row of String(words ?? '').replace(/^Each pair: /, '').split('\n')) {
      const marks = [...row.matchAll(/(^|[.?!] )([ABC](?: and [ABC])?(?:, [ABC](?: and [ABC])?)*): /g)].map(m => ({ from: m.index + m[1].length, to: m.index + m[0].length, who: m[2].split(', ').map(x => x.replace(' and ', '')) })).filter(m => m.who.every(x => [...x].every(l => labels.includes(l))));
      if (!marks.length || marks[0].from > 0) out.push(['', row.slice(0, marks[0]?.from).trim()]);
      marks.forEach((m, i) => out.push([m.who, row.slice(m.to, marks[i + 1]?.from).trim()]));
    }
    return out.filter(q => q[1]);
  }
  const sentences = t => t.split(/(?<=[.?!])(?<!\bal\.) (?=[A-Z0-9])/);
  function sameOnce(list) {
    const rest = list.map(([to, t]) => ({ to, s: sentences(t) })), done = [], join = q => done.push([q.to, q.s.join(' ')]);
    while (rest.length) {
      const q = rest.shift(); let n = 0, same = 0;
      while (q.to && rest[n]?.to && rest[n].s[0] === q.s[0]) n++;
      if (!n) { join(q); continue; }
      const group = [q, ...rest.splice(0, n)], to = group.flatMap(g => g.to);
      while (group.every(g => g.s.length > same && g.s[same] === q.s[same])) same++;
      join({ to: pairNames.every(k => to.includes(k)) ? '' : to, s: q.s.slice(0, same) });
      rest.unshift(...group.map(g => ({ to: g.to, s: g.s.slice(same) })).filter(g => g.s.length));
    }
    return done;
  }
  const say = out => (out.length === 1 && !out[0][0] ? esc(out[0][1]) : out.map(([to, t]) => `<span class="say${to.length > 1 ? ' many' : ''}">${to ? `<span class="pairs-of">${to.map(x => (x.length === 2 ? pairBadges(x) : badge(x))).join(' ')}</span> ` : ''}<span>${esc(t)}</span></span>`).join(' '));
  const speech = words => say(sameOnce(voices(words)));
  const seenList = seen => `<ul class="seen">${seen.map(q => `<li>${who(q.who)} <span>${esc(q.text)}</span></li>`).join('')}</ul>`;
  // The step box: why we ask, what we see, what it means, what is still open. All words come from the engine.
  function stepBox(id) {
    const step = conclusion.chain.find(q => q.id === id);
    if (!step) return '';
    // [name, class, text, letters, lines that are not full of text, width without text]
    const part = (name, cls, t) => { const list = sameOnce(voices(t)); return [name, cls, t && `<p>${speech(t)}</p>`, sumOf(list.map(q => q[1].length + 7 * q[0].length)), list.length * 1.2, 38]; };
    const parts = [part('Why we ask', 'because', step.because), ['What we see', 'see-now', step.seen.length && seenList(step.seen), sumOf(step.seen.map(q => q.text.length)), step.seen.length * 0.75, 42 + 25 * Math.max(...step.seen.map(q => q.who.length))],
      part('What it means', 'means', step.means), part('Still open', 'open', step.open)].filter(q => q[2]);
    // The columns: the smallest number of lines that all texts need if they stand next to each other (a letter is 7.5 units wide, the box 1,040)
    let columns = [], lines = 2;
    do columns = parts.map(([, , , letters, badges, edge]) => Math.max(140, edge + letters * 7.5 / Math.max(0.1, ++lines - badges))); while (sumOf(columns) > 1040 && lines < 400);
    return `<div class="step" style="--columns:${columns.map(v => `${Math.round(v)}fr`).join(' ')}">${parts.map(([name, cls, inner]) => `<div class="${cls}"><h3>${name}</h3>${inner}</div>`).join('')}</div>`;
  }
  // Each question of a level once, with the answers of all pairs. The same answer for all pairs is written one time.
  function answers(id) {
    const list = [];
    for (const k of pairNames) for (const x of QUESTIONS[id](facts(k))) {
      let q = list.find(o => o.q === x.q);
      if (!q) list.push(q = { q: x.q, sets: [] });
      const same = q.sets.find(o => o.a === x.a);
      if (same) same.pairs.push(k); else q.sets.push({ ...x, pairs: [k] });
    }
    const link = x => `<a class="see" href="#${x.at}">${x.see}</a>`;
    return `<dl class="answers">${list.map(({ q, sets }) => {
      const mores = [...new Set(sets.map(x => x.more).filter(Boolean))], having = m => sets.filter(x => x.more === m), links = [...new Map(sets.map(x => [x.at, x])).values()], single = sets.length === 1 && (sets[0].one || sets[0].pairs.length === pairNames.length || !three);
      if (single) return `<div><dt>${q}</dt><dd>${sets[0].a}${sets[0].more ? ` <span class="more">${sets[0].more}</span>` : ''} ${link(sets[0])}</dd></div>`;
      return `<div><dt>${q}</dt>${sets.map(x => `<dd class="of-pair"><span class="pairs-of">${x.pairs.map(pairBadges).join(' ')}</span><span>${x.a}${mores.length > 1 && x.more && having(x.more).length === 1 ? ` <span class="more">${x.more}</span>` : ''}</span></dd>`).join('')}<dd>${mores.filter(m => mores.length === 1 || having(m).length > 1).map(m => `<span class="more">${mores.length === 1 ? '' : `<span class="pairs-of">${having(m).flatMap(x => x.pairs).map(pairBadges).join(' ')}</span> `}${m}</span> `).join('')}${links.map(link).join(' ')}</dd></div>`;
    }).join('')}</dl>`;
  }
  // "More graphs and tables (n)": closed at the start, and drawn when it is opened. items = [['id of the graph', () => html], ...]
  // One function may give more than one graph: ['fig-a fig-b', () => html].
  const later = new Map();
  const more = (id, items) => {
    if (!items.length) return '';
    later.set(id, items);
    return `<details class="extra" data-more="${id}"><summary>More graphs and tables (${items.reduce((n, q) => n + q[0].split(' ').length, 0)})</summary><div></div></details>`;
  };
  // "Questions and answers (n)": closed at the start. html = the result of answers()
  const quiz = html => { const n = html.split('<dt>').length - 1; return n ? `<details class="extra quiz"><summary>Questions and answers (${n})</summary><div>${html}</div></details>` : ''; };
  const setting = name => `<li><b>${name} = ${SETTINGS[name].value}</b> (${{ published: 'published', tool: 'tool default', ours: 'our choice' }[SETTINGS[name].origin]}). ${esc(SETTINGS[name].why)}${SETTINGS[name].source ? ' ' + cite(SETTINGS[name].source) : ''}</li>`;
  // The values of 3GZ next to the output of the Linux commands (CHECKS in guide.js)
  const compareWith = linux => {
    const id = Object.keys(LINUX).find(name => LINUX[name] === linux), rows = id && CHECKS[id] ? CHECKS[id]({ results, D, events }) : [];
    return rows.length ? wideTable(`tab-check-${id}`, 'Check your own work', `Read this in the output of the commands, and compare it with 3GZ.${three && id !== 'three' ? ' The commands use genomes A and B. For another pair, write its letters.' : ''}`,
      rows.map(([name, why, of, pair]) => ({ name, note: why, of, pair: pair && ((p, k) => pair(p, k, { D, events })) })), { caption: 'h4', first: 'In the output' }) : '';
  };
  const method = (words, formulas, settings, linux, differs) => `<details class="method"><summary>Method, settings and Linux commands</summary><div>
    ${words.map(t => `<p>${t}</p>`).join('')}${formulas.length ? `<ul class="formula">${formulas.map(f => `<li>${f}</li>`).join('')}</ul>` : ''}
    ${settings.length ? `<h4>Settings</h4><ul>${settings.map(setting).join('')}</ul>` : ''}
    ${linux.length ? `<h4>Do it yourself in Linux</h4><pre>${linux.map(esc).join('\n')}</pre>${compareWith(linux)}` : ''}
    ${differs.length ? `<h4>Your number may differ, because</h4><ul>${differs.map(d => `<li>${d}</li>`).join('')}</ul>` : ''}</div></details>`;
  // Buttons for sequences: fastaButton('pieces', 'Save ...', () => [[name, letters], ...]). listenFasta(section) makes them work.
  const fastaFiles = new Map();
  const fastaButton = (name, words, records) => { fastaFiles.set(name, records); return `<button class="fasta" data-fasta="${name}">${words}</button>`; };
  const listenFasta = section => section.addEventListener('click', event => {
    const button = event.target.closest('[data-fasta]');
    if (!button) return;
    event.stopPropagation();                               // the row of this button must not open its place
    const link = document.createElement('a');
    link.href = URL.createObjectURL(new Blob([fastaText(fastaFiles.get(button.dataset.fasta)())], { type: 'text/plain' }));
    link.download = `${PROGRAM}_${button.dataset.fasta}.fasta`; document.body.append(link); link.click(); link.remove();
    setTimeout(() => URL.revokeObjectURL(link.href), 60000);
  });
  const download = (kind, words, k) => `<button class="save" data-download="${kind}" data-k="${k}">${words}</button>`;
  // One button for each pair: "Save all SNPs and indels (TSV):  A B   A C   B C"
  const downloads = (kind, words, ok = () => true) => { const list = pairNames.filter(ok); return list.length ? `<p class="downloads">${list.map(k => download(kind, `${words}${three ? ` of ${k[0]} and ${k[1]}` : ''} (TSV)`, k)).join('')}</p>` : ''; };
  // A whole level: key = the one or two important graphs, table = the table of all genomes and pairs, extra = items for "more"
  function section(id, { key = '', table: main = '', extra = [], method: how = '' }) {
    return `<section id="${id}"><header><p class="level">${LEVEL[id]} <span class="resolution">${SEE[id]}</span></p><h2>${TITLE[id]}</h2></header>${stepBox(id)}${key}${main}${quiz(answers(id))}${more(id, extra)}${how}</section>`;
  }

  // ----- small graphs for a narrow column, 340 units wide -----
  const small = (h, name, s, extra = '') => svg(340, h, name, s, extra);
  // Horizontal bars. items = [label, value, fill, own text, more SVG attributes]. max = the end of the scale: give the same one to all panels.
  function smallBars(name, items, left = 118, max = Math.max(1e-9, ...items.map(q => q[1]))) {
    return small(items.length * 30 + 4, name, items.map(([label, v, fill, words, extra], i) => { const y = i * 30 + 3, w = v ? Math.max(2, (340 - left - 100) * v / max) : 0; return text(left - 8, y + 16, label, 'end', 'tick') + rect(left, y, w, 22, fill, `${label}: ${words || num(v)}`, extra) + text(left + w + 6, y + 16, words || num(v), 'start', 'tick'); }).join(''));
  }
  // Columns side by side. rows = { value, mark?, fill, tip? }; ticks = [index, text]
  function smallColumns(name, rows, ticks, xTitle) {
    const max = Math.max(1, ...rows.map(r => Math.max(r.value, r.mark || 0))), w = 340 / rows.length, y = v => 104 - 92 * v / max, X = i => w * (i + 0.5);
    let s = rows.map((r, i) => (r.value ? rect(i * w + 0.4, Math.min(103, y(r.value)), Math.max(0.6, w - 0.8), Math.max(1, 104 - y(r.value)), r.fill) : '')).join('') + line(0, 104, 340, 104, COLOR.soft);
    if (rows[0].mark !== undefined) s += curve(rows.map((r, i) => [X(i), y(r.mark)]), COLOR.ink, 1.5, 'stroke-dasharray="4 3"');
    s += rows.map((r, i) => (r.tip ? rect(i * w, 10, w, 94, 'transparent', r.tip) : '')).join('');
    return small(142, name, s + ticks.map(([i, t]) => (X(i) > 320 ? text(340, 119, t, 'end', 'tick') : text(Math.max(8, X(i)), 119, t, 'middle', 'tick'))).join('') + text(170, 138, xTitle, 'middle', 'tick'));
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

  // The numbers that explain.js needs for the questions and answers of one pair
  const closed = k => [
    { q: 'Why is this level closed for this pair?', a: tooFar(k), more: `3GZ needs an ANI of ${LIMITS.minAni.value}% or more, and ${100 * LIMITS.minAf.value}% or more of one genome must align.`, at: 'fig-dotplot', see: 'Graph: dot plot' },
    { q: 'What can I use for this pair?', a: P(k).copies ? 'Remove the second copy of the sequence from the file, and start 3GZ again.' : `The proteins. ${P(k).aai === null ? 'But we found no matching proteins.' : `Their mean identity (AAI) is ${strong(identityText(P(k).aai))}, from ${many(P(k).proteinPairs, 'pair')}.`} The words of 21 bases (level 2) and the composition (level 1) work for every pair, too.`, more: '', at: 'fig-proteins', see: 'Level 7: proteins' },
    { q: 'Which genomes can I compare base by base?', a: `Genomes of the same species, or of close species. Their ANI is usually above ${LIMITS.lettersAni.value}%.`, more: `Between ${LIMITS.minAni.value}% and ${LIMITS.lettersAni.value}% 3GZ gives a list, with a warning.`, at: 'about', see: 'Limits and sources' }];
  const facts = k => ({ G, three, results, pairNames, p: P(k), a: P(k).first, b: P(k).second, detail: D(k), known: () => known(k), genome, place: cell, skew, genes, silent: () => silent(k), families, genesIn, oddOne, snpRate, rateText, mobile: l => mobile(l, k), gcText, spread: () => spread(k), gaps: () => gaps(k), blocks: () => blocks(k), partners: () => partners(k), topWindows: () => topWindows(k),
    longestGap: () => longestGap(k), pieces: () => pieces(k), clumps: () => clumps(k), changes: () => changes(k), sameProteins: () => sameProteins(k), classes: () => classes(k), changedGenes: () => changedGenes(k), inside: () => inside(k), alone: side => alone(side, k), closed: () => closed(k) });

  return { results, detail, G, labels, pairNames, three, genome, seqOf, orfsOf, P, D, isOpen, openPairs, conclusion, badge, pairBadges, who, shortName,
    once, skew, genes, contigs, tetra, silent, spread, gaps, blocks, indelsOf, partners, masks, trio, families, genesIn, geneNames, gcOf, atGap, known, gapRows, changes, changedGenes, inside, alone, sameProteins, classes, windowPlace, topWindows, snpRate, rateText, gcText,
    span, xOf, where, cell, strandSign, across, goTo, goFrom, goMark, clickable, lens, placeTicks, binPlace, effectWords, TYPE_WORDS, zoneWords, cite, farWords,
    events, search, elsewhere, mobile, pieces, clumps, KINDS, kindFill, density, track, rateTip, highest, poissonRows,
    toggle, explain, table, saveTable, full, figure, noGraph, tableBlock, panel, none, together, forEqual, pairTables, wideTable,
    voices, sentences, sameOnce, say, speech, answers, later, more, fastaButton, listenFasta, method, download, downloads, section, small, smallBars, smallColumns, noTrio, oddOne, facts };
}
