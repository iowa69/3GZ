// proteins.js - level 7: the predicted proteins, their partners, and what the differences do to them.
PARTS.proteins = R => {
  const { three, pairNames, openPairs, genome, orfsOf, P, D, isOpen, badge, pairBadges, inside, alone, changes, changedGenes, xOf, where, cell, strandSign, binPlace, goTo, goMark, effectWords, TYPE_WORDS, zoneWords, amino, cite,
    figure, panel, none, together, pairTables, wideTable, method, section, small } = R;

  // Identity of the protein pairs: small panels with the same axis, bars as a part of all pairs
  const keyFigure = () => {
    const BINS = 24, from = i => 52 + 2 * i, bin = q => (q.identity === 100 ? BINS : Math.max(0, Math.min(BINS - 1, Math.floor((q.identity - 52) / 2)))), counts = Object.fromEntries(pairNames.map(k => { const c = new Array(BINS + 1).fill(0); for (const q of D(k).proteins) c[bin(q)]++; return [k, c]; }));
    const name = i => (i === BINS ? 'exactly 100%' : i === 0 ? 'below 54%' : `${from(i)}% to ${from(i) + 2}%`), H = 168, base = 140, L = 34, w = (340 - L) / (BINS + 1);
    return together('fig-proteins', { name: `Identity of the proteins: ${listOf(pairNames.map(k => `the mean (AAI) is ${P(k).aai === null ? 'not available' : identityText(P(k).aai)} for ${k[0]} and ${k[1]}`))}`, key: 'proteins', side: true, all: true, words: 'The height is the part of all protein pairs, in percent. All panels have the same scale. The grey bar on the right is the pairs that are exactly the same.' }, k => {
      const p = P(k), c = counts[k], n = p.proteinPairs;
      if (!n) return none(p.proteinsA + p.proteinsB ? 'We found no pair of matching proteins.' : 'We found no predicted proteins.');
      let s = '';
      for (const t of [0, 25, 50, 75, 100]) s += line(L, base - 1.25 * t, 340, base - 1.25 * t) + text(L - 5, base - 1.25 * t + 5, `${t}`, 'end', 'tick');
      c.forEach((v, i) => { const h = 125 * v / n; if (v) s += rect(L + i * w + 0.5, base - Math.max(1.5, h), w - 1, Math.max(1.5, h), i === BINS ? COLOR.same : COLOR.diff); s += rect(L + i * w, 12, w, base - 12, 'transparent', `${many(v, 'pair')}: ${name(i)}`); });
      if (c[BINS]) s += text(338, Math.max(24, base - 125 * c[BINS] / n - 5), pct(c[BINS] / n, 1), 'end', 'halo');
      s += line(L, base, 340, base, COLOR.soft, 1.5) + [60, 70, 80, 90, 100].map(t => text(t === 100 ? 340 : L + (t - 52) / 2 * w, base + 18, t + '%', t === 100 ? 'end' : 'middle', 'tick')).join('');
      return panel(`${many(n, 'protein pair')}, ${num(p.proteinsIdentical)} exactly the same`, '', small(H, `Identity of the protein pairs of ${k[0]} and ${k[1]}`, s), '', [['Identity', 'Protein pairs', 'Part'], c.map((v, i) => [name(i), num(v), pct(v / n, 1)]).filter((q, i) => c[i])]);
    });
  };
  const proteinTable = () => {
    const row = (name, of, pair, note, closed = true) => ({ name, of, pair, note, closed }), all = p => p.snps + p.ins + p.del, e = i => p => num(p.byEffect[i]);
    return wideTable('tab-proteins', 'The proteins in numbers', '', [row('Predicted proteins', g => num(g.orfs)), row('Mean amino acid identity (AAI)', undefined, p => (p.aai === null ? 'not available' : identityText(p.aai))), row('Protein pairs', undefined, p => num(p.proteinPairs), 'reciprocal best hits'),
      row('Pairs that are exactly the same', undefined, p => `${num(p.proteinsIdentical)}<br>(${p.proteinPairs ? pct(p.proteinsIdentical / p.proteinPairs, 1) : '0%'})`), row('Without a partner, first genome', undefined, (p, k) => num(alone(0, k).list.length)), row('Without a partner, second genome', undefined, (p, k) => num(alone(1, k).list.length)),
      row('Synonymous SNPs', undefined, e(1), 'the protein stays the same', false), row('Missense SNPs', undefined, e(2), 'another amino acid', false), row('New stop codons', undefined, e(3), '', false), row('Lost stop codons', undefined, e(4), '', false), row('Frameshifts', undefined, e(6), '', false),
      row('Differences outside of predicted proteins', undefined, p => (all(p) ? `${num(p.byEffect[0])}<br>(${pct(p.byEffect[0] / all(p), 1)})` : '0'), '', false)]);
  };

  // ----- more -----
  function trackFigure(k) {
    const p = P(k), d = D(k), a = p.first;
    if (!d.proteins.length) return none('There is no pair of matching proteins.');
    const orfs = orfsOf(a), centre = o => xOf(a, (o.start + o.end) / 2, 910, 74), low = Math.floor(Math.min(100, d.proteins.reduce((m, q) => Math.min(m, q.identity), 100)) / 10) * 10, y0 = Math.min(90, low), Y = v => 26 + 200 * (1 - (v - y0) / (100 - y0));
    let s = '', dots = '', bars = '';
    for (let t = y0; t <= 100; t += y0 < 60 ? 10 : 5) s += line(74, Y(t), 984, Y(t)) + text(66, Y(t) + 5, t + '%', 'end', 'tick');
    for (const q of d.proteins) dots += `M${centre(orfs[q.a]).toFixed(1)} ${Y(q.identity).toFixed(1)}h0`;
    for (const o of alone(0, k).list) bars += `M${centre(o).toFixed(1)} 246v26`;
    s += `<path d="${dots}" stroke="${COLOR.diff}" stroke-opacity=".5" stroke-width="5" stroke-linecap="round"/><path d="${bars}" stroke="${COLOR[a]}" stroke-width="1.6"/>`;
    // hover text for 70 equal parts of the genome
    const parts = 70, sum = Array.from({ length: parts }, () => ({ n: 0, id: 0, alone: 0 })), part = o => Math.max(0, Math.min(parts - 1, Math.floor((centre(o) - 74) / 910 * parts)));
    for (const q of d.proteins) { const c = sum[part(orfs[q.a])]; c.n++; c.id += q.identity; }
    for (const o of alone(0, k).list) sum[part(o)].alone++;
    sum.forEach((c, i) => { s += rect(74 + i * 13, 20, 13, 254, 'transparent', `From ${binPlace(a, i, parts)}: ${many(c.n, 'pair')}${c.n ? `, mean identity ${identityText(c.id / c.n)}` : ''}, ${many(c.alone, 'gene')} without a partner`); });
    s += text(66, 264, 'no partner', 'end', 'tick') + text(74, 17, 'Identity of the protein pair', 'start', 'axis') + niceTicks(genome(a).length, 8).filter(t => t < genome(a).length * 0.985).map(t => text(xOf(a, t + 1, 910, 74), 292, t ? bp(t) : '1', 'middle', 'tick')).join('') + text(529, 316, `Position in genome ${a}`, 'middle', 'axis');
    const least = sum.map((c, i) => [c, i]).sort((u, v) => v[0].alone - u[0].alone || u[1] - v[1])[0];
    return panel(`Protein identity along genome ${a}: ${many(alone(0, k).list.length, 'predicted protein')} ${alone(0, k).list.length === 1 ? 'has' : 'have'} no partner in genome ${p.second}`, `Each dot is one pair of proteins, and each line at the bottom is a gene without a partner.${least[0].alone > 1 ? ` The part with most of them (${num(least[0].alone)}) begins near base ${esc(binPlace(a, least[1], parts))}.` : ''}`, svg(1000, 322, `Identity of the protein pairs along genome ${a}`, s), 'track');
  }
  function effectFigure(k) {
    const p = P(k), all = p.snps + p.ins + p.del, e = p.byEffect;
    if (!all) return none('There is no SNP and no indel. So no predicted protein has changed.');
    const names = EFFECT.map(label => cap(label.replace('outside ORFs', 'outside predicted proteins'))), rows = names.map((label, i) => ({ label, value: e[i], fill: i === 0 || i === 1 ? COLOR.same : i === 9 ? '#8F9BAE' : COLOR.diff, tip: `${label}: ${num(e[i])}` }));
    return panel(`Effects of ${many(all, 'difference')} on the predicted proteins of ${p.first}: ${num(e[1])} synonymous, ${num(e[2])} missense, ${num(e[3] + e[6] + e[8])} that may break a gene`, 'Grey bars do not change a protein. Plum bars change a protein, or may change it.', rowChart({ items: rows, label: 'Effects on proteins', total: all }), 'effects', [['Effect', 'Differences', 'Part of all'], rows.map(r => [r.label, num(r.value), pct(r.value / all, 1)])]);
  }
  function insideFigure(k) {
    const p = P(k), q = inside(k);
    if (!p.snps || !q.inBases || !q.outBases) return none(p.snps ? 'All aligned bases are on one side only: inside genes, or outside of genes.' : 'There is no SNP.');
    const digits = q.digits;
    return panel(`SNPs per 1,000 aligned bases: ${fix(q.inRate, digits)} inside predicted genes, ${fix(q.outRate, digits)} outside${q.clear ? '' : ' (no clear difference)'}`, `The difference is ${fix(Math.abs(q.inRate - q.outRate), digits + 1)}, and its standard error is ${fix(q.error, digits + 1)}. ${!q.clear ? 'So chance and clusters of SNPs can explain it.' : q.inRate < q.outRate ? 'A lower value inside genes is expected, because many changes in a gene are harmful.' : 'Often this value is lower inside genes. Here it is not. The part outside also has RNA genes, promoters and genes with fewer than 100 amino acids, and they can change slowly, too.'}`, rowChart({ items: [['Inside predicted genes', q.inRate, q.inSnps, q.inBases, COLOR.diff], ['Outside', q.outRate, q.outSnps, q.outBases, '#8F9BAE']].map(([label, value, snps, bases, fill]) => ({ label, value, snps, bases, fill, tip: `${label}: ${many(snps, 'SNP')} in ${num(bases)} aligned bases` })), label: 'SNP rate inside and outside of genes', show: r => fix(r.value, digits) }), 'inside',
      [['Place', 'SNPs', 'Aligned bases', 'SNPs per 1,000 bases'], [['Inside predicted genes', num(q.inSnps), num(q.inBases), fix(q.inRate, 4)], ['Outside', num(q.outSnps), num(q.outBases), fix(q.outRate, 4)]]]);
  }
  const geneHead = ['Protein', 'Position', 'Strand', 'Length (amino acids)', 'SNPs', 'Missense', 'Synonymous', 'Indels', 'Changes per 1,000 bases', 'Identity of the pair'];
  const changedTables = () => pairTables('tab-changed', 'Genes with most changes for their length', 'We divide the number of SNPs and indels by the length of the gene. The genes are the predicted genes of the first genome. Click a row to see the gene in level 4.', k => {
    const list = changedGenes(k), partner = new Map(D(k).proteins.map(q => [q.a, q])), a = k[0];
    if (!list.length) return none('No predicted gene has a SNP or an indel.');
    const cells = (g, place) => [num(g.i + 1), place(a, g.start), strandSign(g.strand), num(g.length / 3 - 1), num(g.snps), num(g.missense), num(g.silent), num(g.indels), fix(g.rate, 1), partner.has(g.i) ? identityText(partner.get(g.i).identity) : 'no partner'];
    return { title: list.length > 10 ? `10 of ${num(list.length)} genes with a difference` : `${allOf(list.length, 'gene')} with a difference`, head: geneHead, rows: list.slice(0, 10).map(g => ({ go: goTo(k, g.start + (g.length >> 1)), cells: cells(g, cell) })), all: { head: geneHead, count: list.length, rows: () => list.map(g => cells(g, where)) } };
  });
  const brokenTables = () => pairTables('tab-broken', 'Genes that may be broken or changed at the end', 'These are genes of the first genome of the pair, in the order of the genome. A gene that is broken in the first genome is not in this list. A change near the end of a gene often does less harm. A stop codon near the start can also mean that the real gene begins later.', k => {
    const p = P(k), a = k[0], orfs = orfsOf(a), broken = [...changes(k).broken].sort((u, v) => u.a - v.a || u.type - v.type);
    if (!broken.length) return none('There is no new stop codon, no lost stop codon, no frameshift, and no deletion that cuts a gene.');
    const place = (v, o) => { const n = Math.floor((o.strand ? o.end - 1 - v.a : v.a - o.start) / 3) + 1, all = (o.end - o.start) / 3; return v.a < o.start || v.a >= o.end ? 'before the gene' : `codon ${num(n)} of ${num(all)} (${pct(n / all, 0)})`; };
    const cells = (v, where2) => [where2(a, v.a), EFFECT[v.effect], v.type === SNP ? `${BASES[v.ref]} to ${BASES[v.alt]} (${amino(v.aaFrom)} to ${amino(v.aaTo)})` : `${TYPE_WORDS[v.type]} of ${many(v.length, 'base')}`, `${num(v.orf + 1)} (${num((orfs[v.orf].end - orfs[v.orf].start) / 3 - 1)} amino acids)`, place(v, orfs[v.orf]), zoneWords(v.zone)];
    const head = ['Position', 'Effect', 'Difference', 'Protein', 'Place in the gene', 'Zone'];
    return { title: `${listOf([[3, 'new stop codon'], [4, 'lost stop codon'], [6, 'frameshift'], [8, 'deletion that cuts a gene', 'deletions that cut a gene']].filter(q => p.byEffect[q[0]]).map(([i, one, more]) => many(p.byEffect[i], one, more)))}${broken.length > 10 ? `. The first 10 of ${num(broken.length)}` : ''}`, head,
      rows: broken.slice(0, 10).map(v => ({ go: goTo(k, v.a), cells: cells(v, cell) })), all: { head, count: broken.length, rows: () => broken.map(v => cells(v, where)) } };
  });
  const aloneTables = () => pairTables('tab-alone', 'Proteins without a partner', 'The longest ones of each genome. The last two columns help you to find the reason.', k => {
    const both = [alone(0, k), alone(1, k)], count = both[0].list.length + both[1].list.length, head = ['Genome', 'Protein', 'Position', 'Strand', 'Length (amino acids)', 'Aligned part of the gene', 'What this means'];
    if (!count) return none(P(k).proteinPairs ? 'There are none. Every predicted protein has a partner in the other genome.' : 'There are no predicted proteins.');
    const cells = (side, o, place, mark) => [mark(k[side]), num(o.i + 1), place(k[side], o.start), strandSign(o.strand), num(o.aa), pct(o.aligned, 0), o.aligned < 0.5 ? 'DNA missing or very different' : 'DNA is there: gene broken, shorter or predicted in another way'];
    return { title: `${num(both[0].list.length)} in genome ${k[0]}, ${num(both[1].list.length)} in genome ${k[1]}`, head, rows: both.flatMap((q, side) => q.list.slice(0, 5).map(o => ({ go: goTo(k, side ? undefined : o.start), cells: cells(side, o, cell, badge) }))), all: { head, count, rows: () => both.flatMap((q, side) => q.list.map(o => cells(side, o, where, l => l))) } };
  }, { all: true });
  const how = () => method([`An ORF starts at ATG, GTG or TTG and ends at a stop codon (genetic code 11). Longer ORFs win. For each protein we take at most 4 candidates: those with most shared words of 4 amino acids. We align them (Smith-Waterman, BLOSUM62, gap costs 11 and 1). A pair is kept if each protein is the best hit of the other one.`,
    `${LIMITS.genusAai.text} ${cite('riesco2024')}. SNPs in one codon are read together. If a codon has an N, its effect is unknown.`, `We do not calculate dN/dS. For closely related genomes this ratio depends on the time since they separated, so it can mislead (${cite('rocha2006')}). We only compare the part of synonymous SNPs with the part that random changes would give.`],
    ['AAI = mean identity of all pairs', 'identity of a pair = identical amino acids / alignment columns', 'part of synonymous SNPs = synonymous / (synonymous + missense + stop gained + stop lost)',
      `Synonymous part by chance: we try all 9 single changes of each codon in all predicted genes of the first genome, and count the changes that keep the amino acid. This follows the idea of ${cite('nei1986')}`, 'Changes per 1,000 bases of a gene = 1,000 x (SNPs + indels) / length of the gene', 'Inside against outside of genes: the difference is clear if it is larger than 2 standard errors. Standard error = 1,000 x square root of (index of dispersion x (SNPs inside / bases inside^2 + SNPs outside / bases outside^2)). The index is the one of level 4, but at least 1'], ['minOrf', 'orfOverlap', 'protCandidates', 'protGapOpen', 'protGapExtend', 'protIdentity', 'protCoverage', 'protBand'], LINUX.proteins,
    ['other tools use Prodigal genes and BLAST or DIAMOND. The AAI can differ by one or two points for distant genomes', 'a different gene prediction changes the number of genes without a partner']);
  const few = () => pairNames.filter(k => P(k).proteinShare < 0.25 && P(k).proteinsA + P(k).proteinsB).map(k => `<div class="note"><p>${pairBadges(k)} Less than 25% of the proteins have a partner. The AAI describes only a small part of these genomes.</p></div>`).join('');

  return { draw: () => section('proteins', { key: few() + keyFigure(), table: proteinTable(),
    extra: [['fig-track', () => together('fig-track', { name: 'Protein identity along the genome', all: true, words: 'Each dot is one pair of proteins. Each line at the bottom is a gene without a partner. The horizontal axis is the first genome of the pair.' }, trackFigure)], ['tab-alone', aloneTables]]
      .concat(openPairs.length ? [['fig-effects', () => together('fig-effects', { name: 'Effects of the differences on the predicted proteins', words: 'Grey bars do not change a protein. Plum bars change a protein, or may change it. Each panel has its own scale.' }, effectFigure)],
        ['fig-inside', () => together('fig-inside', { name: 'SNPs inside and outside of genes', words: 'SNPs per 1,000 aligned bases. Each panel has its own scale.' }, insideFigure)], ['tab-changed', changedTables], ['tab-broken', brokenTables]] : []), method: how() }) };
};
