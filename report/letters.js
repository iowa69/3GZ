// letters.js - level 6: every SNP and every indel, by kind, codon position, reading frame and certainty.
PARTS.letters = R => {
  const { three, pairNames, openPairs, seqOf, P, D, pairBadges, changes, classes, snpRate, rateText, where, cell, goTo, effectWords, TYPE_WORDS, zoneWords, amino, cite,
    figure, panel, none, together, pairTables, wideTable, downloads, method, section, small, smallShares } = R;
  const SHADES = ['#F7E3EC', '#E2A9C3', '#C25E8B', '#8B0F50'], noSnp = k => `There is no SNP between ${k[0]} and ${k[1]}.`;

  // The table "base in one genome, base in the other genome", small, one for each pair
  const keyFigure = () => together('fig-matrix', { name: `SNPs by type of change: ${openPairs.length ? listOf(openPairs.map(k => `${num(P(k).snps)} between ${k[0]} and ${k[1]}`)) : 'no pair can be compared'}`, key: 'matrix', side: true, words: 'The row is the base in the first genome, and the column is the base in the second genome. A thick frame marks a transition. The darkest field has the most SNPs of this pair, so compare the numbers and not the colours of two panels.' }, k => {
    const p = P(k), max = Math.max(1, ...p.snpsByChange), size = 62, L = 62, total = p.snps;
    if (!total) return none(`${noSnp(k)} We compared ${num(p.matches)} bases, one by one.`);
    let s = text(L + 2 * size, 14, `Genome ${k[1]}`, 'middle', 'tick') + `<text transform="translate(12 ${42 + 2 * size}) rotate(-90)" text-anchor="middle" class="tick">Genome ${k[0]}</text>`;
    for (let r = 0; r < 4; r++) {
      s += text(L - 14, 42 + r * size + size / 2 + 6, 'ACGT'[r], 'end', 'value') + text(L + r * size + size / 2, 34, 'ACGT'[r], 'middle', 'value');
      for (let c = 0; c < 4; c++) {
        const v = p.snpsByChange[r * 4 + c], x = L + c * size, y = 42 + r * size, part = v / max, transition = (r + c) % 2 === 0;
        if (r === c) { s += rect(x + 1, y + 1, size - 2, size - 2, '#F3F5F8') + text(x + size / 2, y + size / 2 + 5, 'same', 'middle', 'tick'); continue; }
        s += rect(x + 1.5, y + 1.5, size - 3, size - 3, v ? SHADES[Math.min(3, Math.floor(part * 3.999))] : '#fff', `Base ${'ACGT'[r]} in genome ${k[0]}, base ${'ACGT'[c]} in genome ${k[1]}: ${many(v, 'SNP')} (${transition ? 'transition' : 'transversion'})`, transition ? `stroke="${COLOR.ink}" stroke-width="3"` : `stroke="${COLOR.line}"`);
        s += `<text x="${x + size / 2}" y="${y + size / 2 + 5}" text-anchor="middle" class="value" style="fill:${part >= 0.5 ? '#fff' : COLOR.ink}" pointer-events="none">${num(v)}</text>`;
      }
    }
    s += text(L, 42 + 4 * size + 22, `Transitions: ${num(p.transitions)}, transversions: ${num(p.transversions)}`, 'start', 'tick') + text(L, 42 + 4 * size + 42, `Ts/Tv ratio: ${p.transversions ? fix(p.transitions / p.transversions) : 'not available'}`, 'start', 'value');
    return panel(many(total, 'SNP'), '', small(340, `SNPs between ${k[0]} and ${k[1]} by type of change`, s), '', [['Base in the first genome', 'to A', 'to C', 'to G', 'to T'], [0, 1, 2, 3].map(r => ['ACGT'[r], ...[0, 1, 2, 3].map(c => (r === c ? '-' : num(p.snpsByChange[r * 4 + c])))])]);
  });
  const lettersTable = () => {
    const row = (name, pair, note) => ({ name, pair, note }), sure = k => D(k).variants.filter(v => !v.zone).length, codon = i => (p, k) => { const c = changes(k).codon; return sumOf(c) ? `${num(c[i])} (${pct(c[i] / sumOf(c), 1)})` : '-'; }, frame = place => (p, k) => { const [keep, shift] = changes(k).frame[place]; return keep + shift ? `${num(keep)} of ${num(keep + shift)}` : '-'; };
    return wideTable('tab-letters', 'SNPs and indels in numbers', '', [row('SNPs', p => num(p.snps)), row('SNPs per 1,000 aligned bases', p => rateText(snpRate(p))), row('Transitions', p => num(p.transitions)), row('Transversions', p => num(p.transversions)), row('Ts/Tv ratio', p => (p.transversions ? fix(p.transitions / p.transversions) : 'not available')),
      row('Insertions', p => `${num(p.ins)}<br>(${many(p.insBases, 'base')})`, 'extra bases in the second genome'), row('Deletions', p => `${num(p.del)}<br>(${many(p.delBases, 'base')})`, 'extra bases in the first genome'),
      row('SNPs at codon position 1', codon(0)), row('SNPs at codon position 2', codon(1)), row('SNPs at codon position 3', codon(2)), row('Indels in genes that keep the reading frame', frame('inside')), row('Differences in a clear place', (p, k) => (D(k).variants.length ? `${num(sure(k))} of ${num(D(k).variants.length)}` : '-'), 'no repeat, contig end, homopolymer or cluster')]);
  };

  // ----- more -----
  // The first differences of each pair. The file has all of them.
  const callTables = () => pairTables('tab-calls', 'The list of SNPs and indels', 'The first differences along the genome. Click a row to see it in level 4. The files below have all of them.', k => {
    const p = P(k), list = D(k).variants, [a, b] = k;
    if (!list.length) return none(`No SNPs and no indels. We compared ${num(p.matches)} bases, one by one.`);
    const read = ['readA', 'readB'].some(q => list[0][q]), cut = q => (q.length > 14 ? `${q.slice(0, 12)}... (${num(q.length)})` : q);
    return { title: list.length > 10 ? `The first 10 of ${num(list.length)}` : allOf(list.length, 'difference'), head: [`Position in ${a}`, 'Type', a, b, `Position in ${b}`, 'Effect on the protein', 'Zone'].concat(read ? ['Reads'] : []),
      rows: list.slice(0, 10).map(v => {
        const [ref, alt] = variantAlleles(v, seqOf(a), seqOf(b), D(k).blocks[v.block].strand);
        return { go: goTo(k, v.a), cells: [cell(a, v.a), TYPE_WORDS[v.type], `<code>${cut(ref)}</code>`, `<code>${cut(alt)}</code>`, cell(b, v.b), effectWords(v) + (v.type === SNP && v.orf >= 0 ? ` (${amino(v.aaFrom)} to ${amino(v.aaTo)})` : ''), zoneWords(v.zone)].concat(read ? [[['readA', a], ['readB', b]].filter(([q]) => v[q]).map(([q, l]) => `${l}: ${VERDICT[v[q]]}`).join('; ')] : []) };
      }) };
  });
  // Counts in the bars. The rate depends on the base composition of the genome, so it stands only in the table.
  function classesFigure(k) {
    const p = P(k), name = q => `${q.from} to ${q.to}`;
    if (!p.snps) return none(noSnp(k));
    const list = classes(k), best = [...list].sort((u, v) => v.count - u.count)[0];
    return panel(`most SNPs: ${name(best)}, with ${num(best.count)} of ${num(p.snps)}`, '', rowChart({ items: list.map(q => ({ label: name(q), value: q.count, fill: q.transition ? COLOR.diff : '#C25E8B', tip: `${name(q)}: ${many(q.count, 'SNP')} at ${num(q.sites)} aligned ${q.from} pairs` })), labelWidth: 170, label: 'SNPs in six classes', total: p.snps }), 'classes',
      [['Class', 'Type', 'SNPs', 'Part of all SNPs', `Aligned pairs of this type in ${k[0]}`, 'SNPs per 1,000 pairs'], list.map(q => [name(q), q.transition ? 'transition' : 'transversion', num(q.count), pct(q.count / p.snps, 1), num(q.sites), fix(q.rate, 4)])]);
  }
  function codonFigure(k) {
    const c = changes(k).codon, sum = sumOf(c), p = P(k);
    if (!sum) return none('No SNP is inside a predicted gene.');
    const names = ['First position', 'Second position', 'Third position'];
    return panel(`Position in the codon: ${pct(c[2] / sum, 1)} of ${many(sum, 'SNP')} in predicted genes ${sum === 1 ? 'is' : 'are'} at the third position`, `Without selection, each position would have about one third of the SNPs. These are the genes of genome ${p.first}.`,
      rowChart({ items: names.map((label, i) => ({ label, value: c[i], fill: i === 2 ? COLOR.same : COLOR.diff, tip: `${label}: ${many(c[i], 'SNP')}` })), label: 'SNPs by position in the codon', total: sum }), 'codon', [['Position in the codon', 'SNPs', 'Part', 'Expected without selection'], names.map((n, i) => [n, num(c[i]), pct(c[i] / sum, 1), '33.3%'])]);
  }
  function indelFigure(k) {
    const p = P(k), N = 30, W = 1000, H = 372, mid = 160, ins = n => p.indelLengths['+' + n] || 0, del = n => p.indelLengths['-' + n] || 0, lengths = Array.from({ length: N }, (_, i) => i + 1);
    if (!(p.ins + p.del)) return none('There is no insertion and no deletion.');
    const longer = sign => Object.entries(p.indelLengths).filter(([k]) => k[0] === sign && Number(k.slice(1)) > N).reduce((q, [, v]) => q + v, 0), high = Math.max(1, ...lengths.map(ins), ...lengths.map(del), longer('+'), longer('-'));
    let t = '';
    const ones = ins(1) + del(1);
    [...lengths, 0].forEach((n, i) => {
      const x = 60 + i * 30, up = n ? ins(n) : longer('+'), down = n ? del(n) : longer('-'), h = v => (v ? Math.max(2, 118 * v / high) : 0), name = n ? many(n, 'base') : `more than ${N} bases`;
      t += rect(x, mid - h(up), 26, h(up), fillOf(p.second)) + rect(x, mid + 26, 26, h(down), fillOf(p.first)) + rect(x, 20, 28, 290, 'transparent', `${name}: ${many(up, 'insertion')}, ${many(down, 'deletion')}`);
      t += text(x + 13, mid + 19, n || '>30', 'middle', n % 3 === 0 && n ? 'tick strong' : 'tick');
      if (up && (up === high || n === 1 || !n)) t += text(x + 13, mid - h(up) - 5, num(up), 'middle', 'tick');
      if (down && (down === high || n === 1 || !n)) t += text(x + 13, mid + 42 + h(down), num(down), 'middle', 'tick');
    });
    t += text(60, 16, `Extra bases in ${p.second} (${many(p.ins, 'insertion')}, ${many(p.insBases, 'base')})`, 'start', 'axis') + text(60, H - 6, `Extra bases in ${p.first} (${many(p.del, 'deletion')}, ${many(p.delBases, 'base')}). Bold lengths keep the reading frame.`, 'start', 'axis');
    return panel(`${many(p.ins + p.del, 'indel')} by length: ${num(ones)} (${pct(ones / (p.ins + p.del), 1)}) ${ones === 1 ? 'has' : 'have'} one base only`, 'Bars above the line are insertions, and bars below the line are deletions. The numbers in the middle are the length in bases.', svg(W, H, 'Indels by length', t), 'indels',
      [['Length (bases)', `Insertions (extra in ${p.second})`, `Deletions (extra in ${p.first})`], [...lengths.filter(n => ins(n) + del(n)).map(n => [n, num(ins(n)), num(del(n))]), ['more than 30', num(longer('+')), num(longer('-'))]]]);
  }
  function readingFigure(k) {
    const f = changes(k).frame, rows = [['Inside predicted genes', f.inside], ['Between genes', f.outside]], all = sumOf(f.inside) + sumOf(f.outside);
    if (!all) return none('There is no indel to test.');
    let s = '';
    rows.forEach(([name, [keep, shift]], i) => {
      const y = 8 + i * 62, sum = keep + shift, w = sum ? 560 * keep / sum : 0;
      s += text(238, y + 26, name, 'end', 'value');
      if (!sum) { s += text(250, y + 26, 'no indel', 'start', 'value'); return; }
      s += rect(250, y, w, 40, COLOR.same, `${name}: ${many(keep, 'indel')} with a length of 3, 6, 9 ... bases`) + rect(250 + w + (keep && shift ? 2 : 0), y, 560 - w - (keep && shift ? 2 : 0), 40, COLOR.diff, `${name}: ${many(shift, 'indel')} with another length`);
      s += text(822, y + 26, `${pct(keep / sum, 1)} of ${num(sum)}`, 'start', 'value');
    });
    s += line(250 + 560 / 3, 0, 250 + 560 / 3, 116, COLOR.ink, 1.5, 'stroke-dasharray="5 4"') + text(250 + 560 / 3, 136, 'if all lengths were equally frequent: one third', 'middle', 'tick');
    const inside2 = sumOf(f.inside), out = sumOf(f.outside);
    return panel(`Reading frame: ${inside2 ? `${pct(f.inside[0] / inside2, 1)} of the indels in genes keep it` : 'no indel is completely inside a gene'}${out ? `, between genes ${pct(f.outside[0] / out, 1)} have such a length` : ''}`, '<span class="key"><i style="background:' + COLOR.same + '"></i>length 3, 6, 9 ... (keeps the frame)</span><span class="key"><i style="background:' + COLOR.diff + '"></i>other length (shifts the frame)</span>',
      svg(1000, 146, 'Indels that keep the reading frame', s), 'reading', [['Place', 'Length 3, 6, 9 ...', 'Other length', 'Part with 3, 6, 9 ...'], rows.map(([n, [k, o]]) => [n, num(k), num(o), k + o ? pct(k / (k + o), 1) : '-'])]);
  }
  function zoneFigure(k) {
    const d = D(k), zones = {}, all = d.variants.length;
    for (const v of d.variants) for (const z of zoneText(v.zone).split(',')) { zones[z] = zones[z] || [0, 0]; zones[z][v.type === SNP ? 0 : 1]++; }
    const zoneName = { clear: 'Clear: no warning', repeat: 'In a repeat', contig_end: 'Near a contig end', homopolymer: 'Indel in a homopolymer', cluster: 'In a cluster' }, long = { clear: 'No warning', repeat: 'In a repeat, or the allele also exists elsewhere', contig_end: 'Within 100 bases of a contig end', homopolymer: 'Indel in a run of 6 or more equal bases', cluster: 'Less than 21 bases from another difference' };
    const keys = Object.keys(zoneName), of = z => zones[z] || [0, 0], clear = sumOf(of('clear'));
    return panel(`How certain is each call? ${num(clear)} of ${many(all, 'difference')} (${pct(clear / all, 1)}) ${isAre(clear)} in a clear place`, 'We flag places where alignments and assemblies often make errors. One difference can be in more than one such place, so the sum can be larger than 100%.',
      rowChart({ items: keys.map(z => ({ label: zoneName[z], value: sumOf(of(z)), fill: z === 'clear' ? COLOR.same : COLOR.diff, tip: `${long[z]}: ${many(of(z)[0], 'SNP')}, ${many(of(z)[1], 'indel')}` })), label: 'SNPs and indels by zone', total: all }), 'zones', [['Zone', 'SNPs', 'Indels', 'Part of all'], keys.map(z => [long[z], num(of(z)[0]), num(of(z)[1]), pct(sumOf(of(z)) / all, 1)])]);
  }
  const how = () => method([`Each column of the alignment with two different known bases is one SNP. Neighbouring SNPs are counted one by one. Indels are moved as far left as possible (${cite('tan2015')}). An unknown letter (N) is never a match and never a SNP.`,
    `In bacteria, new mutations go more often from C:G to T:A than back (${cite('hershberg2010')}). Our classes compare two living genomes, so they mix both directions.`],
    ['Ts/Tv = (A-G + C-T changes) / all other changes', 'SNPs per 1,000 pairs = 1,000 x SNPs of this class / aligned base pairs of the first type in the first genome', 'Position in the codon = (distance from the start of the gene, along its strand) modulo 3', 'Reading frame: only indels that are completely inside one predicted gene, or completely between genes'], ['endZone', 'homopolymer', 'k'], LINUX.letters,
    ['dnadiff counts each indel base: a deletion of 10 bases counts as 10', 'MUMmer does not move indels to the left. Its position can differ inside a repeat', 'the preset of minimap2 matters. Example: <i>B. subtilis</i> 168 and natto. asm5 finds 41,124 SNPs, asm10 43,912 and asm20 47,240. MUMmer finds 46,745 and we find 46,617. Most SNPs that asm5 misses are in regions with many differences: asm5 does not align these regions', 'paftools ignores alignments shorter than 50,000 bases unless you change <code>-L</code>']);

  const any = openPairs.some(k => D(k).variants.length), stack = (id, name, words, make) => [id, () => together(id, { name, words }, make)];
  return { draw: () => section('letters', { key: keyFigure(), table: lettersTable() + downloads('variants', 'Save all SNPs and indels', k => D(k).variants.length),
    extra: any ? [['tab-calls', callTables], stack('fig-classes', 'Six classes of SNPs', 'The first pair of bases is in the first genome, and the second pair is in the second genome. Dark bars are transitions. Each panel has its own scale.', classesFigure),
      stack('fig-codon', 'SNPs by position in the codon', 'Each panel has its own scale. Compare the parts in percent.', codonFigure), stack('fig-indels', 'Indels by length', 'Bars above the line are extra bases in the second genome. Bars below the line are extra bases in the first genome. Each panel has its own scale.', indelFigure),
      stack('fig-reading', 'Do the indels keep the reading frame?', 'All panels have the same scale, from 0% to 100%.', readingFigure), stack('fig-zones', 'How certain is each call?', 'We flag places where alignments and assemblies often make errors. Each panel has its own scale.', zoneFigure)] : [], method: how() }) };
};
