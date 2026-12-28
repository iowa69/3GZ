// letters.js - level 6: every SNP and every indel, by kind, codon position, reading frame and certainty.
// The pairs can have very different numbers of SNPs. So the graphs show parts in percent on one scale, with the counts in
// words, a dashed line for chance alone, and a white bar if there are too few SNPs or indels to judge.
PARTS.letters = R => {
  const { three, pairNames, openPairs, seqOf, P, D, isOpen, pairBadges, changes, classes, snpRate, rateText, where, cell, goTo, effectWords, TYPE_WORDS, zoneWords, amino, cite,
    figure, noGraph, panel, none, together, forPairs, forEqual, pairTables, wideTable, farNote, downloads, method, section, small } = R;
  const SHADES = ['#F7E3EC', '#E2A9C3', '#B44A7D', '#7A0A45'], noSnp = k => `There is no SNP between ${k[0]} and ${k[1]}.`, tag = k => (three ? k : '');
  const FEW = { kinds: 100, codon: 50, indels: 50 };        // below these numbers chance alone changes the parts a lot (our choice)
  const withSnps = openPairs.filter(k => P(k).snps);
  const headOf = names => [...names].flat(), percent = (n, all, digits = 1) => (all ? `${pct(n / all, digits)} (${num(n)})` : 'none');

  // ----- the key graph: the table "base in one genome, base in the other genome", one for each pair. The colour compares with chance, so all panels have one scale -----
  const keyFigure = () => together('fig-matrix', { name: `SNPs by kind of change: ${openPairs.length ? forPairs(k => many(P(k).snps, 'SNP'), openPairs) : 'no pair can be compared'}`, key: 'matrix', side: true,
    words: `Row: base in the first genome. Column: base in the second genome. Thick frame: transition.<br>By chance alone, each of the 12 fields has 8.3% of the SNPs. ${[['below half of this', 0], ['less', 1], ['more', 2], ['twice or more', 3]].map(([t, i]) => `<span class="key"><i style="background:${SHADES[i]};border:1px solid ${COLOR.soft}"></i>${t}</span>`).join('')}` }, k => {
    const p = P(k), size = 66, L = 50, total = p.snps;
    if (!total) return none(`${noSnp(k)} We compared ${num(p.matches)} bases, one by one.`);
    const [low, high] = chanceRange(total, 1 / 12), [lowTs, highTs] = chanceRange(total, 1 / 3);
    let s = text(L + 2 * size, 14, `Base in genome ${k[1]}`, 'middle', 'tick') + `<text transform="translate(16 ${40 + 2 * size}) rotate(-90)" text-anchor="middle" class="tick">Base in genome ${k[0]}</text>`;
    for (let r = 0; r < 4; r++) {
      s += text(L - 11, 40 + r * size + size / 2 + 6, 'ACGT'[r], 'end', 'value') + text(L + r * size + size / 2, 34, 'ACGT'[r], 'middle', 'value');
      for (let c = 0; c < 4; c++) {
        const v = p.snpsByChange[r * 4 + c], x = L + c * size, y = 40 + r * size, ratio = 12 * v / total, transition = (r + c) % 2 === 0, dark = ratio >= 1;
        if (r === c) { s += rect(x + 1, y + 1, size - 2, size - 2, '#F3F5F8') + text(x + size / 2, y + size / 2 + 5, 'same', 'middle', 'tick'); continue; }
        s += rect(x + 2, y + 2, size - 4, size - 4, v ? SHADES[ratio >= 2 ? 3 : ratio >= 1 ? 2 : ratio >= 0.5 ? 1 : 0] : '#fff', `Base ${'ACGT'[r]} in genome ${k[0]}, base ${'ACGT'[c]} in genome ${k[1]}: ${many(v, 'SNP')}, ${pct(v / total, 1)} (${transition ? 'transition' : 'transversion'})`, transition ? `stroke="${COLOR.ink}" stroke-width="3.5"` : `stroke="${COLOR.line}"`);
        for (const [t, dy, cls] of [[num(v), v ? -2 : 5, 'value'], ...(v ? [[pct(v / total, 1), 17, 'tick']] : [])]) s += `<text x="${x + size / 2}" y="${y + size / 2 + dy}" text-anchor="middle" class="${cls}" style="fill:${dark ? '#fff' : COLOR.ink};${cls === 'value' ? 'font-weight:700' : ''}" pointer-events="none">${t}</text>`;
      }
    }
    return panel(many(total, 'SNP'), '', small(40 + 4 * size + 4, `SNPs between ${k[0]} and ${k[1]} by kind of change`, s) + `<p class="under-panel"><b>${many(p.transitions, 'transition')}</b> (by chance ${total < FEW.kinds ? `${lowTs} to ${highTs}` : num(total / 3)}), ${many(p.transversions, 'transversion')}. Ts/Tv: <b>${p.transversions ? fix(p.transitions / p.transversions) : 'not available'}</b> (by chance 0.50).${total < FEW.kinds ? ` Too few SNPs to compare single fields: chance alone puts ${low} to ${high} SNPs into a field.` : ''}</p>`, '',
      [['Base in the first genome', 'to A', 'to C', 'to G', 'to T'], [0, 1, 2, 3].map(r => ['ACGT'[r], ...[0, 1, 2, 3].map(c => (r === c ? '-' : num(p.snpsByChange[r * 4 + c])))])]);
  });
  const lettersTable = () => {
    const row = (name, pair, note) => ({ name, pair, note }), sure = k => D(k).variants.filter(v => !v.zone).length, codon = i => (p, k) => { const c = changes(k).codon; return sumOf(c) ? `${num(c[i])} (${pct(c[i] / sumOf(c), 1)})` : '-'; }, frame = place => (p, k) => { const [keep, shift] = changes(k).frame[place]; return keep + shift ? `${num(keep)} of ${num(keep + shift)} (${pct(keep / (keep + shift), 1)})` : '-'; };
    return `<div class="tight">${wideTable('tab-letters', 'SNPs and indels in numbers', '', [row('SNPs', p => num(p.snps)), row('SNPs per 1,000 aligned bases', p => rateText(snpRate(p))), row('Transitions (by chance 33.3%)', p => (p.snps ? `${num(p.transitions)} (${pct(p.transitions / p.snps, 1)})` : '0')), row('Transversions', p => (p.snps ? `${num(p.transversions)} (${pct(p.transversions / p.snps, 1)})` : '0')), row('Ts/Tv ratio (by chance 0.50)', p => (p.transversions ? fix(p.transitions / p.transversions) : 'not available')),
      row('Insertions', p => `${num(p.ins)} (${many(p.insBases, 'base')})`, 'extra bases in the second genome'), row('Deletions', p => `${num(p.del)} (${many(p.delBases, 'base')})`, 'extra bases in the first genome'),
      row('SNPs at codon position 1', codon(0)), row('SNPs at codon position 2', codon(1)), row('SNPs at codon position 3', codon(2)), row('In-frame indels, in genes', frame('inside')), row('Same lengths, between genes', frame('outside')), row('Differences without a warning', (p, k) => (D(k).variants.length ? `${num(sure(k))} of ${num(D(k).variants.length)} (${pct(sure(k) / D(k).variants.length, 1)})` : '-'))])}</div>`;
  };

  // ----- more -----
  // The first differences of each pair. A short list is complete. The file has all of them.
  const callTables = () => `<div class="lists">${pairTables('tab-calls', 'The list of SNPs and indels', 'The differences along the genome. A list with 100 differences or fewer is complete. Click a row to see it in level 4. The buttons under the table of this level save all of them.', k => {
    const p = P(k), list = D(k).variants, [a, b] = k, shown = list.length <= 100 ? list.length : 10;
    if (!list.length) return none(`No SNPs and no indels. We compared ${num(p.matches)} bases, one by one.`);
    const read = ['readA', 'readB'].some(q => list[0][q]), cut = q => (q.length > 10 ? `${q.slice(0, 7)}... (${num(q.length)})` : q);
    return { title: (three ? '' : 'SNPs and indels: ') + (list.length > shown ? `${three ? 'The' : 'the'} first ${shown} of ${num(list.length)}` : allOf(list.length, 'difference').replace(/^./, c => (three ? c : c.toLowerCase()))), head: [`Position in ${a}`, 'Type', a, b, `Position in ${b}`, 'Effect on the protein', 'Zone'].concat(read ? ['Reads'] : []),
      rows: list.slice(0, shown).map(v => {
        const [ref, alt] = variantAlleles(v, seqOf(a), seqOf(b), D(k).blocks[v.block].strand);
        return { go: goTo(k, v.a), cells: [cell(a, v.a), TYPE_WORDS[v.type], `<code class="nowrap">${cut(ref)}</code>`, `<code class="nowrap">${cut(alt)}</code>`, cell(b, v.b), effectWords(v) + (v.type === SNP && v.orf >= 0 ? ` (${amino(v.aaFrom)} to ${amino(v.aaTo)})` : ''), zoneWords(v.zone)].concat(read ? [[['readA', a], ['readB', b]].filter(([q]) => v[q]).map(([q, l]) => `${l}: ${VERDICT[v[q]]}`).join('; ')] : []) };
      }) };
  })}</div>`;
  // One graph with all pairs. make(k) gives { all, bars: [{ value, mark, fill, tip }] }: the counts of each category, and the part by chance.
  function parts(id, title, words, key, labels, make, few, { labelWidth, noun, extra } = {}) {
    const sets = openPairs.map(k => [k, make(k)]).filter(q => q[1].all), empty = openPairs.filter(k => !sets.some(q => q[0] === k));
    if (!sets.length) return noGraph(id, title(sets), openPairs.length ? `There is no ${noun} to show.` : 'All pairs are too different to align base by base.');
    const marks = sets.some(([, d]) => d.bars.some(b => b.mark !== undefined)), weak = few ? sets.filter(q => q[1].all < few) : [];
    return figure(id, title(sets), `${words}${marks ? ' ' + chanceKey(extra || 'chance alone') : ''}${weak.length ? ` White bar: fewer than ${few} ${noun}s, too few to judge.` : ''}${empty.length ? ` ${empty.map(k => `${k[0]} and ${k[1]}: no ${noun}`).join('. ')}.` : ''}`,
      pairRows({ label: title(sets), labelWidth, max: Math.max(...sets.flatMap(([, d]) => d.bars.map(b => Math.max(b.value / (b.all ?? d.all) || 0, b.mark || 0)))), groups: labels.map(([label, note], i) => ({ label, note, bars: sets.map(([k, d]) => { const b = d.bars[i], all = b.all ?? d.all; return { pair: tag(k), value: all ? b.value / all : 0, mark: b.mark, fill: b.fill, weak: few && all < few, words: percent(b.value, all), tip: b.tip }; }) })) }), key,
      [headOf(['Kind', ...sets.map(([k]) => [`${pairBadges(k)} number`, `${pairBadges(k)} part`].concat(marks ? [`${pairBadges(k)} by chance`] : []))]), labels.map(([label, note], i) => headOf([`${label}${note ? ` (${note})` : ''}`, ...sets.map(([, d]) => { const b = d.bars[i], all = b.all ?? d.all; return [num(b.value), all ? pct(b.value / all, 1) : '-'].concat(marks ? [b.mark === undefined ? '-' : pct(b.mark, 1)] : []); })]))], { panels: false });
  }
  // The rate of a class depends on the base composition. So "by chance" uses the aligned pairs of bases of each genome: each base has three possible changes.
  const classFigure = () => parts('fig-classes', sets => `Six classes of SNPs${sets.length ? `: ${forEqual(k => pct(P(k).transitions / P(k).snps, 1), sets.map(q => q[0]))} are transitions` : ''}`, 'The first pair of bases is in the first genome, the second pair is in the second genome.', 'classes', CLASSES.map(q => [`${q.from} to ${q.to}`, q.transition ? 'transition' : 'transversion']), k => {
    const list = classes(k), all = P(k).snps, sites = sumOf(list.filter((q, i) => i === 0 || i === 1).map(q => q.sites));
    return { all, bars: list.map(q => ({ value: q.count, mark: sites ? q.sites / sites / 3 : undefined, fill: q.transition ? COLOR.diff : '#C25E8B', tip: `${k[0]} and ${k[1]}, ${q.from} to ${q.to}: ${many(q.count, 'SNP')} at ${num(q.sites)} aligned ${q.from} pairs (${fix(q.rate, 4)} per 1,000)` })) };
  }, FEW.kinds, { noun: 'SNP', labelWidth: 112 });
  const codonFigure = () => parts('fig-codon', sets => `Position in the codon: ${sets.length ? `the third position has ${forEqual(k => { const c = changes(k).codon; return pct(c[2] / sumOf(c), 1); }, sets.map(q => q[0]))}` : 'no SNP is in a gene'}`, 'SNPs in the predicted genes of the first genome.', 'codon', [['First', 'position'], ['Second', 'position'], ['Third', 'position']], k => {
    const c = changes(k).codon, all = sumOf(c);
    return { all, bars: c.map((v, i) => ({ value: v, mark: 1 / 3, fill: i === 2 ? COLOR.path : COLOR.diff, tip: `${k[0]} and ${k[1]}, position ${i + 1}: ${many(v, 'SNP')} of ${num(all)}` })) };
  }, FEW.codon, { noun: 'SNP', labelWidth: 78 });
  // Indels by length: small panels with one scale, in percent of all indels of the pair
  const indelFigure = () => {
    const N = 30, rows = k => { const q = P(k).indelLengths, long = sign => Object.entries(q).filter(([n]) => n[0] === sign && Number(n.slice(1)) > N).reduce((s, [, v]) => s + v, 0); return Array.from({ length: N + 1 }, (_, i) => (i < N ? { n: i + 1, up: q['+' + (i + 1)] || 0, down: q['-' + (i + 1)] || 0 } : { n: 0, up: long('+'), down: long('-') })); };
    const total = k => P(k).ins + P(k).del, some = openPairs.filter(total), high = Math.max(0.01, ...some.flatMap(k => rows(k).flatMap(q => [q.up, q.down]).map(v => v / total(k))));
    return together('fig-indels', { name: `Indels by length: ${some.length ? `${forPairs(k => pct((rows(k)[0].up + rows(k)[0].down) / total(k), 1), some)} have one base only` : 'there is no indel'}`, side: true, key: 'indels', more: { panels: false }, words: `The height is the part of all indels of the pair.${openPairs.length > 1 ? ' All panels have the same scale.' : ''} The numbers in the middle are the length in bases. Bold lengths (3, 6, 9 ...) keep the reading frame.` }, k => {
      const p = P(k), all = total(k), list = rows(k), mid = 118, w = 340 / (N + 1), h = v => (v ? Math.max(1.5, 84 * v / all / high) : 0);
      if (!all) return none('There is no insertion and no deletion.');
      let s = text(0, 14, `Extra bases in ${k[1]}: ${many(p.ins, 'insertion')}`, 'start', 'tick strong') + text(0, 252, `Extra bases in ${k[0]}: ${many(p.del, 'deletion')}`, 'start', 'tick strong');
      list.forEach((q, i) => {
        const x = i * w, name = q.n ? many(q.n, 'base') : `more than ${N} bases`;
        s += rect(x + 0.6, mid - h(q.up), w - 1.2, h(q.up), fillOf(k[1])) + rect(x + 0.6, mid + 22, w - 1.2, h(q.down), fillOf(k[0])) + rect(x, 20, w, 216, 'transparent', `${name}: ${many(q.up, 'insertion')}, ${many(q.down, 'deletion')} (${pct((q.up + q.down) / all, 1)} of all)`);
        if (q.n === 1 || (q.n && q.n % 3 === 0 && (q.n < 13 || q.n % 6 === 0) && q.n < N) || !q.n) s += text(q.n ? x + w / 2 : 340, mid + 16, q.n ? String(q.n) : '>30', q.n ? 'middle' : 'end', q.n && q.n % 3 === 0 ? 'tick strong' : 'tick');
      });
      for (const [q, x, anchor] of [[list[0], w + 4, 'start'], [list[N], 340 - w - 4, 'end']]) { if (q.up) s += text(x, mid - Math.max(4, h(q.up) - 11), num(q.up), anchor, 'tick halo'); if (q.down) s += text(x, mid + 22 + Math.max(12, h(q.down)), num(q.down), anchor, 'tick halo'); }
      return panel(`${many(all, 'indel')}${all < FEW.indels ? ' (few: chance changes the picture)' : ''}`, '', small(258, `Indels between ${k[0]} and ${k[1]} by length`, s), 'indels', [['Length (bases)', `Insertions (extra in ${k[1]})`, `Deletions (extra in ${k[0]})`], list.filter(q => q.up + q.down).map(q => [q.n || 'more than 30', num(q.up), num(q.down)])]);
    });
  };
  const readingFigure = () => parts('fig-reading', () => 'Do the indels keep the reading frame?', 'The bar is the part of the indels with a length of 3, 6, 9 ... bases. Compare the genes with the DNA between them.', 'reading', [['Inside', 'genes'], ['Between', 'genes']], k => {
    const f = changes(k).frame, n = [f.inside, f.outside].map(sumOf);
    return { all: n[0] + n[1], bars: [f.inside, f.outside].map((q, i) => ({ value: q[0], all: n[i], mark: 1 / 3, fill: COLOR.path, tip: `${k[0]} and ${k[1]}, ${i ? 'between' : 'inside'} predicted genes: ${num(q[0])} of ${many(n[i], 'indel')} with a length of 3, 6, 9 ... bases` })) };
  }, FEW.indels, { noun: 'indel', labelWidth: 78, extra: 'if all lengths were equally frequent' });
  const ZONES = [['clear', 'Clear', 'no warning', 'No warning'], ['repeat', 'In a repeat', '', 'In a repeat, or the allele also exists elsewhere'], ['contig_end', 'Contig end', '', 'Within 100 bases of a contig end'], ['homopolymer', 'Homopolymer', 'indels only', 'Indel in a run of 6 or more equal bases'], ['cluster', 'In a cluster', '', 'Less than 21 bases from another difference']];
  const zoneFigure = () => parts('fig-zones', sets => `How certain is each call? ${sets.length ? `${cap(forEqual(k => pct(D(k).variants.filter(v => !v.zone).length / D(k).variants.length, 1), sets.map(q => q[0])))} have no warning` : ''}`, 'We flag places where alignments and assemblies often make errors. One difference can be in several such places.', 'zones', ZONES.map(q => [q[1], q[2]]), k => {
    const list = D(k).variants, count = z => [SNP, INS].map(t => list.filter(v => (v.type === SNP) === (t === SNP) && (z === 'clear' ? !v.zone : v.zone & ZONE[z])).length);
    return { all: list.length, bars: ZONES.map(([z, , , long]) => { const [snps, indels] = count(z); return { value: snps + indels, fill: z === 'clear' ? COLOR.path : COLOR.diff, tip: `${k[0]} and ${k[1]}. ${long}: ${many(snps, 'SNP')}, ${many(indels, 'indel')}` }; }) };
  }, 0, { noun: 'difference', labelWidth: 112 });
  const how = () => method([`Each column of the alignment with two different known bases is one SNP. Neighbouring SNPs are counted one by one. Indels are moved as far left as possible (${cite('tan2015')}). An unknown letter (N) is never a match and never a SNP.`,
    `In bacteria, new mutations go more often from C:G to T:A than from T:A to C:G (${cite('hershberg2010')}). Our classes compare two living genomes, so they mix both directions.`, `Too few to judge (our choice): fewer than ${FEW.kinds} SNPs for the kinds of change, ${FEW.codon} SNPs in genes for the codon positions, and ${FEW.indels} indels for the reading frame.`],
    ['Ts/Tv = (A-G + C-T changes) / all other changes', 'By chance alone = all 12 kinds of change are equally frequent. The range holds the middle 95% of the binomial counts for this number of SNPs', 'Part of a class by chance = aligned base pairs of its first type / all aligned base pairs / 3', 'SNPs per 1,000 pairs = 1,000 x SNPs of this class / aligned base pairs of the first type in the first genome', 'Position in the codon = (distance from the start of the gene, along its strand) modulo 3', 'Reading frame: only indels that are completely inside one predicted gene, or completely between genes'], ['endZone', 'homopolymer', 'k'], LINUX.letters,
    ['dnadiff counts each indel base: a deletion of 10 bases counts as 10', 'MUMmer does not move indels to the left. Its position can differ inside a repeat', 'the preset of minimap2 matters. Example: <i>B. subtilis</i> 168 and natto. asm5 finds 41,124 SNPs, asm10 43,912 and asm20 47,240. MUMmer finds 46,745 and we find 46,617. Most SNPs that asm5 misses are in regions with many differences: asm5 does not align these regions', 'paftools ignores alignments shorter than 50,000 bases unless you change <code>-L</code>']);

  const any = openPairs.some(k => D(k).variants.length);
  return { draw: () => section('letters', { key: three ? `<div class="level-map">${keyFigure()}</div>` : `<div class="beside level-map">${keyFigure()}${lettersTable()}</div>`, table: (three ? lettersTable() : '') + downloads('variants', 'Save all SNPs and indels', k => D(k).variants.length),
    extra: any ? [['tab-calls', callTables], ['fig-classes fig-codon', () => `<div class="duo">${classFigure()}${codonFigure()}</div>`], ['fig-indels', indelFigure], ['fig-reading fig-zones', () => `<div class="duo">${readingFigure()}${zoneFigure()}</div>`]] : [], method: how() }) };
};
