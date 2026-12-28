// proteins.js - level 7: the predicted proteins, their partners, and what the differences do to them.
PARTS.proteins = R => {
  const { G, labels, three, pairNames, openPairs, genome, seqOf, orfsOf, once, P, D, isOpen, badge, pairBadges, who, inside, alone, changes, changedGenes, sameProteins, silent, xOf, where, cell, strandSign, binPlace, goTo, goFrom, effectWords, TYPE_WORDS, zoneWords, amino, cite,
    figure, noGraph, panel, none, together, forPairs, forEqual, pairTables, table, saveTable, wideTable, farNote, fastaButton, listenFasta, method, section } = R;
  const tag = k => (three ? k : ''), aaOf = o => (o.end - o.start) / 3 - 1, FEW = 20;     // fewer SNPs or indels in genes cannot show a pattern: the same limit as in the engine (R::fewest)

  const named = (name, title) => (three ? title : `${name}: ${title[0].toLowerCase()}${title.slice(1)}`);       // with one pair, the title of the pair is the title of the table

  // ----- the two key graphs: identity of the pairs, and what the SNPs and indels do. All pairs stand in one graph -----
  const BINS = 24, binOf = q => (q.identity === 100 ? BINS : Math.max(0, Math.min(BINS - 1, Math.floor((q.identity - 52) / 2)))), binName = i => (i === BINS ? '100% in the aligned part' : i === 0 ? 'below 54%' : `${52 + 2 * i}% to ${54 + 2 * i}%`);
  function identityFigure() {
    const list = pairNames.filter(k => P(k).proteinPairs), missing = pairNames.filter(k => !P(k).proteinPairs), title = `Identity of the proteins: the mean (AAI) is ${forEqual(k => (P(k).aai === null ? 'not available' : identityText(P(k).aai)))}`;
    if (!list.length) return noGraph('fig-proteins', title, G.some(g => g.orfs) ? 'We found no pair of matching proteins.' : 'We found no predicted proteins.');
    const counts = new Map(list.map(k => { const c = new Array(BINS + 1).fill(0); for (const q of D(k).proteins) c[binOf(q)]++; return [k, c]; })), high = Math.max(0.05, ...list.flatMap(k => counts.get(k).map(v => v / P(k).proteinPairs)));
    const W = 480, L = 44, w = (W - L) / (BINS + 1), room = three ? 66 : 170, ticks = niceTicks(100 * high, three ? 2 : 4).filter(t => t <= 100 * high * 1.001);
    let s = '', y = 0;
    for (const k of list) {
      const c = counts.get(k), n = P(k).proteinPairs, base = y + 31 + room, same = sameProteins(k);
      s += `<text x="0" y="${y + 15}" class="strong">${three ? [...k].map((l, j) => `<tspan x="${j * 14}" style="fill:${COLOR[l]}">${l}</tspan>`).join('') + '<tspan x="36">' : '<tspan>'}${many(n, 'pair')}: ${same.whole === n ? 'all are' : same.whole ? `${num(same.whole)} (${pct(same.whole / n, 1)}) ${isAre(same.whole)}` : 'none is'} exactly the same</tspan></text>`;
      for (const t of ticks) s += line(L, base - room * t / 100 / high, W, base - room * t / 100 / high) + text(L - 6, base - room * t / 100 / high + 5, `${t}%`, 'end', 'tick');
      c.forEach((v, i) => { const h = room * v / n / high; if (v) s += rect(L + i * w + 0.5, base - Math.max(1.5, h), w - 1, Math.max(1.5, h), i === BINS ? COLOR.same : COLOR.diff); s += rect(L + i * w, y + 26, w, room + 6, 'transparent', `${k[0]} and ${k[1]}: ${many(v, 'pair')} (${pct(v / n, 1)}) with an identity of ${binName(i)}`); });
      s += line(L, base, W, base, COLOR.soft, 1.5);
      y = base + 8;
    }
    s += [60, 70, 80, 90].map(t => text(L + (t - 52) / 2 * w, y + 12, t + '%', 'middle', 'tick')).join('') + text(W, y + 12, '100%', 'end', 'tick strong') + text((L + W) / 2, y + 32, 'Identity of the two proteins', 'middle', 'axis');
    return figure('fig-proteins', title, `Height: part of all pairs. Grey: 100% in the aligned part.${missing.length ? ` ${missing.map(k => `${k[0]} and ${k[1]}: no pair`).join('. ')}.` : ''}`, svg(W, y + 36, 'Identity of the protein pairs, all pairs of genomes on one scale', s), 'proteins',
      [['Identity', ...list.flatMap(k => [`${pairBadges(k)} pairs`, `${pairBadges(k)} part`])], Array.from({ length: BINS + 1 }, (_, i) => i).filter(i => list.some(k => counts.get(k)[i])).map(i => [binName(i), ...list.flatMap(k => [num(counts.get(k)[i]), pct(counts.get(k)[i] / P(k).proteinPairs, 1)])])], { panels: false });
  }
  const effectsOf = k => once('effects ' + k, () => {        // SNPs that change a codon, and indels that touch a gene
    const { ofSnps: s, ofIndels: d } = changes(k), codons = s[1] + s[2] + s[3] + s[4], indels = sumOf(d) - d[0];
    return { codons, indels, rows: [[s[1], codons, silent(k)], [s[2], codons], [s[3], codons], [d[6], indels], [d[7], indels], [d[8], indels]] };
  });
  function changeFigure() {
    const list = openPairs.filter(k => effectsOf(k).codons + effectsOf(k).indels), quiet = openPairs.filter(k => !list.includes(k)), title = 'What do the differences do to the proteins?';
    if (!list.length) return noGraph('fig-change', title, openPairs.length ? 'No SNP and no indel is in a predicted gene.' : 'All pairs are too different to align base by base. So there is no list of SNPs and indels to test.');
    const LABELS = [['Synonymous', 'SNP: the same'], ['Missense', 'SNP: amino acid'], ['Stop codon', 'SNP: a new stop'], ['Frameshift', 'indel: not 3, 6 ...'], ['In frame', 'indel: 3, 6, 9 ...'], ['Gene cut', 'deletion: an end']], weak = list.some(k => effectsOf(k).codons < FEW || effectsOf(k).indels < FEW);
    const more = list.filter(k => effectsOf(k).codons >= FEW && silent(k));
    return figure('fig-change', more.length === list.length || more.length ? `Synonymous SNPs in genes: ${forEqual(k => pct(effectsOf(k).rows[0][0] / effectsOf(k).codons, 1), more)}. By chance: about ${[...new Set(more.map(k => pct(silent(k), 0)))].join(' and ')}` : title,
      `Rows 1 to 3: SNPs in genes. Rows 4 to 6: indels in genes. ${chanceKey('chance alone')}${weak ? `White bar: fewer than ${FEW}, too few to judge. ` : ''}${quiet.length ? `${quiet.map(k => `${k[0]} and ${k[1]}`).join(', ')}: no difference in a gene.` : ''}`,
      pairRows({ label: title, labelWidth: 118, valueWidth: 116, max: 1, H: three ? 19 : 22, groups: LABELS.map(([label, note], i) => ({ label, note, bars: list.map(k => { const [v, all, mark] = effectsOf(k).rows[i]; return { pair: tag(k), value: all ? v / all : 0, mark: mark ?? undefined, weak: all < FEW, fill: i === 0 || i === 4 ? COLOR.path : COLOR.diff, words: all ? `${pct(v / all, 1)} (${num(v)})` : i < 3 ? 'no SNP' : 'no indel', tip: `${k[0]} and ${k[1]}, ${label.toLowerCase()}: ${num(v)} of ${many(all, i < 3 ? 'SNP' : 'indel')} in genes` }; }) })) }),
      'change', [['Effect', ...list.flatMap(k => [`${pairBadges(k)} number`, `${pairBadges(k)} of all`, `${pairBadges(k)} part`])], LABELS.map(([label, note], i) => [`${label} (${note})`, ...list.flatMap(k => { const [v, all] = effectsOf(k).rows[i]; return [num(v), num(all), all ? pct(v / all, 1) : '-']; })])], { panels: false });
  }

  // ----- tables -----
  const proteinTable = () => {
    const row = (name, of, pair, closed = true) => ({ name, of, pair, closed }), all = p => p.snps + p.ins + p.del, e = i => p => num(p.byEffect[i]), both = (p, k, f) => `${f(0)} of ${k[0]}, ${f(1)} of ${k[1]}`;
    return `<div class="tight">${wideTable('tab-proteins', 'The proteins in numbers', '', [row('Predicted proteins', g => num(g.orfs)), row('Identity (AAI)', undefined, p => (p.aai === null ? 'not available' : identityText(p.aai))), row('Protein pairs (best hits)', undefined, p => num(p.proteinPairs)),
      row('Exactly the same', undefined, (p, k) => `${num(sameProteins(k).whole)} (${p.proteinPairs ? pct(sameProteins(k).whole / p.proteinPairs, 1) : '0%'})`), row('Same, but one end differs', undefined, (p, k) => num(sameProteins(k).part)), row('Without a partner', undefined, (p, k) => both(p, k, i => num(alone(i, k).list.length))),
      row('Codons that became a stop', undefined, (p, k) => num(changes(k).stops), false), row('Genes that may be broken', undefined, (p, k) => num(changes(k).brokenGenes), false),
      row('Differences outside of genes', undefined, p => (all(p) ? `${num(p.byEffect[0])} (${pct(p.byEffect[0] / all(p), 1)})` : '0'), false)])}</div>`;
  };

  // The same gene in all genomes, linked by the protein pairs: { A: 12, B: 15, C: 9 }
  const partners = (l, o) => once(`links ${l}${o}`, () => { const k = l < o ? l + o : o + l, m = new Map(); for (const q of D(k).proteins) if (l < o) m.set(q.a, q); else m.set(q.b, q); return m; });
  function familyOf(l, i) {
    const f = { [l]: i };
    for (const o of labels) if (!(o in f)) { const q = partners(l, o).get(i); if (q) f[o] = l < o ? q.b : q.a; }
    for (const o of labels) if (!(o in f)) for (const m of Object.keys(f)) { const q = partners(m, o).get(f[m]); if (q) { f[o] = m < o ? q.b : q.a; break; } }
    return f;
  }
  const codonOf = (v, o) => Math.max(1, Math.min((o.end - o.start) / 3, v.codon > 0 ? v.codon : Math.floor((o.strand ? o.end - 1 - v.a : v.a - o.start) / 3) + 1));
  // Part of the protein that a stop codon, a frameshift or a cut can change
  const lossOf = (v, o) => { const n = (o.end - o.start) / 3; return v.effect === 8 ? n : n - codonOf(v, o); };
  const breaks = k => once('breaks ' + k, () => { const orfs = orfsOf(k[0]), best = new Map(); for (const v of changes(k).broken) if (v.effect !== 4) { const n = lossOf(v, orfs[v.orf]), was = best.get(v.orf); if (!was || n > was.n) best.set(v.orf, { v, n, i: v.orf }); } return [...best.values()].sort((x, y) => y.n - x.n || x.i - y.i); });
  const breakWords = (v, o) => (v.effect === 8 ? 'gene cut or lost' : `${EFFECT[v.effect].replace('stop gained', 'new stop')} at codon ${num(codonOf(v, o))}`);
  // The most important genes of all pairs in one table. Four short lists; a gene that is important in several pairs is one row.
  function importantTable() {
    const groups = [], used = new Set(), add = (title, picks) => { const list = []; for (const [l, i, p] of picks) { const f = familyOf(l, i), key = labels.map(x => f[x] ?? '-').join(); if (list.length < 6 && !used.has(key)) { used.add(key); list.push({ f, l, p }); } } if (list.length) groups.push([title, list]); };
    // one gene of each pair after the other, so that a pair with few differences is in the table too
    const turns = (lists, n) => Array.from({ length: n }, (_, j) => lists.map(q => q[j]).filter(Boolean)).flat();
    add('Broken: the genes that can lose most of their protein', turns(openPairs.map(k => breaks(k).slice(0, 6).map(q => [k[0], q.i, q.v.a])), 6));
    add('Changed: the most SNPs and indels for their length', turns(openPairs.map(k => changedGenes(k).filter(g => g.snps + g.indels > 1).slice(0, 12).map(g => [k[0], g.i])), 12));
    add('Missing: the longest genes without a partner', turns(pairNames.flatMap(k => [0, 1].map(side => alone(side, k).list.slice(0, 12).map(o => [k[side], o.i]))), 12));
    if (pairNames.some(k => !isOpen(k))) add('Conserved: the most similar proteins of distant genomes (200 amino acids or more)', turns(pairNames.filter(k => !isOpen(k)).map(k => [...D(k).proteins].filter(q => aaOf(orfsOf(k[0])[q.a]) >= 200).sort((x, y) => y.identity - x.identity || x.a - y.a).slice(0, 4).map(q => [k[0], q.a])), 4));
    const title = `The most important genes${three ? ' of all pairs' : ''}`;
    if (!groups.length) return `<div class="tableblock" id="tab-genes"><h3>${title}</h3><p class="none">No gene is changed, broken or missing.</p></div>`;
    const cellOf = (k, f, html) => {
      const [a, b] = k, i = f[a], j = f[b], bold = t => (html ? `<b>${t}</b>` : t), br = html ? '<br>' : '; ';
      if (i === undefined && j === undefined) return html ? '<span class="none">in neither</span>' : 'in neither';
      if (i === undefined || j === undefined) { const l = i === undefined ? b : a, side = l === a ? 0 : 1, o = alone(side, k).list.find(q => q.i === f[l]); const v = side === 0 && isOpen(k) ? breaks(k).find(x => x.i === i)?.v : null, why = o ? (touchesN(l, k, o) ? 'unknown letters (N) here' : o.aligned < 0.5 ? 'DNA missing or very different' : 'the DNA is there') : ''; return v ? `${bold(breakWords(v, orfsOf(a)[i]))}${br}only in ${l}${why && v.effect !== 8 ? `; ${why}` : ''}` : `${bold(`only in ${l}`)}${why && br + why}`; }
      const q = partners(a, b).get(i), c = isOpen(k) ? changes(k).per.get(i) : null, hit = isOpen(k) ? breaks(k).find(x => x.i === i) : null, o = orfsOf(a)[i], n = c ? c.snps + c.indels : 0, out = [];
      const same = !q || q.b !== j ? 'no pair of best hits' : q.identity === 100 && hit ? '100% where aligned' : q.identity < 100 || n || hit ? `identity ${identityText(q.identity)}` : 'the same', list = n > 9 ? `${num(n)} changes` : [[c?.snps, 'SNP'], [c?.indels, 'indel']].filter(x => x[0]).map(x => many(...x)).join(', ');
      if (hit) out.push(bold(breakWords(hit.v, o)), [list, same].filter(Boolean).join('; '));
      else { if (n) out.push(list + (n > 9 ? ` (by chance ${num((P(k).snps + P(k).ins + P(k).del) * (o.end - o.start) / Math.max(1, P(k).alignedA))})` : '')); out.push(same); }
      return out.join(br);
    };
    const anchor = r => labels.find(l => r.f[l] !== undefined), geneCell = (r, html) => { const l = anchor(r), o = orfsOf(l)[r.f[l]]; return html ? `${badge(l)}<b>${num(r.f[l] + 1)}</b> <span class="small nowrap">at ${cell(l, o.start)}</span>` : `${l} ${r.f[l] + 1} at ${where(l, o.start)}`; };
    const head = ['Gene', '<span class="nowrap">Amino acids</span>', ...pairNames.map(pairBadges)], width = pairNames.length + 2, plainHead = ['Group', 'Gene', 'Amino acids', ...pairNames];
    const goOf = r => { if (r.p !== undefined) return goFrom(r.l, r.p); const l = anchor(r), o = orfsOf(l)[r.f[l]]; return goFrom(l, o.start + (o.end - o.start >> 1)) ?? goFrom(l, o.start, o.end); };
    const html = groups.map(([name, list]) => `<tr class="group"><th scope="rowgroup" colspan="${width}">${name}</th></tr>${list.map(r => { const l = anchor(r), go = goOf(r); return `<tr${go ? ` data-go="${go}" tabindex="0"` : ''}><th scope="row">${geneCell(r, true)}</th><td>${num(aaOf(orfsOf(l)[r.f[l]]))}</td>${pairNames.map(k => `<td>${cellOf(k, r.f, true)}</td>`).join('')}</tr>`; }).join('')}`).join('');
    return `<div class="tableblock tall" id="tab-genes"><h3>${title}: ${many(sumOf(groups.map(q => q[1].length)), 'gene')} in ${many(groups.length, 'group')}</h3><p class="words">Click a row to see the gene in level 4. Gene 1 is the longest of its genome. "By chance": if all genes change equally fast.</p>
      <div class="scroll"><table class="matrix genes"><thead><tr>${head.map(h => `<th scope="col">${h}</th>`).join('')}</tr></thead><tbody>${html}</tbody></table></div>${saveTable('genes', { head: plainHead, count: 0, rows: () => groups.flatMap(([name, list]) => list.map(r => { const l = anchor(r); return [name.split(':')[0], geneCell(r, false), num(aaOf(orfsOf(l)[r.f[l]])), ...pairNames.map(k => cellOf(k, r.f, false))]; })) }).replace('Save all 0 rows', 'Save this table')}</div>`;
  }

  // ----- more -----
  // Where the pairs with low identity and the genes without a partner are
  const trackFigure = () => {
    const low = Math.min(90, Math.floor(Math.min(100, ...pairNames.map(k => D(k).proteins.reduce((m, q) => Math.min(m, q.identity), 100))) / 10) * 10), step = low < 60 ? 20 : low < 80 ? 10 : 5;
    return together('fig-track', { name: `Proteins without a partner along the first genome of each pair: ${forPairs(k => num(alone(0, k).list.length))}`, all: true, key: 'track', more: { panels: false }, words: 'Each dot is one pair of proteins, and its height is the identity. Each line at the bottom is a gene without a partner.' + (three ? ' The vertical scale is the same for all pairs.' : '') }, k => {
      const d = D(k), a = k[0], H = three ? 104 : 190;
      if (!d.proteins.length) return none('There is no pair of matching proteins.');
      const orfs = orfsOf(a), centre = o => xOf(a, (o.start + o.end) / 2, 930, 64), Y = v => 10 + H * (1 - (v - low) / (100 - low)), foot = 24 + H, lone = alone(0, k).list;
      let s = '', dots = '', bars = '';
      for (let t = low; t <= 100; t += step) s += line(64, Y(t), 994, Y(t)) + text(56, Y(t) + 5, t + '%', 'end', 'tick');
      for (const q of d.proteins) dots += `M${centre(orfs[q.a]).toFixed(1)} ${Y(q.identity).toFixed(1)}h0`;
      for (const o of lone) bars += `M${centre(o).toFixed(1)} ${foot}v22`;
      s += `<path d="${dots}" stroke="${COLOR.diff}" stroke-opacity=".5" stroke-width="5" stroke-linecap="round"/><path d="${bars}" stroke="${COLOR[a]}" stroke-width="1.6"/>`;
      // hover text for 70 equal parts of the genome
      const N = 70, sum = Array.from({ length: N }, () => ({ n: 0, id: 0, alone: 0 })), at = o => Math.max(0, Math.min(N - 1, Math.floor((centre(o) - 64) / 930 * N)));
      for (const q of d.proteins) { const c = sum[at(orfs[q.a])]; c.n++; c.id += q.identity; }
      for (const o of lone) sum[at(o)].alone++;
      sum.forEach((c, i) => { s += rect(64 + i * 930 / N, 4, 930 / N, foot + 20, 'transparent', `From ${binPlace(a, i, N)}: ${many(c.n, 'pair')}${c.n ? `, mean identity ${identityText(c.id / c.n)}` : ''}, ${many(c.alone, 'gene')} without a partner`); });
      s += text(56, foot + 17, 'alone', 'end', 'tick') + niceTicks(genome(a).length, 8).filter(t => t < genome(a).length * 0.985).map(t => text(xOf(a, t + 1, 930, 64), foot + 40, t ? bp(t) : '1', 'middle', 'tick')).join('');
      const least = sum.map((c, i) => [c, i]).sort((u, v) => v[0].alone - u[0].alone || u[1] - v[1])[0];
      return panel(`${many(lone.length, 'protein')} of ${a} ${lone.length === 1 ? 'has' : 'have'} no partner in ${k[1]}${least[0].alone > 1 ? `. The largest group has ${num(least[0].alone)}, from base ${esc(binPlace(a, least[1], N))} on` : ''}`, '', svg(1000, foot + 46, `Identity of the protein pairs along genome ${a}`, s));
    });
  };
  const allEffects = () => {
    const list = openPairs.filter(k => D(k).variants.length), used = EFFECT.map((_, i) => i).filter(i => list.some(k => P(k).byEffect[i])), name = i => cap(EFFECT[i].replace('outside ORFs', 'outside genes'));
    if (!list.length) return noGraph('fig-effects', 'Effects of all differences', 'There is no SNP and no indel. So no predicted protein has changed.');
    const all = k => D(k).variants.length;
    return figure('fig-effects', `Effects of all differences: ${cap(forEqual(k => pct(P(k).byEffect[0] / all(k), 1), list))} are outside of genes`, `Part of all SNPs and indels. Grey does not change a protein. Plum changes a protein, or may change it.${used.length < EFFECT.length - 1 ? ' Effects that do not occur are left out.' : ''}`,
      pairRows({ label: 'Effects on the predicted proteins', labelWidth: 126, valueWidth: 116, H: three ? 19 : 22, groups: used.map(i => ({ label: name(i), bars: list.map(k => ({ pair: tag(k), value: P(k).byEffect[i] / all(k), words: `${pct(P(k).byEffect[i] / all(k), 1)} (${num(P(k).byEffect[i])})`, fill: i < 2 || i === 9 ? COLOR.path : COLOR.diff, tip: `${k[0]} and ${k[1]}, ${name(i).toLowerCase()}: ${num(P(k).byEffect[i])} of ${num(all(k))}` })) })) }),
      'effects', [['Effect', ...list.flatMap(k => [`${pairBadges(k)} differences`, `${pairBadges(k)} part`])], EFFECT.map((_, i) => [name(i), ...list.flatMap(k => [num(P(k).byEffect[i]), pct(P(k).byEffect[i] / all(k), 1)])])], { panels: false });
  };
  // The rates of two pairs can differ 1,000 times. So each bar is the rate divided by the mean of its own pair: 1 = spread evenly.
  const insideFigure = () => {
    const list = openPairs.filter(k => P(k).snps && inside(k).inBases && inside(k).outBases), mean = k => { const q = inside(k); return 1000 * P(k).snps / (q.inBases + q.outBases); };
    if (!list.length) return noGraph('fig-inside', 'SNPs inside and outside of genes', openPairs.some(k => P(k).snps) ? 'All aligned bases are on one side only: inside genes, or outside of genes.' : 'There is no SNP.');
    const few = list.filter(k => P(k).snps < 20), verdict = k => { const q = inside(k); return few.includes(k) ? 'too few SNPs' : !q.clear ? 'no clear difference' : q.inRate < q.outRate ? 'fewer in genes' : 'more in genes'; };
    return figure('fig-inside', `SNPs inside and outside of genes: ${forEqual(verdict, list)}`, `A bar of length 1 is the mean of the pair. The number is SNPs per 1,000 aligned bases. ${chanceKey('SNPs spread evenly')}`,
      pairRows({ label: 'SNP rate inside and outside of genes', labelWidth: 82, valueWidth: 136, groups: [['Inside', 'genes', 'inRate', 'inSnps', 'inBases'], ['Outside', 'of genes', 'outRate', 'outSnps', 'outBases']].map(([label, note, rate, snps, bases], i) => ({ label, note, bars: list.map(k => { const q = inside(k); return { pair: tag(k), value: q[rate] / mean(k), mark: 1, weak: !q.clear, fill: i ? COLOR.path : COLOR.diff, words: `${fix(q[rate], q.digits)} (${num(q[snps])})`, tip: `${k[0]} and ${k[1]}, ${label.toLowerCase()} ${note}: ${many(q[snps], 'SNP')} in ${num(q[bases])} aligned bases` }; }) })) }) + `<p class="under-panel">White bars: chance and clusters of SNPs can explain the difference. ${list.map(k => { const q = inside(k); return `${three ? `${k[0]} and ${k[1]}: d` : 'D'}ifference ${fix(Math.abs(q.inRate - q.outRate), q.digits + 1)}, standard error ${fix(q.error, q.digits + 1)}`; }).join('. ')}.</p>`,
      'inside', [['Place', ...list.flatMap(k => [`${pairBadges(k)} SNPs`, `${pairBadges(k)} aligned bases`, `${pairBadges(k)} SNPs per 1,000`])], [['Inside predicted genes', 'inSnps', 'inBases', 'inRate'], ['Outside', 'outSnps', 'outBases', 'outRate']].map(([name, a, b, c]) => [name, ...list.flatMap(k => { const q = inside(k); return [num(q[a]), num(q[b]), fix(q[c], 4)]; })])], { panels: false });
  };
  const geneHead = ['Gene', 'Position', 'Strand', 'Amino acids', 'SNPs', 'Missense', 'Synonymous', 'Indels', 'Changes per 1,000 bases', 'Identity of the pair'];
  const changedTables = () => pairTables('tab-changed', 'Genes with most changes for their length', 'The number of SNPs and indels, divided by the length of the gene. The genes are those of the first genome. Click a row to see the gene in level 4.', k => {
    const list = changedGenes(k), partner = partners(k[0], k[1]), a = k[0];
    if (!list.length) return none('No predicted gene has a SNP or an indel.');
    const cells = (g, place) => [num(g.i + 1), place(a, g.start), strandSign(g.strand), num(g.length / 3 - 1), num(g.snps), num(g.missense), num(g.silent), num(g.indels), fix(g.rate, 1), partner.has(g.i) ? identityText(partner.get(g.i).identity) : 'no partner'];
    return { title: named('Genes with most changes for their length', list.length > 10 ? `10 of ${num(list.length)} genes with a difference` : `${allOf(list.length, 'gene')} with a difference`), head: geneHead, rows: list.slice(0, 10).map(g => ({ go: goTo(k, g.start + (g.length >> 1)), cells: cells(g, cell) })), all: { head: geneHead, count: list.length, rows: () => list.map(g => cells(g, where)) } };
  });
  // One row for each codon: several SNPs of one codon make one stop codon
  const brokenTables = () => pairTables('tab-broken', 'Genes that may be broken or changed at the end', 'These are genes of the first genome of the pair, in the order of the genome. A gene that is broken in the first genome is not in this list. A change near the end of a gene often does less harm. A stop codon near the start can also mean that the real gene begins later.', k => {
    const p = P(k), a = k[0], orfs = orfsOf(a), sorted = [...changes(k).broken].sort((u, v) => u.a - v.a || u.type - v.type), list = [], codons = new Map();
    for (const v of sorted) { const key = v.effect === 3 || v.effect === 4 ? `${v.effect} ${v.orf} ${v.codon}` : ''; if (key && codons.has(key)) codons.get(key).push(v); else { const row = [v]; if (key) codons.set(key, row); list.push(row); } }
    if (!list.length) return none('There is no new stop codon, no lost stop codon, no frameshift, and no deletion that cuts a gene.');
    const place = (v, o) => { const n = codonOf(v, o), all = (o.end - o.start) / 3; return v.effect === 8 && (v.a < o.start || v.a >= o.end) ? 'before the gene' : `codon ${num(n)} of ${num(all)} (${pct(n / all, 0)})`; };
    const what = v => (v.type === SNP ? `${BASES[v.ref]} to ${BASES[v.alt]}` : `${TYPE_WORDS[v.type]} of ${many(v.length, 'base')}`), cells = (row, where2) => { const v = row[0], o = orfs[v.orf]; return [where2(a, v.a), EFFECT[v.effect], row.map(what).join(' and ') + (v.type === SNP ? ` (${amino(v.aaFrom)} to ${amino(v.aaTo)})` : ''), `${num(v.orf + 1)} (${num(aaOf(o))} amino acids)`, place(v, o), zoneWords(row.reduce((z, x) => z | x.zone, 0))]; };
    const head = ['Position', 'Effect', 'Difference', 'Gene', 'Place in the gene', 'Zone'], count = i => list.filter(q => q[0].effect === i).length;
    return { title: named('Genes that may be broken or changed at the end', `${listOf([[3, 'new stop codon'], [4, 'lost stop codon'], [6, 'frameshift'], [8, 'deletion that cuts a gene', 'deletions that cut a gene']].filter(q => count(q[0])).map(([i, one, more]) => many(count(i), one, more)))}${list.length > 10 ? `. The first 10 of ${num(list.length)}` : ''}`), head,
      rows: list.slice(0, 10).map(q => ({ go: goTo(k, q[0].a), cells: cells(q, cell) })), all: { head, count: list.length, rows: () => list.map(q => cells(q, where)) } };
  });
  // Unknown letters in the gene, or opposite to it: then the reason is the assembly, not the gene
  const touchesN = (l, k, o) => { const mask = l === k[0] ? R.masks(k).a : R.masks(k).b, s = seqOf(l).seq; for (let p = o.start; p < o.end; p++) if (mask[p] === 3 || s[p] > 3) return true; return false; };
  const aloneTables = () => pairTables('tab-alone', 'Proteins without a partner', 'The longest ones of each genome. The last two columns help you to find the reason.', k => {
    const both = [alone(0, k), alone(1, k)], count = both[0].list.length + both[1].list.length, head = ['Genome', 'Gene', 'Position', 'Strand', 'Amino acids', 'Aligned part of the gene', 'What this means'];
    if (!count) return none(P(k).proteinPairs ? 'There are none. Every predicted protein has a partner in the other genome.' : 'There are no predicted proteins.');
    const reason = (l, o) => (touchesN(l, k, o) ? 'Unknown letters (N) here: we cannot compare' : o.aligned < 0.5 ? 'DNA missing or very different' : 'DNA is there: gene broken, shorter or predicted in another way');
    const cells = (side, o, place, mark) => [mark(k[side]), num(o.i + 1), place(k[side], o.start), strandSign(o.strand), num(o.aa), pct(o.aligned, 0), reason(k[side], o)];
    return { title: named('Proteins without a partner', `${num(both[0].list.length)} in genome ${k[0]}, ${num(both[1].list.length)} in genome ${k[1]}`), head, rows: both.flatMap((q, side) => q.list.slice(0, 5).map(o => ({ go: goFrom(k[side], o.start, o.end), cells: cells(side, o, cell, badge) }))), all: { head, count, rows: () => both.flatMap((q, side) => q.list.map(o => cells(side, o, where, l => l))) } };
  }, { all: true });
  // All predicted genes, with their partners: the list that turns a gene number into a place
  const proteinOf = (l, o) => { let s = o.strand ? reverseComplement(seqOf(l).seq.slice(o.start, o.end)) : seqOf(l).seq.slice(o.start, o.end), out = 'M'; for (let i = 3; i + 5 < s.length; i += 3) out += s[i] > 3 || s[i + 1] > 3 || s[i + 2] > 3 ? 'X' : CODE[s[i] << 4 | s[i + 1] << 2 | s[i + 2]]; return out; };
  const geneList = () => {
    const list = labels.filter(l => orfsOf(l).length), order = l => orfsOf(l).map((o, i) => ({ ...o, i })).sort((x, y) => x.start - y.start), others = l => labels.filter(o => o !== l), pairOf = (l, o) => (l < o ? l + o : o + l);
    const head = l => ['Gene', 'Contig', 'Start', 'End', 'Strand', 'Amino acids', 'GC content', ...others(l).flatMap(o => [`Partner in ${o}`, `Identity with ${o}`]), ...openPairs.filter(k => k[0] === l).flatMap(k => [`SNPs against ${k[1]}`, `Missense against ${k[1]}`, `Indels against ${k[1]}`])];
    const cells = (l, o) => { const c = seqOf(l).contigs[contigAt(seqOf(l), o.start)], gc = R.gcOf(l, o.start, o.end - o.start); return [o.i + 1, c.name, o.start - c.start + 1, o.end - c.start, strandSign(o.strand), aaOf(o), gc === null ? '-' : fix(gc, 1) + '%', ...others(l).flatMap(x => { const q = partners(l, x).get(o.i); return q ? [(l < x ? q.b : q.a) + 1, identityText(q.identity)] : ['-', '-']; }), ...openPairs.filter(k => k[0] === l).flatMap(k => { const g = changes(k).per.get(o.i); return g ? [g.snps, g.missense, g.indels] : [0, 0, 0]; })]; };
    return `<div class="tableblock" id="tab-all-genes"><h3>All predicted genes of each genome</h3><p class="words">Genes have numbers from long to short: gene 1 is the longest of its genome. These are our numbers, not the names of an annotation. The TSV files give the place, the partners and the changes of every gene. You can use the FASTA files in BLAST or DIAMOND.</p>
      <p>${list.map(l => saveTable(`genes_${l}`, { head: head(l), count: orfsOf(l).length, rows: () => order(l).map(o => cells(l, o)) }).replace(/>Save all ([\d,]+) rows \(TSV\)/, `>Save the $1 genes of ${l} (TSV)`)).join('')}</p>
      <p>${list.map(l => fastaButton(`proteins_${l}`, `Save the proteins of ${l} (FASTA)`, () => order(l).map(o => [`${l}_gene_${o.i + 1} ${where(l, o.start).replace(/,/g, '')} strand ${strandSign(o.strand)}, ${aaOf(o)} amino acids`, proteinOf(l, o)]))).join('')}</p></div>`;
  };
  const how = () => method([`An ORF starts at ATG, GTG or TTG and ends at a stop codon (genetic code 11). Longer ORFs win. For each protein we take at most ${S.protCandidates} candidates: those with most shared words of 4 amino acids. We align them (Smith-Waterman, BLOSUM62, gap costs 11 and 1). A pair is kept if each protein is the best hit of the other one.`,
    'Genes have numbers from long to short: gene 1 is the longest predicted gene of its genome. These are our numbers, not the names of an annotation.', '"Exactly the same" means: both proteins have the same amino acids from the first to the last one. If only the aligned part is the same, one protein can be shorter because of a stop codon, a frameshift, or another predicted start.',
    `${LIMITS.genusAai.text} ${cite('riesco2024')}. SNPs in one codon are read together: two SNPs in one codon can make one stop codon. If a codon has an N, its effect is unknown.`, `We do not calculate dN/dS. For closely related genomes this ratio depends on the time since they separated, so it can mislead (${cite('rocha2006')}). We only compare the part of synonymous SNPs with the part that chance alone would give.`],
    ['AAI = mean identity of all pairs', 'identity of a pair = identical amino acids / alignment columns', 'part of synonymous SNPs = synonymous / (synonymous + missense + stop gained + stop lost)',
      `Synonymous part by chance: we try all 9 single changes of each codon in all predicted genes of the first genome, and count the changes that keep the amino acid. Transitions and transversions get the same weight as in the real SNPs. This follows the idea of ${cite('nei1986')}`, 'Changes per 1,000 bases of a gene = 1,000 x (SNPs + indels) / length of the gene', 'Changes of a gene by chance = all SNPs and indels of the pair x length of the gene / aligned bases', 'Inside against outside of genes: the difference is clear if it is larger than 2 standard errors. Standard error = 1,000 x square root of (index of dispersion x (SNPs inside / bases inside^2 + SNPs outside / bases outside^2)). The index is the one of level 4, but at least 1'], ['minOrf', 'orfOverlap', 'protCandidates', 'protGapOpen', 'protGapExtend', 'protIdentity', 'protCoverage', 'protBand'], LINUX.proteins,
    ['other tools use Prodigal genes and BLAST or DIAMOND. The AAI can differ by one or two points for distant genomes', 'a different gene prediction changes the number of genes without a partner']);
  const few = () => { const list = pairNames.filter(k => P(k).proteinShare < 0.25 && P(k).proteinsA + P(k).proteinsB); return list.length ? `<div class="note"><p>${list.map(pairBadges).join(' ')} Less than 25% of the proteins have a partner. The AAI describes only a small part of these genomes.</p></div>` : ''; };

  return { draw: () => section('proteins', { key: `<div class="level-map">${few()}<div class="duo">${identityFigure()}${changeFigure()}</div></div>`, table: importantTable() + proteinTable(),
    extra: [...(openPairs.length ? [['fig-effects fig-inside', () => `<div class="duo">${allEffects()}${insideFigure()}</div>`]] : []), ['fig-track', trackFigure], ...(openPairs.length ? [['tab-changed', () => `<div class="lists">${changedTables()}</div>`], ['tab-broken', () => `<div class="lists">${brokenTables()}</div>`]] : []), ['tab-alone', () => `<div class="lists">${aloneTables()}</div>`], ['tab-all-genes', geneList]], method: how() }), after: listenFasta };
};
