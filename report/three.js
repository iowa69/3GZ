// three.js - the three genomes together: which one is different, where, and how far each one is from the common point.
// All counts come from the engine (results.three): it uses only the positions where the three alignments agree. We call them the core.
PARTS.three = R => {
  const { results, G, P, pairNames, isOpen, badge, pairBadges, trio, families, windowPlace, goMark, xOf, where, placeTicks, track, highest, binPlace, snpRate, rateText, cite, noTrio, figure, noGraph, wideTable, method, section } = R;
  const t = results.three, LETTERS = ['A', 'B', 'C'], odd = l => t['odd' + l], all = t ? t.oddA + t.oddB + t.oddC + t.allDiffer : 0;
  const duo = (...figures) => `<div class="duo">${figures.join('')}</div>`;

  // ----- which genome differs -----
  function oddFigure() {
    if (!all) return noGraph('fig-three', 'Positions where the genomes do not agree', `There are none. All ${num(t.core)} shared positions are the same.`);
    const items = LETTERS.map(l => [`Only genome ${l} differs`, odd(l), fillOf(l)]).concat([['All three differ', t.allDiffer, COLOR.diff]]), high = Math.max(...items.map(q => q[1]));
    const s = items.map(([label, v, fill], i) => { const y = i * 46 + 4, w = v ? Math.max(2, 160 * v / high) : 0; return text(168, y + 23, label, 'end', 'value') + rect(180, y, w, 34, fill, `${label}: ${many(v, 'position')}`) + text(180 + w + 9, y + 23, `${num(v)} (${pct(v / all, 1)})`, 'start', 'value strong'); }).join('');
    return figure('fig-three', `Which genome has another base? ${many(all, 'position')} where the three do not agree`, '', svg(500, 184, 'Positions where only one genome differs', line(180, 0, 180, 184, COLOR.soft, 1.5) + s), 'three',
      [['Position', 'Count', 'Part of these positions', 'Part of the core'], items.map(([label, v]) => [label, num(v), pct(v / all, 1), pct(v / t.core, 3)])]);
  }

  // ----- how far is each genome from the common point -----
  const percent = v => (v ? `${(100 * v).toFixed(4)}%` : '0%');
  function branchFigure() {
    const b = t?.branch, longest = b ? Math.max(b.A, b.B, b.C) : 0;
    if (!(longest > 0)) return noGraph('fig-branch', 'How far is each genome from the common point?', b ? 'The three genomes have the same base at all shared positions. So all branches have the length zero.' : 'We cannot calculate this, because one pair is too different to align.');
    // The branches are true to scale. A name stands 46 units behind the end of its branch, so names never cover each other.
    const way = { A: [-0.86, -0.5], B: [-0.86, 0.5], C: [1, 0] }, far = l => [way[l][0] * b[l], way[l][1] * b[l]], ends = LETTERS.map(far), xs = ends.map(q => q[0]), ys = ends.map(q => q[1]);
    const unit = Math.min(210 / Math.max(1e-12, Math.max(...xs) - Math.min(...xs)), 84 / Math.max(1e-12, Math.max(...ys) - Math.min(...ys))), x0 = 145 - unit * Math.min(...xs), y0 = 92 - unit * (Math.max(...ys) + Math.min(...ys)) / 2;
    const at = LETTERS.map((l, i) => ({ l, x: x0 + unit * ends[i][0], y: y0 + unit * ends[i][1], nx: x0 + unit * ends[i][0] + 46 * way[l][0], ny: y0 + unit * ends[i][1] + 92 * way[l][1] }));
    const s = at.map(q => line(q.x, q.y, q.nx, q.ny, COLOR.path, 2, 'stroke-dasharray="2 4"')).join('') + at.map(q => line(x0, y0, q.x, q.y, COLOR[q.l], 8, 'stroke-linecap="round"')).join('')
      + `<circle cx="${x0.toFixed(1)}" cy="${y0.toFixed(1)}" r="6" fill="${COLOR.ink}" data-tip="The common point"/>`
      + at.map(q => { const words = `Genome ${q.l}: ${percent(b[q.l])}`; return `<circle cx="${q.nx.toFixed(1)}" cy="${q.ny.toFixed(1)}" r="16" fill="${fillOf(q.l)}" data-tip="${words}"/><text x="${q.nx.toFixed(1)}" y="${(q.ny + 6).toFixed(1)}" text-anchor="middle" class="onfill">${q.l}</text>` + text(q.nx + 23 * Math.sign(way[q.l][0]), q.ny + 6, percent(b[q.l]), way[q.l][0] < 0 ? 'end' : 'start', 'value strong'); }).join('');
    return figure('fig-branch', `How far is each genome from the common point? ${LETTERS.filter(l => b[l] === longest).length > 1 ? 'No genome is the farthest one' : `Genome ${LETTERS.find(l => b[l] === longest)} is the farthest: ${percent(longest)}`}`, '', svg(500, 184, 'Branch lengths of the three genomes', s), 'branch',
      [['Genome', 'Branch length', 'Changes per 1,000 bases'], LETTERS.map(l => [badge(l), percent(b[l]), fix(1000 * b[l], 4)])]);
  }

  // ----- where are these positions -----
  function privateFigure() {
    if (!(t.oddA + t.oddB + t.oddC)) return noGraph('fig-private', 'Private SNPs', 'No genome has a private SNP.');
    const sites = trio(), FEW = 200, bins = Math.min(500, t.windows.length), last = R.span('A'), core = new Float64Array(bins), snps = LETTERS.map(() => new Float64Array(bins)), bases = new Float64Array(bins);
    // Each window of 1,000 bases belongs to the bar that holds its middle, and so do its SNPs
    const list = t.windows.map((n, i) => { const w = windowPlace('AB', i), bin = Math.min(bins - 1, Math.floor(((w.from + w.to) / 2 - 1) * bins / last)); core[bin] += n; bases[bin] += w.to - w.from; return { ...w, bin }; });
    LETTERS.forEach((l, i) => { let w = 0; for (const p of sites[l]) { while (w + 1 < list.length && list[w + 1].from <= p) w++; snps[i][list[w].bin]++; } });
    const rates = snps.map(n => Array.from(n, (v, i) => (core[i] >= Math.max(1, 0.1 * bases[i]) ? 1000 * v / core[i] : null))), few = LETTERS.map(l => sites[l].length <= FEW), high = Math.max(1, ...rates.filter((_, i) => !few[i]).map(highest));
    let s = '';
    LETTERS.forEach((l, i) => {
      const top = i * 96 + 30, base = top + 50, n = sites[l].length, k = l === 'B' ? 'AB' : 'AC';
      s += text(0, top - 16, `Only genome ${l} differs: ${n ? many(n, 'SNP') : 'none'}${!n ? '' : few[i] ? '. Each line is one SNP.' : ', as SNPs per 1,000 bases of the core.'}`, 'start', 'axis strong');
      s += few[i] ? Array.from(sites[l], p => { const x = xOf('A', p, 1000); return line(x, top + 14, x, base, COLOR[l], 2.5) + rect(x - 5, top, 10, base - top, 'transparent', `${where('A', p)}: only genome ${l} differs. Click: see the bases in level 4`, goMark(l === 'A' ? 'AB' : k, p)); }).join('')
        : track('A', rates[i], { top, base, high, color: COLOR[l], tip: q => `${binPlace('A', q, bins)}: ${rates[i][q] === null ? 'less than 10% of these bases are in the core' : `${fix(rates[i][q], 1)} SNPs per 1,000 bases where only genome ${l} differs`}` }).s;
      s += line(0, base, 1000, base, COLOR.soft, 1.5);
    });
    s += placeTicks('A', 292) + text(500, 312, 'Position in genome A', 'middle', 'axis');
    const parts = 20, per = LETTERS.map(l => { const c = new Array(parts).fill(0); for (const p of sites[l]) c[Math.min(parts - 1, Math.floor((p - 1) * parts / last))]++; return c; });
    const bars = few.filter(v => !v).length;
    return figure('fig-private', `Where are these positions? ${LETTERS.map(l => `${num(odd(l))} only in ${l}`).join(', ')}`, `${bars > 1 ? 'The graphs with bars have the same scale. ' : ''}${LETTERS.every(l => sites[l].length === odd(l)) ? '' : 'The graph also shows some positions outside of the core, so its numbers are a little higher.'}`, svg(1000, 318, 'Positions along genome A where only one genome differs', s), 'private',
      [['Part of genome A', 'Only A differs', 'Only B differs', 'Only C differs'], per[0].map((v, i) => [`${5 * i}% to ${5 * i + 5}%`, num(v), num(per[1][i]), num(per[2][i])])]);
  }

  // ----- shared proteins -----
  function familyFigure() {
    const f = families(), totals = Object.fromEntries(LETTERS.map(l => [l, sumOf(Object.entries(f).filter(([k]) => k.includes(l)).map(q => q[1]))])), groups = sumOf(Object.values(f)), keys = ['ABC', 'AB', 'AC', 'BC', 'A', 'B', 'C'];
    if (!groups) return noGraph('fig-families', 'Shared proteins', 'There are no predicted proteins.');
    return figure('fig-families', `Shared proteins: ${num(f.ABC)} of ${many(groups, 'group')} (${pct(f.ABC / groups, 1)}) ${isAre(f.ABC)} in all three genomes`, 'Partners from level 7 are in one group, and so are extra copies of the same protein.', upsetChart({ items: keys.map(key => ({ key, value: f[key] })), labels: LETTERS, totals, noun: 'protein groups' }), 'upset',
      [['Found in', 'Groups of proteins', 'Part of all'], keys.map(k => [k.length === 3 ? 'all three genomes' : k.length === 1 ? `genome ${k} only` : `genomes ${k[0]} and ${k[1]} only`, num(f[k]), pct(f[k] / groups, 1)])], { noun: 'protein groups' });
  }

  const trioTable = () => {
    const f = families(), row = (name, of, pair, note, closed = true) => ({ name, of, pair, note, closed });
    return wideTable('tab-triangle', 'The three genomes side by side', '', [
      ...(t ? [row('Core: part of the genome', g => pct(t.core / g.length, 1), undefined, `${num(t.core)} bases`), row('SNPs in the core', g => num(odd(g.label)), (p, k) => num(t.snps[k]), 'A, B, C: only this genome differs')] : []),
      row('SNPs in all aligned bases', undefined, p => num(p.snps), '', false), row('SNPs per 1,000 aligned bases', undefined, p => rateText(snpRate(p)), '', false),
      row('ANI', undefined, p => identityText(p.ani), '', false), row('Aligned part', undefined, (p, k) => `${pct(p.afA, 1)} of ${k[0]}<br>${pct(p.afB, 1)} of ${k[1]}`),
      row('Protein groups', g => num(f[g.label]), (p, k) => num(f[k]), `only here. ${num(f.ABC)} are in all three`),
      row('AAI', undefined, p => (p.aai === null ? 'not available' : identityText(p.aai))), row('Protein pairs', undefined, p => num(p.proteinPairs)), row('Jaccard index of the 21-mers', undefined, p => correlationText(p.jaccard))]);
  };
  const words = ['Protein groups: two proteins are linked if they are a pair in level 7, or if one is an extra copy of the other. A group is everything that is linked, directly or through a third protein.'], tools = 'other tools, for example Roary or Panaroo, use gene annotation and other limits for the groups of proteins';
  const how = () => (t ? method([`The core is the set of positions where the three alignments agree: A-B, A-C and B-C put the same three known bases side by side. ${num(t.leftOut)} more bases of genome A have a partner in both other genomes, but the three alignments do not agree there, or the place of an indel is not certain. These bases are usually in repeats. We do not count them.`,
    `Branch lengths are exact arithmetic from the three distances in the core (${cite('fitch1967')}).`].concat(words), ['branch of A = (d(AB) + d(AC) - d(BC)) / 2, with d = SNPs in the core / core', 'this is the same as: (private SNPs of A + half of the positions where all three differ) / core', 'private SNPs per 1,000 bases = 1,000 x private SNPs / bases of the core'], [], LINUX.three,
    ['paftools does not check if the three alignments agree. So it finds a few more positions, usually in repeats', tools]) : method(words, [], [], [], [tools]));
  return { draw: () => section('three', { key: t ? duo(oddFigure(), branchFigure()) + privateFigure() : `<p class="note-line">${pairNames.some(k => P(k).copies) ? noTrio() : `${pairNames.filter(k => !isOpen(k)).map(pairBadges).join(' ')} do not align base by base. So no single base can be compared in all three genomes. The predicted proteins still can.`}</p>${familyFigure()}`,
    table: trioTable(), extra: t ? [['fig-families', familyFigure]] : [], method: how() }) };
};
