// three.js - the three genomes together: which one is different, and where.
PARTS.three = R => {
  const { results, G, three, pairNames, P, isOpen, badge, trio, masks, families, span, xOf, where, placeTicks, track, rateTip, highest, snpRate, rateText, cite, noTrio, figure, noGraph, wideTable, method, section } = R;
  const t = results.three;
  function privateFigure() {
    const t = results.three, sites = trio(), bins = 500, maskB = masks('AB').a, maskC = masks('AC').a, core = new Float64Array(bins), last = span('A');
    for (let p = 1; p <= last; p++) if (maskB[p] === 1 && maskC[p] === 1) core[Math.floor((p - 1) * bins / last)]++;
    const rates = ['A', 'B', 'C'].map(l => { const n = new Float64Array(bins); for (const p of sites[l]) n[Math.floor((p - 1) * bins / last)]++; return Array.from(n, (v, i) => (core[i] >= Math.min(100, last / bins / 2) ? 1000 * v / core[i] : null)); }), high = Math.max(...rates.map(highest));
    let s = '';
    rates.forEach((rate, i) => { const l = 'ABC'[i], y = 38 + i * 140; const few = sites[l].length <= 200; s += text(0, y - 20, `Only genome ${l} differs: ${many(sites[l].length, 'SNP')}${few && sites[l].length ? '. Each line is one SNP.' : ''}`, 'start', 'axis') + (few ? Array.from(sites[l], q => { const x = xOf('A', q, 1000); return line(x, y + 40, x, y + 90, COLOR[l], 2) + rect(x - 5, y + 20, 10, 70, 'transparent', `${where('A', q)}: only genome ${l} differs`); }).join('') : track('A', rate, { top: y, base: y + 90, high, color: COLOR[l], tip: rateTip('A', rate, ` SNPs per 1,000 bases where only ${l} differs`) }).s) + line(0, y + 90, 1000, y + 90, COLOR.soft, 1.5); });
    s += placeTicks('A', 38 + 2 * 140 + 110) + text(500, 38 + 2 * 140 + 134, 'Position in genome A', 'middle', 'axis');
    const count = [['A', t.oddA], ['B', t.oddB], ['C', t.oddC]], parts = 20, per = l => { const c = new Array(parts).fill(0); for (const p of sites[l]) c[Math.floor((p - 1) * parts / last)]++; return c; }, all = ['A', 'B', 'C'].map(per);
    return figure('fig-private', `Private SNPs along genome A: ${listOf(count.map(([l, v]) => `${num(v)} for ${l}`))}`, 'Each graph shows where one genome alone has another base than the other two. The bars are SNPs per 1,000 bases that align in all three genomes, and all bars have the same scale.', svg(1000, 460, 'Private SNPs of each genome along genome A', s), 'private', [['Part of genome A', 'Only A differs', 'Only B differs', 'Only C differs'], all[0].map((v, i) => [`${5 * i}% to ${5 * i + 5}%`, num(v), num(all[1][i]), num(all[2][i])])]);
  }
  function oddFigure() {
    const all = t.oddA + t.oddB + t.oddC + t.allDiffer, items = [['A', t.oddA], ['B', t.oddB], ['C', t.oddC]].map(([l, v]) => ({ label: `Only genome ${l} differs`, value: v, fill: fillOf(l) })).concat({ label: 'All three differ', value: t.allDiffer, fill: COLOR.diff });
    if (!all) return noGraph('fig-three', 'Positions where the genomes do not agree', `There are none. All ${num(t.core)} shared positions are the same.`);
    return figure('fig-three', `${many(all, 'position')} where the three genomes do not agree`, 'At each of these positions, we ask which genome has another base than the other two.', rowChart({ items, label: 'Odd one out', total: all }), 'three', [['Position', 'Count', 'Part'], items.map(q => [q.label, num(q.value), pct(q.value / all, 1)])]);
  }
  function branchFigure() {
    const b = t?.branch, longest = b ? Math.max(b.A, b.B, b.C) : 0;
    if (!(longest > 0)) return noGraph('fig-branch', 'Distance of each genome from the common point', b ? 'The three genomes have the same base at all shared positions. So all branches have the length zero.' : 'We cannot calculate this, because one pair is too different to align.');
    const size = l => Math.max(0, b[l]) * 330 / longest, up = 0.42 * size('A') + 40, high = up + 0.42 * size('B') + 40, percent = v => `${(100 * v).toFixed(4)}%`, arm = l => (b[l] < 0 ? 'about 0%' : percent(b[l]));
    const arms = [['A', -0.9, -0.42], ['B', -0.9, 0.42], ['C', 1, 0]].map(([l, dx, dy]) => ({ l, x: 480 + dx * size(l), y: up + dy * size(l), left: dx < 0, down: dy }));
    return figure('fig-branch', `Distance of each genome from the common point: ${listOf(arms.map(q => `${arm(q.l)} for ${q.l}`))}`, 'The length of each line is the part of the bases that changed on this branch. A very short branch is hidden behind its dot.' + (Math.min(b.A, b.B, b.C) < 0 ? ' "About 0%" is a branch that is too short to measure. The calculation gives a value a little below zero.' : ''), svg(1000, high, 'Branch lengths of the three genomes',
      arms.map(q => line(480, up, q.x, q.y, COLOR[q.l], 6, 'stroke-linecap="round"')).join('') + arms.map(q => `<circle cx="${q.x.toFixed(1)}" cy="${q.y.toFixed(1)}" r="9" fill="${COLOR[q.l]}" stroke="#fff" stroke-width="2" data-tip="Genome ${q.l}: ${arm(q.l)}"/>` + text(q.x + (q.left ? -18 : 18), q.y + (q.down < 0 ? -8 : q.down > 0 ? 20 : 6), `${q.l}: ${arm(q.l)}`, q.left ? 'end' : 'start', 'big')).join('')), 'branch',
      [['Genome', 'Branch length', 'Changes per 1,000 bases'], arms.map(q => [badge(q.l), percent(b[q.l]), fix(1000 * b[q.l], 4)])]);
  }
  function familyFigure() {
    const f = families(), totals = Object.fromEntries(G.map(g => [g.label, sumOf(Object.entries(f).filter(([k]) => k.includes(g.label)).map(q => q[1]))])), groups = sumOf(Object.values(f)), keys = ['ABC', 'AB', 'AC', 'BC', 'A', 'B', 'C'];
    if (!groups) return noGraph('fig-families', 'Shared proteins', 'There are no predicted proteins.');
    return figure('fig-families', `Shared proteins: ${num(f.ABC)} of ${many(groups, 'group')} of matching proteins (${pct(f.ABC / groups, 1)}) are in all three genomes`, 'We link proteins that are the best hit of each other. All linked proteins make one group.', upsetChart({ items: keys.map(key => ({ key, value: f[key] })), labels: ['A', 'B', 'C'], totals, noun: 'protein groups' }), 'upset', [['Found in', 'Groups of proteins', 'Part of all'], keys.map(k => [k.length === 3 ? 'all three genomes' : k.length === 1 ? `genome ${k} only` : `genomes ${k[0]} and ${k[1]} only`, num(f[k]), pct(f[k] / groups, 1)])], { noun: 'protein groups' });
  }
  const trioTable = () => {
    const f = families(), row = (name, of, pair, note, closed = true) => ({ name, of, pair, note, closed }), odd = l => t['odd' + l];
    return wideTable('tab-triangle', 'The three genomes side by side', '', [...(t ? [row('Positions where only this genome differs', g => num(odd(g.label)), undefined, `of ${num(t.core)} bases that align in all three`), row('Length of its branch', g => { const b = t.branch; return !b ? '-' : b[g.label] < 0 ? 'about 0%' : `${(100 * b[g.label]).toFixed(4)}%`; }, undefined, 'changed bases since the common point')] : []),
      row('Protein groups only in this genome or pair', g => num(f[g.label]), (p, k) => num(f[k]), 'not in the third genome'), row('ANI', undefined, p => identityText(p.ani), '', false), row('Aligned part', undefined, (p, k) => `${pct(p.afA, 1)} of ${k[0]}<br>${pct(p.afB, 1)} of ${k[1]}`), row('SNPs', undefined, p => num(p.snps), '', false), row('SNPs per 1,000 aligned bases', undefined, p => rateText(snpRate(p)), '', false),
      row('AAI', undefined, p => (p.aai === null ? 'not available' : identityText(p.aai))), row('Protein pairs', undefined, p => num(p.proteinPairs)), row('Jaccard index of the 21-mers', undefined, p => correlationText(p.jaccard))]);
  };
  const words = ['Protein groups: two proteins are linked if they are a pair in level 7. A group is everything that is linked, directly or through a third protein.'], tools = 'other tools, for example Roary or Panaroo, use gene annotation and other limits for the groups of proteins';
  const how = () => (t ? method([`We use only bases of genome A that are aligned (not in a gap) in both other genomes. Branch lengths are exact arithmetic from the three distances (${cite('fitch1967')}).`].concat(words), ['branch of A = (d(AB) + d(AC) - d(BC)) / 2, with d = 1 - ANI/100', 'private SNPs per 1,000 bases = 1,000 x private SNPs / bases that align in all three genomes'], [], [], ['the three ANI values do not use exactly the same bases, so a very short branch can be slightly negative', tools]) : method(words, [], [], [], [tools]));
  const any = t && t.oddA + t.oddB + t.oddC + t.allDiffer;
  return { draw: () => section('three', { key: t ? oddFigure() + (any ? privateFigure() : noGraph('fig-private', 'Private SNPs', 'No genome has a private SNP.')) : `<div class="locked"><b>We cannot count single bases for all three genomes together.</b> ${noTrio()}</div>`,
    table: trioTable(), extra: [['fig-branch', branchFigure], ['fig-families', familyFigure]], method: how() }) };
};
