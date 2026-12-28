// synteny.js - level 3: which blocks of the genomes belong together, in which order and direction.
PARTS.synteny = R => {
  const { G, labels, three, pairNames, genome, seqOf, P, D, badge, pairBadges, blocks, xOf, where, cell, strandSign, goTo, goMark, clickable, lens, cite,
    figure, noGraph, panel, none, together, pairTables, wideTable, downloads, method, section, small } = R;
  const oddBlock = v => Boolean(v.inverted || v.moved), blockTip = (k, v) => `${num(v.lengthA)} bases: ${where(k[0], v.a)} in ${k[0]}, ${where(k[1], v.forwardB)} in ${k[1]}, strand ${strandSign(v.strand)}${v.inverted ? ', inverted' : ''}${v.moved ? ', moved' : ''}`;
  const both = k => D(k).blocks.filter(v => v.inverted && v.moved).length;
  const keyWords = `<span class="key"><i style="background:${COLOR.path}"></i>same order and direction</span> <span class="key"><i style="background:${COLOR.diff}"></i>inverted or moved</span>`;

  // All genomes below each other. The bands join each genome with the next one.
  function mapFigure() {
    const max = Math.max(...G.map(g => g.length)), wide = l => 950 * genome(l).length / max, X = (l, v) => xOf(l, v, wide(l), 40), step = three ? 150 : 206, bar = 34, top = 40, rowOf = l => top + labels.indexOf(l) * step;
    const joins = labels.slice(1).map((l, i) => labels[i] + l);
    if (joins.every(k => !D(k).blocks.length)) return noGraph('fig-map', 'Map of the blocks', 'No block aligns, so there is nothing to draw.');
    let s = '';
    for (const k of joins) {
      const y0 = rowOf(k[0]) + bar, y1 = rowOf(k[1]);
      if (!D(k).blocks.length) s += text(500, (y0 + y1) / 2 + 5, `${k[0]} and ${k[1]}: no block aligns`, 'middle', 'axis');
      for (const odd of [false, true]) for (const v of D(k).blocks) {
        if (oddBlock(v) !== odd) continue;
        let u1 = X(k[1], v.forwardB), u2 = X(k[1], v.forwardB + v.lengthB);
        const x1 = X(k[0], v.a), x2 = Math.max(x1 + 0.6, X(k[0], v.a + v.lengthA));
        if (u2 - u1 < 0.6) u2 = u1 + 0.6;
        if (v.strand) [u1, u2] = [u2, u1];
        s += `<path d="M${x1.toFixed(1)} ${y0}L${x2.toFixed(1)} ${y0}L${u2.toFixed(1)} ${y1}L${u1.toFixed(1)} ${y1}Z" fill="${odd ? COLOR.diff : COLOR.path}" fill-opacity="${odd ? 0.75 : 0.38}" ${odd ? `stroke="${COLOR.diff}" stroke-width="1.5"` : ''}${goMark(k, v.a)} data-tip="${esc(blockTip(k, v))}"/>`;
      }
    }
    for (const l of labels) {
      const y = rowOf(l);
      s += text(4, y + 27, l, 'start', 'genome', `fill="${COLOR[l]}"`) + rect(40, y, wide(l), bar, fillOf(l), `Genome ${l}: ${num(genome(l).length)} bases`);
      for (const c of seqOf(l).contigs.slice(1)) s += line(X(l, c.start), y, X(l, c.start), y + bar, '#fff', 2);
    }
    const ends = [labels[0], labels[labels.length - 1]];
    ends.forEach((l, i) => { for (const t of niceTicks(genome(l).length, 8)) if (t < genome(l).length * 0.985) s += text(X(l, t + 1), i ? rowOf(l) + bar + 20 : top - 10, t ? bp(t) : '1', t ? 'middle' : 'start', 'tick'); });
    const odd = joins.map(k => D(k).blocks.filter(oddBlock).length), sum = sumOf(odd);
    return figure('fig-map', sum ? `Map of ${three ? 'all genomes' : 'the two genomes'}: ${three ? joins.map((k, i) => `${num(odd[i])} (${k[0]} and ${k[1]})`).join(', ') + ' blocks are' : many(sum, 'block is', 'blocks are')} inverted or moved` : `Map of ${three ? 'all genomes' : 'the two genomes'}: all blocks have the same order and direction`,
      `Each band joins a region of one genome with its partner in the genome below. White gaps have no partner.${three ? ' The pair A and C is not drawn here. See the dot plots.' : ''} ${keyWords}`, svg(1000, rowOf(ends[1]) + bar + 28, 'Map of the blocks of all genomes', s), 'map');
  }
  // Small dot plots next to each other: every pair at the same scale
  function smallDots() {
    const max = Math.max(...G.map(g => g.length)), side = 292, L = 40, top = 6, x = v => L + side * (v - 1) / max, y = v => top + side - side * (v - 1) / max;
    return together('fig-dotplot', { name: 'Dot plot of each pair: all plots have the same scale', key: 'dotplot', side: true, all: true, words: `Each line is a region that aligns. ${keyWords} Click a place to see it in level 4.` }, k => {
      const p = P(k), [a, b] = k;
      if (!D(k).blocks.length) return none('No block aligns, so there is nothing to draw.');
      let s = rect(L, y(genome(b).length), x(genome(a).length) - L, y(1) - y(genome(b).length), '#fff', '', `stroke="${COLOR.soft}"`);
      for (const t of niceTicks(max, 4)) if (t) { if (t <= genome(a).length) s += line(x(t + 1), y(genome(b).length), x(t + 1), y(1)) + text(x(t + 1), top + side + 16, bp(t).replace('.00', ''), 'middle', 'tick'); if (t <= genome(b).length) s += line(L, y(t + 1), x(genome(a).length), y(t + 1)); }
      if (seqOf(a).contigs.length < 80) for (const c of seqOf(a).contigs.slice(1)) s += line(x(c.start), y(genome(b).length), x(c.start), y(1), COLOR.soft, 0.7, 'stroke-dasharray="2 4"');
      if (seqOf(b).contigs.length < 80) for (const c of seqOf(b).contigs.slice(1)) s += line(L, y(c.start), x(genome(a).length), y(c.start), COLOR.soft, 0.7, 'stroke-dasharray="2 4"');
      for (const odd of [false, true]) for (const v of D(k).blocks) if (oddBlock(v) === odd) {
        const x1 = x(v.a), x2 = x(v.a + v.lengthA), y1 = y(v.forwardB), y2 = y(v.forwardB + v.lengthB);
        s += line(x1, v.strand ? y2 : y1, x2, v.strand ? y1 : y2, odd ? COLOR.diff : COLOR.path, odd ? 5 : 4, `stroke-linecap="round"${goMark(k, v.a)} data-tip="${esc(blockTip(k, v))}"`);
      }
      s += text(L + side / 2, top + side + 36, `Position in genome ${a}`, 'middle', 'tick') + `<text transform="translate(${L - 12} ${top + side / 2}) rotate(-90)" text-anchor="middle" class="tick">Position in genome ${b}</text>`;
      s += lens(k, L, x(genome(a).length) - L, top, side);
      return panel(`${many(p.blocks, 'block')}: ${num(p.inverted)} inverted, ${num(p.moved)} moved`, '', small(top + side + 42, `Dot plot of genome ${a} and genome ${b}`, s, clickable(k, L, x(genome(a).length) - L)));
    });
  }
  const notes = () => pairNames.map(k => {
    const list = P(k).notes, turned = list.filter(n => n.code === 'reverse_strand'), shifted = list.filter(n => n.code !== 'reverse_strand'), [a, b] = k, out = [];
    if (turned.length === 1) out.push(`A contig of genome ${b} (${esc(cutText(turned[0].contigB, 40))}) is written from the opposite strand than its partner in genome ${a}.`);
    if (turned.length > 1) out.push(`${num(turned.length)} contigs of genome ${b} are written from the opposite strand than their partners in genome ${a}.`);
    if (shifted.length === 1) out.push(`The two files start at different points of the circle. Base 1 of ${esc(cutText(shifted[0].contigA, 40))} is at base ${num(shifted[0].firstBaseOfAInB)} of ${esc(cutText(shifted[0].contigB, 40))}.`);
    if (shifted.length > 1) out.push(`${num(shifted.length)} contigs start at different points of the circle.`);
    return out.length ? `<p>${pairBadges(k)} ${out.join(' ')} This is a choice of the assembly, not a rearrangement.</p>` : '';
  }).join('');
  const syntenyTable = () => {
    const row = (name, pair, note) => ({ name, pair, note, closed: true });
    return wideTable('tab-synteny', 'The alignment in numbers', '', [row('Blocks', p => num(p.blocks)), row('Aligned part of the first genome', p => pct(p.afA)), row('Aligned part of the second genome', p => pct(p.afB)),
      row('Inverted blocks', p => num(p.inverted)), row('Moved blocks', p => num(p.moved)), row('Both inverted and moved', (p, k) => num(both(k)), 'counted in both rows above'),
      row('Half of the aligned bases are in', (p, k) => (D(k).blocks.length ? many(blocks(k).half, 'block') : '-')), row('90% of the aligned bases are in', (p, k) => (D(k).blocks.length ? many(blocks(k).most, 'block') : '-')),
      row('Longest block (bases)', (p, k) => (D(k).blocks.length ? num(blocks(k).lengths[0]) : '-'))]);
  };

  // ----- more -----
  function dotFigure(k) {
    const p = P(k), d = D(k), W = 1000, L = 84, side = 640, H = side + 70, a = p.first, b = p.second;
    const x = v => xOf(a, v, W - L - 20, L), y = v => 14 + side - xOf(b, v, side), ga = seqOf(a), gb = seqOf(b);
    if (!d.blocks.length) return none('No block aligns, so there is nothing to draw.');
    let s = rect(L, 14, W - L - 20, side, '#fff', '', `stroke="${COLOR.soft}"`);
    for (const t of niceTicks(genome(a).length, 6)) if (t <= genome(a).length) s += line(x(t + 1), 14, x(t + 1), 14 + side) + text(x(t + 1), side + 34, bp(t), 'middle', 'tick');
    for (const t of niceTicks(genome(b).length, 6)) if (t <= genome(b).length) s += line(L, y(t + 1), W - 20, y(t + 1)) + text(L - 8, y(t + 1) + 5, bp(t), 'end', 'tick');
    for (const c of ga.contigs.slice(1)) s += line(x(c.start), 14, x(c.start), 14 + side, COLOR.soft, 1, 'stroke-dasharray="2 4"');
    for (const c of gb.contigs.slice(1)) s += line(L, y(c.start), W - 20, y(c.start), COLOR.soft, 1, 'stroke-dasharray="2 4"');
    s += lens(k, L, W - L - 20, 14, side);
    for (const v of d.blocks) {
      const odd = v.inverted || v.moved, x1 = x(v.a), x2 = x(v.a + v.lengthA), y1 = y(v.forwardB), y2 = y(v.forwardB + v.lengthB);
      s += line(x1, v.strand ? y2 : y1, x2, v.strand ? y1 : y2, odd ? COLOR.diff : COLOR.path, odd ? 5 : 4, `stroke-linecap="round"${goMark(k, v.a)} data-tip="${esc(`${num(v.lengthA)} bases at ${where(a, v.a)} in ${a}, ${where(b, v.forwardB)} in ${b}, strand ${strandSign(v.strand)}${v.inverted ? ', inverted' : ''}${v.moved ? ', moved' : ''}`)}"`);
      if (odd) s += `<circle cx="${((x1 + x2) / 2).toFixed(1)}" cy="${((y1 + y2) / 2).toFixed(1)}" r="10" fill="none" stroke="${COLOR.diff}" stroke-width="2.5" pointer-events="none"/>`;
    }
    s += text((L + W) / 2, H - 6, `Position in genome ${a}`, 'middle', 'axis') + `<text transform="translate(16 ${14 + side / 2}) rotate(-90)" text-anchor="middle" class="axis">Position in genome ${b}</text>`;
    return panel(`Dot plot of genomes ${a} and ${b}: ${many(d.blocks.length, 'block')}, ${num(p.inverted)} inverted, ${num(p.moved)} moved. <span class="key"><i style="background:${COLOR.path}"></i>same order and direction</span> <span class="key"><i class="ring"></i>inverted or moved</span>`,
      'Each line is a region that aligns between the two genomes. Click a place to see it in level 4.', svg(W, H, `Dot plot of genome ${a} and genome ${b}`, s, clickable(k, L, W - L - 20)), 'dotplot');
  }
  function blockFigure(k) {
    const d = D(k), s = blocks(k);
    if (d.blocks.length < 2) return none(d.blocks.length ? 'There is only one block.' : 'No block aligns.');
    const edges = [0, 100, 1000, 10000, 100000, 1000000, Infinity], names = ['below 100 bases', '100 to 999 bases', '1,000 to 9,999 bases', '10,000 to 99,999 bases', '100,000 to 999,999 bases', '1 million bases or more'];
    const rows = names.map((name, i) => { const list = s.lengths.filter(v => v >= edges[i] && v < edges[i + 1]); return { label: cap(name), count: list.length, value: sumOf(list), fill: COLOR.path, tip: `${many(list.length, 'block')} with ${num(sumOf(list))} bases` }; }).filter((q, i, all) => all.slice(i).some(v => v.count) && all.slice(0, i + 1).some(v => v.count));
    return panel(`Length of the blocks: half of the aligned bases are in ${many(s.half, 'block')}, and 90% are in ${many(s.most, 'block')}`, 'Each bar is the number of aligned bases in blocks of this length. The text gives their part of all aligned bases, and the number of blocks.',
      rowChart({ items: rows, labelWidth: 250, label: 'Aligned bases by block length', show: q => (q.count ? `${pct(q.value / s.total, 1)} in ${many(q.count, 'block')}` : 'no block') }), 'blocks', [['Length of the block', 'Blocks', 'Aligned bases', 'Part of the aligned bases'], rows.map(q => [q.label, num(q.count), num(q.value), pct(q.value / s.total)])]);
  }
  const longBlocks = () => pairTables('tab-blocks', 'The longest blocks', 'Click a row to see its first base in level 4.', k => {
    const p = P(k), list = [...D(k).blocks].sort((u, v) => v.lengthA - u.lengthA).slice(0, 8), base = v => 100 * v.matches / Math.max(1, v.matches + v.mismatches);
    if (!list.length) return none('No block aligns.');
    return { title: list.length === 1 ? 'The block' : `The ${num(list.length)} longest blocks`, head: [`Position in ${k[0]}`, `Position in ${k[1]}`, 'Length', 'Strand', p.mode === 'proteins' ? 'Mismatches' : 'SNPs', 'Identity', 'Order'],
      rows: list.map(v => ({ go: goTo(k, v.a), cells: [cell(k[0], v.a), cell(k[1], v.forwardB), num(v.lengthA), strandSign(v.strand), num(v.mismatches), identityText(base(v)), [v.inverted && 'inverted', v.moved && 'moved'].filter(Boolean).join(', ') || 'same'] })) };
  }, { all: true });
  const how = () => method(['1. We find 21-mers that occur exactly once in each genome (anchors). 2. Each anchor grows to a maximal exact match. 3. Matches in the same order are joined into chains by dynamic programming. 4. The best chains are kept, so that each base is used at most once (one-to-one). 5. We search again inside the gaps of a chain. This finds, for example, a short inversion.',
    'A block is "inverted" if its strand differs from the main strand of its contig pair. A block is "moved" if it is not in the longest common order. Circular genomes are handled: the start point does not matter.'],
    ['chain score = matched bases - (1 + shift/10) for each change of diagonal', 'aligned part (AF) = bases in aligned columns (with N) / genome length', 'half of the aligned bases: we add up the blocks from long to short, until the sum is 50% of all bases of the first genome that are in blocks'], ['k', 'chainGap', 'lookBack', 'minBlock', 'stitchGap'], LINUX.synteny,
    ['nucmer reports overlapping alignments. We use each base only once', 'tools that keep repeats show many more short lines']);

  return { draw: () => {
    const note = notes();
    return section('synteny', { key: (note ? `<div class="note">${note}</div>` : '') + mapFigure() + smallDots(), table: syntenyTable() + downloads('blocks', 'Save all blocks', k => D(k).blocks.length),
      extra: [['fig-dots', () => together('fig-dots', { name: 'Large dot plots', key: 'dotplot', all: true, words: 'The same plots, larger. Each plot fills the width, so the scales differ.' }, dotFigure)],
        ['fig-blocks', () => together('fig-blocks', { name: 'Length of the blocks', all: true, words: 'Each bar is the number of aligned bases in blocks of this length. Each panel has its own scale.' }, blockFigure)], ['tab-blocks', longBlocks]], method: how() });
  } };
};
