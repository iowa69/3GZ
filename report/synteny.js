// synteny.js - level 3: which blocks of the genomes belong together, in which order and direction.
PARTS.synteny = R => {
  const { G, labels, three, once, pairNames, genome, seqOf, P, D, isOpen, badge, pairBadges, blocks, partners, where, cell, span, strandSign, goTo, goMark, clickable, lens, 
    figure, noGraph, panel, none, together, pairTables, tableBlock, wideTable, downloads, method, section, small } = R;
  const oddBlock = v => Boolean(v.inverted || v.moved), blockTip = (k, v) => `${num(v.lengthA)} bases: ${where(k[0], v.a)} in ${k[0]}, ${where(k[1], v.forwardB)} in ${k[1]}, strand ${strandSign(v.strand)}${v.inverted ? ', inverted' : ''}${v.moved ? ', moved' : ''}`;
  const both = k => D(k).blocks.filter(v => v.inverted && v.moved).length;
  const keyWords = `<span class="key"><i style="background:${COLOR.path}"></i>same order and direction</span> <span class="key"><i style="background:${COLOR.diff}"></i>inverted or moved</span>`;

  // A file does not tell the order of the contigs of a draft. For the graphs only: the contigs stand in the order of their partners in
  // the genome with the fewest contigs, and a contig on the other strand is turned. "mummerplot --layout" does the same.
  const steady = G.reduce((m, g) => (g.contigs.length < m.contigs.length ? g : m)).label;
  const layout = l => once('layout ' + l, () => {
    const list = seqOf(l).contigs, file = { changed: false, turned: 0, at: list.map(c => c.start), turn: list.map(() => false) };
    if (l === steady || list.length < 2) return file;
    const k = l < steady ? l + steady : steady + l, rows = partners(k)[k.indexOf(l)], order = rows.filter(q => q.main !== null).sort((x, y) => x.at - y.at).concat(rows.filter(q => q.main === null)).map(q => q.contig), at = [], turn = rows.map(q => q.main !== null && q.turned);
    let next = 1;
    for (const i of order) { at[i] = next; next += list[i].length + 1; }
    const turned = turn.filter(Boolean).length, moved = order.some((q, i) => q !== i);
    return moved || turned ? { changed: true, moved, turned, at, turn } : file;
  });
  // The two ends of a piece of genome l in the graph, as [end at the first base, end at the last base]
  const ends = (l, from, length) => { const i = contigAt(seqOf(l), from), c = seqOf(l).contigs[i], q = layout(l), a = from - c.start; return q.turn[i] ? [q.at[i] + c.length - a, q.at[i] + c.length - a - length] : [q.at[i] + a, q.at[i] + a + length]; };
  const joined = (k, v) => { const [a1, a2] = ends(k[0], v.a, v.lengthA), [b1, b2] = ends(k[1], v.forwardB, v.lengthB); return v.strand ? [a1, a2, b2, b1] : [a1, a2, b1, b2]; };       // a1 belongs to b1, and a2 to b2
  const drafts = labels.filter(l => layout(l).changed), pieces = l => genome(l).contigs.length;
  const turnedIn = drafts.filter(l => layout(l).turned), seeContigs = '<a href="#tab-partners">Table: each contig and its partner</a>';
  const draftWords = !drafts.length ? '' : `The file does not tell the order of the contigs of a draft (${drafts.map(l => `${l}: ${num(pieces(l))} contigs`).join(', ')}). For the graphs only, we sorted them by their place in genome ${steady}${turnedIn.length ? `, and we turned those on the other strand (${turnedIn.map(l => `${l}: ${num(layout(l).turned)}`).join(', ')})` : ''}. ${seeContigs}`;

  // All genomes below each other. The bands join each genome with the next one.
  function mapFigure() {
    const max = Math.max(...G.map(g => g.length)), wide = l => 950 * genome(l).length / max, X = (l, v) => 40 + wide(l) * (v - 1) / span(l), step = three ? 108 : 150, bar = 32, top = 36, rowOf = l => top + labels.indexOf(l) * step;
    const joins = labels.slice(1).map((l, i) => labels[i] + l);
    if (joins.every(k => !D(k).blocks.length)) return noGraph('fig-map', 'Map of the blocks', 'No block aligns, so there is nothing to draw.');
    let s = '';
    for (const k of joins) {
      const y0 = rowOf(k[0]) + bar, y1 = rowOf(k[1]);
      if (!D(k).blocks.length) s += text(500, (y0 + y1) / 2 + 5, `${k[0]} and ${k[1]}: no block aligns`, 'middle', 'axis');
      for (const odd of [false, true]) for (const v of D(k).blocks) {
        if (oddBlock(v) !== odd) continue;
        const [a1, a2, b1, b2] = joined(k, v), x1 = X(k[0], a1), u1 = X(k[1], b1), least = (from, to) => (Math.abs(to - from) < 0.6 ? from + (to < from ? -0.6 : 0.6) : to), x2 = least(x1, X(k[0], a2)), u2 = least(u1, X(k[1], b2));
        s += `<path d="M${x1.toFixed(1)} ${y0}L${x2.toFixed(1)} ${y0}L${u2.toFixed(1)} ${y1}L${u1.toFixed(1)} ${y1}Z" fill="${odd ? COLOR.diff : COLOR.path}" fill-opacity="${odd ? 0.75 : 0.38}" ${odd ? `stroke="${COLOR.diff}" stroke-width="1.5"` : ''}${goMark(k, v.a)} data-tip="${esc(blockTip(k, v))}"/>`;
      }
    }
    for (const l of labels) {
      const y = rowOf(l), at = layout(l).at.filter(v => v > 1), room = Math.min(2, 0.3 * wide(l) / Math.max(1, at.length));
      s += text(4, y + 26, l, 'start', 'genome', `fill="${COLOR[l]}"`) + rect(40, y, wide(l), bar, fillOf(l), `Genome ${l}: ${num(genome(l).length)} bases${pieces(l) > 1 ? ` in ${num(pieces(l))} contigs` : ''}`);
      for (const v of at) s += line(X(l, v), y, X(l, v), y + bar, '#fff', Math.max(0.4, room));
    }
    const last = labels[labels.length - 1];
    [labels[0], last].forEach((l, i) => { for (const t of niceTicks(genome(l).length, 8)) if (t < genome(l).length * 0.985) s += text(X(l, t + 1), i ? rowOf(l) + bar + 19 : top - 9, t ? bp(t) : '1', t ? 'middle' : 'start', 'tick'); });
    const odd = joins.map(k => D(k).blocks.filter(oddBlock).length), sum = sumOf(odd), what = three ? 'Map of all genomes' : 'Map of the two genomes', broken = labels.some(l => pieces(l) > 1);
    return figure('fig-map', sum ? `${what}. Inverted or moved blocks: ${three ? joins.map((k, i) => `${odd[i] ? num(odd[i]) : 'none'} between ${k[0]} and ${k[1]}`).join(', ') : num(sum)}` : `${what}: ${broken ? 'inside each contig, all blocks' : 'all blocks'} have the same order and direction`,
      `Each band joins a region of one genome with its partner in the genome below. White gaps have no partner.<br>${keyWords}${draftWords ? `<br>${draftWords}` : ''}${notes()}`, svg(1000, rowOf(last) + bar + 24, 'Map of the blocks of all genomes', s), 'map', undefined, { drafts: drafts.length });
  }
  // Dot plots next to each other: every pair at the same scale. size = the width of one plot
  function dotPlots(id, name, size, words, big) {
    const max = Math.max(...G.map(g => g.length)), L = 40, side = size - L - 8, top = 6;
    return together(id, { name, key: 'dotplot', side: true, all: true, words, more: { drafts: drafts.length } }, k => {
      const p = P(k), [a, b] = k, x = v => L + side * (v - 1) / max, y = v => top + side - side * (v - 1) / max, right = x(genome(a).length), high = y(genome(b).length), low = y(1);
      if (!D(k).blocks.length) return none('No block aligns, so there is nothing to draw.');
      let s = rect(L, high, right - L, low - high, '#fff', '', `stroke="${COLOR.soft}"`);
      for (const t of niceTicks(max, big ? 6 : 4)) if (t) { if (t <= genome(a).length) s += line(x(t + 1), high, x(t + 1), low) + text(x(t + 1), top + side + 16, bp(t).replace('.00', ''), 'middle', 'tick'); if (t <= genome(b).length) s += line(L, y(t + 1), right, y(t + 1)); }
      if (pieces(a) < 80) for (const v of layout(a).at) if (v > 1) s += line(x(v), high, x(v), low, COLOR.soft, 0.7, 'stroke-dasharray="2 4"');
      if (pieces(b) < 80) for (const v of layout(b).at) if (v > 1) s += line(L, y(v), right, y(v), COLOR.soft, 0.7, 'stroke-dasharray="2 4"');
      for (const odd of [false, true]) for (const v of D(k).blocks) if (oddBlock(v) === odd) {
        const [a1, a2, b1, b2] = joined(k, v), x1 = x(a1), x2 = x(a2), y1 = y(b1), y2 = y(b2);
        s += line(x1, y1, x2, y2, odd ? COLOR.diff : COLOR.path, odd ? 5 : 4, `stroke-linecap="round"${goMark(k, v.a)} data-tip="${esc(blockTip(k, v))}"`);
        if (odd && big) s += `<circle cx="${((x1 + x2) / 2).toFixed(1)}" cy="${((y1 + y2) / 2).toFixed(1)}" r="9" fill="none" stroke="${COLOR.diff}" stroke-width="2" pointer-events="none"/>`;
      }
      const sort = l => (layout(l).changed ? ' (contigs sorted)' : '');
      s += text(L + side / 2, top + side + 36, `Position in genome ${a}${sort(a)}`, 'middle', 'tick') + `<text transform="translate(${L - 12} ${top + side / 2}) rotate(-90)" text-anchor="middle" class="tick">Position in genome ${b}${sort(b)}</text>`;
      const plain = !layout(a).changed;                    // a click on the paper needs the order of the file
      if (plain) s += lens(k, L, right - L, high, low - high);
      return panel(many(p.blocks, 'block'), '', svg(size, top + side + 42, `Dot plot of genome ${a} and genome ${b}`, s, plain ? clickable(k, L, right - L) : ''));
    });
  }
  // Start point and strand are choices of the assembly: one short sentence for each pair, the details are in the table of the contigs
  const notes = () => pairNames.map(k => {
    const list = P(k).notes, turned = list.filter(n => n.code === 'reverse_strand').length, shifted = list.length - turned, [a, b] = k;
    if (!list.length || [a, b].some(l => layout(l).changed)) return '';           // for a draft, draftWords says it
    const what = pieces(a) + pieces(b) === 2 ? [shifted ? 'begin at different points of the circle' : '', turned ? 'are written from opposite strands' : ''].filter(Boolean).join(' and ') : '';
    return `<br>${pairBadges(k)} ${what ? `The two files ${what}.` : `${[turned ? `${many(turned, 'contig')} of genome ${b} ${isAre(turned)} written from the other strand` : '', shifted ? `${many(shifted, 'contig')} of genome ${a} ${shifted === 1 ? 'begins' : 'begin'} at another point of the circle` : ''].filter(Boolean).join(', and ')}.`} This is a choice of the assembly, not a rearrangement. ${seeContigs}`;
  }).join('');
  const syntenyTable = () => {
    const row = (name, pair, note) => ({ name, pair, note, closed: true });
    return wideTable('tab-synteny', 'The alignment in numbers', '', [row('Blocks', p => num(p.blocks)), row('Aligned part of the first genome', p => pct(p.afA)), row('Aligned part of the second genome', p => pct(p.afB)),
      row('Inverted blocks', (p, k) => num(p.inverted) + (both(k) ? ` (${num(both(k))} of them also moved)` : '')), row('Moved blocks', (p, k) => num(p.moved) + (both(k) ? ` (${num(both(k))} of them also inverted)` : '')),
      row('Blocks with 50% / 90% of bases', (p, k) => (D(k).blocks.length ? `${num(blocks(k).half)} / ${num(blocks(k).most)}` : '-')),
      row('Longest block (bases)', (p, k) => (D(k).blocks.length ? num(blocks(k).lengths[0]) : '-'))]);
  };

  // ----- more -----
  // One row for each contig and each other genome. On the screen: contigs without a good partner first, then the longest ones.
  const partnerTable = () => {
    const list = labels.flatMap(l => genome(l).contigs.map((c, i) => ({ l, c, i }))).flatMap(({ l, c, i }) => labels.filter(x => x !== l).map(x => { const k = l < x ? l + x : x + l; return { k, l, x, c, ...partners(k)[k.indexOf(l)][i] }; }));
    const depth = G.some(g => g.reads?.contigDepth), share = q => (q.length ? q.aligned / q.length : 0), most = 20;
    const cells = (q, bad) => {
      const g = seqOf(q.x), name = q.main === null ? '' : g.contigs[q.main].name, from = q.main === null ? 0 : g.contigs[q.main].start, d = genome(q.l).reads?.contigDepth?.[q.contig];
      return [badge(q.l) + ' ' + esc(cutText(q.c.name, 20)), num(q.length), q.c.gc === null ? '-' : fix(q.c.gc) + '%', bad ? badge(q.x) : `in ${q.x}`, pct(share(q), 1), q.main === null ? 'none' : esc(cutText(name, 20)), q.main === null ? '-' : pct(q.mainBases / q.length, 1), q.main === null ? '-' : `${num(q.there[0] - from + 1)} to ${num(q.there[1] - from + 1)}`, q.main === null ? '-' : q.turned ? '-' : '+', num(q.blocks), isOpen(q.k) ? num(q.snps) : 'not counted', ...(depth ? [d === undefined || d === null ? '-' : fix(d, 1) + 'x'] : [])];
    };
    const head = ['Contig', 'Length', 'GC', 'Compared with', 'Aligned part', 'Main partner', 'Aligned with it', 'Place there', 'Strand', 'Blocks', 'SNPs', ...(depth ? ['Depth'] : [])], poor = list.filter(q => share(q) < 0.5), sorted = [...poor.sort((x, y) => y.length - x.length), ...list.filter(q => share(q) >= 0.5).sort((x, y) => y.length - x.length)], few = list.length <= most;
    const lost = list.filter(q => q.main === null).length;
    return tableBlock('tab-partners', 'Each contig and its partner', `One row for each contig and each other genome. The main partner is the contig with most aligned bases. If much less is aligned with it than in total, the contig is split over several partners.${lost ? ' A contig without a partner can be a plasmid, extra DNA or contamination.' : ''} ${few ? '' : `Here: contigs with less than 50% aligned first, then the longest ones (${num(most)} of ${num(list.length)} rows).`}`, head, (few ? list : sorted.slice(0, most)).map(q => cells(q, true)), { all: few ? undefined : { count: list.length, head, rows: () => list.map(q => { const row = cells(q, false); row[0] = `${q.l} ${esc(q.c.name)}`; return row; }) } });
  };
  // Side by side, with the same scale: all aligned bases = 100%
  function blockFigure(k) {
    const d = D(k), s = blocks(k);
    if (!d.blocks.length) return none('No block aligns.');
    const edges = [0, 100, 1000, 10000, 100000, 1000000, Infinity], names = ['below 100 bases', '100 to 999', '1,000 to 9,999', '10,000 to 99,999', '100,000 to 999,999', '1 million or more'];
    const rows = names.map((name, i) => { const list = s.lengths.filter(v => v >= edges[i] && v < edges[i + 1]); return { label: name, count: list.length, value: sumOf(list) }; }), draw = rows.map((q, i) => {
      const y = i * 42, w = 332 * q.value / s.total;
      return text(4, y + 14, q.label, 'start', 'tick') + text(336, y + 14, q.count ? `${pct(q.value / s.total, 1)} in ${many(q.count, 'block')}` : 'no block', 'end', 'tick strong') + rect(4, y + 19, 332, 14, '#fff', '', `stroke="${COLOR.line}"`) + (q.value ? rect(4, y + 19, Math.max(1.5, w), 14, COLOR.path, `${many(q.count, 'block')} with ${num(q.value)} bases`) : '');
    }).join('');
    return panel(d.blocks.length === 1 ? 'one block' : `half of the bases in ${many(s.half, 'block')}, 90% in ${many(s.most, 'block')}`, '', small(rows.length * 42, `Aligned bases by block length, genomes ${k[0]} and ${k[1]}`, draw), 'blocks', [['Length of the block (bases)', 'Blocks', 'Aligned bases', 'Part of the aligned bases'], rows.map(q => [q.label, num(q.count), num(q.value), pct(q.value / s.total)])]);
  }
  const longBlocks = () => pairTables('tab-blocks', 'The longest blocks', 'Click a row to see its first base in level 4.', k => {
    const p = P(k), list = [...D(k).blocks].sort((u, v) => v.lengthA - u.lengthA).slice(0, 8), base = v => 100 * v.matches / Math.max(1, v.matches + v.mismatches);
    if (!list.length) return none('No block aligns.');
    return { title: list.length === 1 ? 'The block' : `The ${num(list.length)} longest blocks`, head: [`Position in ${k[0]}`, `Position in ${k[1]}`, 'Length', 'Strand', p.mode === 'proteins' ? 'Mismatches' : 'SNPs', 'Identity', 'Order'],
      rows: list.map(v => ({ go: goTo(k, v.a), cells: [cell(k[0], v.a), cell(k[1], v.forwardB), num(v.lengthA), strandSign(v.strand), num(v.mismatches), identityText(base(v)), [v.inverted && 'inverted', v.moved && 'moved'].filter(Boolean).join(', ') || 'same'] })) };
  }, { all: true }) + downloads('blocks', 'Save all blocks', k => D(k).blocks.length);
  const how = () => method(['1. We find 21-mers that occur exactly once in each genome (anchors). 2. Each anchor grows to a maximal exact match. 3. Matches in the same order are joined into chains by dynamic programming. 4. The best chains are kept, so that each base is used at most once (one-to-one). 5. We search again inside the gaps of a chain. This finds, for example, a short inversion.',
    'A block is "inverted" if its strand differs from the main strand of its contig pair. A block is "moved" if it is not in the longest common order. Circular genomes are handled: the start point does not matter.'],
    ['chain score = matched bases - (1 + shift/10) for each change of diagonal', 'aligned part (AF) = bases in aligned columns (with N) / genome length', 'half of the aligned bases: we add up the blocks from long to short, until the sum is 50% of all bases of the first genome that are in blocks'], ['k', 'chainGap', 'lookBack', 'minBlock', 'stitchGap'], LINUX.synteny,
    ['nucmer reports overlapping alignments. We use each base only once', 'tools that keep repeats show many more short lines']);

  return { draw: () => {
    const dots = dotPlots('fig-dotplot', three ? 'Dot plot of each pair: all plots have the same scale' : 'Dot plot', 340, `Each line is a region that aligns. The grid has the same steps on both axes. The colours are the same as in the map.${draftWords ? '' : ' Click a place to see it in level 4. <span class="key"><i class="open-place"></i>open in level 4 now</span>'}`);
    return section('synteny', { key: mapFigure() + (three ? dots + syntenyTable() : `<div class="beside">${dots}${syntenyTable()}</div>`),
      extra: [['tab-partners', partnerTable], ['fig-dots', () => dotPlots('fig-dots', 'Large dot plots', 500, `The same plots, larger. All plots have the same scale, and the grid has the same steps on both axes. ${keyWords} A ring marks each inverted or moved block, because some are very short.`, true)],
        ['fig-blocks', () => together('fig-blocks', { name: 'Length of the blocks', side: true, all: true, words: 'Each bar is the part of all aligned bases that lies in blocks of this length. The frame is 100%, so all panels have the same scale.' }, blockFigure)], ['tab-blocks', longBlocks]], method: how() });
  } };
};
