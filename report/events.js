// events.js - level 5: pieces of 50 bases or more that are extra, divergent, inverted or moved.
PARTS.events = R => {
  const { G, labels, three, pairNames, P, D, isOpen, badge, pairBadges, genome, where, cell, xOf, span, goTo, goMark, placeTicks, pieces, mobile, KINDS, kindFill, cite,
    figure, noGraph, panel, none, together, pairTables, wideTable, downloads, method, section, small, smallBars } = R;
  const nothing = k => `There is no structural difference of 50 bases or more between ${k[0]} and ${k[1]}.`;
  const far = k => P(k).mode === 'proteins' && !P(k).copies, anyPiece = pairNames.some(k => pieces(k).length);
  const kindColor = kind => (kind.startsWith('only ') ? COLOR[kind.slice(5)] : COLOR.diff), colors = kind => (kind === 'divergent' ? '#fff' : kindFill(kind));

  const pin = (k, e, x, y, r) => { // circle = extra piece, hollow circle = divergent, diamond = inverted or moved
    const tip = `${num(e.length)} bases at ${where(e.label, e.start)} in genome ${e.label}: ${e.kind}, ${e.note}. ${many(e.genes, 'predicted gene')}`, go = goMark(k, e.focus), color = kindColor(e.kind);
    return e.kind === 'inverted' || e.kind === 'moved' ? `<path d="M${x.toFixed(1)} ${(y - r - 1).toFixed(1)}l${r + 1} ${r + 1}l${-r - 1} ${r + 1}l${-r - 1} ${-r - 1}z" fill="${color}" fill-opacity=".75" stroke="#fff" data-tip="${esc(tip)}"${go}/>`
      : `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${r}" fill="${e.kind === 'divergent' ? '#fff' : color}" fill-opacity=".75" stroke="${e.kind === 'divergent' ? COLOR.diff : '#fff'}" stroke-width="${e.kind === 'divergent' ? 2.5 : 1}" data-tip="${esc(tip)}"${go}/>`;
  };
  // Bases in the pieces of each kind: one small panel for each pair, with the same scale
  const basesOf = (k, kind) => sumOf(pieces(k).filter(e => e.kind === kind).map(e => e.length));
  const keyFigure = () => {
    const max = Math.max(1, ...pairNames.flatMap(k => KINDS(k).map(q => basesOf(k, q))));
    return together('fig-events', { name: `Pieces of 50 bases or more: ${listOf(pairNames.map(k => `${num(pieces(k).length)} between ${k[0]} and ${k[1]}`))}`, key: 'events', side: true, all: true, words: `The length of a bar is the number of bases in all pieces of this kind. All panels have the same scale. For divergent, inverted and moved pieces, this is the length in the first genome.` }, k => {
      const list = pieces(k);
      if (!list.length) return none(nothing(k));
      return panel(`largest: ${many(list[0].length, 'base')}`, '', smallBars(`Bases in the pieces between ${k[0]} and ${k[1]}`, KINDS(k).map(q => { const own = list.filter(e => e.kind === q), n = basesOf(k, q); return [cap(q), n, kindColor(q) === COLOR.diff ? (q === 'divergent' ? '#fff' : COLOR.diff) : kindFill(q), own.length ? `${bp(n)} in ${num(own.length)}` : 'none', q === 'divergent' ? `stroke="${COLOR.diff}" stroke-width="2.5"` : '']; }), 78, max),
        '', [['Kind', 'Pieces', 'Bases', 'Longest', 'Also found elsewhere', 'Predicted genes in them'], KINDS(k).map(r => { const own = list.filter(e => e.kind === r); return [cap(r), num(own.length), num(sumOf(own.map(e => e.length))), own.length ? num(own[0].length) : '-', r.startsWith('only ') ? num(own.filter(e => e.copy).length) : '-', num(sumOf(own.map(e => e.genes)))]; })]);
    });
  };
  // Where the pieces are, with all genomes below each other. In each row: the pieces that only this genome has, against each other genome.
  function placesFigure() {
    if (!anyPiece) return noGraph('fig-places', 'Where the pieces are', 'There is no structural difference of 50 bases or more.');
    const biggest = Math.max(1000, ...pairNames.map(k => pieces(k)[0]?.length || 0)), decades = Math.ceil(log10(biggest) - 0.0001), H = 84, L = 122, longest = Math.max(...G.map(g => g.length));
    let s = '', y0 = 40;
    for (const l of labels) {
      const wide = (1000 - L) * genome(l).length / longest, X = p => xOf(l, p, wide, L);
      s += text(0, y0 - 14, l, 'start', 'genome', `fill="${COLOR[l]}"`) + rect(L, y0 - 32, wide, 14, fillOf(l), `Genome ${l}: ${num(genome(l).length)} bases`);
      for (const k of pairNames.filter(q => q.includes(l))) {
        const list = pieces(k).filter(e => e.label === l), y = v => y0 + H * (1 - (log10(Math.max(50, v)) - log10(50)) / (decades - log10(50)));
        for (const t of [100, 10000, 1000000]) if (t <= Math.pow(10, decades) * 1.01) s += line(L, y(t), L + wide, y(t)) + text(L - 6, y(t) + 5, bp(t).replace('.0', '').replace('.00', ''), 'end', 'tick');
        s += text(0, y0 + H / 2 + 5, `against ${l === k[0] ? k[1] : k[0]}`, 'start', 'tick strong');
        for (const e of list) { const x = X(e.start + e.length / 2); s += line(x, y0 + H, x, y(e.length), kindColor(e.kind), 1.2, 'stroke-opacity=".5"'); }
        for (const e of list) s += pin(k, e, X(e.start + e.length / 2), y(e.length), 4.5);
        if (!list.length) s += text(L + wide / 2, y0 + H / 2 + 5, 'no piece', 'middle', 'tick');
        s += line(L, y0 + H, L + wide, y0 + H, COLOR.soft, 1.5);
        y0 += H + 16;
      }
      s += placeTicks(l, y0 + 4, L, L + wide); y0 += 62;
    }
    const spots = 20, count = (k, l) => { const c = new Array(spots).fill(0); for (const e of pieces(k)) if (e.label === l) c[Math.min(spots - 1, Math.floor(spots * (e.start - 1) / span(l)))]++; return c; }, columns = pairNames.flatMap(k => [...k].map(l => [k, l, count(k, l)]));
    return figure('fig-places', `Where the pieces are: all genomes at the same scale`, `Each pin is one piece, and its height is its size (logarithmic). Filled circle: extra piece. Hollow circle: divergent. Diamond: inverted or moved. Divergent, inverted and moved pieces stand only in the row of the first genome of the pair.`, svg(1000, y0 - 44, 'Position of the structural differences in all genomes', s), 'places',
      [['Part of the genome', ...columns.map(([k, l]) => `${badge(l)} against ${l === k[0] ? k[1] : k[0]}`)], Array.from({ length: spots }, (_, i) => [`${5 * i}% to ${5 * i + 5}%`, ...columns.map(q => num(q[2][i]))])]);
  }
  const eventTable = () => {
    const row = (name, pair, note) => ({ name, pair, note, closed: true }), only = (i, f) => (p, k) => f(pieces(k).filter(e => e.kind === `only ${k[i]}`), k), of = (kind, f) => (p, k) => f(pieces(k).filter(e => e.kind === kind));
    const size = list => (list.length ? `${num(list.length)}<br>(${many(sumOf(list.map(e => e.length)), 'base')})` : '0'), copies = i => (p, k) => num(pieces(k).filter(e => e.kind === `only ${k[i]}` && e.copy).length);
    return wideTable('tab-pieces', 'The structural differences in numbers', '', [row('All pieces of 50 bases or more', (p, k) => num(pieces(k).length)), row('Only in the first genome', only(0, size)), row('Only in the second genome', only(1, size)), row('Divergent', of('divergent', size)), row('Inverted', of('inverted', size), 'a block that is inverted and moved is counted here'), row('Moved', of('moved', size)),
      row('Largest piece (bases)', (p, k) => (pieces(k).length ? num(pieces(k)[0].length) : '-')), row('Extra copies, first genome', copies(0), 'the other genome has 80% or more of the 21-mers'), row('Extra copies, second genome', copies(1)), row('Predicted genes in extra pieces', (p, k) => num(sumOf(pieces(k).filter(e => e.kind.startsWith('only ')).map(e => e.genes)))),
      row('Extra pieces with the size of an IS', (p, k) => num(mobile(k[0], k).all + mobile(k[1], k).all), '700 to 2,500 bases')]);
  };

  // ----- more -----
  function eventFigure(k) {
    const list = pieces(k), rows = KINDS(k), W = 1000, L = 190, top = 10, H = rows.length * 58 + 60;
    if (!list.length) return none(nothing(k));
    const max = Math.max(1000, ...pairNames.map(q => pieces(q)[0]?.length || 0)), decades = Math.ceil(log10(max) - 0.0001), x = v => L + (W - L - 110) * (log10(v) - log10(50)) / (decades - log10(50));
    let s = '';
    for (const t of [50, 100, 1000, 10000, 100000, 1000000, 10000000]) if (t <= Math.pow(10, decades) * 1.01) s += line(x(t), top, x(t), H - 50) + text(x(t), H - 30, bp(t), 'middle', 'tick');
    rows.forEach((r, i) => {
      const own = list.filter(e => e.kind === r), y = top + 29 + i * 58;
      s += text(L - 14, y + 6, cap(r), 'end', 'value') + line(L, y, W - 110, y);
      own.forEach((e, n) => { s += pin(k, e, x(Math.max(50, e.length)), y + ((n * 7) % 5 - 2) * 7, 7); });
      s += text(W - 100, y - 2, num(own.length), 'start', 'value') + text(W - 100, y + 16, bp(sumOf(own.map(e => e.length))), 'start', 'tick');
    });
    s += text((L + W - 110) / 2, H - 6, 'Size (logarithmic)', 'middle', 'axis');
    return panel(`${many(list.length, 'piece')}, the largest has ${many(list[0].length, 'base')}`, '', svg(W, H, 'Structural differences by size', s));
  }
  function sizesFigure(k) {
    const p = P(k), list = pieces(k).filter(e => e.kind === `only ${p.first}` || e.kind === `only ${p.second}` || e.kind === 'divergent'), edges = [50, 200, IS_SIZE[0], IS_SIZE[1] + 1, 10000, 50000, Infinity];
    if (!list.length) return none('No piece is extra or divergent.');
    const names = ['50 to 199', '200 to 699', '700 to 2,500 (IS size)', '2,501 to 9,999', '10,000 to 49,999', '50,000 or more'], kinds = [`only ${p.first}`, `only ${p.second}`, 'divergent'], fills = [fillOf(p.first), fillOf(p.second), COLOR.diff];
    const cells = names.map((_, i) => kinds.map(k => list.filter(e => e.kind === k && e.length >= edges[i] && e.length < edges[i + 1]))), is = list.filter(e => e.kind !== 'divergent' && e.length >= IS_SIZE[0] && e.length <= IS_SIZE[1]), again = mobile(p.first, k).again + mobile(p.second, k).again;
    return panel(is.length ? `Size groups: ${many(is.length, 'extra piece')} ${is.length === 1 ? 'has' : 'have'} the size of an insertion sequence, and ${num(again)} ${again === 1 ? 'occurs' : 'occur'} again in the same genome` : 'Size groups: no extra piece has the size of an insertion sequence', `<span class="key"><i style="background:${COLOR[p.first]}"></i>only ${p.first}</span><span class="key"><i style="background:${COLOR[p.second]}"></i>only ${p.second}</span><span class="key"><i style="background:${COLOR.diff}"></i>divergent</span>`,
      groupChart({ groups: names.map((label, i) => ({ label, bars: kinds.map((k, j) => ({ value: cells[i][j].length, fill: fills[j], tip: `${many(cells[i][j].length, 'piece')} (${k}) with ${label} bases, ${num(sumOf(cells[i][j].map(e => e.length)))} bases in all` })) })), xTitle: 'Size of the piece (bases)', yTitle: 'Pieces', label: 'Size of the pieces' }), 'sizes',
      [['Size (bases)', ...kinds.map(k => `${cap(k)}: pieces`), ...kinds.map(k => `${cap(k)}: bases`)], names.map((n, i) => [n, ...cells[i].map(q => num(q.length)), ...cells[i].map(q => num(sumOf(q.map(e => e.length))))])]);
  }
  const share = e => (e.share === undefined ? '-' : e.share === null ? 'not known' : `${pct(e.share, 0)}${e.copy ? ' (a copy)' : ''}`);
  const cells = (e, plain) => [plain ? e.kind : `<span class="nowrap">${e.kind}</span>`, plain ? e.label : badge(e.label), plain ? where(e.label, e.start) : cell(e.label, e.start), num(e.length), e.gc === null ? '-' : fix(e.gc, 1) + '%', num(e.genes), share(e), plain ? e.note : esc(e.note)];
  const eventLists = () => pairTables('tab-events', 'The largest pieces', '"Found elsewhere" is the part of the 21-mers of this piece that the other genome has. With 80% or more, the piece is an extra copy.', k => {
    const list = pieces(k), head = ['Kind', 'Genome', 'Position', 'Length', 'GC content', 'Predicted genes', 'Found elsewhere', 'Note'];
    if (!list.length) return none(nothing(k));
    return { title: list.length > 10 ? `The 10 largest of ${num(list.length)} pieces` : allOf(list.length, 'piece'), head, rows: list.slice(0, 10).map(e => ({ go: goTo(k, e.focus), cells: cells(e) })), all: { head, count: list.length, rows: () => list.map(e => cells(e, true)) } };
  }, { all: true });
  const how = () => method(['We list indels of 50 bases or more inside blocks, and all segments outside the blocks. Blocks and segments together contain every base exactly once.', '"Also found elsewhere" means: at least 80% of the 21-mers of this piece occur in the other genome. Then the piece is probably an extra copy of a repeat.', '"Divergent": both genomes have a piece here, of similar size (the shorter is at least half of the longer), but the pieces do not align at 80% identity.',
    `Most insertion sequences have 700 to 2,500 bases (${cite('mahillon1998')}).`], ['Predicted genes in a piece = genes with at least half of their bases inside the piece', 'A piece occurs again in the same genome if at least 80% of its 21-mers occur two times or more in this genome (both strands)', 'GC content of a piece = (G + C) / (A + C + G + T) of the piece'], ['largeEvent', 'copyShare', 'pairedSize', 'breakIdentity', 'breakScore'], LINUX.events,
    ['other tools use other smallest sizes for a structural variant', 'the exact ends of a piece can move if its two ends are the same (a repeat)']);

  return { draw: () => section('events', {
    key: pairNames.filter(far).map(k => `<div class="note"><p>${pairBadges(k)} These genomes are very different. Most pieces are listed because they do not align, not because a piece was gained or lost.</p></div>`).join('') + keyFigure() + placesFigure(), table: eventTable(),
    extra: anyPiece ? [['fig-pieces', () => together('fig-pieces', { name: 'Every piece by its size', key: 'events', all: true, words: 'Each mark is one difference. Diamonds are inverted or moved pieces. The numbers on the right are the count and the sum of the bases. All panels have the same scale.' }, eventFigure)],
      ['fig-sizes', () => together('fig-sizes', { name: 'Size groups of the pieces', all: true, words: 'Each panel has its own scale.' }, sizesFigure)],
      ['tab-events', () => eventLists() + downloads('segments', 'Save all unaligned segments') + '<p class="small">These files have the unaligned segments only. Indels of 50 bases or more are also in the files of level 6. Inverted and moved blocks are in the files of level 3.</p>']] : [], method: how() }) };
};
