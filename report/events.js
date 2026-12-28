// events.js - level 5: pieces of 50 bases or more that are extra, divergent, inverted or moved.
//
// pieces(k) (core.js) is the list of one pair. rows() joins the lists of all pairs: a piece that A and B have and C does not
// have is in the lists of the pairs AC and BC, but it is one piece, so it is one row here.
PARTS.events = R => {
  const { G, labels, three, pairNames, P, D, isOpen, badge, pairBadges, who, genome, seqOf, once, gapRows, where, cell, xOf, span, across, goFrom, pieces, mobile, KINDS, kindFill, cite,
    figure, noGraph, panel, none, together, forEqual, table, saveTable, wideTable, fastaButton, listenFasta, downloads, method, section, small } = R;
  const nothing = k => `There is no structural difference of 50 bases or more between ${k[0]} and ${k[1]}.`;
  const far = k => P(k).mode === 'proteins' && !P(k).copies, tag = k => (three ? k : ''), otherOf = (k, l) => (k[0] === l ? k[1] : k[0]);
  const isTurned = kind => kind === 'inverted' || kind === 'moved', names = list => listOf([...list].sort());

  // ----- every piece one time, for all genomes together -----
  // { kind: extra | divergent | inverted | moved, places: { A: { start, length }, ... }, pairs: ['AC', ...], e: the entry of the first pair }
  // places = the genomes that have an extra piece. For the other kinds it is the place in each genome that takes part.
  const rows = () => once('piece rows', () => {
    const list = [], like = (u, start, length) => u && Math.min(u.start + u.length, start + length) - Math.max(u.start, start) >= 0.5 * Math.max(u.length, length);
    for (const k of pairNames) for (const e of pieces(k)) {
      const l = e.label, o = otherOf(k, l), kind = e.kind.startsWith('only ') ? 'extra' : e.kind, extra = kind === 'extra';
      let row = list.find(r => r.kind === kind && like(r.places[l], e.start, e.length) && !(extra && r.places[o]));
      if (!row && three) {                                 // the third genome has the same piece, and it differs from o in the same way
        const h = labels.find(x => x !== l && x !== o), q = l < h ? l + h : h + l, with3 = h < o ? h + o : o + h;
        const to = isOpen(q) ? across(q, l, e.start + (e.length >> 1)) : null;
        if (to && to.p !== null) row = list.find(r => { const u = r.places[h]; return r.kind === kind && u && !r.places[l] && r.pairs.includes(with3) && to.p >= u.start && to.p < u.start + u.length && Math.min(u.length, e.length) >= 0.5 * Math.max(u.length, e.length); });
      }
      if (!row) list.push(row = { kind, places: {}, pairs: [], e });
      row.places[l] = row.places[l] || { start: e.start, length: e.length };
      row.pairs.push(k);
      if (extra || row.places[o]) continue;                // the place in the second genome of the pair
      const x = kind === 'divergent' ? D(k).segments[1].find(s => s.kind === 'divergent' && s.length === e.partner && s.partner === e.length) : D(k).blocks.find(b => b.a === e.start && b.lengthA === e.length);
      if (x) row.places[o] = kind === 'divergent' ? { start: x.start, length: x.length } : { start: x.forwardB, length: x.lengthB };
    }
    return list.sort((x, y) => y.e.length - x.e.length || x.e.start - y.e.start);
  });
  const against = (r, l) => [...new Set(r.pairs.filter(k => k.includes(l)).map(k => otherOf(k, l)))].sort().join('');      // the genomes that differ from l here
  const lacks = r => labels.filter(l => !r.places[l] && r.pairs.some(k => k.includes(l)));
  const wordsOf = r => { const has = Object.keys(r.places); return r.kind === 'extra' ? `extra piece in ${names(has)}, not in ${lacks(r).join(' or ')}` : r.kind === 'divergent' ? `${names(has)} have other DNA at this place (divergent)` : `${r.kind}: the piece is in ${names(has)}, but ${r.kind === 'inverted' ? 'in another direction' : 'in another place'}`; };

  // circle = extra piece, hollow circle = divergent, diamond = inverted or moved
  const mark = (kind, x, y, r, color, tip, go) => { const more = `data-tip="${esc(tip)}"${go ? ` data-go="${go}"` : ''}`;
    return isTurned(kind) ? `<path d="M${x.toFixed(1)} ${(y - r - 1).toFixed(1)}l${r + 1} ${r + 1}l${-r - 1} ${r + 1}l${-r - 1} ${-r - 1}z" fill="${COLOR.diff}" fill-opacity=".8" stroke="#fff" ${more}/>`
      : `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${r}" fill="${kind === 'divergent' ? '#fff' : color}" fill-opacity=".8" stroke="${kind === 'divergent' ? COLOR.diff : '#fff'}" stroke-width="${kind === 'divergent' ? 2.5 : 1}" ${more}/>`; };
  const KEY = `<span class="key"><i style="width:13px;height:13px;border-radius:50%;background:${COLOR.ink}"></i>extra piece</span><span class="key"><i class="ring" style="width:14px;height:14px"></i>other DNA (divergent)</span><span class="key"><i style="width:11px;height:11px;border-radius:1px;transform:rotate(45deg);background:${COLOR.diff}"></i>inverted or moved</span>`;

  // The key graph: all genomes on one map. One row for each group of genomes that differ from this genome.
  function mapFigure() {
    const all = rows();
    if (!all.length) return noGraph('fig-places', 'Where the pieces are', three ? 'There is no structural difference of 50 bases or more between these genomes.' : nothing(pairNames[0]));
    const lanes = labels.map(l => { const m = new Map(); for (const r of all) if (r.places[l]) { const key = against(r, l); if (!m.has(key)) m.set(key, []); m.get(key).push(r); } return [l, [...m].sort((x, y) => x[0].length - y[0].length || (x[0] < y[0] ? -1 : 1))]; });
    // A group with few pieces beside a large group gets a low row, so the map stays small
    const large = q => q[1].length > 4 || q[1].length === Math.max(...lanes.flatMap(x => x[1].map(z => z[1].length))), many3 = lanes.reduce((n, q) => n + q[1].filter(large).length, 0), highOf = q => (!large(q) ? 32 : many3 > 6 ? 40 : 58);
    const L = 184, W = 1000, longest = Math.max(...G.map(g => g.length)), X = (l, p) => xOf(l, p, (W - L - 8) * genome(l).length / longest, L), decades = Math.ceil(log10(Math.max(1000, all[0].e.length)) - 0.0001);
    let s = '', y = 4;
    for (const [l, own] of lanes) {
      const end = X(l, span(l));
      s += text(0, y + 24, l, 'start', 'genome', `fill="${COLOR[l]}"`);
      if (!own.length) { s += text(32, y + 20, 'no piece differs', 'start', 'tick'); y += 30; }
      for (const q of own) {
        const [key, list] = q, H = highOf(q), base = y + H, Y = v => y + 6 + (H - 6) * (1 - (log10(Math.max(50, v)) - log10(50)) / (decades - log10(50))), size = `${many(list.length, 'piece')}`, name = `${names(key)} ${key.length === 1 ? 'differs' : 'differ'}`;
        s += large(q) ? text(32, y + 17, name, 'start', 'strong') + text(32, y + 35, size, 'start', 'tick') + (H > 50 ? text(32, y + 52, bp(sumOf(list.map(r => r.places[l].length))), 'start', 'tick') : '') : `<text x="32" y="${y + 20}" class="strong">${name}<tspan class="tick" dx="7" style="font-weight:400">${size}</tspan></text>`;
        if (large(q)) for (const t of [100, 10000, 1000000]) if (t < Math.pow(10, decades)) s += line(L, Y(t), end, Y(t)) + text(L - 7, Y(t) + 5, bp(t).replace('.0', '').replace('.00', ''), 'end', 'tick');
        for (const r of list) { const u = r.places[l], x = X(l, u.start + u.length / 2); s += line(x, base, x, Y(u.length), r.kind === 'extra' ? COLOR[l] : COLOR.diff, 1.2, 'stroke-opacity=".55"'); }
        s += line(L, base, end, base, COLOR.soft);
        for (const r of list) { const u = r.places[l]; s += mark(r.kind, X(l, u.start + u.length / 2), Y(u.length), 5, COLOR[l], `${many(u.length, 'base')} at ${where(l, u.start)} of genome ${l}: ${wordsOf(r)}`, goFrom(l, u.start, u.start + u.length)); }
        y += H + 5;
      }
      // the genome at its true size: grey = no piece of this level, colour or plum = a piece
      s += rect(L, y - 2, end - L, 12, COLOR.same, `Genome ${l}: ${num(genome(l).length)} bases`);
      for (const [, list] of own) for (const r of list) { const u = r.places[l]; s += rect(X(l, u.start), y - 2, Math.max(1.3, X(l, u.start + u.length) - X(l, u.start)), 12, r.kind === 'extra' ? COLOR[l] : COLOR.diff); }
      if (seqOf(l).contigs.length > 1 && seqOf(l).contigs.length <= 200) for (const c of seqOf(l).contigs.slice(1)) s += line(X(l, c.start), y - 4, X(l, c.start), y + 12, COLOR.ink, 1);
      y += 26;
    }
    s = niceTicks(longest, 8).filter(t => t < longest * 0.985).map(t => { const x = L + (W - L - 8) * t / longest; return line(x, 2, x, y - 10, '#EDF0F5') + text(x, y + 8, t ? bp(t) : '1', t ? 'middle' : 'start', 'tick'); }).join('') + s + text((L + W) / 2, y + 30, 'Position in each genome', 'middle', 'axis');
    const owners = new Map(); for (const r of all) if (r.kind === 'extra') { const key = `in ${names(Object.keys(r.places))}, not in ${lacks(r).join(' or ')}`; owners.set(key, (owners.get(key) || 0) + 1); }
    const others = all.filter(r => r.kind !== 'extra').length, spots = 20, columns = lanes.flatMap(([l, own]) => own.map(([key, list]) => { const c = new Array(spots).fill(0); for (const r of list) c[Math.min(spots - 1, Math.floor(spots * (r.places[l].start - 1) / span(l)))]++; return [l, key, c]; }));
    return figure('fig-places', `All genomes on one map: ${num(all.length)} different ${all.length === 1 ? 'piece' : 'pieces'} of 50 bases or more`,
      `${owners.size ? `Extra pieces: ${[...owners].sort((x, y) => y[1] - x[1]).map(([key, n]) => `<b>${num(n)}</b> ${key}`).join('; ')}. ` : ''}${others ? `Divergent, inverted or moved: <b>${num(others)}</b>. ` : ''}<br>${KEY}<span class="nowrap">height = size (logarithmic)</span> &nbsp; <span class="key"><i style="background:${COLOR.same}"></i>no difference of this size</span>`,
      svg(W, y + 36, 'All genomes on one map, with the pieces that are different', s), 'places',
      [['Part of the genome', ...columns.map(([l, key]) => `${badge(l)} ${names(key)} ${key.length === 1 ? 'differs' : 'differ'}`)], Array.from({ length: spots }, (_, i) => [`${5 * i}% to ${5 * i + 5}%`, ...columns.map(q => num(q[2][i]))]).concat([['Sum', ...columns.map(q => num(sumOf(q[2])))]])], { panels: false });
  }

  // ----- tables -----
  const eventTable = () => {
    const row = (name, pair) => ({ name, pair, closed: true }), only = i => (p, k) => size(pieces(k).filter(e => e.kind === `only ${k[i]}`)), of = kind => (p, k) => size(pieces(k).filter(e => e.kind === kind));
    const size = list => (list.length ? `${num(list.length)} (${many(sumOf(list.map(e => e.length)), 'base')})` : '0'), extras = k => pieces(k).filter(e => e.kind.startsWith('only '));
    return wideTable('tab-pieces', `The structural differences${three ? ' of each pair,' : ''} in numbers`, '', [row('All pieces of 50 bases or more', (p, k) => num(pieces(k).length)), ...gapRows((name, pair, note) => ({ ...row(name, pair), note })), row('Extra in the first genome', only(0)), row('Extra in the second genome', only(1)), row('Divergent (in the first genome)', of('divergent')), row('Inverted', of('inverted')), row('Moved', of('moved')),
      row('Largest piece (bases)', (p, k) => (pieces(k).length ? num(pieces(k)[0].length) : '-')), row('Extra pieces that are copies', (p, k) => num(extras(k).filter(e => e.copy).length)), row('Predicted genes in extra pieces', (p, k) => num(sumOf(extras(k).map(e => e.genes)))),
      row('Extra pieces of 700 to 2,500 bases', (p, k) => num(mobile(k[0], k).all + mobile(k[1], k).all))]);
  };
  const KIND_WORDS = { extra: 'Extra piece', divergent: 'Other DNA', inverted: 'Inverted', moved: 'Moved' }, LACK_WORDS = { extra: 'not in', divergent: 'other DNA in', inverted: 'turned in', moved: 'moved in' };
  const recordsOf = r => Object.entries(r.places).map(([l, q]) => [`${l}_${where(l, q.start).replace(/,/g, '').replace(':', '_')}-${num(q.start + q.length - seqOf(l).contigs[contigAt(seqOf(l), q.start)].start).replace(/,/g, '')} ${wordsOf(r)}, ${q.length} bases`, letters(seqOf(l).seq, q.start, q.start + q.length)]);
  // The place of the row in the first genome of the first pair is its reference: the others are described against it
  const holders = r => (r.kind === 'extra' ? Object.keys(r.places) : [...new Set(r.pairs.map(k => k[0]))]).sort(), partners = r => (r.kind === 'extra' ? lacks(r) : Object.keys(r.places).filter(l => !holders(r).includes(l)));
  const elsewhereOf = r => (r.kind !== 'extra' ? '-' : [...new Map(r.pairs.map(k => { const l = Object.keys(r.places).find(x => k.includes(x)), e = pieces(k).find(x => x.label === l && x.start === r.places[l].start && x.length === r.places[l].length); return [otherOf(k, l), e?.share]; }))].filter(q => q[1] !== undefined).reduce((m, [o, v]) => { const t = `${v === null ? 'not known' : pct(v, 0)}|${v !== null && v >= S.copyShare ? ' (a copy)' : ''}`, was = m.find(q => q[0] === t); if (was) was[1].push(o); else m.push([t, [o]]); return m; }, []).map(([t, l]) => t.replace('|', three ? ` in ${names(l)}` : '')).join(', ') || '-');
  const rowCells = (r, html) => {
    const place = html ? cell : where, l0 = holders(r)[0], q0 = r.places[l0], note = r.e.note && !['inside a block', 'between two blocks', 'same place'].includes(r.e.note) && r.kind === 'extra' ? r.e.note : '';
    return [html ? `<b class="nowrap">${KIND_WORDS[r.kind]}</b>${note ? `<span class="note-of">${esc(note)}</span>` : ''}` : KIND_WORDS[r.kind] + (note ? ` (${note})` : ''),
      html ? `<span class="nowrap">${who(holders(r))} ${LACK_WORDS[r.kind]} ${partners(r).length ? who(partners(r)) : '-'}</span>` : `${holders(r).join('')} ${LACK_WORDS[r.kind]} ${partners(r).join('')}`, num(q0.length),
      Object.entries(r.places).sort().map(([l, q]) => `<span class="nowrap">${html ? badge(l) : l}${html ? '' : ' '}${place(l, q.start)}</span>`).join(html ? ' ' : '; '), r.e.gc === null ? '-' : fix(r.e.gc, 1) + '%', num(r.e.genes), elsewhereOf(r)];
  };
  // The most important rows of all pairs in one list. A row opens its place in level 4.
  function eventList() {
    const near = r => r.pairs.some(isOpen), some = rows().some(near) && !rows().every(near), all = [...rows()].sort((x, y) => near(y) - near(x)), SHOWN = 30, head = ['Kind', 'In which genomes?', 'Length', 'Position', 'GC', 'Genes', 'Found elsewhere'];
    if (!all.length) return `<div class="tableblock" id="tab-events"><h3>The largest pieces</h3><p class="none">There is no piece to list.</p></div>`;
    const button = (r, i) => fastaButton(`piece_${i + 1}`, 'FASTA', () => recordsOf(r));
    return `<div class="tableblock tall" id="tab-events"><h3>The largest pieces of all genomes: ${all.length > SHOWN ? `${SHOWN} of ${num(all.length)}` : allOf(all.length, 'piece').toLowerCase()}</h3>
      <p class="words">Click a row to see its place in level 4. "Found elsewhere": the part of its 21-mers that the other genome has at any place.${some ? ' The first rows are pieces of genomes that align.' : ''}</p>
      ${table([...head.map(h => `<span class="nowrap">${h}</span>`), 'Sequence'], all.slice(0, SHOWN).map((r, i) => { const l = Object.keys(r.places).sort()[0], q = r.places[l]; return { go: goFrom(l, q.start, q.start + q.length), cells: [...rowCells(r, true), button(r, i)] }; }))}
      ${saveTable('events', { head, count: all.length, rows: () => all.map(r => rowCells(r, false)) })}${fastaButton('pieces', 'Save the sequences of all pieces (FASTA)', () => all.flatMap(recordsOf))}</div>`;
  }

  // ----- more -----
  // Bases in the pieces of each kind, for all pairs
  const KIND_NAMES = [['Extra in the', 'first genome'], ['Extra in the', 'second genome'], ['Divergent', ''], ['Inverted', ''], ['Moved', '']];
  const basesFigure = () => figure('fig-events', `Pieces of 50 bases or more: ${forEqual(k => num(pieces(k).length))}`, 'The length of a bar is the number of bases in all pieces of this kind. Behind it: the number of pieces.',
    pairRows({ label: 'Bases in the pieces of each kind', labelWidth: 118, valueWidth: 118, groups: KIND_NAMES.map(([label, note], i) => ({ label, note, bars: pairNames.map(k => { const kind = KINDS(k)[i], own = pieces(k).filter(e => e.kind === kind), n = sumOf(own.map(e => e.length)); return { pair: tag(k), value: n, words: own.length ? `${bp(n)} in ${num(own.length)}` : 'none', fill: kindFill(kind), weak: kind === 'divergent', tip: `${k[0]} and ${k[1]}, ${kind}: ${many(own.length, 'piece')}, ${many(n, 'base')}` }; }) })) }),
    'kinds', [['Kind', ...pairNames.flatMap(k => [`${pairBadges(k)} pieces`, `${pairBadges(k)} bases`, `${pairBadges(k)} longest`, `${pairBadges(k)} predicted genes`])], KIND_NAMES.map((q, i) => [q.join(' ').trim(), ...pairNames.flatMap(k => { const own = pieces(k).filter(e => e.kind === KINDS(k)[i]); return [num(own.length), num(sumOf(own.map(e => e.length))), own.length ? num(own[0].length) : '-', num(sumOf(own.map(e => e.genes)))]; })])], { panels: false });
  // Do the pieces sit close together? The first genome is cut into as many equal parts as it has pieces, so chance alone would give one piece for each part.
  function clumpFigure() {
    const sets = pairNames.map(k => [k, R.clumps(k)]), GROUPS = ['No piece', '1 piece', '2 pieces', '3 pieces', '4 or more'];
    if (!sets.some(q => q[1].n)) return noGraph('fig-clumps', 'Are the pieces spread by chance?', 'There is no piece in the first genome of a pair.');
    return figure('fig-clumps', `Are the pieces spread by chance? ${cap(forEqual(k => { const c = R.clumps(k); return !c.n ? 'no piece' : !c.testable ? 'too few pieces to test' : c.close ? 'they sit close together' : c.even ? 'they are spread more evenly' : 'chance can explain it'; }))}`,
      `We cut the first genome into as many equal parts as there are pieces. ${chanceKey('chance alone')}${sets.some(q => q[1].n && !q[1].testable) ? 'White bar: fewer than 20 pieces, too few to judge.' : ''}`,
      pairRows({ label: 'Parts of the first genome by their number of pieces', labelWidth: 96, valueWidth: 130, groups: GROUPS.map((label, i) => ({ label, bars: sets.filter(q => q[1].n).map(([k, c]) => ({ pair: tag(k), value: c.seen[i] / c.n, mark: c.chance[i], weak: !c.testable, words: `${pct(c.seen[i] / c.n, 0)} (${num(c.seen[i])} of ${num(c.n)})`, tip: `${k[0]} and ${k[1]}: ${many(c.seen[i], 'part')} with ${label.toLowerCase()}. By chance about ${fix(c.chance[i] * c.n, 1)}` })) })) }),
      'clumps', [['Pieces in one part', ...sets.flatMap(([k]) => [`${pairBadges(k)} parts`, `${pairBadges(k)} by chance`])], GROUPS.map((label, i) => [label, ...sets.flatMap(([, c]) => (c.n ? [num(c.seen[i]), fix(c.chance[i] * c.n, 1)] : ['-', '-']))])], { panels: false });
  }
  // Every piece by its size: all pairs on one scale
  function sizeFigure() {
    const W = 1000, L = three ? 262 : 214, right = 120, lane = three ? 27 : 44, max = Math.max(1000, ...pairNames.map(q => pieces(q)[0]?.length || 0)), decades = Math.ceil(log10(max) - 0.0001), x = v => L + (W - L - right) * (log10(v) - log10(50)) / (decades - log10(50));
    let s = '', y = 6;
    KIND_NAMES.forEach(([label, note], i) => {
      if (i) s += line(0, y - 8, W, y - 8);
      s += text(0, y + 18, `${label} ${note}`.trim(), 'start', 'strong');
      pairNames.forEach(k => {
        const kind = KINDS(k)[i], own = pieces(k).filter(e => e.kind === kind), mid = y + lane / 2;
        if (three) s += `<text x="${L - 46}" y="${mid + 5}" class="tick strong">${[...k].map((l, j) => `<tspan x="${L - 46 + j * 13}" style="fill:${COLOR[l]}">${l}</tspan>`).join('')}</text>`;
        s += line(L, mid, W - right, mid, COLOR.line);
        own.forEach((e, n) => { s += mark(kind.startsWith('only ') ? 'extra' : kind, x(Math.max(50, e.length)), mid + ((n * 7) % 5 - 2) * (three ? 3 : 6), 5.5, kind.startsWith('only ') ? COLOR[kind.slice(5)] : COLOR.diff, `${many(e.length, 'base')} at ${where(e.label, e.start)} of genome ${e.label}: ${e.kind}, ${e.note}. ${many(e.genes, 'predicted gene')}`, goFrom(e.label, e.start, e.start + e.length)); });
        s += text(W - right + 14, mid + 5, own.length ? `${num(own.length)} (${bp(sumOf(own.map(e => e.length)))})` : 'none', 'start', 'tick strong');
        y += lane;
      });
      y += 16;
    });
    const low = x(IS_SIZE[0]), high = x(IS_SIZE[1]), grid = [50, 100, 1000, 10000, 100000, 1000000, 10000000].filter(t => t <= Math.pow(10, decades) * 1.01).map(t => line(x(t), 0, x(t), y - 6) + (t === 100 && x(100) - x(50) < 62 ? '' : text(x(t), y + 12, bp(t), 'middle', 'tick'))).join('');
    return figure('fig-pieces', 'Every piece by its size', `${KEY}<span class="key"><i style="background:#FFF3C9;border:1px solid #8A6500"></i>usual size of an insertion sequence (IS)</span> The numbers on the right are the count and the sum of the bases.`, svg(W, y + 38, 'Structural differences by size, all pairs', rect(low, 0, high - low, y - 6, '#FFF3C9') + grid + s + text((L + W - right) / 2, y + 33, 'Size of the piece (logarithmic)', 'middle', 'axis')), 'events', undefined, { panels: false });
  }
  const EDGES = [50, 200, IS_SIZE[0], IS_SIZE[1] + 1, 10000, 50000, Infinity], SIZE_NAMES = ['50 to 199', '200 to 699', '700 to 2,500', '2,501 to 9,999', '10,000 to 49,999', '50,000 or more'];
  const grouped = k => once('size groups ' + k, () => { const kinds = [`only ${k[0]}`, `only ${k[1]}`, 'divergent']; return SIZE_NAMES.map((_, i) => kinds.map(kind => pieces(k).filter(e => e.kind === kind && e.length >= EDGES[i] && e.length < EDGES[i + 1]))); });
  const groupsFigure = () => {
    const high = Math.max(1, ...pairNames.flatMap(k => grouped(k).flat().map(q => q.length)));
    return together('fig-sizes', { name: `Size groups: extra pieces with the size of an insertion sequence (700 to 2,500 bases): ${forEqual(k => num(mobile(k[0], k).all + mobile(k[1], k).all))}`, side: true, all: true, words: `Number of pieces in each group of sizes.${three ? ' All panels have the same scale.' : ''} The three bars of a group: only in the first genome, only in the second genome, divergent (white).`, key: 'sizes', more: { panels: false } }, k => {
      const cells = grouped(k), kinds = [`only ${k[0]}`, `only ${k[1]}`, 'divergent'], L = 122, room = 340 - L - 40, again = [...k].filter(l => mobile(l, k).all).map(l => `${num(mobile(l, k).again)} of ${num(mobile(l, k).all)} from ${l}`);
      if (!cells.flat(2).length) return none(pieces(k).length ? 'No piece is extra or divergent.' : nothing(k));
      let s = '';
      cells.forEach((q, i) => { const y = i * 56; s += (i ? line(0, y - 4, 340, y - 4) : '') + text(L - 10, y + 22, SIZE_NAMES[i], 'end', i === 2 ? 'tick strong' : 'tick') + (i === 2 ? text(L - 10, y + 39, 'usual for an IS', 'end', 'tick') : '');
        q.forEach((list, j) => { const w = list.length ? Math.max(2, room * list.length / high) : 0; s += rect(L, y + j * 16 + 1, w, 13, j === 2 ? '#fff' : fillOf(k[j]), '', j === 2 && w ? `stroke="${COLOR.diff}" stroke-width="2"` : '') + text(L + w + 6, y + j * 16 + 13, num(list.length), 'start', 'tick') + rect(L, y + j * 16, 340 - L, 16, 'transparent', `${many(list.length, 'piece')} (${kinds[j]}) with ${SIZE_NAMES[i]} bases, ${num(sumOf(list.map(e => e.length)))} bases in all`); }); });
      return panel(again.length ? `Again in the same genome: ${again.join(', ')}` : 'No extra piece has the size of an IS', '', small(334, `Size of the pieces between ${k[0]} and ${k[1]}`, s), 'sizes',
        [['Size (bases)', ...kinds.map(q => `${cap(q)}: pieces`), ...kinds.map(q => `${cap(q)}: bases`)], SIZE_NAMES.map((n, i) => [n, ...cells[i].map(q => num(q.length)), ...cells[i].map(q => num(sumOf(q.map(e => e.length))))])]);
    });
  };
  const files = () => `<div class="tableblock" id="tab-segments"><h3>All parts that are not aligned, as files</h3><p class="words">These files have the unaligned segments only. Indels of 50 bases or more are also in the files of level 6. Inverted and moved blocks are in the files of level 3.</p>${downloads('segments', 'Save all unaligned segments').replace('<p class="downloads">', '<p>')}</div>`;
  const how = () => method(['We list indels of 50 bases or more inside blocks, and all segments outside the blocks. Blocks and segments together contain every base exactly once.', ...(three ? ['The map and the list of the largest pieces join the pairs. Two entries are the same piece if they overlap by half of their length or more in one genome, directly or through the alignment of the third genome.'] : []),
    '"Found elsewhere" is the part of the 21-mers of a piece that occur in the other genome. With 80% or more, the piece is an "extra copy", probably of a repeat.', '"Divergent": both genomes have a piece here, of similar size (the shorter is at least half of the longer), but the pieces do not align at 80% identity. A block that is inverted and moved is counted once, as inverted.',
    `Most insertion sequences have 700 to 2,500 bases (${cite('mahillon1998')}).`], ['Predicted genes in a piece = genes with at least half of their bases inside the piece', 'A piece occurs again in the same genome if at least 80% of its 21-mers occur two times or more in this genome (both strands)', 'GC content of a piece = (G + C) / (A + C + G + T) of the piece',
    'Spread by chance: we cut the first genome into n equal parts, for its n pieces. The part with j pieces is then about 1 / (e x j!) (Poisson): 37% have none. We call the pieces close together if the number of empty parts is more than 2 standard deviations higher: 0.37 n + 2 x square root of 0.097 n. We need 20 pieces or more'], ['largeEvent', 'copyShare', 'pairedSize', 'breakIdentity', 'breakScore'], LINUX.events,
    ['other tools use other smallest sizes for a structural variant', 'the exact ends of a piece can move if its two ends are the same (a repeat)']);

  return { draw: () => { const any = pairNames.some(k => pieces(k).length), note = pairNames.filter(far);
    return section('events', { key: '<div class="level-map">' + (note.length ? `<div class="note"><p>${note.map(pairBadges).join(' ')} These genomes are very different. Most pieces are listed because they do not align, not because a piece was gained or lost.</p></div>` : '') + mapFigure() + '</div>', table: any ? eventList() + eventTable() : eventTable(),
      extra: any ? [['fig-events fig-clumps', () => `<div class="duo">${basesFigure()}${clumpFigure()}</div>`], ['fig-pieces', sizeFigure], ['fig-sizes', groupsFigure], ['tab-segments', files]] : [], method: how() }); }, after: listenFasta };
};
