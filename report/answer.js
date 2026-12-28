// answer.js - the first screen: the conclusion, one picture of all genomes, all results in one table, the chain of steps, and what is not sure.
// All words of the conclusion come from the engine (results.conclusion). They are plain text, so esc() is always needed.

// The parts of the page, in order: [id, name in the navigation, size of the dot]
const pageParts = R => [['answer', 'The answer', 13], ['all-results', 'All results', 13], ['chain', 'Step by step', 13], ['unsure', 'What is not sure', 13], ['size', '1 Size', 26], ['kmers', '2 Shared k-mers', 23], ['synteny', '3 Synteny', 20], ['landscape', '4 Zoom to one base', 17], ['events', '5 Structural differences', 14], ['letters', '6 SNPs and indels', 10], ['proteins', '7 Proteins', 7],
  ...(R.G.some(g => g.reads) ? [['reads', 'Reads', 7]] : []), ...(R.three ? [['three', 'Three genomes', 7]] : []), ['why', R.conclusion.reasons.length ? 'Why do they differ?' : 'No reasons needed', 7], ['about', 'Limits and sources', 7]];

PARTS.answer = R => {
  const { results, G, labels, three, pairNames, genome, P, isOpen, conclusion, speech, badge, shortName, explain } = R;
  // "Genome C" and "A and B" stay on one line in the headline
  const keep = t => t.replace(/(Genomes?) ([ABC])\b/g, '$1\u00a0$2').replace(/\b([ABC]) and ([ABC])\b/g, '$1\u00a0and\u00a0$2');
  // Each genome is a dot. Genomes of one group stand close to each other, in a frame.
  function picture() {
    const groups = conclusion.groups.length ? conclusion.groups : labels.map(l => [l]), pair = groups.find(g => g.length === 2), lone = pair && three ? labels.find(l => !pair.includes(l)) : null, all = groups.some(g => g.length === G.length);
    const W = 430, H = three ? 300 : 166, right = 368, at = !three ? { A: [62, 78], B: [right, 78] } : lone ? { [pair[0]]: [74, 66], [pair[1]]: [74, 222], [lone]: [right, 144] } : { A: [74, 66], B: [74, 222], C: [right, 144] };
    let s = '';
    if (all) s += rect(6, 4, W - 12, H - 8, '#F3F6FA', '', `rx="26" stroke="${COLOR.soft}" stroke-width="2" stroke-dasharray="7 6"`);
    else if (lone) s += rect(20, 4, 108, H - 8, '#F3F6FA', '', `rx="26" stroke="${COLOR.soft}" stroke-width="2" stroke-dasharray="7 6"`);
    const words = pairNames.map(k => {
      const p = P(k), [x1, y1] = at[k[0]], [x2, y2] = at[k[1]], near = groups.some(g => g.includes(k[0]) && g.includes(k[1])), up = x1 === x2;
      const lines = !isOpen(k) ? ['too different to align', p.aai === null ? '' : `proteins: ${identityText(p.aai)}`] : p.sameLetters || p.sameCircle ? ['no difference', ''] : [many(p.snps, 'SNP'), `ANI ${identityText(p.ani)}`];
      s += line(x1, y1, x2, y2, near ? COLOR.path : COLOR.diff, near ? 9 : 4, isOpen(k) ? '' : 'stroke-dasharray="3 9" stroke-linecap="round"');
      // the label of a slanting line stands above the upper line and below the lower line
      const x = up ? x1 + 62 : (x1 + x2) / 2 + (three ? 24 : 0), y = up ? (y1 + y2) / 2 : (y1 + y2) / 2 + (!three ? -30 : y1 + y2 < H ? -45 : 41);
      return text(x, y, lines[0], up ? 'start' : 'middle', 'big halo') + (lines[1] ? text(x, y + 21, lines[1], up ? 'start' : 'middle', 'halo') : '');
    });
    for (const l of labels) { const [x, y] = at[l]; s += `<circle cx="${x}" cy="${y}" r="31" fill="${fillOf(l)}" stroke="#fff" stroke-width="4" data-tip="${esc(`Genome ${l}: ${num(genome(l).length)} bases`)}"/>` + `<text x="${x}" y="${y + 10}" text-anchor="middle" class="node">${l}</text>` + text(x, three && y === 66 ? y - 38 : y + 50, bp(genome(l).length), 'middle', 'tick halo'); }       // the line to the genome below starts under the upper one
    return svg(W, H, `The genomes ${labels.join(', ')} and the number of SNPs between them`, s + words.join(''));
  }
  const LEVEL_OF = { sure: ['Sure', 'the numbers leave no doubt'], likely: ['Likely', ''], open: ['Open', ''] };
  return { draw: () => {
    const [button, words] = explain('answer'), sure = LEVEL_OF[conclusion.certainty] || LEVEL_OF.open;
    return `<section id="answer" class="answer"><div class="topline"><p class="made"><span class="sign">${AUTHOR}. </span>${PROGRAM} ${esc(results.version)}.${results.made ? ` Report made on ${esc(longDate(results.made))}.` : ''} Result checksum ${results.digest.slice(0, 12)}</p><div class="tools"><button data-all>Open all explanations</button><button data-every>Open all graphs and tables</button></div></div>
      <ul class="names">${G.map(g => `<li>${badge(g.label)} <span class="name">${esc(shortName(g.label))}</span> <span class="file">${esc(cutText(g.file, 60))}</span></li>`).join('')}</ul>
      ${results.warnings.length ? `<div class="note"><h2>Check your files first</h2><ul>${results.warnings.map(w => `<li>${esc(cutText(w.text, 400))}</li>`).join('')}</ul></div>` : ''}
      <div class="verdict"><h1>${esc(keep(conclusion.headline) || 'The conclusion is missing in this report')}</h1><div class="verdict-words"><ul class="facts">${conclusion.sentences.map(t => `<li>${esc(t)}</li>`).join('')}</ul>${conclusion.headline ? `<p class="sure ${esc(conclusion.certainty)}"><b>How sure is this? ${sure[0]}.</b> ${speech(conclusion.certaintyWhy)}</p>` : ''}</div>
      <figure id="fig-answer">${picture()}<div class="under">${button}</div></figure></div>${words}</section>`;
  } };
};

PARTS['all-results'] = R => {
  const { results, G, labels, three, once, pairNames, genome, seqOf, orfsOf, P, D, isOpen, conclusion, badge, pairBadges, masks, skew, events, contigs, gaps, gapRows, changes, sameProteins, snpRate, rateText, gcText, where, goFrom, cite, figure, noGraph, together, panel, table, saveTable, tableBlock, more } = R;
  const none = '<span class="none">not given</span>', t = results.three, reads = G.some(g => g.reads);
  const LEVELS = { size: ['1', 'Level 1: size and composition'], kmers: ['2', 'Level 2: shared k-mers'], synteny: ['3', 'Level 3: synteny'], landscape: ['4', 'Level 4: zoom to one base'], events: ['5', 'Level 5: structural differences'], letters: ['6', 'Level 6: SNPs and indels'], proteins: ['7', 'Level 7: proteins'], reads: ['R', 'Reads'], three: ['T', 'Three genomes together'] };

  // Every result one time: [level, name, value, note, main result?, false = only for pairs that can be aligned]
  const ofGenome = [
    ['size', 'Length (bases)', g => num(g.length), '', true], ['size', 'Contigs', g => num(g.contigs.length), '', true], ['size', 'GC content', g => gcText(g), '', true], ['size', 'N50 (bases)', g => num(g.n50)], ['size', 'Predicted proteins', g => num(g.orfs)], ['kmers', 'Different 21-mers', g => num(g.distinctKmers)],
    ...(reads ? [['reads', 'Depth of the reads', g => (g.reads ? fix(g.reads.baseDepth, 1) + 'x' : 'no reads')], ['reads', 'Quality value (QV)', g => (!g.reads ? '-' : g.reads.qv === null ? 'no missing 21-mer' : fix(g.reads.qv, 1))]] : []),
    ...(t ? [['three', 'Only this genome differs', g => num(t['odd' + g.label]), 'positions', true]] : [])];
  const ofPair = [
    ...(Object.keys(conclusion.pairs).length ? [['landscape', 'In short', (p, k) => esc(conclusion.pairs[k]?.verdict ?? ''), '', true]] : []),
    ['landscape', 'ANI', p => identityText(p.ani), 'of the aligned part', true, false], ['synteny', 'Aligned part', (p, k) => `<span class="nowrap">${pct(p.afA, 1)} of ${k[0]}</span><br><span class="nowrap">${pct(p.afB, 1)} of ${k[1]}</span>`, '', true], ['landscape', 'SNPs', p => num(p.snps), '', true, false], ['events', 'Pieces of 50 bases or more', (p, k) => num(events(k).length), 'extra, missing or moved', true, false],
    ['size', 'Difference in length', (p, k) => many(Math.abs(genome(k[0]).length - genome(k[1]).length), 'base')], ['size', 'Tetranucleotide correlation', p => correlationText(p.tetra)],
    ['kmers', 'Shared 21-mers', p => num(p.sharedKmers)], ['kmers', 'Jaccard index', p => correlationText(p.jaccard)], ['kmers', 'Identity from 21-mers (Mash)', p => (p.mash === null ? 'not defined' : identityText(p.mashIdentity))],
    ['synteny', 'Blocks', p => num(p.blocks)], ['synteny', 'Inverted, moved', p => `${num(p.inverted)}, ${num(p.moved)}`],
    ['landscape', 'SNPs per 1,000 aligned bases', p => rateText(snpRate(p)), '', false, false], ['landscape', 'Longest stretch without a difference', (p, k) => (gaps(k).free.length ? many(gaps(k).free.length, 'base') : 'none'), '', false, false],
    ['events', 'Largest piece', (p, k) => (events(k).length ? many(events(k)[0].length, 'base') : 'none'), '', false, false],
    ['letters', 'Transitions / transversions', p => (p.transversions ? `${fix(p.transitions / p.transversions)} (${num(p.transitions)} / ${num(p.transversions)})` : `${num(p.transitions)} / 0`), '', false, false], ['letters', 'Insertions', p => `${num(p.ins)} (${many(p.insBases, 'base')})`, 'extra bases in the second genome', false, false], ['letters', 'Deletions', p => `${num(p.del)} (${many(p.delBases, 'base')})`, 'extra bases in the first genome', false, false], ...gapRows((words, of, note) => ['letters', words, of, note, false, false]),
    ['proteins', 'Protein identity (AAI)', p => (p.aai === null ? 'not available' : identityText(p.aai))], ['proteins', 'Protein pairs', p => num(p.proteinPairs)], ['proteins', 'Protein pairs, exactly the same', (p, k) => num(sameProteins(k).whole)], ['proteins', 'Changed amino acids', p => num(p.byEffect[2]), 'missense SNPs', false, false], ['proteins', 'New stop codons, frameshifts', (p, k) => `${num(changes(k).stops)}, ${num(p.byEffect[6])}`, '', false, false],
    ...(reads ? [['reads', 'Differences that the reads contradict', (p, k) => [...k].filter(l => p.reads?.[l]).map(l => `${num(p.reads[l].contradicted)} (reads of ${l})`).join('<br>') || 'not tested']] : [])];
  const valueOf = (row, k) => (row[5] === false && !isOpen(k) ? none : row[2](P(k), k));
  function mainTable() {
    const name = ([level, words, , note, main]) => `<th scope="row"><a class="lev" href="#${level}" title="${LEVELS[level][1]}" aria-label="${LEVELS[level][1]}">${LEVELS[level][0]}</a><span>${main ? `<b>${words}</b>` : words}${note ? ` <span class="note-of">${note}</span>` : ''}</span></th>`;
    const rows = (list, columns, of) => list.map((q, i) => `<tr${q[4] ? ` class="main${list[i + 1]?.[4] ? '' : ' end'}"` : ''}>${name(q)}${columns.map(c => `<td>${q[4] ? `<b>${of(q, c)}</b>` : of(q, c)}</td>`).join('')}</tr>`).join('');
    const one = (heads, body) => `<div class="scroll"><table class="matrix"><thead><tr>${heads}</tr></thead><tbody>${body}</tbody></table></div>`;
    const levels = q => LEVELS[q[0]][1], all = { head: ['Part', 'Measure', ...labels, ...pairNames.map(k => `${k[0]} and ${k[1]}`)], count: ofGenome.length + ofPair.length, rows: () => [...ofGenome.map(q => [levels(q), q[1], ...G.map(g => q[2](g)), ...pairNames.map(() => '')]), ...ofPair.map(q => [levels(q), q[1], ...labels.map(() => ''), ...pairNames.map(k => String(valueOf(q, k)).replace(/<br>/g, ', '))])] };
    return `<div class="results"><div id="tab-key"><div><h3>Each genome</h3>${one(`<th scope="col">Measure</th>${labels.map(l => `<th scope="col">${badge(l)}</th>`).join('')}`, rows(ofGenome, G, (q, g) => q[2](g)))}</div>
      <div><h3>${three ? 'Each pair' : 'The pair'}</h3>${one(`<td class="corner"><b>Measure</b></td>${pairNames.map(k => `<th scope="col">${pairBadges(k)}</th>`).join('')}`, rows(ofPair, pairNames, valueOf))}<p class="after">${saveTable('key', all)}</p></div></div>${circleFigure(home)}</div>`;
  }

  // ----- the circular map -----
  // Only for a genome that is mainly one contig: the order of many contigs is not known, so there is no circle.
  const PARTS_OF_CIRCLE = 360, whole = 0.9;
  const long = l => seqOf(l).contigs.reduce((m, c) => (c.length > m.length ? c : m)), round = l => long(l).length >= whole * genome(l).length;
  const home = labels.find(round) ?? null, others = labels.filter(l => l !== home && round(l));
  // The values of each of the 360 parts of the longest contig
  const circle = l => once('circle ' + l, () => {
    const c = long(l), n = Math.min(PARTS_OF_CIRCLE, c.length), seq = seqOf(l).seq, size = c.length / n, part = p => Math.min(n - 1, Math.floor((p - c.start) / size)), inside = p => p >= c.start && p < c.start + c.length;
    const bins = Array.from({ length: n }, (_, i) => ({ from: c.start + Math.ceil(i * size), to: c.start + Math.ceil((i + 1) * size) })), genes = [new Uint8Array(seq.length), new Uint8Array(seq.length)];
    for (const o of orfsOf(l)) genes[o.strand ? 1 : 0].fill(1, o.start, o.end);
    const rings = labels.filter(x => x !== l).map(x => { const k = l < x ? l + x : x + l; return { x, k, first: k[0] === l, open: isOpen(k) }; });
    for (const q of rings) if (q.open) { q.snps = new Float64Array(n); q.aligned = new Float64Array(n); const mask = q.first ? masks(q.k).a : masks(q.k).b; bins.forEach((b, i) => { let s = 0; for (let p = b.from; p < b.to; p++) if (mask[p]) s++; q.aligned[i] = s; }); for (const v of D(q.k).variants) if (v.type === SNP) { const p = q.first ? v.a : v.b; if (inside(p)) q.snps[part(p)]++; } }
    bins.forEach(b => { const count = [0, 0, 0, 0, 0]; let plus = 0, minus = 0; for (let p = b.from; p < b.to; p++) { count[seq[p] > 3 ? 4 : seq[p]]++; plus += genes[0][p]; minus += genes[1][p]; } const size = b.to - b.from, gc = count[1] + count[2]; Object.assign(b, { size, plus: plus / size, minus: minus / size, gc: size > count[4] ? gc / (size - count[4]) : 0, skew: gc ? (count[2] - count[1]) / gc : 0 }); });
    return { c, bins, rings, mean: sumOf(bins.map(b => b.gc * b.size)) / c.length };
  });
  const rate = (q, i) => (q.aligned[i] ? 1000 * q.snps[i] / q.aligned[i] : 0);
  function circleFigure(l, id = 'fig-circle') {
    if (!l) return noGraph(id, 'Circular map', `We draw a circle only if one contig holds ${100 * whole}% or more of a genome. Here every genome has many contigs, and their order is not known.`);
    const { c, bins, rings, mean } = circle(l), open = rings.filter(q => q.open), n = bins.length, X0 = 270, Y0 = 229, turn = i => 2 * Math.PI * i / n, at = (r, i) => `${(X0 + r * Math.sin(turn(i))).toFixed(1)} ${(Y0 - r * Math.cos(turn(i))).toFixed(1)}`;
    const rates = open.flatMap(q => bins.map((b, i) => rate(q, i))).filter(Boolean).sort((a, b) => a - b), high = rates[Math.floor(0.9 * rates.length)] || 1, top = [1, 2, 3, 5, 10, 20, 30, 50, 100, 200, 300].find(v => v >= high) || 500, topGc = Math.max(0.01, ...bins.map(b => Math.abs(b.gc - mean))), topSkew = Math.max(0.02, ...bins.map(b => Math.abs(b.skew)));
    const block = (r0, r1, i) => `M${at(r0, i)}L${at(r1, i)}L${at(r1, i + 1)}L${at(r0, i + 1)}Z`, path = (d, fill) => (d ? `<path d="${d}" fill="${fill}"/>` : '');
    const legend = [], pick = [16, 6, 0][open.length];
    let r = 197, s = '';
    const ring = (height, name, swatch, draw) => { const inner = r - height; s += draw(inner, r); legend.push([name, swatch, inner + height / 2]); r = inner - 4; };
    const bars = f => (r0, r1) => bins.map((b, i) => { const v = f(b, i); return v > 0 ? block(r0, r0 + Math.max(1.6, (r1 - r0) * Math.min(1, v)), i) : ''; }).join('');
    const both = f => (r0, r1) => { const mid = (r0 + r1) / 2; return `<circle cx="${X0}" cy="${Y0}" r="${mid.toFixed(1)}" fill="none" stroke="${COLOR.same}"/>` + path(bins.map((b, i) => { const v = f(b) * (r1 - r0) / 2; return Math.abs(v) < 0.2 ? '' : v > 0 ? block(mid, mid + v, i) : block(mid + v, mid, i); }).join(''), COLOR.path); };
    ring(12, 'genes on the + strand', COLOR[l], (a, b) => path(bars(v => v.plus)(a, b), COLOR[l])); ring(12, 'genes on the - strand', COLOR[l], (a, b) => path(bars(v => v.minus)(a, b), COLOR[l]));
    for (const q of open) {
      ring(13 + pick, `aligned with ${q.x}`, `g${q.x}`, (a, b) => path(bars((v, i) => q.aligned[i] / v.size)(a, b), fillOf(q.x)));
      ring(20 + pick, `SNPs with ${q.x}`, COLOR.diff, (a, b) => `<circle cx="${X0}" cy="${Y0}" r="${a}" fill="none" stroke="${COLOR.same}"/>` + path(bars((v, i) => rate(q, i) / top)(a, b), COLOR.diff));
    }
    ring(22 + pick, `GC content (mean ${pct(mean, 1)})`, COLOR.path, both(b => (b.gc - mean) / topGc)); ring(22 + pick, 'GC skew, (G - C) / (G + C)', COLOR.path, both(b => b.skew / topSkew));
    s += `<circle cx="${X0}" cy="${Y0}" r="200" fill="none" stroke="${COLOR.ink}" stroke-width="1.5"/>`;
    // scale, origin and terminus outside of the circle
    const k = skew(l), marks = k.clear && k.contig.start === c.start ? [[k.low.p, 'ori?'], [k.high.p, 'ter?']] : [], apart = (a, b) => { const d = Math.abs(a - b) / c.length; return Math.min(d, 1 - d); };
    const label = (p, words, cls) => { const a = 2 * Math.PI * p / c.length, x = X0 + 212 * Math.sin(a), y = Y0 - 212 * Math.cos(a); return line(X0 + 200 * Math.sin(a), Y0 - 200 * Math.cos(a), X0 + 207 * Math.sin(a), Y0 - 207 * Math.cos(a), COLOR.ink, 2) + text(x, y + (Math.cos(a) > 0.8 ? 0 : Math.cos(a) < -0.8 ? 13 : 5), words, Math.abs(Math.sin(a)) < 0.2 ? 'middle' : Math.sin(a) > 0 ? 'start' : 'end', cls); };
    for (const v of niceTicks(c.length, 6)) if (v && v < c.length * 0.96 && marks.every(m => apart(m[0] - c.start, v) > 0.045)) s += label(v, bp(v).replace(/\.0+ /, ' '), 'tick');
    if (marks.every(m => apart(m[0] - c.start, 0) > 0.045)) s += label(0, 'base 1', 'tick');
    for (const [p, words] of marks) s += label(p - c.start, words, 'tick strong');
    s += legend.map(([, , y], i) => `<text x="${X0}" y="${(Y0 - y + 6).toFixed(1)}" text-anchor="middle" class="tick strong ring">${i + 1}</text>`).join('') + text(X0, Y0 + 3, l, 'middle', 'genome', `fill="${COLOR[l]}"`) + text(X0, Y0 + 24, bp(c.length), 'middle', 'tick');
    s += bins.map((b, i) => { const go = goFrom(l, b.from + Math.floor(b.size / 2)); return `<path d="${block(r, 200, i)}" fill="transparent"${go ? ` data-go="${go}"` : ''} data-tip="${esc(`${where(l, b.from)} to ${num(b.to - c.start)}. Genes: ${pct(b.plus, 0)} on +, ${pct(b.minus, 0)} on -. ${open.map(q => `With ${q.x}: ${pct(q.aligned[i] / b.size, 0)} aligned, ${many(q.snps[i], 'SNP')}.`).join(' ')} GC ${pct(b.gc, 1)}, GC skew ${fix(b.skew, 3)}`)}"/>`; }).join('');
    const closed = rings.filter(q => !q.open).map(q => q.x), box = v => (/^g[ABC]$/.test(v) ? `<i class="${v}"></i>` : `<i style="background:${v}"></i>`);
    const keys = `<span class="rings">${legend.map(([name, swatch], i) => `<span class="key"><b>${i + 1}</b>${box(swatch)}${name}</span>`).join('')}</span>`;
    return figure(id, `Circular map of genome ${l}`, `One turn is ${seqOf(l).contigs.length === 1 ? 'the whole genome' : `the longest contig (${pct(c.length / genome(l).length, 1)} of the genome)`}. The rings, from the outside to the inside:${keys}${open.length ? `In the SNP rings, the full height is ${num(top)} or more SNPs per 1,000 aligned bases. ` : ''}In the GC rings, a bar to the outside is above the mean, or more G than C. ${closed.length ? `Genome ${closed.join(' and genome ')} ${closed.length === 1 ? 'has' : 'have'} no ring: too different to align. ` : ''}${marks.length ? '<b>ori?</b> and <b>ter?</b>: the probable origin and terminus of replication, from the GC skew.' : ''}`, svg(540, 460, `Circular map of genome ${l}`, s), 'circle',
      [['Part of the circle', 'Genes on +', 'Genes on -', ...open.flatMap(q => [`Aligned with ${q.x}`, `SNPs with ${q.x}`]), 'GC content', 'GC skew'], bins.map((b, i) => [`${num(b.from - c.start + 1)} to ${num(b.to - c.start)}`, pct(b.plus, 1), pct(b.minus, 1), ...open.flatMap(q => [pct(q.aligned[i] / b.size, 1), num(q.snps[i])]), pct(b.gc), fix(b.skew, 3)])], { A: l, bin: num(c.length / n), parts: num(n), rings: open.length });
  }
  // Every base of the two genomes of a pair, counted once: small panels with one scale for all genomes
  function ledgerFigure(k) {
    const p = P(k), max = Math.max(...G.map(g => g.length)), far = p.mode === 'proteins';
    let s = '';
    [[k[0], p.ledgerA], [k[1], p.ledgerB]].forEach(([l, L], i) => {
      const y = 4 + i * 128, length = genome(l).length, room = 304;
      let x = 32;
      s += text(2, y + 27, l, 'start', 'genome', `fill="${COLOR[l]}"`);
      for (const [v, fill, name] of [[L.same, COLOR.same, 'the same'], [L.snp, COLOR.diff, far ? 'mismatches' : 'SNPs'], [L.indel + L.unaligned, fillOf(l), `no partner in genome ${i ? k[0] : k[1]}`], [L.unknown, '#fff', 'unknown (N)']]) {
        const w = room * v / max;
        if (!v) continue;
        s += rect(x, y, Math.max(1, w), 34, fill, `${num(v)} bases: ${name} (${pct(v / length)})`, fill === '#fff' ? `stroke="${COLOR.soft}"` : '');
        x += w;
      }
      [`${num(L.same)} same`, `${many(L.snp, far ? 'mismatch' : 'SNP', far ? 'mismatches' : 'SNPs')}${L.unknown ? `, ${num(L.unknown)} unknown (N)` : ''}`, `${num(L.indel + L.unaligned)} without a partner`].forEach((words, j) => { s += text(32, y + 53 + j * 20, words, 'start', 'tick strong'); });
    });
    const share = (v, l) => pct(v / genome(l).length, 3), kinds = [['The same', 'same'], [far ? 'Mismatches' : 'SNPs', 'snp'], ['In indels', 'indel'], ['Not aligned', 'unaligned'], ['Aligned with an unknown letter (N)', 'unknown']];
    return panel(`the same: ${pct(p.ledgerA.same / genome(k[0]).length, 1)} of ${k[0]}, ${pct(p.ledgerB.same / genome(k[1]).length, 1)} of ${k[1]}`, '', svg(340, 230, `All bases of genome ${k[0]} and genome ${k[1]}, counted once`, s), 'ledger',
      [['Bases', `Genome ${k[0]}`, `Part of ${k[0]}`, `Genome ${k[1]}`, `Part of ${k[1]}`], kinds.map(([name, q]) => [name, num(p.ledgerA[q]), share(p.ledgerA[q], k[0]), num(p.ledgerB[q]), share(p.ledgerB[q], k[1])]).concat([['Sum', num(genome(k[0]).length), '100%', num(genome(k[1]).length), '100%']])]);
  }
  // The published limits, applied to these genomes
  const limitTable = () => {
    const open = f => k => (isOpen(k) ? f(P(k), k) : none), genes = p => 2 * p.proteinPairs / Math.max(1, p.proteinsA + p.proteinsB), row = (name, limit, f, source, meaning) => [name, ...pairNames.map(f), limit, meaning, source];
    return tableBlock('tab-limits', 'The published limits, applied to these genomes', 'The limits are conventions. They are not laws of nature, and names do not always follow them.', ['Measure', ...pairNames.map(pairBadges), 'Limit', 'What it means', 'Source'], [
      row('ANI', '95% to 96%', open(p => `${identityText(p.ani)}<br>${p.ani >= 96 ? 'above' : p.ani >= 95 ? 'at the limit' : 'below'}`), `${cite('richter2009')}; ${cite('goris2007')}`, 'above: usually one species'),
      row('ANI', '99.99%', open(p => (p.ani >= LIMITS.strainAni.value ? 'above' : 'below')), cite('rodriguez2024'), 'above: a proposal for one strain. It also needs the next line'),
      row('Shared genes', 'more than 99.0%', k => (P(k).proteinPairs ? `${pct(genes(P(k)), 1)}<br>${genes(P(k)) > 0.99 ? 'above' : 'below'}` : none), cite('viver2024'), 'above: the second part of the proposal for one strain. We use our predicted proteins'),
      row('AAI', `${LIMITS.genusAai.value}%`, k => (P(k).aai === null || P(k).proteinPairs < 100 ? none : `${identityText(P(k).aai)}<br>${P(k).aai >= LIMITS.genusAai.value ? 'above' : 'below'}`), cite('riesco2024'), 'below: lower than the usual value for one genus'),
      row('Difference in GC content', `${LIMITS.gcSpecies.value} point`, k => { const d = Math.abs(genome(k[0]).gc - genome(k[1]).gc); return `${d && d < 0.001 ? '<0.001' : fix(d, d && d < 0.1 ? 3 : 2)}<br>${d <= LIMITS.gcSpecies.value ? 'inside' : 'larger'}`; }, cite('meier2014'), 'larger: unusual for one species'),
      row('Tetranucleotide correlation', '0.999', k => (P(k).tetra === null ? none : `${correlationText(P(k).tetra)}<br>${P(k).tetra > 0.999 ? 'above' : 'below'}`), cite('richter2009'), 'above: fits one species, together with the ANI')]);
  };
  return { draw: () => `<section id="all-results"><header><h2>All results in one table</h2><p>Bold: the main results. The number before each measure is its level${reads ? ' (R: reads' : ''}${t ? `${reads ? ', ' : ' ('}T: three genomes` : ''}${reads || t ? ')' : ''}: click it to go there.</p></header>${mainTable()}${more('all-results', [['fig-ledger', () => together('fig-ledger', { name: 'Every base, counted once', side: true, all: true, words: 'All bars have the same scale.' }, ledgerFigure)], ['tab-limits', limitTable], ...(others.length ? [[others.map(l => `fig-circle-${l}`).join(' '), () => `<div class="beside">${others.map(l => circleFigure(l, `fig-circle-${l}`)).join('')}</div>`]] : [])])}</section>` };
};

PARTS.chain = R => {
  const { results, G, labels, three, pairNames, genome, P, known, isOpen, badge, pairBadges, events, sameProteins, conclusion, voices, sentences, sameOnce, say, speech } = R, steps = conclusion.chain.filter(q => q.id !== 'answer'), last = conclusion.chain.find(q => q.id === 'answer'), t = results.three;
  // The short answer: "brief" of the engine, else the first sentence of "means" for each pair, without the source in brackets
  const plain = words => String(words).replace(/ \([^()]*\d{4}[a-z]?\)/g, '').replace(/ \((?:\d[^(),]*), [^()]*\d{4}\)/g, '');
  // Step 3 asks for the order, and step 6 for the certainty. There the answer is the sentence with this word, also if it stands in "seen".
  const ASKED = { synteny: /order|another place|identical/, letters: /certain|[Ee]rrors are/ };
  const first = (words, q, to) => {
    const list = sentences(plain(words)), seen = q.id === 'synteny' && isOpen(to ? to[0] : pairNames[0]) ? q.seen.filter(s => !to || to.includes(s.who)).flatMap(s => sentences(s.text)) : [];
    return (ASKED[q.id] && [...list, ...seen].find(t => ASKED[q.id].test(t))) || list.slice(0, /^If /.test(list[0]) ? 2 : 1).join(' ');
  };
  const joined = list => { const m = new Map(); for (const [to, words] of list) m.set(words, (m.get(words) || []).concat(to || [])); return [...m].map(([words, to]) => [to.length && to.length < pairNames.length ? to : '', words]); };       // the same words for several pairs: one time
  // A step that was not needed says why. Several such steps one after the other say it one time.
  const reason = q => sentences(q.because).filter(t => !/^This step is not needed\.$/.test(t)).join(' ');
  const short = (q, i) => (q.needed === false ? esc(i && steps[i - 1].needed === false && reason(steps[i - 1]) === reason(q) ? 'Not needed, for the same reason.' : `Not needed. ${reason(q)}`) : q.brief ? speech(q.brief)
    : say(joined(voices(q.means).map(([to, words]) => [to, first(words, q, to)]))));
  // The open point in one or two lines: all of it, or what all pairs share, or the question of each pair
  const open = q => {
    const words = String(q.openBrief || q.open), list = voices(words);
    if (words.length <= 170) return speech(words);
    const all = sameOnce(list), shared = all.filter(([to]) => !to).map(([, w]) => w).join(' ');
    if (list.length > 1 && shared && !shared.includes('?') && words.includes('?')) return say(all.filter(([to]) => to));
    return list.length > 1 && shared ? esc(shared) : say(joined(list.map(([to, w]) => [to, sentences(w).find(x => x.endsWith('?')) || sentences(w)[0]])));
  };
  // The most important number of each step, for each genome or pair: { name, cells: [{ to, value, bars: [[part of the full width, fill]] }] }
  const ofG = (f, max) => G.map(g => ({ to: badge(g.label), value: num(f(g)), bars: [[f(g) / Math.max(1, max), g.label]] })), closed = { value: 'not counted', bars: [] };
  const ofP = f => pairNames.map(k => ({ to: pairBadges(k), ...f(P(k), k) })), count = f => { const of = k => (isOpen(k) ? f(P(k), k) : 0), max = Math.max(1, ...pairNames.map(of)); return ofP((p, k) => (isOpen(k) ? { value: num(of(k)), bars: [[of(k) / max]] } : closed)); };
  const hard = k => { const list = known(k).filter(v => v.type === SNP || v.length < S.largeEvent); return [list.filter(v => v.zone & (ZONE.repeat | ZONE.contig_end | ZONE.homopolymer)).length, list.length]; }, part = (n, all) => ({ value: `${num(n)} of ${num(all)}`, bars: [[all ? n / all : 0]] });
  const VALUES = {
    size: () => ['Length in bases', ofG(g => g.length, Math.max(...G.map(g => g.length)))],
    kmers: () => ['Jaccard index of the 21-mers (full bar = 1)', ofP(p => ({ value: correlationText(p.jaccard), bars: [[p.jaccard]] }))],
    synteny: () => ['Aligned part of each genome (full bar = 100%)', ofP((p, k) => ({ value: pct(p.afA, 1) === pct(p.afB, 1) ? `${pct(p.afA, 1)} (both)` : `${pct(p.afA, 1)}, ${pct(p.afB, 1)}`, bars: [[p.afA, k[0]], [p.afB, k[1]]] }))],
    landscape: () => ['SNPs', count(p => p.snps)],
    events: () => ['Pieces of 50 bases or more', count((p, k) => events(k).length)],
    letters: () => ['Small differences in difficult places', ofP((p, k) => (isOpen(k) ? part(...hard(k)) : closed))],
    proteins: () => ['Protein pairs that are exactly the same', ofP((p, k) => part(sameProteins(k).whole, p.proteinPairs))],
    reads: () => ['Differences that the reads contradict', ofP((p, k) => { const list = [...k].filter(l => p.reads?.[l]).map(l => { const r = p.reads[l]; return [l, r.contradicted, r.supported + r.contradicted + r.mixed + r.unclear]; }); return list.length ? { value: list.map(([l, n, all]) => `${num(n)} of ${num(all)} (${l})`).join(', '), bars: list.map(([l, n, all]) => [all ? n / all : 0, l]) } : { value: 'not tested', bars: [] }; })],
    three: () => ['Positions where only this genome differs', t ? ofG(g => t['odd' + g.label], Math.max(...labels.map(l => t['odd' + l]))) : labels.map(l => ({ to: badge(l), value: 'not counted', bars: [] }))],
  };
  const bar = ([v, l]) => `<i class="bar">${!v ? '' : `<i${l ? ` class="g${l}"` : ''} style="width:${(100 * v).toFixed(2)}%"></i>`}</i>`;
  const values = id => { const [name, cells] = VALUES[id] ? VALUES[id]() : ['', []]; return cells.length ? `<div class="values"><p>${name}</p><ul>${cells.map(c => `<li>${c.to} <b>${c.value}</b>${c.bars.map(bar).join('')}</li>`).join('')}</ul></div>` : ''; };
  return { draw: () => `<section id="chain"><header><h2>Step by step: how we come to this answer</h2><p class="resolution">The open point leads to the next question. Click a step to see all of it.</p></header>
    <ol class="chain">${steps.map((q, i) => `<li><span class="number">${i + 1}</span><div class="link"><h3><a href="#${esc(q.id)}">${esc(q.question)}</a></h3><div class="brief">${short(q, i)}</div></div>${q.needed === false ? '' : values(q.id)}${q.open ? `<div class="open"><b>Still open:</b> <div>${open(q)}</div></div>` : ''}</li>`).join('')}
    <li class="last"><span class="number">=</span><div class="link"><h3><a href="#why">${esc(conclusion.headline)}</a></h3>${last?.open ? `<div class="open"><b>Still open:</b> <div>${esc(sentences(last.open)[0])}${conclusion.reasons.length ? ' See the possible reasons.' : ''}</div></div>` : ''}</div></li></ol></section>` };
};

PARTS.unsure = R => {
  const { conclusion, three } = R;
  return { draw: () => `<section id="unsure"><header><h2>What we cannot be sure about</h2></header><ul class="unsure">${conclusion.unsure.map(q => `<li><b>${esc(q.title)}</b> ${esc(q.text)}</li>`).join('')}</ul>
    <details class="method"><summary>How we choose the words for each pair</summary><div><p>The words follow fixed rules. 3GZ uses the first rule that fits.</p><ul>
      <li><b>Identical:</b> every base is the same. A different start point, strand or contig order is allowed, and we say so.</li>
      <li><b>Shared sequence, but in several copies:</b> the genomes do not align, but one contains ${100 * S.sharedCopies}% or more of the 21-mers of the other (our choice).</li>
      <li><b>Too different to compare base by base:</b> ANI is below ${LIMITS.minAni.value}%, or less than ${100 * LIMITS.minAf.value}% aligns in both genomes.</li>
      <li><b>One genome is inside the other:</b> 90% or more of one genome aligns, but less than 50% of the other (our choice).</li>
      <li><b>Similar, but only in part:</b> less than 60% aligns in both genomes (our choice).</li>
      <li><b>Distantly related:</b> ANI from ${LIMITS.minAni.value}% to ${LIMITS.lettersAni.value}%. <b>Related, but probably two species:</b> ${LIMITS.lettersAni.value}% to ${LIMITS.speciesAni.value}%. <b>Similar, at the species limit:</b> ${LIMITS.speciesAni.value}% to 96%.</li>
      <li><b>Very similar:</b> ANI of 96% or more. <b>Almost identical:</b> ${LIMITS.strainAni.value}% or more.</li>${three ? '<li><b>Odd one out:</b> one genome alone has the different base at more than half of the positions where the three do not agree (our choice).</li>' : ''}</ul>
      <p>The sources are in "Limits and sources" at the end of the report.</p>
      <p><b>When do we say that a window has more SNPs than chance allows?</b> We cut the genome into windows of 1,000 bases, and use those with 500 aligned bases or more. If chance alone places the SNPs, their number in a window follows a binomial distribution, with the SNP rate of this pair. The limit is the smallest number c for which we expect fewer than 0.01 windows with c or more SNPs in the whole genome. So each pair has its own limit. We need at least 20 SNPs and 20 windows for this test. The numbers 500, 0.01 and 20 are our choice. A window above the limit does not prove recombination: the mutation rate also differs along a genome.</p>
      <p><b>Long pieces:</b> in "Why do they differ?" we call a piece long if it has 5,000 bases or more. This is also our choice.</p></div></details></section>` };
};
