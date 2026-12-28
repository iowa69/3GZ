// report.js - builds the report from the results. It only shows numbers; it never calculates a new result
// except the "clues", whose rules are written next to them.

function renderReport(root, results, detail, options = {}) {
  const G = results.genomes, pairNames = Object.keys(results.pairs), three = G.length === 3;
  const state = { pair: pairNames[0], focus: 0 };
  let savedNote = '';
  const genome = label => G['ABC'.indexOf(label)], seqOf = label => detail.genomes['ABC'.indexOf(label)];
  const badge = label => `<b class="badge g${label}">${label}</b>`;
  const cutText = (t, n) => (t.length > n ? t.slice(0, n - 1) + '…' : t);   // names come from the files and can be very long
  const shortName = label => { const t = genome(label).title.replace(/^\S+\s+/, '').replace(/,?\s*(complete (genome|sequence)|whole genome shotgun sequence|chromosome)\b/gi, '').replace(/,\s*$/, '').trim(); return cutText(t || genome(label).file, 90); };
  const P = () => results.pairs[state.pair], D = () => detail.pairs[state.pair];
  const context = () => ({ A: P().first, B: P().second, p: P(), n3: three, bpPerPixel: num(genome(P().first).length / 1000) });

  // ----- small building blocks -----
  let panels = 0;                                        // every panel needs its own id: one graph type can occur twice
  const explain = key => {
    const e = EXPLAIN[key](context()), id = `explain-${key}-${++panels}`;
    return `<button class="ask" aria-expanded="false" aria-controls="${id}">Explain this</button><div class="explain" id="${id}" hidden>
      <h4>What it shows</h4><p>${esc(e.shows)}</p><h4>How to read it</h4><ul>${e.read.map(([a, b]) => `<li><b>${esc(a)}:</b> ${esc(b)}</li>`).join('')}</ul>
      <h4>What it cannot tell you</h4><p>${esc(e.cannot)}</p><h4>Be careful</h4><p>${esc(e.careful)}</p></div>`;
  };
  const figure = (title, body, key) => `<figure><figcaption>${title}</figcaption>${body}${explain(key)}</figure>`;
  const table = (head, rows, cls = '') => `<div class="scroll"><table class="${cls}"><thead><tr>${head.map(h => `<th scope="col">${h}</th>`).join('')}</tr></thead><tbody>${rows.map(r => `<tr${r.go !== undefined ? ` data-go="${r.go}" tabindex="0"` : ''}>${(r.cells || r).map((c, i) => (i ? `<td>${c}</td>` : `<th scope="row">${c}</th>`)).join('')}</tr>`).join('')}</tbody></table></div>`;
  const cite = key => `<a href="https://doi.org/${SOURCES[key][1]}">${esc(SOURCES[key][0])}</a>`;
  const setting = name => `<li><b>${name} = ${SETTINGS[name].value}</b> (${{ published: 'published', tool: 'tool default', ours: 'our choice' }[SETTINGS[name].origin]}). ${esc(SETTINGS[name].why)}${SETTINGS[name].source ? ' ' + cite(SETTINGS[name].source) : ''}</li>`;
  const method = (text, formulas, settings, linux, differs) => `<details class="method"><summary>Method, settings and Linux commands</summary><div>
    ${text.map(t => `<p>${t}</p>`).join('')}${formulas.length ? `<ul class="formula">${formulas.map(f => `<li>${f}</li>`).join('')}</ul>` : ''}
    ${settings.length ? `<h4>Settings</h4><ul>${settings.map(setting).join('')}</ul>` : ''}
    ${linux.length ? `<h4>Do it yourself in Linux</h4><pre>${linux.map(esc).join('\n')}</pre>` : ''}
    ${differs.length ? `<h4>Your number may differ, because</h4><ul>${differs.map(d => `<li>${d}</li>`).join('')}</ul>` : ''}</div></details>`;
  const download = (kind, text) => `<button class="save" data-download="${kind}">${text}</button>`;
  const LEVEL = { size: 1, kmers: 2, synteny: 3, landscape: 4, events: 5, letters: 6, proteins: 7 };
  const section = (id, title, resolution, body) => `<section id="${id}"><header>${LEVEL[id] ? `<p class="level">Level ${LEVEL[id]} of 7</p>` : ''}<h2>${title}</h2><p class="resolution">${resolution}</p></header>${body}</section>`;
  const locked = why => `<div class="locked"><b>This level is closed for this pair.</b> ${why}</div>`;
  const tooFar = () => (P().copies ? 'One file contains the same sequence more than once, so 3GZ cannot align the genomes. Please check the file.' : `Only ${pct(P().afA, 1)} of genome ${P().first} and ${pct(P().afB, 1)} of genome ${P().second} can be aligned. A list of SNPs would describe only that small part. It would mislead you. Please read level 7 (proteins).`);
  const effectWords = v => EFFECT[v.effect].replace('outside ORFs', 'outside predicted proteins');
  const TYPE_WORDS = ['SNP', 'insertion', 'deletion'];     // the TSV files use the short codes

  const ZONE_WORDS = { repeat: 'in a repeat', contig_end: 'near a contig end', homopolymer: 'in a homopolymer', cluster: 'close to another difference' };
  const zoneWords = zone => (zone ? zoneText(zone).split(',').map(z => ZONE_WORDS[z]).join(', ') : 'clear');

  const amino = code => AMINO3[AMINO[code]];

  // ----- position <-> x on a graph; contigs are drawn one after the other -----
  const span = label => seqOf(label).seq.length - 2;
  const xOf = (label, p, width, left = 0) => left + width * (p - 1) / span(label);
  const where = (label, p) => { const g = seqOf(label), i = contigAt(g, p), c = g.contigs[i]; return (g.contigs.length > 1 ? cutText(c.name, 40) + ':' : '') + num(p - c.start + 1); };
  const cell = (label, p) => esc(where(label, p));        // contig names come from the file: never trust them as HTML

  // ----- verdict -----
  function verdict(pair = state.pair) {
    const p = results.pairs[pair], a = `genome ${p.first}`, b = `genome ${p.second}`;
    if (p.sameLetters) return ['Identical', `Every base of ${a} and ${b} is the same.`];
    if (p.sameCircle) return ['Identical, but written differently', `${a[0].toUpperCase() + a.slice(1)} and ${b} are the same sequence. Only the start point, the strand or the order of the contigs is different.`];
    const [low, high] = p.afA <= p.afB ? [a, b] : [b, a], afLow = Math.min(p.afA, p.afB), afHigh = Math.max(p.afA, p.afB);
    if (p.copies) return ['Shared sequence, but in several copies', `The genomes share ${pct(Math.max(p.containA, p.containB), 1)} of their 21-mers. But one file contains the same sequence more than once. Then no 21-mer is unique, and 3GZ cannot align the genomes. Please check the file.`];
    if (p.mode === 'proteins') return ['Too different to compare base by base', `Only ${pct(Math.min(p.afA, p.afB), 1)} of the sequence can be aligned. We compare the predicted proteins instead: ${p.aai === null ? 'no matching proteins were found' : `their mean identity (AAI) is ${identityText(p.aai)}`}.`];
    const ani = identityText(p.ani), small = detail.pairs[pair].variants.filter(v => v.type !== SNP && v.length < S.largeEvent).length;
    const counts = `We count ${many(p.snps, 'SNP')}, ${many(small, 'indel')} below ${S.largeEvent} bases and ${many(events(pair).length, 'structural difference')} of ${S.largeEvent} bases or more.`, part = `The aligned part is ${pct(p.afA, 1)} of ${a}.`;
    const Cap = t => t[0].toUpperCase() + t.slice(1);
    if (afHigh >= 0.9 && afLow < 0.5) return ['One genome is inside the other', `${pct(afHigh, 1)} of ${high} aligns with ${low}, with an ANI of ${ani}. But only ${pct(afLow, 1)} of ${low} aligns. ${Cap(high)} can be a part of a genome, a plasmid or an incomplete assembly. ${counts}`];
    if (afHigh < 0.6 && p.mode === 'letters') return ['Similar, but only in part', `ANI is ${ani}, but only ${pct(p.afA, 1)} of ${a} and ${pct(p.afB, 1)} of ${b} align. The ANI does not describe the rest. ${counts}`];
    if (p.mode === 'caution') return ['Distantly related', `ANI is ${ani}. ${part} Below 90% this method gives an ANI that is too high.`];
    if (p.ani >= LIMITS.strainAni.value) return [afLow >= 0.9 ? 'Almost identical' : 'Almost identical where they align', `ANI is ${ani}. ${part} ${counts}`];
    if (p.ani >= 96) return ['Very similar', `ANI is ${ani}. This is above the usual limit for one species (95-96%). ${part} ${counts}`];
    if (p.ani >= LIMITS.speciesAni.value) return ['Similar, at the species limit', `ANI is ${ani}. The usual limit for one species is 95-96%. ${part} ${counts}`];
    return ['Related, but probably two species', `ANI is ${ani}. This is below the usual limit for one species (95-96%). ${part} ${counts}`];
  }

  function notSure() {
    const p = P(), out = [];
    const withReads = [p.first, p.second].filter(l => genome(l).reads);
    const same = p.sameLetters || p.sameCircle, none = `No reads were given for genome ${p.first} and genome ${p.second}.`;
    if (withReads.length === 0) out.push(same ? `<b>Are the assemblies correct?</b> ${none} The two files agree, but both could contain the same error. FASTQ files of the same samples would help.`
      : `<b>Real differences or assembly errors?</b> ${none} We compare two assemblies. Some differences may be errors. Add the FASTQ files of the same samples to test them.`);
    else if (withReads.length === 1) out.push(`<b>Only genome ${withReads[0]} has reads.</b> We cannot check the bases of genome ${withReads[0] === p.first ? p.second : p.first}.`);
    for (const l of withReads) {
      const r = p.reads[l];
      if (r && r.contradicted) out.push(`<b>${num(r.contradicted)} of the ${num(r.supported + r.contradicted + r.mixed + r.unclear)} SNPs and indels may be assembly errors in genome ${l}.</b> At these places, the reads of genome ${l} do not agree with its own assembly.`);
      if (r && r.mixed + r.unclear) out.push(`<b>${num(r.mixed + r.unclear)} SNPs and indels are not decided by the reads of genome ${l}.</b> The reads show both bases, or we cannot test the place.`);
    }
    for (const l of [p.first, p.second]) if (genome(l).contigs.length > 1) out.push(`<b>Genome ${l} has ${num(genome(l).contigs.length)} contigs.</b> A FASTA file does not say how they are connected, or if one is a plasmid.`);
    if (p.mode === 'caution') out.push(`<b>The rest of the genomes.</b> The SNPs and indels come only from the aligned part (${pct(p.afA, 1)} of genome ${p.first}). The other part has more differences, but we cannot list them.`);
    const hard = D().variants.filter(v => v.zone & ~ZONE.cluster).length;
    if (p.mode !== 'proteins' && hard) out.push(`<b>Difficult places: ${num(hard)} of ${many(D().variants.length, 'difference')}.</b> They are in repeats, near contig ends or in homopolymers. They are less certain.`);
    if (p.sameLetters && genome(p.first).file === genome(p.second).file) out.push('<b>Two different files?</b> Both files have the same name. Did you choose the same file twice?');
    if (!p.sameLetters) out.push('<b>The cause.</b> Two FASTA files show what differs. They do not show why, or which genome changed.');
    return out;
  }

  // ----- structural events of 50 bases or more -----
  const eventCache = {};
  function events(pair = state.pair) {
    if (eventCache[pair]) return eventCache[pair];
    const p = results.pairs[pair], d = detail.pairs[pair], list = [];
    for (const v of d.variants) if (v.type !== SNP && v.length >= S.largeEvent) list.push({ kind: v.type === DEL ? `only ${p.first}` : `only ${p.second}`, label: v.type === DEL ? p.first : p.second, start: v.type === DEL ? v.a : v.b, length: v.length, focus: v.a, note: 'inside a block' });
    d.segments.forEach((segments, side) => {
      const label = side ? p.second : p.first;
      for (const s of segments) if (s.length >= S.largeEvent) {
        const divergent = s.kind === 'divergent';
        if (divergent && side) continue;                  // the partner in the first genome is already listed
        const copy = s.elsewhere !== null && s.elsewhere >= S.copyShare;
        list.push({ kind: divergent ? 'divergent' : `only ${label}`, label, start: s.start, length: s.length, focus: side ? null : s.start,
          note: divergent ? `faces ${num(s.partner)} bases in genome ${p.second}` : s.kind === 'whole_contig' ? 'a whole contig' : copy ? 'also found elsewhere in the other genome (extra copy)' : s.kind === 'contig_edge' ? 'at the end of a contig' : 'between two blocks', whole: s.kind === 'whole_contig', copy });
      }
    });
    for (const x of d.blocks) {
      if (x.lengthA < S.largeEvent) continue;
      if (x.inverted) list.push({ kind: 'inverted', label: p.first, start: x.a, length: x.lengthA, focus: x.a, note: x.moved ? 'and in another place' : 'same place' });
      else if (x.moved) list.push({ kind: 'moved', label: p.first, start: x.a, length: x.lengthA, focus: x.a, note: `at ${where(p.second, x.forwardB)} in genome ${p.second}` });
    }
    return (eventCache[pair] = list.sort((x, y) => y.length - x.length || x.start - y.start));
  }

  // ----- the ledger: every base counted once -----
  function ledger() {
    const p = P(), max = Math.max(genome(p.first).length, genome(p.second).length), W = 1000, room = 960;
    let s = '';
    [[p.first, p.ledgerA], [p.second, p.ledgerB]].forEach(([l, L], i) => {
      const y = 8 + i * 104, length = genome(l).length;
      let x = 40;
      s += text(4, y + 38, l, 'start', 'genome', `fill="${COLOR[l]}"`);
      for (const [v, fill, name] of [[L.same, COLOR.same, 'the same'], [L.snp, COLOR.diff, p.mode === 'proteins' ? 'mismatches' : 'SNPs'], [L.indel + L.unaligned, fillOf(l), `no partner in genome ${i ? p.first : p.second}`], [L.unknown, '#fff', 'unknown (N)']]) {
        const w = room * v / max;
        if (!v) continue;
        if (x > 40 && w > 4) s += line(x, y, x, y + 56, '#fff', 3);
        s += rect(x + (x > 40 && w > 4 ? 1.5 : 0), y, Math.max(1, w), 56, fill, `${num(v)} bases: ${name} (${pct(v / length)})`, fill === '#fff' ? `stroke="${COLOR.soft}"` : '');
        x += w;
      }
      const parts = [`${num(L.same)} same`, many(L.snp, p.mode === 'proteins' ? 'mismatch' : 'SNP', p.mode === 'proteins' ? 'mismatches' : 'SNPs'), `${num(L.indel + L.unaligned)} without a partner`].concat(L.unknown ? [`${num(L.unknown)} unknown`] : []);
      s += text(40, y + 80, `${parts.join(' + ')} = ${num(length)} bases`, 'start', 'value');
    });
    return svg(W, 206, `All bases of genome ${p.first} and genome ${p.second}, counted once`, s);
  }

  // ----- level 1 -----
  function levelSize() {
    const max = Math.max(...G.map(g => g.length));
    const all = G.flatMap(g => g.gcTrack).filter(v => v !== null), low = Math.floor(Math.min(...all) / 5) * 5, high = Math.max(low + 10, Math.ceil(Math.max(...all) / 5) * 5);
    let s = '', y = 4;
    for (const g of G) {
      const d = seqOf(g.label), w = 950 * g.length / max;
      s += text(4, y + 27, g.label, 'start', 'genome', `fill="${COLOR[g.label]}"`) + rect(36, y, w, 36, fillOf(g.label), `Genome ${g.label}: ${num(g.length)} bases`);
      for (const c of d.contigs.slice(1)) { const x = xOf(g.label, c.start, w, 36); s += line(x, y, x, y + 36, '#fff', 2); }
      const track = g.gcTrack, top = y + 46, h = 96, yy = v => top + h * (1 - (v - low) / (high - low));
      for (const t of [low, high]) s += line(36, yy(t), 36 + w, yy(t)) + text(30, yy(t) + 5, `${t}%`, 'end', 'tick');
      const points = track.map((v, i) => (v === null ? null : `${(36 + w * (i + 0.5) / track.length).toFixed(1)},${yy(v).toFixed(1)}`)).filter(Boolean);
      s += line(36, yy(g.gc), 36 + w, yy(g.gc), COLOR.soft, 1, 'stroke-dasharray="5 4"') + `<polyline points="${points.join(' ')}" fill="none" stroke="${COLOR[g.label]}" stroke-width="1.6"/>`;
      s += text(Math.min(996, 36 + w), top + h + 20, `${num(g.length)} bases, mean GC ${fix(g.gc)}%, windows of ${num(g.gcWindow)} bases`, 'end', 'value');
      y += 180;
    }
    const cell = f => G.map(f);
    return section('size', 'How big are they, and what are they made of?', 'You see: the whole genome. You do not see: any position or base.',
      figure(`Size at true scale, and GC content in windows (dashed line: mean)`, svg(1000, y, 'Size and GC content of each genome', s), 'size')
      + table(['', ...G.map(g => `${badge(g.label)} ${esc(shortName(g.label))}`)], [
        ['Length (bases)', ...cell(g => num(g.length))], ['Contigs', ...cell(g => num(g.contigs.length))], ['N50 (bases)', ...cell(g => num(g.n50))],
        ['GC content', ...cell(g => fix(g.gc) + '%')], ['Unknown letters (N)', ...cell(g => num(g.unknown))],
        ['Repeated sequence', ...cell(g => pct(g.repeated))], ['Predicted proteins (100 amino acids or more)', ...cell(g => num(g.orfs))],
        ['SHA-256 of the sequence', ...cell(g => `<code>${g.sha256.slice(0, 16)}</code>`)]])
      + table(['Pair', 'Difference in length', 'Difference in GC', 'Tetranucleotide correlation'], pairNames.map(k => { const p = results.pairs[k], a = genome(p.first), b = genome(p.second); return [`${badge(p.first)} ${badge(p.second)}`, num(Math.abs(a.length - b.length)), fix(Math.abs(a.gc - b.gc)) + ' points', p.tetra === null ? 'not available' : fix(p.tetra, 4)]; }))
      + method(['We count the letters of each file. N50 is the contig length such that half of the assembly is in contigs of this length or longer. "Repeated sequence" is the part of the bases where no 21-mer is unique in its own genome.',
        `${LIMITS.gcSpecies.text} ${cite('meier2014')}. ${LIMITS.tetra.text} ${cite('richter2009')}.`],
        ['GC = (G + C) / (A + C + G + T)', `Tetranucleotide z-score = (observed - expected) / standard deviation, with expected(n1n2n3n4) = N(n1n2n3) x N(n2n3n4) / N(n2n3). We report the Pearson correlation of the 256 z-scores. ${cite('teeling2004')}`], ['minOrf', 'orfOverlap'],
        LINUX.size, ['some tools divide GC by all letters, and include N', 'gene finders such as Prodigal also find short genes, so they report more proteins']));
  }

  // ----- level 2 -----
  function levelKmers() {
    let s = '', y = 6;
    const max = Math.max(...G.map(g => g.distinctKmers));
    for (const g of G) {
      let x = 36;
      s += text(4, y + 28, g.label, 'start', 'genome', `fill="${COLOR[g.label]}"`);
      const groups = Object.entries(results.sharing).filter(([k]) => k.includes(g.label)).sort((a, b) => b[0].length - a[0].length || (a[0] < b[0] ? -1 : 1));
      for (const [k, v] of groups) {
        const all = k.length === G.length, own = k.length === 1, w = 950 * v / max;
        s += rect(x, y, Math.max(0.8, w), 40, all ? COLOR.same : own ? fillOf(k) : '#8F9BAE', `${num(v)} k-mers: ${all ? 'in all genomes' : own ? `only in genome ${k}` : `in genomes ${k.split('').join(' and ')}`} (${pct(v / g.distinctKmers)})`);
        if (w > 150) s += text(x + w / 2, y + 26, all ? (three ? 'in all three' : 'in both') : own ? `only ${k}` : `${k.split('').join(' and ')}`, 'middle', own ? 'onfill' : 'value');
        x += w;
      }
      y += 58;
    }
    // Jaccard index against measured identity
    const W = 1000, H = 380, L = 74, R = 40, lowest = Math.min(90, ...pairNames.map(k => Math.floor((results.pairs[k].ani ?? results.pairs[k].mashIdentity ?? 90) - 2))), low = Math.max(60, lowest);
    const cx = v => L + (W - L - R) * (v - low) / (100 - low), cy = v => 14 + (H - 74) * (1 - v), curve = [];
    for (let i = 0; i <= 200; i++) { const id = low + (100 - low) * i / 200, keep = power(id / 100, S.k), j = keep / (2 - keep); curve.push(`${cx(id).toFixed(1)},${cy(j).toFixed(1)}`); }
    let g2 = '';
    for (const t of [0, 0.25, 0.5, 0.75, 1]) g2 += line(L, cy(t), W - R, cy(t)) + text(L - 8, cy(t) + 5, t.toFixed(2), 'end', 'tick');
    for (let t = Math.ceil(low); t <= 100; t += Math.max(1, Math.round((100 - low) / 10))) g2 += text(cx(t), H - 38, t + '%', 'middle', 'tick');
    g2 += `<polyline points="${curve.join(' ')}" fill="none" stroke="${COLOR.soft}" stroke-width="2.5"/>`;
    const placed = [];
    for (const k of pairNames) {
      const p = results.pairs[k], id = p.ani ?? p.mashIdentity, x = cx(Math.max(low, id ?? low)), yy = cy(p.jaccard);
      const close = placed.filter(q => Math.abs(q[0] - x) < 260 && Math.abs(q[1] - yy) < 24).length; placed.push([x, yy]);
      g2 += `<circle cx="${x}" cy="${yy}" r="8" fill="${p.ani === null ? '#fff' : COLOR.diff}" stroke="${COLOR.diff}" stroke-width="3" data-tip="${esc(`${p.first} and ${p.second}: Jaccard ${fix(p.jaccard, 4)}, ${p.ani === null ? 'no ANI, Mash estimate' : 'ANI'} ${identityText(id)}`)}"/>` + (x < W - 190 ? text(x + 14, yy + (p.jaccard < 0.05 ? -14 : 6) + close * 22, `${p.first} and ${p.second}`, 'start', 'value') : text(x - 16, yy + 6 + close * 22, `${p.first} and ${p.second}`, 'end', 'value'));
    }
    g2 += text((L + W) / 2, H - 8, 'Identity (ANI, measured by alignment)', 'middle', 'axis');
    return section('kmers', 'How much sequence do they share?', 'You see: words of 21 bases. You do not see: where they are.',
      figure(`All different 21-mers of each genome`, svg(1000, y, 'Shared and own k-mers', s), 'kmers')
      + figure('Shared k-mers (Jaccard index) against identity. Curve: theory if SNPs are the only difference', svg(W, H, 'Jaccard index against identity', g2), 'mash')
      + table(['Pair', 'Shared 21-mers', 'Jaccard index', 'Mash distance', 'Identity (Mash)', 'Identity (containment)', 'ANI (level 4)'], pairNames.map(k => { const p = results.pairs[k]; return [`${badge(p.first)} ${badge(p.second)}`, num(p.sharedKmers), fix(p.jaccard, 5), p.mash === null ? 'not defined' : fix(p.mash, 6), p.mash === null ? 'not defined' : identityText(p.mashIdentity) + (p.jaccard < 0.01 ? ' (unreliable)' : ''), identityText(p.containIdentity), identityText(p.ani)]; }))
      + method(['A k-mer and its reverse complement count as one word (canonical k-mer). We compare the complete sets. Mash and sourmash compare a small sample of the set (a sketch), so they have a sampling error. We do not.',
        'If the Jaccard index is below 0.01, the identity from k-mers is not reliable: a few shared repeats or rRNA genes can dominate it.'],
        [`J = shared / (A + B - shared)`, `Mash distance D = -(1/k) x ln(2J / (1 + J)) ${cite('ondov2016')}`, 'Identity (Mash) = 1 - D', 'Identity (containment) = (shared / smaller set)^(1/k)', 'Curve: J = c / (2 - c), with c = identity^k'], ['k'], LINUX.kmers,
        ['Mash uses 1,000 k-mers by default. Use a larger sketch (<code>-s 100000</code>) to come closer to the exact value']));
  }

  // ----- level 3 -----
  function levelSynteny() {
    const p = P(), d = D(), W = 1000, L = 84, side = 640, H = side + 70, a = p.first, b = p.second;
    const x = v => xOf(a, v, W - L - 20, L), y = v => 14 + side - xOf(b, v, side), ga = seqOf(a), gb = seqOf(b);
    let s = rect(L, 14, W - L - 20, side, '#fff', '', `stroke="${COLOR.soft}"`);
    for (const t of niceTicks(genome(a).length, 6)) if (t <= genome(a).length) s += line(x(t + 1), 14, x(t + 1), 14 + side) + text(x(t + 1), side + 34, bp(t), 'middle', 'tick');
    for (const t of niceTicks(genome(b).length, 6)) if (t <= genome(b).length) s += line(L, y(t + 1), W - 20, y(t + 1)) + text(L - 8, y(t + 1) + 5, bp(t), 'end', 'tick');
    for (const c of ga.contigs.slice(1)) s += line(x(c.start), 14, x(c.start), 14 + side, COLOR.soft, 1, 'stroke-dasharray="2 4"');
    for (const c of gb.contigs.slice(1)) s += line(L, y(c.start), W - 20, y(c.start), COLOR.soft, 1, 'stroke-dasharray="2 4"');
    if (p.mode !== 'proteins') s += `<rect class="lens" data-lens="dot" y="14" height="${side}" x="${x(state.focus).toFixed(1)}" width="3"/>`;
    for (const v of d.blocks) {
      const odd = v.inverted || v.moved, x1 = x(v.a), x2 = x(v.a + v.lengthA), y1 = y(v.forwardB), y2 = y(v.forwardB + v.lengthB);
      s += line(x1, v.strand ? y2 : y1, x2, v.strand ? y1 : y2, odd ? COLOR.diff : COLOR.path, odd ? 5 : 4, `stroke-linecap="round" data-go="${v.a}" data-tip="${esc(`${num(v.lengthA)} bases at ${where(a, v.a)} in ${a}, ${where(b, v.forwardB)} in ${b}, strand ${v.strand ? '-' : '+'}${v.inverted ? ', inverted' : ''}${v.moved ? ', moved' : ''}`)}"`);
      if (odd) s += `<circle cx="${((x1 + x2) / 2).toFixed(1)}" cy="${((y1 + y2) / 2).toFixed(1)}" r="10" fill="none" stroke="${COLOR.diff}" stroke-width="2.5" pointer-events="none"/>`;
    }
    s += text((L + W) / 2, H - 6, `Position in genome ${a}`, 'middle', 'axis') + `<text transform="translate(16 ${14 + side / 2}) rotate(-90)" text-anchor="middle" class="axis">Position in genome ${b}</text>`;
    const notes = p.notes.map(n => (n.code === 'reverse_strand' ? `Genome ${b} (${esc(cutText(n.contigB, 40))}) is written from the opposite strand. This is not an inversion. It is not biology.`
      : `The two files start at different points of the circle. Base 1 of ${esc(cutText(n.contigA, 40))} is at base ${num(n.firstBaseOfAInB)} of ${esc(cutText(n.contigB, 40))}. This is not a rearrangement.`));
    const longest = [...d.blocks].sort((u, v) => v.lengthA - u.lengthA).slice(0, 12);
    return section('synteny', 'Are the same pieces in the same order?', `You see: one pixel is about ${num(genome(a).length / 1000)} bases. You do not see: single SNPs.`,
      (notes.length ? `<div class="note">${notes.map(n => `<p>${n}</p>`).join('')}</div>` : '')
      + figure(`Dot plot of genomes ${a} and ${b}. <span class="key"><i style="background:${COLOR.path}"></i>same order and direction</span> <span class="key"><i class="ring"></i>inverted or moved</span>`, svg(W, H, `Dot plot of genome ${a} and genome ${b}`, s, 'data-click="dot"'), 'dotplot')
      + table(['Blocks', 'Aligned part', 'Inverted blocks', 'Moved blocks'], [[num(p.blocks), `${pct(p.afA)} of ${a}, ${pct(p.afB)} of ${b}`, num(p.inverted), num(p.moved) + (D().blocks.some(v => v.inverted && v.moved) ? ` (${num(D().blocks.filter(v => v.inverted && v.moved).length)} of them also inverted)` : '')]])
      + `<h3>The ${num(longest.length)} longest blocks</h3>` + table([`Position in ${a}`, `Position in ${b}`, 'Length', 'Strand', 'SNPs', 'Identity'], longest.map(v => ({ go: v.a, cells: [cell(a, v.a), cell(b, v.forwardB), num(v.lengthA), v.strand ? '-' : '+', num(v.mismatches), identityText(100 * v.matches / Math.max(1, v.matches + v.mismatches))] })))
      + download('blocks', 'Save all blocks (TSV)')
      + method(['1. We find 21-mers that occur exactly once in each genome (anchors). 2. Each anchor grows to a maximal exact match. 3. Matches in the same order are joined into chains by dynamic programming. 4. The best chains are kept, so that each base is used at most once (one-to-one). 5. We search again inside the gaps of a chain. This finds, for example, a short inversion.',
        'A block is "inverted" if its strand differs from the main strand of its contig pair. A block is "moved" if it is not in the longest common order. Circular genomes are handled: the start point does not matter.'],
        ['chain score = matched bases - (1 + shift/10) for each change of diagonal', 'aligned part (AF) = bases in aligned columns (with N) / genome length'], ['k', 'chainGap', 'lookBack', 'minBlock', 'stitchGap'], LINUX.synteny,
        ['nucmer reports overlapping alignments. We use each base only once', 'tools that keep repeats show many more short lines']));
  }

  // ----- level 4: three linked views -----
  const REGION = 40000, LETTERS = 64;
  function wholeView() {
    const p = P(), w = p.windows, a = p.first, g = seqOf(a), bins = 500, W = 1000, H = 150, rate = [], part = [];
    for (let i = 0; i < bins; i++) {
      const from = 1 + span(a) * i / bins, to = 1 + span(a) * (i + 1) / bins;
      let snps = 0, aligned = 0, n = 0;
      const c = contigAt(g, Math.floor((from + to) / 2)), first = w.offsets[c], count = Math.ceil(g.contigs[c].length / p.windowSize);
      const k0 = Math.max(0, Math.floor((from - g.contigs[c].start) / p.windowSize)), k1 = Math.min(count - 1, Math.max(k0, Math.ceil((to - g.contigs[c].start) / p.windowSize) - 1));
      for (let k = k0; k <= k1; k++) { snps += w.snps[first + k]; aligned += w.aligned[first + k]; n += Math.min(p.windowSize, g.contigs[c].length - k * p.windowSize); }
      rate.push(aligned > 100 ? 1000 * snps / aligned : null); part.push(n ? aligned / n : 0);
    }
    const ticks = niceTicks(Math.max(1, ...rate), 4), high = Math.max(ticks[ticks.length - 1] || 1, ...rate), top = 20, base = 102, y = v => base - (base - top) * Math.min(1, v / high);
    let s = '';
    for (const t of ticks) s += line(0, y(t), W, y(t));
    rate.forEach((v, i) => { if (v) s += rect(i * 2, Math.min(y(v), base - 1), 1.7, Math.max(1, base - y(v)), COLOR.diff); });
    for (const t of ticks) if (t) s += text(2, y(t) - 4, String(t), 'start', 'tick halo');
    part.forEach((v, i) => { s += rect(i * 2, base + 4, 2, 20, COLOR.same); if (v < 0.995) s += rect(i * 2, base + 4, 2, 20 * (1 - v), COLOR[a]); });
    for (const t of niceTicks(genome(a).length, 8)) if (t < genome(a).length * 0.99) s += text(Math.max(1, xOf(a, t + 1, W)), base + 42, t ? bp(t) : '1', t ? 'middle' : 'start', 'tick');
    for (let i = 0; i < bins; i++) s += rect(i * 2, 0, 2, base + 24, 'transparent', `${where(a, Math.min(span(a), 1 + Math.floor(span(a) * i / bins)))}: ${rate[i] === null ? 'not aligned' : fix(rate[i], 1) + ' SNPs per 1,000 aligned bases'}`);
    s += `<rect class="lens" data-lens="whole" y="2" height="${base + 24}" x="0" width="9"/>`;
    return `<p class="viewname">Whole genome ${a}: SNPs per 1,000 aligned bases. Grey band: aligned with ${p.second}.</p>` + svg(W, H, `SNP density along genome ${a}`, s, 'data-click="whole"');
  }
  const funnel = (x1, x2) => `<svg class="funnel" viewBox="0 0 1000 20" preserveAspectRatio="none" aria-hidden="true"><polygon points="${x1},0 ${x2},0 1000,20 0,20"/></svg>`;
  function regionBounds() {
    const g = seqOf(P().first), c = g.contigs[contigAt(g, state.focus)], size = Math.min(REGION, c.length);
    const from = Math.max(c.start, Math.min(c.start + c.length - size, state.focus - (size >> 1)));
    return [from, from + size];
  }
  function regionView() {
    const p = P(), d = D(), a = p.first, [from, to] = regionBounds(), W = 1000, x = v => W * (v - from) / (to - from);
    let s = rect(0, 62, W, 22, COLOR[a]);
    for (const v of d.blocks) if (v.a < to && v.a + v.lengthA > from) s += rect(x(Math.max(from, v.a)), 62, x(Math.min(to, v.a + v.lengthA)) - x(Math.max(from, v.a)), 22, COLOR.same);
    let snps = 0, indels = 0;
    for (const v of d.variants) {
      if (v.a < from || v.a >= to) continue;
      if (v.type === SNP) { snps++; s += rect(x(v.a) - 0.6, 24, 1.3, 36, COLOR.diff); }
      else { indels++; const q = x(v.a), up = v.type === INS; if (v.type === DEL && v.length > 200) s += rect(q, 62, x(Math.min(to, v.a + v.length)) - q, 22, COLOR[a]); s += `<path d="M${q - 5} ${up ? 20 : 8}h10l-5 ${up ? -12 : 12}z" fill="${COLOR[up ? p.second : a]}"/>`; }
    }
    detail.orfs['ABC'.indexOf(a)].forEach((o, i) => {
      if (o.end <= from || o.start >= to) return;
      const x1 = x(Math.max(from, o.start)), x2 = x(Math.min(to, o.end)), y = o.strand ? 118 : 94, tip = Math.min(8, (x2 - x1) / 2);
      s += `<path d="${o.strand ? `M${x2} ${y}V${y + 18}H${x1 + tip}L${x1} ${y + 9}L${x1 + tip} ${y}Z` : `M${x1} ${y}V${y + 18}H${x2 - tip}L${x2} ${y + 9}L${x2 - tip} ${y}Z`}" fill="#EDF0F5" stroke="${COLOR.soft}" data-go="${Math.floor((o.start + o.end) / 2)}" data-tip="Predicted protein ${i + 1}, ${num((o.end - o.start) / 3 - 1)} amino acids, strand ${o.strand ? '-' : '+'}"/>`;
    });
    s += text(0, 160, where(a, from), 'start', 'tick') + text(W, 160, where(a, to - 1), 'end', 'tick');
    s += `<rect class="lens" x="${Math.max(0, x(state.focus) - 4)}" y="2" width="8" height="136"/>`;
    return `<p class="viewname">${num(to - from)} bases: ${many(snps, 'SNP')} (lines), ${many(indels, 'indel')} (triangles) and predicted proteins (arrows).</p>` + svg(W, 168, 'One region of the genome', s, 'data-click="region"');
  }

  // Alignment columns around a position of the first genome, rebuilt from the block and its variants.
  function columnsAt(position, wide) {
    const d = D(), index = d.blocks.findIndex(v => position >= v.a && position < v.a + v.lengthA), a = P().first, A = seqOf(a).seq, out = [];
    if (index < 0) {
      const c = seqOf(a).contigs[contigAt(seqOf(a), position)], from = Math.max(c.start, position - (wide >> 1));
      for (let q = from; q < Math.min(c.start + c.length, from + wide); q++) out.push({ a: q, x: A[q], b: -1, y: -1, lone: true });
      return { columns: out, block: null };
    }
    const block = d.blocks[index], B = seqOf(P().second).seq, last = B.length - 1;
    const base = q => (block.strand ? (B[last - q] < 4 ? 3 - B[last - q] : B[last - q]) : B[q]);
    let qa = block.a, qb = block.b;
    const end = block.a + block.lengthA, wanted = position - (wide >> 1);
    const push = (ca, cb) => { if (out.length < wide && (ca >= wanted || (ca < 0 && qa >= wanted))) out.push({ a: ca, x: ca < 0 ? -1 : A[ca], b: cb < 0 ? -1 : block.strand ? last - cb : cb, y: cb < 0 ? -1 : base(cb) }); };
    const indels = blockIndels(index);
    for (let i = 0; out.length < wide && qa < end;) {
      const v = indels[i], stop = v ? (v.type === INS ? v.a + 1 : v.a) : end;
      if (stop < wanted) { qb += stop - qa; qa = stop; }
      while (qa < stop && out.length < wide) { if (qa < wanted) { const jump = Math.min(stop, wanted) - qa; qa += jump; qb += jump; continue; } push(qa, qb); qa++; qb++; }
      if (!v || out.length >= wide) break;
      if (v.type === INS) for (let k = 0; k < v.length; k++, qb++) push(-1, qb); else for (let k = 0; k < v.length; k++, qa++) push(qa, -1);
      i++;
    }
    return { columns: out, block };
  }
  const indelCache = {};
  function blockIndels(index) {
    const store = indelCache[state.pair] || (indelCache[state.pair] = new Map());
    if (!store.size) { D().variants.forEach(v => { if (v.type === SNP) return; if (!store.has(v.block)) store.set(v.block, []); store.get(v.block).push(v); }); store.set(-1, []); }
    return store.get(index) || [];
  }
  function letterView() {
    const p = P(), { columns, block } = columnsAt(state.focus, LETTERS), tile = (here, code, diff, label) => (code < 0 ? `<i class="gap${here ? ' here' : ''}">-</i>` : `<i class="${here ? 'here ' : ''}${code === 0 || code === 2 ? 'pu' : code < 4 ? 'py' : 'n'}${diff ? ' diff' : label ? ' lone' + label : ''}">${BASES[code]}</i>`);
    const row = (key, other, label) => `<div class="row"><b class="badge g${label}">${label}</b>${columns.map(c => tile(c.a === state.focus, c[key], !c.lone && c[key] >= 0 && c[other] >= 0 && c[key] !== c[other], c[key] >= 0 && c[other] < 0 ? label : '')).join('')}</div>`;
    const here = new Set(columns.map(c => c.a)), index = D().blocks.indexOf(block), all = D().variants.filter(v => v.block === index && here.has(v.a)), chosen = all.find(v => v.a === state.focus);
    const first = columns.find(c => c.a >= 0), last = [...columns].reverse().find(c => c.a >= 0);
    return `<p class="viewname">${columns.length} columns, ${cell(p.first, first.a)} to ${cell(p.first, last.a)}. Square: purine (A, G). Round: pyrimidine (C, T).</p>
      <div class="letters">${row('x', 'y', p.first)}${block ? row('y', 'x', p.second) : ''}</div>
      ${block ? '' : `<p>This place of genome ${p.first} is not aligned with genome ${p.second}.</p>`}
      ${block ? `<p class="calls">${chosen ? describe(chosen) : 'No difference at the selected base.'}${all.length - (chosen ? 1 : 0) > 0 ? ` This view has ${many(all.length - (chosen ? 1 : 0), chosen ? 'more difference' : 'difference')}. Level 6 lists them.` : ''}</p>` : ''}`;
  }
  function describe(v) {
    const p = P(), a = cell(p.first, v.a), effect = v.orf >= 0 ? ` Protein ${v.orf + 1}${v.type === SNP && v.codon ? `, codon ${v.codon}: ${amino(v.aaFrom)} to ${amino(v.aaTo)}` : ''} (${effectWords(v)}).` : ' Outside predicted proteins.';
    const what = v.type === SNP ? `SNP at ${a}: base ${BASES[v.ref]} in genome ${p.first}, base ${BASES[v.alt]} in genome ${p.second}.` : `${v.type === INS ? 'Insertion' : 'Deletion'} at ${a}: ${num(v.length)} ${v.length === 1 ? 'base' : 'bases'} only in genome ${v.type === INS ? p.second : p.first}.${v.last > v.a ? ` The same change can also be written up to ${num(v.last - v.a)} bases to the right.` : ''}`;
    const reads = [['readA', p.first], ['readB', p.second]].filter(([k]) => v[k]).map(([k, l]) => ` Reads of ${l}: ${VERDICT[v[k]]}${(v[k + 'Own'] ?? -1) >= 0 && (v[k + 'Other'] ?? -1) >= 0 ? ` (${v[k + 'Own']} show the own allele, ${v[k + 'Other']} the other)` : ''}.`).join('');
    return what + effect + (v.zone ? ` Note: ${zoneWords(v.zone)}.` : '') + reads;
  }
  function levelLandscape() {
    const p = P(), w = p.windows;
    if (p.mode === 'proteins') return section('landscape', 'Where are the differences?', 'You see: windows of 1,000 bases.', locked(tooFar()));
    const low = 80, bins = Array.from({ length: 41 }, (_, i) => ({ from: low + i * 0.5, value: 0 }));
    let used = 0, perfect = 0;
    w.aligned.forEach((n, i) => { if (n < 500) return; used++; const id = 100 - 100 * w.snps[i] / n; if (w.snps[i] === 0) perfect++; bins[Math.max(0, Math.min(40, Math.floor((id - low) * 2)))].value++; });
    const items = bins.map((b, i) => ({ value: b.value, label: i % 4 === 0 ? b.from + '%' : '', fill: i === 40 ? COLOR.same : COLOR.diff, tip: `${many(b.value, 'window')}: ${i === 40 ? '100%' : `${b.from}% to ${b.from + 0.5}%`}` }));
    return section('landscape', 'Where are the differences?', 'You see: from the whole genome down to one base. Click a view, or use the arrow buttons.',
      `<figure class="zoomer"><figcaption>One place, three scales</figcaption><div class="steps"><button data-step="-1">Previous difference</button><button data-step="1">Next difference</button><label>Go to position <input id="goto" size="16" autocomplete="off"></label><button data-goto>Go</button><span id="goto-note" role="status"></span></div><div id="zoomer"></div>${explain('zoom')}</figure>`
      + figure(`Identity of ${many(used, 'window')} of 1,000 bases (grey bar: windows with no SNP, ${num(perfect)})`, barChart({ items, xTitle: 'Identity of the window', yTitle: 'Windows', label: 'Identity of windows' }), 'identity')
      + table(['Measure', 'Value'], [['ANI (our method)', identityText(p.ani)], ['Aligned part', `${pct(p.afA)} of ${p.first}, ${pct(p.afB)} of ${p.second}`], ['SNPs per 1,000 aligned bases', fix(1000 * p.snps / (p.matches + p.snps), 3)], ['Distance corrected for repeated changes (Jukes-Cantor)', p.distanceJC === null ? 'not available' : fix(p.distanceJC, 6)]])
      + method(['Between two anchors we align every base with dynamic programming (affine gaps). A stretch below 80% identity is not used for SNPs. It becomes a "divergent" segment (level 5). At the ends of a block we continue base by base with a stricter score. If a contig ends there, we also try its other end, because the genome may be a circle.',
        `${LIMITS.speciesAni.text} ${cite('richter2009')}, ${cite('goris2007')}. ${LIMITS.gapLow.text} ${cite('jain2018')}. This limit is debated: ${cite('murray2021')}. ${LIMITS.strainAni.text} ${cite('rodriguez2024')}. ${LIMITS.lettersAni.text} ${cite('yoon2017')}. ${LIMITS.minAf.text} ${cite('shaw2023')}.`],
        ['ANI = 100 x matches / (matches + SNPs). Indels are not in this number', 'Jukes-Cantor distance = -3/4 x ln(1 - 4/3 x p), p = SNPs / aligned bases', `Gap alignment: ${cite('gotoh1982')}`], ['match', 'mismatch', 'gapOpen', 'gapExtend', 'endMismatch', 'endGapOpen', 'endWindow', 'splitCells', 'maxCells', 'breakIdentity', 'breakScore'], LINUX.landscape,
        ['dnadiff counts every indel base as an error in its AvgIdentity, so its value is lower', 'FastANI and skani use fragments or k-mers, and skani corrects its value with a trained model', 'each tool decides in its own way which divergent regions still align']));
  }

  // ----- level 5 -----
  function levelEvents() {
    const p = P(), list = events(), rows = [`only ${p.first}`, `only ${p.second}`, 'divergent', 'inverted', 'moved'], W = 1000, L = 190, top = 10, H = rows.length * 58 + 60;
    const max = Math.max(1000, ...list.map(e => e.length)), decades = Math.ceil(log10(max) - 0.0001), x = v => L + (W - L - 110) * (log10(v) - log10(50)) / (decades - log10(50));
    let s = '';
    for (const t of [50, 100, 1000, 10000, 100000, 1000000, 10000000]) if (t <= Math.pow(10, decades) * 1.01) s += line(x(t), top, x(t), H - 50) + text(x(t), H - 30, bp(t), 'middle', 'tick');
    rows.forEach((r, i) => {
      const own = list.filter(e => e.kind === r), y = top + 29 + i * 58, color = r.startsWith('only ') ? COLOR[r.slice(5)] : COLOR.diff;
      s += text(L - 14, y + 6, r[0].toUpperCase() + r.slice(1), 'end', 'value') + line(L, y, W - 110, y);
      own.forEach((e, k) => { const yy = y + ((k * 7) % 5 - 2) * 7, tip = `${num(e.length)} bases at ${where(e.label, e.start)} in genome ${e.label}: ${e.kind}, ${e.note}`; const go = e.focus === null ? '' : ` data-go="${e.focus}"`;
        s += r === 'inverted' || r === 'moved' ? `<path d="M${x(Math.max(50, e.length))} ${yy - 8}l8 8l-8 8l-8 -8z" fill="${color}" fill-opacity=".75" stroke="#fff" data-tip="${esc(tip)}"${go}/>` : `<circle cx="${x(Math.max(50, e.length))}" cy="${yy}" r="7" fill="${r === 'divergent' ? '#fff' : color}" fill-opacity=".75" stroke="${r === 'divergent' ? COLOR.diff : '#fff'}" stroke-width="${r === 'divergent' ? 3 : 1}" data-tip="${esc(tip)}"${go}/>`; });
      s += text(W - 100, y - 2, num(own.length), 'start', 'value') + text(W - 100, y + 16, bp(own.reduce((q, e) => q + e.length, 0)), 'start', 'tick');
    });
    s += text((L + W - 110) / 2, H - 6, 'Size (logarithmic)', 'middle', 'axis');
    const warnFar = p.mode === 'proteins' && !p.copies ? `<div class="note"><p>These genomes are very different. Most segments are listed because they do not align, not because a piece was gained or lost.</p></div>` : '';
    if (!list.length) return section('events', 'Which larger pieces are extra, missing or moved?', 'You see: differences of 50 bases or more. You do not see: SNPs.', '<p>There is no structural difference of 50 bases or more.</p>');
    return section('events', 'Which larger pieces are extra, missing or moved?', 'You see: differences of 50 bases or more. You do not see: SNPs.',
      warnFar + figure(many(list.length, 'structural difference'), svg(W, H, 'Structural differences by size', s), 'events')
      + (list.length > 15 ? `<h3>The 15 largest of ${num(list.length)}</h3>` : '') + table(['Type', 'Genome', 'Position', 'Length', 'Note'], list.slice(0, 15).map(e => ({ go: e.focus ?? undefined, cells: [e.kind, badge(e.label), cell(e.label, e.start), num(e.length), esc(e.note)] }))) + download('segments', 'Save all unaligned segments (TSV)') + '<p class="small">This file has the unaligned segments only. Indels of 50 bases or more are in the file of level 6. Inverted and moved blocks are in the file of level 3.</p>'
      + method(['We list indels of 50 bases or more inside blocks, and all segments outside the blocks. Blocks and segments together contain every base exactly once.', '"Also found elsewhere" means: at least 80% of the 21-mers of this piece occur in the other genome. Then the piece is probably an extra copy of a repeat.', '"Divergent": both genomes have a piece here, of similar size (the shorter is at least half of the longer), but the pieces do not align at 80% identity.'], [], ['largeEvent', 'copyShare', 'pairedSize', 'breakIdentity', 'breakScore'], LINUX.events,
        ['other tools use other smallest sizes for a structural variant', 'the exact ends of a piece can move if its two ends are the same (a repeat)']));
  }

  // ----- level 6 -----
  function levelLetters() {
    const p = P(), d = D();
    if (p.mode === 'proteins') return section('letters', 'Which bases changed, and into what?', 'You see: single bases.', locked(tooFar()));
    const max = Math.max(1, ...p.snpsByChange), size = 92, L = 210;
    let s = '';
    for (let r = 0; r < 4; r++) {
      s += text(L - 18, 64 + r * size + size / 2 + 8, 'ACGT'[r], 'end', 'big') + text(L + r * size + size / 2, 50, 'ACGT'[r], 'middle', 'big');
      for (let c = 0; c < 4; c++) {
        const v = p.snpsByChange[r * 4 + c], x = L + c * size, y = 64 + r * size;
        if (r === c) { s += rect(x + 1, y + 1, size - 2, size - 2, '#F3F5F8') + text(x + size / 2, y + size / 2 + 6, 'same', 'middle', 'tick'); continue; }
        const share = v / max, shade = ['#F7E3EC', '#E2A9C3', '#C25E8B', '#8B0F50'][Math.min(3, Math.floor(share * 3.999))], transition = (r + c) % 2 === 0;
        s += rect(x + 1, y + 1, size - 2, size - 2, shade, `Base ${'ACGT'[r]} in genome ${p.first}, base ${'ACGT'[c]} in genome ${p.second}: ${many(v, 'SNP')} (${transition ? 'transition' : 'transversion'})`, transition ? `stroke="${COLOR.ink}" stroke-width="3"` : '');
        s += `<text x="${x + size / 2}" y="${y + size / 2 + 7}" text-anchor="middle" class="cell" style="fill:${share >= 0.5 ? '#fff' : COLOR.ink}" pointer-events="none">${num(v)}</text>`;
      }
    }
    s += text(L + 2 * size, 20, `Genome ${p.second}`, 'middle', 'axis') + text(6, 64 + 2 * size, `Genome ${p.first}`, 'start', 'axis');
    const total = p.snps, tx = 640;
    s += text(tx, 90, 'Transitions (thick frame)', 'start', 'value') + rect(tx, 102, 330 * (total ? p.transitions / total : 0), 30, COLOR.diff) + text(tx, 156, `${num(p.transitions)} (${total ? pct(p.transitions / total, 1) : '0%'})`, 'start', 'value');
    s += text(tx, 206, 'Transversions', 'start', 'value') + rect(tx, 218, 330 * (total ? p.transversions / total : 0), 30, '#C25E8B') + text(tx, 272, `${num(p.transversions)} (${total ? pct(p.transversions / total, 1) : '0%'})`, 'start', 'value');
    s += text(tx, 330, `Ts/Tv ratio: ${p.transversions ? fix(p.transitions / p.transversions) : 'not available'}`, 'start', 'big') + text(tx, 356, 'If all changes were equally likely: 0.50', 'start', 'tick');

    const N = 30, W = 1000, H = 372, mid = 160, ins = n => p.indelLengths['+' + n] || 0, del = n => p.indelLengths['-' + n] || 0, lengths = Array.from({ length: N }, (_, i) => i + 1);
    const longer = sign => Object.entries(p.indelLengths).filter(([k]) => k[0] === sign && Number(k.slice(1)) > N).reduce((q, [, v]) => q + v, 0), high = Math.max(1, ...lengths.map(ins), ...lengths.map(del), longer('+'), longer('-'));
    let t = '';
    [...lengths, 0].forEach((n, i) => {
      const x = 60 + i * 30, up = n ? ins(n) : longer('+'), down = n ? del(n) : longer('-'), h = v => (v ? Math.max(2, 118 * v / high) : 0), name = n ? `${n} base${n > 1 ? 's' : ''}` : `more than ${N} bases`;
      t += rect(x, mid - h(up), 26, h(up), fillOf(p.second)) + rect(x, mid + 26, 26, h(down), fillOf(p.first)) + rect(x, 20, 28, 290, 'transparent', `${name}: ${many(up, 'insertion')}, ${many(down, 'deletion')}`);
      t += text(x + 13, mid + 19, n || '>30', 'middle', n % 3 === 0 && n ? 'tick strong' : 'tick');
      if (up && (up === high || n === 1 || !n)) t += text(x + 13, mid - h(up) - 5, num(up), 'middle', 'tick');
      if (down && (down === high || n === 1 || !n)) t += text(x + 13, mid + 42 + h(down), num(down), 'middle', 'tick');
    });
    t += text(60, 16, `Extra bases in ${p.second} (${many(p.ins, 'insertion')}, ${many(p.insBases, 'base')})`, 'start', 'axis') + text(60, H - 6, `Extra bases in ${p.first} (${many(p.del, 'deletion')}, ${many(p.delBases, 'base')}). Bold lengths keep the reading frame.`, 'start', 'axis');

    const zones = {};
    for (const v of d.variants) for (const z of zoneText(v.zone).split(',')) { zones[z] = zones[z] || [0, 0]; zones[z][v.type === SNP ? 0 : 1]++; }
    const zoneName = { clear: 'Clear: no warning', repeat: 'In a repeat, or the allele also exists elsewhere', contig_end: 'Within 100 bases of a contig end', homopolymer: 'Indel in a run of 6 or more equal bases', cluster: 'Less than 21 bases from another difference' };
    return section('letters', 'Which bases changed, and into what?', 'You see: every SNP and every indel.',
      `<div id="calllist"></div>${download('variants', 'Save all SNPs and indels (TSV)')}`
      + figure(`${many(p.snps, 'SNP')} by type of change`, svg(1000, 448, 'SNPs by type of change', s), 'matrix')
      + figure(`${many(p.ins + p.del, 'indel')} by length`, svg(W, H, 'Indels by length', t), 'indels')
      + '<h3>How certain is each call?</h3>' + table(['Zone', 'SNPs', 'Indels'], Object.keys(zoneName).filter(z => zones[z]).map(z => [zoneName[z], num(zones[z][0]), num(zones[z][1])])) + '<p class="small">One difference can be in more than one zone.</p>'
      + method([`Each column of the alignment with two different known bases is one SNP. Neighbouring SNPs are counted one by one. Indels are moved as far left as possible (${cite('tan2015')}). An unknown letter (N) is never a match and never a SNP.`], ['Ts/Tv = (A-G + C-T changes) / all other changes'], ['endZone', 'homopolymer', 'k'], LINUX.letters,
        ['dnadiff counts each indel base: a deletion of 10 bases counts as 10', 'MUMmer does not move indels to the left. Its position can differ inside a repeat', 'the preset of minimap2 matters. Example: <i>B. subtilis</i> 168 and natto. asm5 finds 41,124 SNPs, asm10 43,912 and asm20 47,240. MUMmer finds 46,745 and we find 46,617. Most SNPs that asm5 misses are in regions with many differences: asm5 does not align these regions', 'paftools ignores alignments shorter than 50,000 bases unless you change <code>-L</code>']));
  }
  function callList() {
    const p = P(), list = D().variants, at = list.findIndex(v => v.a >= state.focus), from = Math.max(0, Math.min(list.length - 12, (at < 0 ? list.length : at) - 5));
    if (!list.length) return `<p class="none">No SNPs and no indels. We compared ${num(p.matches)} bases, one by one.</p>`;
    return `<h3>Differences near the selected place (${num(from + 1)} to ${num(Math.min(list.length, from + 12))} of ${num(list.length)})</h3>` + table([`Position in ${p.first}`, 'Type', p.first, p.second, `Position in ${p.second}`, 'Effect on the protein', 'Zone'].concat(['readA', 'readB'].some(k => list[0][k]) ? ['Reads'] : []),
      list.slice(from, from + 12).map(v => {
        const [ref, alt] = variantAlleles(v, seqOf(p.first), seqOf(p.second), D().blocks[v.block].strand), cut = q => (q.length > 14 ? `${q.slice(0, 12)}... (${num(q.length)})` : q);
        return { go: v.a, cells: [cell(p.first, v.a), TYPE_WORDS[v.type], `<code>${cut(ref)}</code>`, `<code>${cut(alt)}</code>`, cell(p.second, v.b), effectWords(v) + (v.type === SNP && v.orf >= 0 ? ` (${amino(v.aaFrom)} to ${amino(v.aaTo)})` : ''), zoneWords(v.zone)].concat(['readA', 'readB'].some(k => v[k]) ? [[['readA', p.first], ['readB', p.second]].filter(([k]) => v[k]).map(([k, l]) => `${l}: ${VERDICT[v[k]]}`).join('; ')] : []) };
      }), 'calls-table');
  }

  // ----- level 7 -----
  function levelProteins() {
    const p = P(), d = D(), bins = Array.from({ length: 36 }, (_, i) => ({ from: 30 + 2 * i, value: 0 }));
    for (const q of d.proteins) bins[q.identity === 100 ? 35 : Math.floor((q.identity - 30) / 2)].value++;
    const items = bins.map((b, i) => ({ value: b.value, label: i % 5 === 0 ? b.from + '%' : '', fill: i === 35 ? COLOR.same : COLOR.diff, tip: `${many(b.value, 'pair')}: ${i === 35 ? 'exactly 100%' : `${b.from}% to ${b.from + 2}%`}` }));
    const effects = p.mode === 'proteins' ? '' : figure(`Effect of ${num(p.snps + p.ins + p.del)} SNPs and indels on the predicted proteins of ${p.first}`, rowChart({ items: EFFECT.map(label => label.replace('outside ORFs', 'outside predicted proteins')).map((label, i) => ({ label: label[0].toUpperCase() + label.slice(1), value: p.byEffect[i], fill: i === 0 || i === 1 ? COLOR.same : label === 'unknown' ? '#8F9BAE' : COLOR.diff })), label: 'Effects on proteins', total: p.snps + p.ins + p.del }), 'effects');
    return section('proteins', 'What happens to the proteins?', 'You see: predicted proteins. You do not see: their function.',
      figure(`Identity of ${num(p.proteinPairs)} protein pairs (grey bar: exactly the same)`, barChart({ items, xTitle: 'Identity of the protein pair', yTitle: 'Pairs', label: 'Identity of protein pairs' }), 'proteins')
      + table(['Measure', 'Value'], [['Mean amino acid identity (AAI)', p.aai === null ? 'not available' : identityText(p.aai)], ['Protein pairs (reciprocal best hits)', num(p.proteinPairs)], ['Pairs that are exactly the same', `${num(p.proteinsIdentical)} (${p.proteinPairs ? pct(p.proteinsIdentical / p.proteinPairs, 1) : '0%'})`],
        [`Proteins of ${p.first} with a partner`, `${num(p.proteinPairs)} of ${num(p.proteinsA)} (${pct(p.proteinPairs / Math.max(1, p.proteinsA), 1)})`], [`Proteins of ${p.second} with a partner`, `${num(p.proteinPairs)} of ${num(p.proteinsB)} (${pct(p.proteinPairs / Math.max(1, p.proteinsB), 1)})`]])
      + (p.proteinShare < 0.25 ? '<div class="note"><p>Less than 25% of the proteins have a partner. The AAI describes only a small part of these genomes.</p></div>' : '') + effects
      + method([`An ORF starts at ATG, GTG or TTG and ends at a stop codon (genetic code 11). Longer ORFs win. For each protein we take at most 4 candidates: those with most shared words of 4 amino acids. We align them (Smith-Waterman, BLOSUM62, gap costs 11 and 1). A pair is kept if each protein is the best hit of the other one.`,
        `${LIMITS.genusAai.text} ${cite('riesco2024')}. SNPs in one codon are read together. If a codon has an N, its effect is unknown.`], ['AAI = mean identity of all pairs', 'identity of a pair = identical amino acids / alignment columns'], ['minOrf', 'orfOverlap', 'protCandidates', 'protGapOpen', 'protGapExtend', 'protIdentity', 'protCoverage', 'protBand'], LINUX.proteins,
        ['other tools use Prodigal genes and BLAST or DIAMOND. The AAI can differ by one or two points for distant genomes']));
  }

  // ----- reads -----
  function levelReads() {
    const withReads = G.filter(g => g.reads);
    if (!withReads.length) return '';
    const p = P();
    return section('reads', 'Do the reads agree?', 'You see: how often each 21-mer of the assembly occurs in the reads.', withReads.map(g => {
      const r = g.reads, every = Math.max(1, Math.ceil(r.histogram.length / 12)), judged = p.reads[g.label];
      const items = r.histogram.map((v, i) => ({ value: v, label: i % every === 0 ? String(i) : '', fill: i < r.threshold ? COLOR.diff : fillOf(g.label), tip: `${num(v)} k-mers occur ${i}${i === r.histogram.length - 1 ? ' times or more' : ' times'}` }));
      const W = 1000, H = 250, q = r.quality, x = i => 60 + 925 * i / Math.max(1, q.length - 1), y = v => 14 + 180 * (1 - Math.min(45, v) / 45);
      const quality = [0, 10, 20, 30, 40].map(t => line(60, y(t), 985, y(t)) + text(52, y(t) + 5, String(t), 'end', 'tick')).join('') + `<polyline points="${q.map((v, i) => `${x(i).toFixed(1)},${y(v).toFixed(1)}`).join(' ')}" fill="none" stroke="${COLOR[g.label]}" stroke-width="3"/>` + text(60, 214, '1', 'start', 'tick') + text(985, 214, q.length === 500 ? '500 and more' : String(q.length), 'end', 'tick') + text(520, H - 8, 'Position in the read', 'middle', 'axis');
      const low = r.kmerDepth < 10 ? ' (low: weak evidence)' : r.baseDepth < LIMITS.goodDepth.value ? ' (below the recommended 50x)' : '';
      return `<h3>${badge(g.label)} Reads of genome ${g.label}</h3>`
        + (judged ? figure(`At each difference between ${p.first} and ${p.second}: do the reads show the base of genome ${g.label}?`, rowChart({ items: [['Supported', judged.supported, COLOR.same], ['Contradicted', judged.contradicted, COLOR.diff], ['Mixed', judged.mixed, '#C25E8B'], ['Unclear', judged.unclear, '#8F9BAE']].map(([label, value, fill]) => ({ label, value, fill })), label: 'Read evidence', total: judged.supported + judged.contradicted + judged.mixed + judged.unclear }), 'evidence') : `<p>The selected pair does not use these reads.</p>`)
        + figure('How often single-copy 21-mers of the assembly occur in the reads (plum: below the support limit)', barChart({ items, xTitle: 'Times seen in the reads', yTitle: 'k-mers', label: 'k-mer depth' }), 'depth')
        + figure('Mean quality score at each position of the read', svg(W, H, 'Read quality', quality), 'quality')
        + table(['Measure', 'Value'], [['Reads used', num(r.reads) + (r.capped ? ` (we stopped at ${S.readDepthCap}x)` : '')], ['Bases used', num(r.bases)], ['Read length: shortest, mean, longest', `${num(r.minLength)}, ${fix(r.meanLength, 1)}, ${num(r.maxLength)}`], ['Depth (bases / genome length)', fix(r.baseDepth, 1) + 'x' + low], ['Median k-mer depth', num(r.kmerDepth) + 'x'], ['Assembly k-mers found in the reads', pct(r.seen, 3)], ['Read k-mers found in the assembly', pct(r.foundShare, 2)], ['Assembly quality value (QV)', r.qv === null ? 'no missing k-mer, so QV has no upper limit' : fix(r.qv, 1) + (r.kmerDepth < 20 ? ' (depth too low for a good estimate)' : '')], ['Reads needed to support an allele', num(r.threshold)]]);
    }).join('') + method(['We do not map the reads. For each difference we take the 21-mers that show one allele only: they cover the place, occur once in their own assembly, and do not occur in the other one. Then we count them in the reads.', `Recommended depth for an assembly: 50x or more (${cite('riesco2024')}).`], ['depth = bases in reads / genome length', `QV = -10 x log10(E), E = 1 - (1 - missing / all)^(1/k) ${cite('rhie2020')}`], ['readDepthCap', 'minReadSupport', 'k'], LINUX.reads, ['mapping tools count reads per base. We count k-mers, so our depth is a little lower', `we stop reading at ${S.readDepthCap}x`, 'we count each different k-mer once for the QV. Another tool may count a repeated k-mer several times']));
  }

  // ----- three genomes -----
  // One sentence for the top of the report. "Odd one out": one genome alone has more than half of the positions.
  const noTrio = () => (pairNames.some(k => results.pairs[k].copies) ? 'One file contains the same sequence more than once. So 3GZ cannot say which genome is the odd one out.'
    : `${pairNames.filter(k => results.pairs[k].mode === 'proteins').map(k => `${k[0]} and ${k[1]}`).join(', ')}: too different to align base by base. So 3GZ cannot count which genome is the odd one out. Compare the pairs in the table above.`);
  function oddOne() {
    const t = results.three;
    if (!t) return noTrio();
    const all = t.oddA + t.oddB + t.oddC + t.allDiffer, [l, v] = [['A', t.oddA], ['B', t.oddB], ['C', t.oddC]].sort((x, y) => y[1] - x[1])[0];
    if (!all) return `The three genomes have the same base at all ${num(t.core)} positions that align in all of them.`;
    if (v <= all / 2) return `No genome is the odd one out. The ${num(all)} positions where the genomes do not agree are spread over all three.`;
    return `<b>Genome ${l} is the odd one out.</b> The genomes do not agree at ${many(all, 'position')}. At ${num(v)} of them, only genome ${l} differs.`;
  }
  function levelThree() {
    if (!three) return '';
    const t = results.three;
    if (!t) return section('three', 'Which genome is the odd one out?', 'You see: bases that are aligned in all three genomes.', `<div class="locked"><b>This part needs three genomes that align.</b> ${noTrio()}</div>`);
    const all = t.oddA + t.oddB + t.oddC + t.allDiffer, items = [['A', t.oddA], ['B', t.oddB], ['C', t.oddC]].map(([l, v]) => ({ label: `Only genome ${l} differs`, value: v, fill: fillOf(l) })).concat({ label: 'All three differ', value: t.allDiffer, fill: COLOR.diff });
    const b = t.branch, scale = b ? 300 / Math.max(1e-9, b.A, b.B, b.C) : 0;
    const star = b ? svg(1000, 250, 'Branch lengths', [['A', -0.94, -0.34], ['B', -0.94, 0.34], ['C', 1, 0]].map(([l, dx, dy]) => { const v = Math.max(0, b[l]) * scale, x = 480 + dx * v, y = 125 + dy * v; return line(480, 125, x, y, COLOR[l], 6, 'stroke-linecap="round"') + `<circle cx="${x}" cy="${y}" r="9" fill="${COLOR[l]}"/>` + text(x + (dx > 0 ? 18 : -18), y + (dy < 0 ? -8 : dy > 0 ? 24 : 6), `${l}: ${(100 * b[l]).toFixed(4)}%`, dx > 0 ? 'start' : 'end', 'big'); }).join('') ) : '';
    return section('three', 'Which genome is the odd one out?', `You see: ${num(t.core)} bases that are aligned in all three genomes.`,
      figure(`${num(all)} positions where the three genomes do not agree`, rowChart({ items, label: 'Odd one out', total: all }), 'three') + (b ? `<h3>Distance of each genome from the common point</h3>${star}` : '')
      + method([`We use only bases of genome A that are aligned (not in a gap) in both other genomes. Branch lengths are exact arithmetic from the three distances (${cite('fitch1967')}).`], ['branch of A = (d(AB) + d(AC) - d(BC)) / 2, with d = 1 - ANI/100'], [], [], ['the three ANI values do not use exactly the same bases, so a very short branch can be slightly negative']));
  }

  // ----- clues: possible reasons -----
  function clues() {
    const p = P(), d = D(), list = events(), rows = [], add = (seen, one, other, check) => rows.push([seen, one, other, check]);
    if (p.notes.length) add('The files start at different points or on different strands', 'a choice made during assembly', 'none: this is not biology', 'rotate one genome to the same start, for example dnaA');
    const lone = list.filter(e => e.whole);
    if (lone.length) add(`${num(lone.length)} whole contig${lone.length > 1 ? 's' : ''} without a partner (${bp(lone.reduce((s, e) => s + e.length, 0))})`, 'a plasmid', 'contamination, or a piece that was not assembled in the other genome', 'search the contig with BLAST; look for plasmid genes; compare its read depth');
    const copies = list.filter(e => e.copy && !e.whole);
    if (copies.length) add(`${many(copies.length, 'piece')} with a copy elsewhere in the other genome`, 'another number of copies of a repeat, for example an insertion sequence or an rRNA operon', 'a collapsed repeat in one assembly', 'compare the read depth of the repeat');
    const large = list.filter(e => e.kind.startsWith('only ') && !e.whole && !e.copy && e.length >= 5000);
    if (large.length && p.mode !== 'proteins') add(`${many(large.length, 'piece')} of 5,000 bases or more in one genome only`, p.mode === 'caution' ? 'the piece is too different to align' : 'a prophage, a genomic island or another mobile element', p.mode === 'caution' ? 'a prophage or a genomic island' : 'a real loss of genes in the other genome', 'annotate the piece; look for integrase and phage genes');
    if (p.mode !== 'proteins') {
      const w = p.windows, bases = w.aligned.reduce((s, v) => s + v, 0), rate = p.snps / Math.max(1, bases) * 1000, n = w.aligned.filter(v => v >= 500).length;
      if (p.snps >= 20) {                                 // smallest count whose Poisson tail is below 0.01 / number of windows
        let term = exp(-rate), tail = 1, c = 0;
        while (tail >= 0.01 / n && c < 1000) { tail -= term; c++; term = term * rate / c; }
        const hot = w.snps.filter((v, i) => v >= c && w.aligned[i] >= 500).length;
        if (hot) add(`${many(hot, 'window')} with ${c} or more SNPs per 1,000 bases (chance alone: fewer than 0.01 windows expected)`, 'recombination with another strain', 'a gene under fast change, or a wrong alignment in a repeat', 'use a recombination tool (for example Gubbins or ClonalFrameML) with more genomes');
      }
      const homo = d.variants.filter(v => v.zone & ZONE.homopolymer).length;
      if (homo) add(`${many(homo, 'indel')} in runs of 6 or more equal bases`, 'sequencing or assembly errors', 'real slippage during DNA replication', 'check these places with accurate reads');
      const broken = p.byEffect[3] + p.byEffect[6];
      if (broken) add(`${many(broken, 'new stop codon or frameshift', 'new stop codons or frameshifts')} in predicted proteins`, 'broken genes (pseudogenes)', 'assembly errors, or ORFs that are not real genes', 'check the reads; compare with the annotation');
    }
    if (list.some(e => e.kind === 'inverted' || e.kind === 'moved')) add('Inverted or moved blocks', 'a genome rearrangement', 'a wrong join in one assembly', 'look for long reads that cross both ends');
    return section('clues', 'Why do they differ? Clues, not proof', 'Each clue has more than one possible reason.', rows.length ? table(['What we see', 'Possible reason', 'Another possible reason', 'How to check'], rows, 'clues') : '<p>We found no difference that needs a reason.</p>');
  }

  function about() {
    const limit = l => `<li>${esc(l.text)} ${l.source ? cite(l.source) : ''}${l.critic ? `. Criticism: ${cite(l.critic)}` : ''}</li>`;
    return section('about', 'Limits, sources and how to repeat this', 'Read this before you trust a number.',
      `<h3>Known limits of 3GZ</h3><ul>${KNOWN_LIMITS.map(t => `<li>${t}</li>`).join('')}</ul><h3>Published limits used in this report</h3><ul>${Object.values(LIMITS).map(limit).join('')}</ul>
      <h3>Warnings about your files</h3><p>${results.warnings.length ? 'See the box at the top of this report.' : 'None.'}</p>
      <h3>Hand in a PDF</h3><p>Choose the pair of genomes. Open the explanations that you want to keep. Then print this page and choose "Save as PDF". The PDF shows one pair.</p>
      <h3>Repeat this result</h3><p>${FULL_NAME}, version ${esc(results.version)}. It compares two or three assemblies, and no more. Result checksum: <code class="wrap">${results.digest}</code></p><p>The same files and the same version give the same checksum. File names do not change it.</p>
      <ul>${G.map(g => `<li>Genome ${g.label}: ${esc(cutText(g.file, 120))}, sequence SHA-256 <code class="wrap">${g.sha256}</code></li>`).join('')}</ul>`);
  }

  // ----- page -----
  const LEVELS = [['top', 'Answer', 13], ['size', '1 Size', 26], ['kmers', '2 Shared k-mers', 23], ['synteny', '3 Synteny', 20], ['landscape', '4 Where', 17], ['events', '5 Structural differences', 14], ['letters', '6 SNPs and indels', 10], ['proteins', '7 Proteins', 7], ...(G.some(g => g.reads) ? [['reads', 'Reads', 7]] : []), ...(three ? [['three', 'Three genomes', 7]] : []), ['clues', 'Why', 7], ['about', 'Limits and sources', 7]];
  function defaultFocus() {
    const p = P(), w = p.windows, g = seqOf(p.first);
    let best = -1;
    w.snps.forEach((v, i) => { if (v > 0 && (best < 0 || v > w.snps[best])) best = i; });
    if (best < 0) { const v = D().variants[0]; return v ? Math.max(1, v.a) : g.contigs[0].start + (g.contigs[0].length >> 1); }
    let c = 0;
    while (c + 1 < w.offsets.length && w.offsets[c + 1] <= best) c++;
    const start = g.contigs[c].start + (best - w.offsets[c]) * p.windowSize, v = D().variants.find(q => q.type === SNP && q.a >= start);
    return v ? v.a : start;
  }
  function overview() {
    return `<div class="scroll"><table class="overview"><thead><tr>${['Pair', 'Answer', 'ANI', 'Aligned part', 'SNPs', 'Indels (all sizes)'].map(h => `<th scope="col">${h}</th>`).join('')}</tr></thead><tbody>${pairNames.map(k => {
      const p = results.pairs[k], none = p.ani === null;
      return `<tr data-pair="${k}"${k === state.pair ? ' class="now"' : ''}><th scope="row"><button data-pair="${k}" aria-pressed="${k === state.pair}">${badge(p.first)}${badge(p.second)}</button></th><td>${esc(verdict(k)[0])}</td><td>${none ? 'not given' : identityText(p.ani)}</td><td>${pct(p.afA, 1)} of ${p.first}, ${pct(p.afB, 1)} of ${p.second}</td><td>${none ? 'not given' : num(p.snps)}</td><td>${none ? 'not given' : num(p.ins + p.del)}</td></tr>`;
    }).join('')}</tbody></table></div><p class="odd">${oddOne()}</p>`;
  }
  function draw() {
    const [headline, sentence] = verdict(), p = P();
    root.innerHTML = `<nav class="rail" aria-label="Levels"><p class="brand"><b>3GZ</b>Trio Genome Zoom</p><ol>${LEVELS.map(([id, name, r]) => `<li><a href="#${id}"><span class="dot" style="--w:${r}px;width:${r}px;height:${r}px"></span>${name}</a></li>`).join('')}</ol></nav>
      <div class="page"><div class="bar"><div class="pairs" role="group" aria-label="Pair of genomes">${pairNames.map(k => `<button data-pair="${k}" aria-pressed="${k === state.pair}">${badge(k[0])}${badge(k[1])}</button>`).join('')}</div>
        <div class="legend"><span class="key"><i style="background:${COLOR.same}"></i>same</span><span class="key"><i style="background:${COLOR.diff}"></i>different</span></div><div class="tools"><button data-all>Open all explanations</button>${options.onSave ? '<button data-new>New comparison</button><button data-savereport class="primary">Save report</button>' : ''}</div><p class="saved" role="status" hidden></p></div>
      <section id="top" class="answer"><p class="made">${PROGRAM} ${esc(results.version)}. ${results.made ? `Report made on ${longDate(results.made)}. ` : ''}Result checksum ${results.digest.slice(0, 12)}</p>
        <ul class="names">${G.map(g => `<li>${badge(g.label)} ${esc(shortName(g.label))} <span>${esc(cutText(g.file, 80))}</span></li>`).join('')}</ul>
        ${three ? overview() : ''}<h1>${three ? `<span class="which">Genomes ${p.first} and ${p.second}</span> ` : ''}${esc(headline)}</h1><p class="lead">${esc(sentence)}</p>${results.warnings.length ? `<div class="note"><h2>Check your files first</h2><ul>${results.warnings.map(w => `<li>${esc(cutText(w.text, 400))}</li>`).join('')}</ul></div>` : ''}${figure('Every base, counted once', ledger(), 'ledger')}
        <details class="method"><summary>How we choose this answer</summary><div><p>The headline follows fixed rules. 3GZ uses the first rule that fits.</p><ul>
          <li><b>Identical:</b> every base is the same. A different start point, strand or contig order is allowed, and we say so.</li>
          <li><b>Shared sequence, but in several copies:</b> the genomes do not align, but one contains ${100 * S.sharedCopies}% or more of the 21-mers of the other (our choice).</li>
          <li><b>Too different to compare base by base:</b> ANI is below ${LIMITS.minAni.value}%, or less than ${100 * LIMITS.minAf.value}% aligns in both genomes.</li>
          <li><b>One genome is inside the other:</b> 90% or more of one genome aligns, but less than 50% of the other (our choice).</li>
          <li><b>Similar, but only in part:</b> less than 60% aligns in both genomes (our choice).</li>
          <li><b>Distantly related:</b> ANI from ${LIMITS.minAni.value}% to ${LIMITS.lettersAni.value}%. <b>Related, but probably two species:</b> ${LIMITS.lettersAni.value}% to ${LIMITS.speciesAni.value}%. <b>Similar, at the species limit:</b> ${LIMITS.speciesAni.value}% to 96%.</li>
          <li><b>Very similar:</b> ANI of 96% or more. <b>Almost identical:</b> ${LIMITS.strainAni.value}% or more.</li>${three ? '\n          <li><b>Odd one out:</b> one genome alone has the different base at more than half of the positions where the three do not agree (our choice).</li>' : ''}</ul>
          <p>The sources are in "Limits and sources" at the end of the report.</p></div></details>
        <div class="unsure"><h2>What we cannot be sure about</h2><ul>${notSure().map(t => `<li>${t}</li>`).join('')}</ul></div></section>
      ${levelSize()}${levelKmers()}${levelSynteny()}${levelLandscape()}${levelEvents()}${levelLetters()}${levelProteins()}${levelReads()}${levelThree()}${clues()}${about()}</div><div class="tip" hidden></div>`;
    if (p.mode !== 'proteins') focusOn(state.focus);
    watchRail();
    if (savedNote) { const note = root.querySelector('.saved'); note.textContent = savedNote; note.hidden = false; }
  }
  function focusOn(position) {
    const p = P();
    if (p.mode === 'proteins') return;
    const g = seqOf(p.first), c = g.contigs[contigAt(g, Math.max(1, position))];
    state.focus = Math.max(c.start, Math.min(c.start + c.length - 1, Math.round(position)));
    const zoomer = root.querySelector('#zoomer');
    if (!zoomer) return;
    if (!zoomer.firstChild) zoomer.innerHTML = '<div id="v1"></div><div id="f1"></div><div id="v2"></div><div id="f2"></div><div id="v3"></div>';
    if (zoomer.dataset.shown !== state.pair) { zoomer.querySelector('#v1').innerHTML = wholeView(); zoomer.dataset.shown = state.pair; }
    const [from, to] = regionBounds(), x1 = xOf(p.first, from, 1000), x2 = Math.max(x1 + 4, xOf(p.first, to, 1000)), lens = zoomer.querySelector('[data-lens="whole"]');
    lens.setAttribute('x', x1.toFixed(1)); lens.setAttribute('width', (x2 - x1).toFixed(1));
    zoomer.querySelector('#f1').innerHTML = funnel(x1, x2);
    zoomer.querySelector('#v2').innerHTML = regionView();
    const m = 1000 * (state.focus - from) / (to - from);
    zoomer.querySelector('#f2').innerHTML = funnel(m - 4, m + 4);
    zoomer.querySelector('#v3').innerHTML = letterView();
    const dot = root.querySelector('[data-lens="dot"]');
    if (dot) dot.setAttribute('x', xOf(p.first, state.focus, 896, 84).toFixed(1));
    root.querySelector('#calllist').innerHTML = callList();
  }
  function watchRail() {
    if (typeof IntersectionObserver === 'undefined') return;
    const links = new Map([...root.querySelectorAll('.rail a')].map(a => [a.getAttribute('href').slice(1), a]));
    const seen = new IntersectionObserver(entries => { for (const e of entries) if (e.isIntersecting) { links.forEach(a => a.removeAttribute('aria-current')); links.get(e.target.id)?.setAttribute('aria-current', 'true'); } }, { rootMargin: '-20% 0px -70% 0px' });
    root.querySelectorAll('section[id]').forEach(s => seen.observe(s));
  }
  function saveFile(name, content, type) {
    const link = document.createElement('a');
    link.href = URL.createObjectURL(new Blob([content], { type }));
    link.download = name; document.body.append(link); link.click(); link.remove();
    setTimeout(() => URL.revokeObjectURL(link.href), 60000);
  }

  root.onclick = event => {
    const t = event.target, button = t.closest('button');
    if (button?.classList.contains('ask')) { const panel = root.querySelector('#' + button.getAttribute('aria-controls')), open = panel.hidden; panel.hidden = !open; button.setAttribute('aria-expanded', open); button.textContent = open ? 'Close the explanation' : 'Explain this'; return; }
    const pairOf = t.closest('[data-pair]');
    if (pairOf) { state.pair = pairOf.dataset.pair; state.focus = defaultFocus(); const y = window.scrollY; draw(); window.scrollTo(0, y); (pairOf.closest('.overview') ? root.querySelector(`.overview button[data-pair="${state.pair}"]`) : root.querySelector(`.pairs [data-pair="${state.pair}"]`)).focus({ preventScroll: true }); return; }
    if (button?.hasAttribute('data-all')) { const open = button.dataset.open !== '1'; button.dataset.open = open ? '1' : ''; button.textContent = open ? 'Close all explanations' : 'Open all explanations'; root.querySelectorAll('.ask').forEach(b => { if ((b.getAttribute('aria-expanded') === 'true') !== open) b.click(); }); return; }
    if (button?.hasAttribute('data-goto')) { goTo(); return; }
    if (button?.hasAttribute('data-new')) { location.reload(); return; }
    if (button?.hasAttribute('data-savereport')) { const note = root.querySelector('.saved'); try { savedNote = options.onSave(); } catch (error) { savedNote = `The report could not be saved: ${error.message}. Close other tabs and try again.`; } note.textContent = savedNote; note.hidden = false; setTimeout(() => { savedNote = ''; root.querySelector('.saved').hidden = true; }, 20000); return; }
    if (button?.dataset.download) {
      const make = { variants: variantsTsv, blocks: blocksTsv, segments: segmentsTsv }[button.dataset.download], p = P();
      saveFile(`${PROGRAM}_${state.pair}_${button.dataset.download}.tsv`, make(state.pair, D(), seqOf(p.first), seqOf(p.second)), 'text/tab-separated-values'); return;
    }
    if (button?.dataset.step) {
      const list = D().variants, step = Number(button.dataset.step);
      const next = step > 0 ? list.find(v => v.a > state.focus) : [...list].reverse().find(v => v.a < state.focus);
      if (next) focusOn(next.a); return;
    }
    const go = t.closest('[data-go]');
    if (go) { focusOn(Number(go.dataset.go)); if (!go.closest('#zoomer')) root.querySelector('#landscape').scrollIntoView({ behavior: matchMedia('(prefers-reduced-motion: reduce)').matches ? 'auto' : 'smooth' }); return; }
    const graph = t.closest('svg[data-click]');
    if (graph && P().mode !== 'proteins') {
      const box = graph.getBoundingClientRect(), x = 1000 * (event.clientX - box.left) / box.width, label = P().first;
      if (graph.dataset.click === 'region') { const [from, to] = regionBounds(); focusOn(from + (to - from) * x / 1000); }
      else if (graph.dataset.click === 'whole') focusOn(1 + span(label) * x / 1000);
      else if (x > 84 && x < 980) focusOn(1 + span(label) * (x - 84) / 896);
    }
  };
  // "Go to position": a number, or contig name:number. Wrong input gets an answer, never silence.
  function goTo() {
    const input = root.querySelector('#goto'), note = root.querySelector('#goto-note'), typed = input.value.trim(), g = seqOf(P().first);
    const m = /^(?:(.+):)?\s*(\d[\d, ]*)$/.exec(typed);
    if (!m) { note.textContent = 'Please type a position, for example 120000' + (g.contigs.length > 1 ? ` or ${g.contigs[0].name}:500` : '') + '.'; return; }
    const c = m[1] ? g.contigs.find(q => q.name.toLowerCase() === m[1].trim().toLowerCase()) : g.contigs[0], p = Number(m[2].replace(/[, ]/g, ''));
    if (!c) { note.textContent = `Genome ${P().first} has no contig with the name "${m[1]}".`; return; }
    if (p < 1 || p > c.length) { note.textContent = `${g.contigs.length > 1 ? c.name : 'Genome ' + P().first} has positions 1 to ${num(c.length)}.`; return; }
    note.textContent = '';
    focusOn(c.start + p - 1);
  }
  root.onkeydown = event => {
    if (event.key !== 'Enter') return;
    if (event.target.id === 'goto') { goTo(); return; }
    if (!event.target.matches('tr[data-go]')) return;
    const rows = [...event.target.parentElement.children], at = rows.indexOf(event.target), inList = !!event.target.closest('#calllist');
    event.target.click();
    if (inList) root.querySelectorAll('#calllist tr[data-go]')[at]?.focus({ preventScroll: true });
  };
  root.onmousemove = event => {
    const tip = root.querySelector('.tip'), target = event.target.closest?.('[data-tip]');
    if (!tip) return;
    tip.hidden = !target;
    if (!target) return;
    tip.textContent = target.dataset.tip;
    tip.style.left = Math.min(window.innerWidth - tip.offsetWidth - 12, event.clientX + 16) + 'px'; tip.style.top = (event.clientY + 18) + 'px';
  };
  state.focus = defaultFocus();
  draw();
}
