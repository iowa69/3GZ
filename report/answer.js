// answer.js - the first screen: the conclusion, one picture of all genomes, all results in one table, the chain of steps, and what is not sure.
// All words of the conclusion come from the engine (results.conclusion). They are plain text, so esc() is always needed.

// The parts of the page, in order: [id, name in the navigation, size of the dot]
const pageParts = R => [['answer', 'The answer', 13], ['all-results', 'All results', 13], ['chain', 'Step by step', 13], ['unsure', 'What is not sure', 13], ['size', '1 Size', 26], ['kmers', '2 Shared k-mers', 23], ['synteny', '3 Synteny', 20], ['landscape', '4 Zoom to one base', 17], ['events', '5 Structural differences', 14], ['letters', '6 SNPs and indels', 10], ['proteins', '7 Proteins', 7],
  ...(R.G.some(g => g.reads) ? [['reads', 'Reads', 7]] : []), ...(R.three ? [['three', 'Three genomes', 7]] : []), ['why', 'Why do they differ?', 7], ['about', 'Limits and sources', 7]];

PARTS.answer = R => {
  const { results, G, labels, three, pairNames, genome, P, isOpen, conclusion, speech, badge, shortName, explain } = R;
  // "Genome C" and "A and B" stay on one line in the headline
  const keep = t => t.replace(/(Genomes?) ([ABC])\b/g, '$1\u00a0$2').replace(/\b([ABC]) and ([ABC])\b/g, '$1\u00a0and\u00a0$2');
  // Each genome is a dot. Genomes of one group stand close to each other, in a frame.
  function picture() {
    const groups = conclusion.groups.length ? conclusion.groups : labels.map(l => [l]), pair = groups.find(g => g.length === 2), lone = pair && three ? labels.find(l => !pair.includes(l)) : null, all = groups.some(g => g.length === G.length);
    const W = 430, H = three ? 288 : 166, right = 368, at = !three ? { A: [62, 78], B: [right, 78] } : lone ? { [pair[0]]: [74, 58], [pair[1]]: [74, 214], [lone]: [right, 136] } : { A: [74, 58], B: [74, 214], C: [right, 136] };
    let s = '';
    if (all) s += rect(6, 4, W - 12, H - 8, '#F3F6FA', '', `rx="26" stroke="${COLOR.soft}" stroke-width="2" stroke-dasharray="7 6"`);
    else if (lone) s += rect(20, 4, 108, H - 8, '#F3F6FA', '', `rx="26" stroke="${COLOR.soft}" stroke-width="2" stroke-dasharray="7 6"`);
    const words = pairNames.map(k => {
      const p = P(k), [x1, y1] = at[k[0]], [x2, y2] = at[k[1]], near = groups.some(g => g.includes(k[0]) && g.includes(k[1])), up = x1 === x2;
      const lines = !isOpen(k) ? ['too different to align', p.aai === null ? '' : `proteins: ${identityText(p.aai)}`] : p.sameLetters || p.sameCircle ? ['no difference', ''] : [many(p.snps, 'SNP'), `ANI ${identityText(p.ani)}`];
      s += line(x1, y1, x2, y2, near ? COLOR.path : COLOR.diff, near ? 9 : 4, isOpen(k) ? '' : 'stroke-dasharray="3 9" stroke-linecap="round"');
      // the label of a slanting line stands above the upper line and below the lower line
      const x = up ? x1 + 62 : (x1 + x2) / 2 + (three ? 24 : 0), y = up ? (y1 + y2) / 2 : (y1 + y2) / 2 + (!three ? -26 : y1 + y2 < H ? -30 : 34);
      return text(x, y, lines[0], up ? 'start' : 'middle', 'big halo') + (lines[1] ? text(x, y + 20, lines[1], up ? 'start' : 'middle', 'halo') : '');
    });
    for (const l of labels) { const [x, y] = at[l]; s += `<circle cx="${x}" cy="${y}" r="31" fill="${fillOf(l)}" stroke="#fff" stroke-width="4" data-tip="${esc(`Genome ${l}: ${num(genome(l).length)} bases`)}"/>` + `<text x="${x}" y="${y + 10}" text-anchor="middle" class="node">${l}</text>` + text(x, y + 50, bp(genome(l).length), 'middle', 'tick halo'); }
    return svg(W, H, `The genomes ${labels.join(', ')} and the number of SNPs between them`, s + words.join(''));
  }
  const LEVEL_OF = { sure: ['Sure', 'the numbers leave no doubt'], likely: ['Likely', ''], open: ['Open', ''] };
  return { draw: () => {
    const [button, words] = explain('answer'), sure = LEVEL_OF[conclusion.certainty] || LEVEL_OF.open;
    return `<section id="answer" class="answer"><div class="topline"><p class="made">${PROGRAM} ${esc(results.version)}.${results.made ? ` Report made on ${esc(longDate(results.made))}.` : ''} Result checksum ${results.digest.slice(0, 12)}</p><div class="tools"><button data-all>Open all explanations</button><button data-every>Open all graphs and tables</button></div></div>
      <ul class="names">${G.map(g => `<li>${badge(g.label)} <span class="name">${esc(shortName(g.label))}</span> <span class="file">${esc(cutText(g.file, 60))}</span></li>`).join('')}</ul>
      ${results.warnings.length ? `<div class="note"><h2>Check your files first</h2><ul>${results.warnings.map(w => `<li>${esc(cutText(w.text, 400))}</li>`).join('')}</ul></div>` : ''}
      <div class="verdict"><h1>${esc(keep(conclusion.headline) || 'The conclusion is missing in this report')}</h1><div class="verdict-words"><ul class="facts">${conclusion.sentences.map(t => `<li>${esc(t)}</li>`).join('')}</ul>${conclusion.headline ? `<p class="sure ${esc(conclusion.certainty)}"><b>How sure is this? ${sure[0]}.</b> ${speech(conclusion.certaintyWhy)}</p>` : ''}</div>
      <figure id="fig-answer">${picture()}<div class="under">${button}</div></figure></div>${words}</section>`;
  } };
};

PARTS['all-results'] = R => {
  const { results, G, three, pairNames, genome, P, D, isOpen, conclusion, badge, events, contigs, gaps, snpRate, rateText, gcText, cell, cite, together, panel, wideTable, tableBlock, pairBadges, more } = R;
  const link = (id, name) => `<a href="#${id}">${name}</a>`, none = '<span class="none">not given</span>';
  const mainTable = () => {
    const row = (name, of, pair, note, closed = true) => ({ name, of, pair, note, closed }), t = results.three, reads = G.some(g => g.reads), only = (i, field) => p => many(p[field], 'base');
    const rows = [
      ...(Object.keys(conclusion.pairs).length ? [row('<b>In short</b>', undefined, (p, k) => `<b>${esc(conclusion.pairs[k]?.verdict ?? '')}</b>`)] : []),
      row('<b>ANI</b>', undefined, p => `<b>${identityText(p.ani)}</b>`, 'identity of the aligned part', false), row('<b>Aligned part</b>', undefined, (p, k) => `<b>${pct(p.afA, 1)}</b> of ${k[0]}<br><b>${pct(p.afB, 1)}</b> of ${k[1]}`), row('<b>SNPs</b>', undefined, p => `<b>${num(p.snps)}</b>`, '', false),
      { group: link('size', '1 Size and composition') }, row('Length (bases)', g => num(g.length), (p, k) => many(Math.abs(genome(k[0]).length - genome(k[1]).length), 'base'), 'pair: difference'), row('Contigs', g => num(g.contigs.length)), row('N50 (bases)', g => num(g.n50)), row('GC content', g => gcText(g)), row('Predicted proteins', g => num(g.orfs)), row('Tetranucleotide correlation', undefined, p => correlationText(p.tetra)),
      { group: link('kmers', '2 Shared k-mers') }, row('Different 21-mers', g => num(g.distinctKmers), p => num(p.sharedKmers), 'pair: shared'), row('Jaccard index', undefined, p => correlationText(p.jaccard)), row('Identity from 21-mers (Mash)', undefined, p => (p.mash === null ? 'not defined' : identityText(p.mashIdentity))),
      { group: link('synteny', '3 Synteny') }, row('Blocks', undefined, p => num(p.blocks)), row('Inverted, moved', undefined, p => `${num(p.inverted)}, ${num(p.moved)}`),
      { group: link('landscape', '4 Where the differences are') }, row('SNPs per 1,000 aligned bases', undefined, p => rateText(snpRate(p)), '', false), row('Longest stretch without a difference', undefined, (p, k) => (gaps(k).free.length ? many(gaps(k).free.length, 'base') : 'none'), '', false),
      { group: link('events', '5 Structural differences') }, row('Pieces of 50 bases or more', undefined, (p, k) => num(events(k).length)), row('Largest piece', undefined, (p, k) => (events(k).length ? many(events(k)[0].length, 'base') : 'none')),
      { group: link('letters', '6 SNPs and indels') }, row('Transitions / transversions', undefined, p => (p.transversions ? `${fix(p.transitions / p.transversions)}<br>(${num(p.transitions)} / ${num(p.transversions)})` : `${num(p.transitions)} / 0`), '', false), row('Insertions', undefined, p => `${num(p.ins)}<br>(${many(p.insBases, 'base')})`, 'extra bases in the second genome', false), row('Deletions', undefined, p => `${num(p.del)}<br>(${many(p.delBases, 'base')})`, 'extra bases in the first genome', false),
      { group: link('proteins', '7 Proteins') }, row('Protein identity (AAI)', undefined, p => (p.aai === null ? 'not available' : identityText(p.aai))), row('Protein pairs', undefined, p => num(p.proteinPairs)), row('Protein pairs that are exactly the same', undefined, p => num(p.proteinsIdentical)), row('Changed amino acids (missense SNPs)', undefined, p => num(p.byEffect[2]), '', false), row('New stop codons and frameshifts', undefined, p => num(p.byEffect[3] + p.byEffect[6]), '', false),
      ...(reads ? [{ group: link('reads', 'Reads') }, row('Depth', g => (g.reads ? fix(g.reads.baseDepth, 1) + 'x' : 'no reads')), row('Quality value (QV)', g => (!g.reads ? '-' : g.reads.qv === null ? 'no missing 21-mer' : fix(g.reads.qv, 1))), row('Differences that the reads contradict', undefined, (p, k) => [...k].filter(l => p.reads?.[l]).map(l => `${num(p.reads[l].contradicted)} (reads of ${l})`).join('<br>') || 'not tested')] : []),
      ...(t ? [{ group: link('three', 'Three genomes together') }, row('Positions where only this genome differs', g => num(t['odd' + g.label]))] : [])];
    return wideTable('tab-key', '', '', rows);
  };
  // Every base of the two genomes of a pair, counted once
  function ledgerFigure(k) {
    const p = P(k), max = Math.max(...G.map(g => g.length)), room = 960, far = p.mode === 'proteins';
    let s = '';
    [[k[0], p.ledgerA], [k[1], p.ledgerB]].forEach(([l, L], i) => {
      const y = 4 + i * 78, length = genome(l).length;
      let x = 40;
      s += text(4, y + 28, l, 'start', 'genome', `fill="${COLOR[l]}"`);
      for (const [v, fill, name] of [[L.same, COLOR.same, 'the same'], [L.snp, COLOR.diff, far ? 'mismatches' : 'SNPs'], [L.indel + L.unaligned, fillOf(l), `no partner in genome ${i ? k[0] : k[1]}`], [L.unknown, '#fff', 'unknown (N)']]) {
        const w = room * v / max;
        if (!v) continue;
        if (x > 40 && w > 4) s += line(x, y, x, y + 38, '#fff', 3);
        s += rect(x + (x > 40 && w > 4 ? 1.5 : 0), y, Math.max(1, w), 38, fill, `${num(v)} bases: ${name} (${pct(v / length)})`, fill === '#fff' ? `stroke="${COLOR.soft}"` : '');
        x += w;
      }
      const parts = [`${num(L.same)} same`, many(L.snp, far ? 'mismatch' : 'SNP', far ? 'mismatches' : 'SNPs'), `${num(L.indel + L.unaligned)} without a partner`].concat(L.unknown ? [`${num(L.unknown)} unknown`] : []);
      s += text(40, y + 60, `${parts.join(' + ')} = ${num(length)} bases`, 'start', 'value');
    });
    const share = (v, l) => pct(v / genome(l).length, 3), kinds = [['The same', 'same'], [far ? 'Mismatches' : 'SNPs', 'snp'], ['In indels', 'indel'], ['Not aligned', 'unaligned'], ['Aligned with an unknown letter (N)', 'unknown']];
    return panel(`${pct(p.ledgerA.same / genome(k[0]).length, 1)} of genome ${k[0]} is the same in genome ${k[1]}`, '', svg(1000, 150, `All bases of genome ${k[0]} and genome ${k[1]}, counted once`, s), 'ledger',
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
  return { draw: () => `<section id="all-results"><header><h2>All results in one table</h2><p>${three ? 'Columns A, B and C: values of one genome. Other columns: values of a pair.' : 'Columns A and B: values of one genome. Last column: values of the pair.'}</p></header>${mainTable()}${more('all-results', [['fig-ledger', () => together('fig-ledger', { name: 'Every base, counted once', all: true, words: 'All bars have the same scale.' }, ledgerFigure)], ['tab-limits', limitTable]])}</section>` };
};

PARTS.chain = R => {
  const { conclusion, who, three, speech } = R, steps = conclusion.chain.filter(q => q.id !== 'answer'), last = conclusion.chain.find(q => q.id === 'answer');
  return { draw: () => `<section id="chain"><header><h2>Step by step: how we come to this answer</h2><p class="resolution">Each step answers one question. What stays open is the reason for the next step.</p></header>
    <ol class="chain">${steps.map((q, i) => `<li><span class="number">${i + 1}</span><div><h3><a href="#${esc(q.id)}">${esc(q.question)}</a></h3><p class="see-short">${q.seen.map(x => `<span class="say"><span class="pairs-of">${who(x.who)}</span> <span>${esc(x.text)}</span></span>`).join(' ')}</p></div><div class="so"><p><b>So:</b> ${speech(q.means)}</p>${q.open ? `<p class="still"><b>Still open:</b> ${speech(q.open)}</p>` : ''}</div></li>`).join('')}
    <li class="last"><span class="number">=</span><div><h3>The answer</h3><p class="see-short">${last ? speech(last.because) : ''}</p></div><div class="so"><p>${esc(conclusion.headline)}</p>${last?.open ? `<p class="still"><b>Still open:</b> ${speech(last.open)} <a href="#why">Why do they differ?</a></p>` : ''}</div></li></ol>
    <details class="method"><summary>How we choose the words for each pair</summary><div><p>The words follow fixed rules. 3GZ uses the first rule that fits.</p><ul>
      <li><b>Identical:</b> every base is the same. A different start point, strand or contig order is allowed, and we say so.</li>
      <li><b>Shared sequence, but in several copies:</b> the genomes do not align, but one contains ${100 * S.sharedCopies}% or more of the 21-mers of the other (our choice).</li>
      <li><b>Too different to compare base by base:</b> ANI is below ${LIMITS.minAni.value}%, or less than ${100 * LIMITS.minAf.value}% aligns in both genomes.</li>
      <li><b>One genome is inside the other:</b> 90% or more of one genome aligns, but less than 50% of the other (our choice).</li>
      <li><b>Similar, but only in part:</b> less than 60% aligns in both genomes (our choice).</li>
      <li><b>Distantly related:</b> ANI from ${LIMITS.minAni.value}% to ${LIMITS.lettersAni.value}%. <b>Related, but probably two species:</b> ${LIMITS.lettersAni.value}% to ${LIMITS.speciesAni.value}%. <b>Similar, at the species limit:</b> ${LIMITS.speciesAni.value}% to 96%.</li>
      <li><b>Very similar:</b> ANI of 96% or more. <b>Almost identical:</b> ${LIMITS.strainAni.value}% or more.</li>${three ? '<li><b>Odd one out:</b> one genome alone has the different base at more than half of the positions where the three do not agree (our choice).</li>' : ''}</ul>
      <p>The sources are in "Limits and sources" at the end of the report.</p></div></details></section>` };
};

PARTS.unsure = R => ({ draw: () => `<section id="unsure"><header><h2>What we cannot be sure about</h2></header><ul class="unsure">${R.conclusion.unsure.map(q => `<li><b>${esc(q.title)}</b> ${esc(q.text)}</li>`).join('')}</ul></section>` });
