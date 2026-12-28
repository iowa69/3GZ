// why.js - possible reasons for the differences. The engine weighs them (results.conclusion.reasons). This part only shows them:
// first all reasons and all pairs in one table, then one small card for each reason. A fact that several pairs share stands in the card one time.
PARTS.why = R => {
  const { G, conclusion, voices, pairBadges, badge, pairNames, three } = R;
  const STATUS = { supported: 'Some facts fit well', possible: 'Possible', not_tested: 'Not tested', unlikely: 'Facts speak against it' }, ORDER = Object.keys(STATUS);
  const rank = q => (ORDER.indexOf(q.status) + 9) % 9, pairsOf = q => (q.who || []).flatMap(w => (w.length === 2 ? [w] : w.length === 1 ? pairNames.filter(k => k.includes(w)) : pairNames));
  const list = [...conclusion.reasons].sort((x, y) => rank(x) - rank(y)), ids = [...new Set(list.map(q => q.id))], titleOf = id => list.find(q => q.id === id).title;
  const chip = status => `<b class="status ${esc(status)}">${STATUS[status] ?? esc(status)}</b>`, pairList = pairs => pairs.map(k => (k.length === 2 ? pairBadges(k) : badge(k))).join(' ');

  // ----- the graph or table that shows a fact. The words come from conclusion.cpp; the first rule that fits is used. A fact without a rule has no link.
  const PLACES = [[/keep the amino acid/, 'fig-effects', 'Graph: effects'], [/windows?\b/, 'fig-density', 'Graph: SNP density'], [/reads of genome|the reads (show|cover)/, 'fig-evidence', 'Graph: reads'], [/predicted proteins|proteins have a partner/, 'fig-proteins', 'Graph: protein pairs'],
    [/whole contig|contig has|contigs of its own|of \d[\d,]* bases or more|different DNA|GC content|extra pieces? .*(copy|another place|in one file)|extra piece at/, 'tab-events', 'Table: pieces'], [/insertion sequence|again in the same genome|of them occur|occurs? again/, 'fig-sizes', 'Graph: sizes'],
    [/inverted or in another place/, 'fig-map', 'Graph: map'], [/strand|start point|different points|equal partner|aligned sequence is in/, 'fig-dotplot', 'Graph: dot plot'], [/run of|in a repeat|near the end of a contig/, 'fig-zones', 'Graph: difficult places'], [/SNP|small difference/, 'tab-calls', 'Table: SNPs, indels'], [/unknown letter/, 'fig-ledger', 'Graph: all bases'], [/align|partner/, 'fig-dotplot', 'Graph: dot plot']];
  const listed = pairNames.some(k => R.pieces(k).length), place = text => { let found = PLACES.find(q => q[0].test(text)); if (found && !listed && /^(tab-events|fig-sizes)$/.test(found[1])) found = [0, 'events', 'Level 5']; return found && !(found[1] === 'fig-evidence' && !G.some(g => g.reads)) ? ` <a class="see" href="#${found[1]}">${found[2]}</a>` : ''; };

  // ----- facts of several pairs that differ only in their numbers become one sentence: "85.9% / 86.3% of the SNPs ..."
  const PART = /\d[\d,]*(?:\.\d+)?|(?<=[Gg]enome )[ABC]\b/g, inOrder = pairs => pairNames.filter(k => pairs.includes(k));
  function merge(facts) {                                 // facts = [[pairs, text], ...]
    const out = [];
    for (const [pairs, text] of facts) {
      const shape = text.replace(PART, '#'), set = [inOrder(pairs), text.match(PART) || []], same = out.find(q => q.shape === shape && !q.sets.some(s => s[0].some(k => pairs.includes(k))));
      if (same) same.sets.push(set); else out.push({ shape, sets: [set] });
    }
    return out.map(({ shape, sets }) => {
      sets.sort((x, y) => pairNames.indexOf(x[0][0]) - pairNames.indexOf(y[0][0]));
      let i = 0;
      const text = shape.replace(/#/g, () => { const each = sets.flatMap(q => q[0].map(() => q[1][i])); i++; return each.every(v => v === each[0]) ? each[0] : each.join(' / '); });
      return { pairs: sets.flatMap(q => q[0]), text: text.replace(/(\d)( \/ [\d,.]+)+%/g, m => m.replace(/ \/ /g, '% / ')), differ: sets.length > 1 };
    });
  }
  const factsOf = (cases, field) => cases.flatMap(q => (q[field] || []).flatMap(t => voices(t).map(([to, words]) => [to ? to : pairsOf(q), words])));
  const against = list.filter(q => q.status === 'unlikely'), open = list.filter(q => q.status !== 'unlikely');
  // Why a pair is not tested is often the same for many reasons. Then it stands above the cards, one time.
  const untested = open.filter(q => q.status === 'not_tested'), common = [...new Set(factsOf(untested, 'missing').map(q => q.join('|')))].map(id => [id, factsOf(untested, 'missing').filter(q => q.join('|') === id)]).filter(q => q[1].length > 1).map(([id, same]) => [id, same[0]]);
  const isCommon = f => common.some(q => q[0] === f.join('|'));

  // One card: a reason with all its pairs. cases = the entries of the engine for this reason
  const checksOf = cases => [...new Set(cases.map(q => q.check).filter(Boolean))].join(' ');
  function card(id, cases) {
    // The numbers of a fact have the order of the badges in the head of the card. Only if this order is mixed, the fact shows its own badges.
    cases = [...cases].sort((x, y) => pairNames.indexOf(pairsOf(x)[0]) - pairNames.indexOf(pairsOf(y)[0]));
    const pairs = cases.flatMap(pairsOf), clear = pairs.join() === inOrder(pairs).join(), status = [...cases].sort((x, y) => rank(x) - rank(y))[0].status, list = field => merge(factsOf(cases, field).filter(f => field !== 'missing' || !isCommon(f)));
    const row = (name, cls, items) => items.map(f => `<li class="${cls}"><b>${name}</b> ${three && ((f.differ && !clear) || !pairs.every(k => f.pairs.includes(k))) ? `<span class="pairs-of">${pairList(f.pairs)}</span> ` : ''}${esc(f.text)}${cls === 'missing' ? '' : place(f.text)}</li>`).join('');
    return `<article class="reason ${esc(status)}"><header><h3>${esc(titleOf(id))}</h3><p>${cases.map(q => `<span class="nowrap">${three ? pairList(pairsOf(q)) : ''} ${chip(q.status)}</span>`).join(' ')}</p></header>
      <ul class="weigh">${row('For', 'for', list('supports'))}${row('Against', 'against', list('against'))}${row('Not known', 'missing', list('missing'))}${checksOf(cases) ? `<li class="check"><b>How to check</b> ${esc(checksOf(cases))}</li>` : ''}</ul></article>`;
  }
  // All reasons and all pairs at one look
  const overview = () => `<div class="tableblock" id="tab-why"><div class="scroll"><table class="data matrix"><thead><tr><th scope="col">Possible reason</th>${pairNames.map(k => `<th scope="col">${pairBadges(k)}</th>`).join('')}</tr></thead><tbody>${ids.map(id => `<tr><th scope="row">${esc(titleOf(id))}</th>${pairNames.map(k => {
    const q = list.find(x => x.id === id && pairsOf(x).includes(k));
    return `<td>${q ? `<a class="status ${esc(q.status)}" href="#why-${q.status === 'unlikely' ? 'not-' : ''}${esc(id)}">${STATUS[q.status] ?? esc(q.status)}</a>` : ''}</td>`;
  }).join('')}</tr>`).join('')}</tbody></table></div></div>`;
  const group = all => ids.map(id => [id, all.filter(q => q.id === id)]).filter(q => q[1].length), cards = (all, prefix) => all.map(([id, cases]) => `<div id="${prefix}${esc(id)}">${card(id, cases)}</div>`).join('');
  // A reason without any fact, because no pair was tested: only its name, and how to check it
  const empty = ([, cases]) => cases.every(q => q.status === 'not_tested' && !(q.supports || []).length && !(q.against || []).length && factsOf([q], 'missing').every(isCommon)), all = group(open), bare = all.filter(empty);
  return { draw: () => `<section id="why"><header><h2>${list.length ? 'Why do they differ? Possible reasons, not proof' : 'No difference, so no reason to look for'}</h2>${list.length ? '<p class="resolution">Genome files show that genomes differ, and where. They do not show the cause. One fact often fits more than one reason.</p>' : ''}</header>
    ${list.length ? `${overview()}${all.length ? `<h3>The facts for and against each reason</h3>${three ? '<p class="words">Pairs with the same kind of fact share one line. "1 / 2" means 1 for the first pair, and 2 for the second pair, in the order of the badges.</p>' : ''}
    ${merge(common.map(q => q[1])).map(f => `<p class="untested">${three ? pairList(f.pairs) : ''} ${chip('not_tested')} ${esc(f.text)}${place(f.text)}</p>`).join('')}<div class="reasons">${cards(all.filter(q => !empty(q)), 'why-')}
    ${bare.length ? `<article class="reason not_tested"><header><h3>Not tested for any pair</h3></header><ul class="weigh">${bare.map(([id, cases]) => `<li class="check" id="why-${esc(id)}"><b>${esc(titleOf(id))}.</b> How to check: ${esc(checksOf(cases))}</li>`).join('')}</ul></article>` : ''}</div>` : ''}
    ${against.length ? `<details class="extra"><summary>Reasons that the facts speak against (${group(against).length})</summary><div class="reasons">${cards(group(against), 'why-not-')}</div></details>` : ''}` : '<p>We found no difference that needs a reason. Files that are equal can still contain the same error. See <a href="#unsure">what we cannot be sure about</a>.</p>'}
    <details class="method"><summary>Method: how we weigh the reasons</summary><div><p>For each possible reason, 3GZ looks for facts that fit it and for facts that do not fit it. The rules are fixed, so the same files always give the same list.</p><ul>
      <li><b>Some facts fit well</b> does not mean "proven". Another reason in the list can fit the same facts, and several reasons can be true at the same time.</li><li><b>Possible</b> means that some facts fit, but they are weak, or a simpler reason also fits.</li><li><b>Not tested</b> means that the numbers or the files are missing. It does not mean "no".</li><li><b>Facts speak against it</b> means that the usual sign of this reason is missing in the data. A small effect can still exist.</li>
      <li>Windows with more SNPs than chance allows do not prove recombination. Mutation rates also differ along a genome, and a wrong partner in a repeat makes the same picture.</li><li>Two genomes do not show if one genome gained a piece, or if the other one lost it.</li></ul></div></details></section>` };
};
