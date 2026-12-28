// why.js - possible reasons for the differences. The engine weighs them (results.conclusion.reasons). This part only shows them.
PARTS.why = R => {
  const { conclusion, speech, pairBadges, who, pairNames, labels } = R;
  const STATUS = { supported: ['Some facts fit well', 1], possible: ['Possible', 2], not_tested: ['Not tested', 3], unlikely: ['Facts speak against it', 4] };
  const list = [...conclusion.reasons].sort((x, y) => (STATUS[x.status]?.[1] ?? 9) - (STATUS[y.status]?.[1] ?? 9));
  const name = q => esc(`why-${q.id}-${(q.who || []).join('')}`);
  // All reasons and all pairs at one look. A reason for one genome counts for its pairs.
  function overview() {
    const titles = [...new Map(list.map(q => [q.id, q.title]))];
    return `<div class="tableblock" id="tab-why"><h3>All reasons at one look</h3><div class="scroll"><table class="data"><thead><tr><th>Possible reason</th>${pairNames.map(k => `<th>${pairBadges(k)}</th>`).join('')}</tr></thead><tbody>${titles.map(([id, title]) => `<tr><th>${esc(title)}</th>${pairNames.map(k => {
      const q = list.find(x => x.id === id && (x.who || []).some(w => w === k || w === labels.join('') || (w.length === 1 && k.includes(w))));
      return `<td>${q ? `<a class="status ${esc(q.status)}" href="#${name(q)}">${STATUS[q.status]?.[0] ?? esc(q.status)}</a>` : ''}</td>`;
    }).join('')}</tr>`).join('')}</tbody></table></div></div>`;
  }
  const against = list.filter(q => q.status === 'unlikely');
  const part = (name, items) => (items?.length ? `<div><h4>${name}</h4><ul>${items.map(t => `<li>${speech(t)}</li>`).join('')}</ul></div>` : '');
  const card = q => `<article class="reason ${esc(q.status)}" id="${name(q)}"><header><h3>${esc(q.title)}</h3><p>${(q.who || []).map(k => (k.length === 2 ? pairBadges(k) : who(k))).join(' ')} <b class="status">${STATUS[q.status]?.[0] ?? esc(q.status)}</b></p></header>
    <div class="for-against">${part('For it', q.supports)}${part('Against it', q.against)}${part('What we do not know', q.missing)}</div>${q.check ? `<p class="check"><b>How to check:</b> ${esc(q.check)}</p>` : ''}</article>`;
  return { draw: () => `<section id="why"><header><h2>Why do they differ? Possible reasons, not proof</h2><p class="resolution">Two files show that genomes differ, and where. They do not show the cause. One fact often fits more than one reason.</p></header>
    ${list.length ? `${overview()}<h3>The facts for and against each reason</h3><div class="reasons">${list.filter(q => q.status !== 'unlikely').map(card).join('')}</div>${against.length ? `<details class="extra"><summary>Reasons that the facts speak against (${against.length})</summary><div class="reasons">${against.map(card).join('')}</div></details>` : ''}` : '<p>We found no difference that needs a reason.</p>'}
    <details class="method"><summary>Method: how we weigh the reasons</summary><div><p>For each possible reason, 3GZ looks for facts that fit it and for facts that do not fit it. The rules are fixed, so the same files always give the same list.</p><ul>
      <li><b>Some facts fit well</b> does not mean "proven". Another reason in the list can fit the same facts.</li><li><b>Not tested</b> means that the numbers or the files are missing. It does not mean "no".</li><li>Many windows with more SNPs than by chance do not prove recombination. Mutation rates also differ along a genome.</li></ul></div></details></section>` };
};
