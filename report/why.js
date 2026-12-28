// why.js - possible reasons for the differences. The engine weighs them (results.conclusion.reasons). This part only shows them.
PARTS.why = R => {
  const { conclusion, pairBadges, who } = R;
  const STATUS = { supported: ['Some facts fit well', 1], possible: ['Possible', 2], not_tested: ['Not tested', 3], unlikely: ['The facts speak against it', 4] };
  const list = [...conclusion.reasons].sort((x, y) => (STATUS[x.status]?.[1] ?? 9) - (STATUS[y.status]?.[1] ?? 9));
  const part = (name, items) => (items?.length ? `<div><h4>${name}</h4><ul>${items.map(t => `<li>${esc(t)}</li>`).join('')}</ul></div>` : '');
  const card = q => `<article class="reason ${esc(q.status)}" id="why-${esc(q.id)}"><header><h3>${esc(q.title)}</h3><p>${(q.who || []).map(k => (k.length === 2 ? pairBadges(k) : who(k))).join(' ')} <b class="status">${STATUS[q.status]?.[0] ?? esc(q.status)}</b></p></header>
    <div class="for-against">${part('For it', q.supports)}${part('Against it', q.against)}${part('What we do not know', q.missing)}</div>${q.check ? `<p class="check"><b>How to check:</b> ${esc(q.check)}</p>` : ''}</article>`;
  return { draw: () => `<section id="why"><header><h2>Why do they differ? Possible reasons, not proof</h2><p class="resolution">Two files show that genomes differ, and where. They do not show the cause. One fact often fits more than one reason.</p></header>
    ${list.length ? `<div class="reasons">${list.map(card).join('')}</div>` : '<p>We found no difference that needs a reason.</p>'}
    <details class="method"><summary>Method: how we weigh the reasons</summary><div><p>For each possible reason, 3GZ looks for facts that fit it and for facts that do not fit it. The rules are fixed, so the same files always give the same list.</p><ul>
      <li><b>Some facts fit well</b> does not mean "proven". Another reason in the list can fit the same facts.</li><li><b>Not tested</b> means that the numbers or the files are missing. It does not mean "no".</li><li>Many windows with more SNPs than by chance do not prove recombination. Mutation rates also differ along a genome.</li></ul></div></details></section>` };
};
