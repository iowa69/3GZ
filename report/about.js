// about.js - limits, sources, how to print and how to repeat the result. Two columns on a wide screen.
PARTS.about = R => {
  const { results, G, badge, cite } = R;
  const limit = l => `<li>${esc(l.text)} ${l.source ? cite(l.source) : ''}${l.critic ? `. Criticism: ${cite(l.critic)}` : ''}</li>`;
  return { draw: () => `<section id="about"><header><h2>Limits, sources and how to repeat this</h2><p class="resolution">Read this before you trust a number.</p></header>
    <h3>Known limits of 3GZ</h3><ul class="two">${KNOWN_LIMITS.map(t => `<li>${t}</li>`).join('')}</ul>
    <h3>Published limits used in this report</h3><ul class="two">${Object.values(LIMITS).map(limit).join('')}</ul>
    <h3>Published methods used in this report</h3><ul class="two">${Object.keys(EXTRA_SOURCES).map(k => `<li>${cap(EXTRA_SOURCES[k][2])}: ${cite(k)}</li>`).join('')}</ul>
    <div class="duo"><div><h3>Hand in a PDF</h3><p>Open the explanations, graphs and tables that you want to keep. The two buttons at the top open all of them. Then print this page and choose "Save as PDF". The PDF shows all genomes together.</p></div>
    <div><h3>Use the keyboard</h3><p>Press Tab to go from one graph or button to the next. Inside a graph, the arrow keys show the values one by one. Enter opens the selected place in level 4.</p></div></div>
    <h3>Repeat this result</h3><p class="full">${FULL_NAME}, version ${esc(results.version)}. The same files and the same version give the same checksum. File names do not change it. Warnings about your files: ${results.warnings.length ? '<b>see the box at the top of this report</b>' : 'none'}.</p>
    <ul class="sums"><li>Result checksum: <code class="wrap">${results.digest}</code></li>${G.map(g => `<li>${badge(g.label)} ${esc(cutText(g.file, 120))}, SHA-256 of the sequence: <code class="wrap">${g.sha256}</code></li>`).join('')}</ul></section>` };
};
