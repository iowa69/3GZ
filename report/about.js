// about.js - limits, sources, how to print and how to repeat the result.
PARTS.about = R => {
  const { results, G, cite } = R;
  const limit = l => `<li>${esc(l.text)} ${l.source ? cite(l.source) : ''}${l.critic ? `. Criticism: ${cite(l.critic)}` : ''}</li>`;
  return { draw: () => `<section id="about"><header><h2>Limits, sources and how to repeat this</h2><p class="resolution">Read this before you trust a number.</p></header>
    <h3>Known limits of 3GZ</h3><ul>${KNOWN_LIMITS.map(t => `<li>${t}</li>`).join('')}</ul><h3>Published limits used in this report</h3><ul>${Object.values(LIMITS).map(limit).join('')}</ul>
    <h3>Published methods used in this report</h3><ul>${Object.keys(EXTRA_SOURCES).map(k => `<li>${cap(EXTRA_SOURCES[k][2])}: ${cite(k)}</li>`).join('')}</ul>
    <h3>Warnings about your files</h3><p>${results.warnings.length ? 'See the box at the top of this report.' : 'None.'}</p>
    <h3>Hand in a PDF</h3><p>Open the explanations, graphs and tables that you want to keep. The two buttons at the top open all of them. Then print this page and choose "Save as PDF". The PDF shows all genomes together.</p>
    <h3>Use the keyboard</h3><p>Press Tab to go from one graph or button to the next. Inside a graph, the arrow keys show the values one by one. Enter opens the selected place in level 4.</p>
    <h3>Repeat this result</h3><p>${FULL_NAME}, version ${esc(results.version)}. It compares two or three assemblies, and no more. Result checksum: <code class="wrap">${results.digest}</code></p><p>The same files and the same version give the same checksum. File names do not change it.</p>
    <ul>${G.map(g => `<li>Genome ${g.label}: ${esc(cutText(g.file, 120))}, sequence SHA-256 <code class="wrap">${g.sha256}</code></li>`).join('')}</ul></section>` };
};
