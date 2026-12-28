// document.js - puts code, style and data together into one HTML report. Used by the page and by cli.mjs.

// "</script" inside a script would end it. In JSON, "<" can always be written as \u003c.
const safeJson = value => JSON.stringify(value).replace(/</g, '\\u003c');

// The icon: three genomes as bars, with one difference. SVG, and PNG for browsers that do not show SVG icons.
const ICON_LINKS = '/*ICON_LINKS*/';

// "2026-12-28 12:03" -> "28 December 2026 at 12:03". Written by hand, so every computer prints the same text.
const MONTHS = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December'];
const longDate = made => { const [, y, m, d, time] = /^(\d+)-(\d+)-(\d+) (.+)$/.exec(made); return `${Number(d)} ${MONTHS[m - 1]} ${y} at ${time}`; };

function reportDocument({ css, engine, report }, results, detail) {
  const files = results.genomes.map(g => g.file);
  return `<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>${esc(`${PROGRAM} report: ${files.join(', ')}`)}</title>
${ICON_LINKS}
<style>${css}</style></head><body><div id="report"><div style="padding:40px"><h2>${PROGRAM} report</h2><p>Genomes: ${esc(files.join(', '))}.${results.made ? ` Made on ${longDate(results.made)}.` : ''} ${FULL_NAME}, version ${esc(results.version)}.</p><p>Result checksum: ${results.digest}</p>
<p>The report opens in a moment. If this text stays, the graphs cannot be drawn here. Please download the file and open it in a current version of Chrome, Edge, Firefox or Safari.</p></div></div>
<script type="application/json" id="data-results">${safeJson(results)}<\/script>
<script type="application/json" id="data-detail">${safeJson(packDetail(detail))}<\/script>
<script>${engine}
${report}
renderReport(document.getElementById('report'), JSON.parse(document.getElementById('data-results').textContent), unpackDetail(JSON.parse(document.getElementById('data-detail').textContent)));
<\/script></body></html>`;
}
