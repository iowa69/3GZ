// charts.js - small helpers that draw SVG graphs as text. No library. Each graph is 1000 units wide.

const COLOR = { A: '#004E9A', B: '#C44F00', C: '#008573', diff: '#8B0F50', same: '#CBD2DC', path: '#76839A', ink: '#161B26', soft: '#5A6475', line: '#DDE2EA' };

const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const num = v => (v === null || v === undefined ? 'not available' : Math.round(v).toString().replace(/\B(?=(\d{3})+(?!\d))/g, ','));
const fix = (v, digits = 2) => (v === null || v === undefined ? 'not available' : v.toFixed(digits));
// A part of a whole. "Almost all" is never printed as 100%, and "a few" is never printed as 0%.
const pct = (part, digits = 2) => {
  if (part === null || part === undefined) return 'not available';
  const s = (100 * part).toFixed(digits), step = Math.pow(10, -digits);
  if (part > 0 && Number(s) === 0) return `<${step.toFixed(digits)}%`;
  if (part < 1 && Number(s) === 100) return `>${(100 - step).toFixed(digits)}%`;
  return (part === 0 ? '0' : part === 1 ? '100' : s) + '%';
};
const many = (n, one, more = one + 's') => `${num(n)} ${n === 1 ? one : more}`;   // 1 window, 2 windows
const AMINO3 = { A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly', H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser', T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', '*': 'stop', X: 'unknown' };
const bp = v => (v >= 1e6 ? (v / 1e6).toFixed(2) + ' Mb' : v >= 1e4 ? (v / 1e3).toFixed(0) + ' kb' : v >= 1e3 ? (v / 1e3).toFixed(1) + ' kb' : v + ' bp');
// Identity: never print 100% unless it is exactly 100%.
const identityText = v => { if (v === null || v === undefined) return 'not reported'; if (v === 100) return '100%'; let d = 2; while (d < 6 && Number(v.toFixed(d)) === 100) d++; return v.toFixed(d) + '%'; };

// Correlation: never print 1.0000 unless it is exactly 1.
const correlationText = r => (r === null ? 'not available' : r === 1 ? '1' : r > 0.99995 ? '>0.9999' : r.toFixed(4));

// Patterns: B has stripes and C has dots, so the genomes differ without colour.
const PATTERNS = `<defs>
  <pattern id="pA" width="8" height="8" patternUnits="userSpaceOnUse"><rect width="8" height="8" fill="${COLOR.A}"/></pattern>
  <pattern id="pB" width="8" height="8" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><rect width="8" height="8" fill="${COLOR.B}"/><rect width="2" height="8" fill="#fff" opacity=".45"/></pattern>
  <pattern id="pC" width="8" height="8" patternUnits="userSpaceOnUse"><rect width="8" height="8" fill="${COLOR.C}"/><circle cx="4" cy="4" r="1.5" fill="#fff" opacity=".6"/></pattern>
</defs>`;
const fillOf = label => `url(#p${label})`;

const svg = (w, h, label, body, extra = '') => `<svg viewBox="0 0 ${w} ${h}" role="img" aria-label="${esc(label)}" ${extra}>${PATTERNS}${body}</svg>`;
const rect = (x, y, w, h, fill, tip, extra = '') => `<rect x="${x.toFixed(2)}" y="${y.toFixed(2)}" width="${Math.max(0, w).toFixed(2)}" height="${Math.max(0, h).toFixed(2)}" fill="${fill}" ${tip ? `data-tip="${esc(tip)}"` : ''} ${extra}/>`;
const line = (x1, y1, x2, y2, color = COLOR.line, width = 1, extra = '') => `<line x1="${x1.toFixed(2)}" y1="${y1.toFixed(2)}" x2="${x2.toFixed(2)}" y2="${y2.toFixed(2)}" stroke="${color}" stroke-width="${width}" ${extra}/>`;
const text = (x, y, s, anchor = 'start', cls = '', extra = '') => `<text x="${x.toFixed(1)}" y="${y.toFixed(1)}" text-anchor="${anchor}" class="${cls}" ${extra}>${esc(s)}</text>`;

// Round tick values that cover [0, max].
function niceTicks(max, wanted = 5) {
  if (!(max > 0)) return [0, 1];
  const raw = max / wanted, power10 = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 5, 10].map(m => m * power10).find(s => s >= raw * 0.999);
  const out = [];
  for (let i = 0; i * step <= max * 1.0001; i++) out.push(Number((i * step).toPrecision(12)));
  return out;
}

// A vertical bar graph. items = [{ label, value, tip, fill, mark }], labels are printed for every "every"-th bar.
// mark = a second value, for example the number expected by chance: a ring, joined by a dashed line.
function barChart({ items, width = 1000, height = 300, xTitle, yTitle, every = 1, label, showValues = false, left = 74 }) {
  const top = 24, bottom = 58, max = Math.max(1, ...items.map(d => Math.max(d.value, d.mark || 0))), ticks = niceTicks(max).filter(Number.isInteger), high = Math.max(max, ticks[ticks.length - 1]);
  const slot = (width - left - 10) / items.length, y = v => top + (height - top - bottom) * (1 - v / high);
  let s = '';
  for (const t of ticks) s += line(left, y(t), width - 10, y(t)) + text(left - 8, y(t) + 5, num(t), 'end', 'tick');
  items.forEach((d, i) => {
    const x = left + i * slot, gap = slot > 6 ? 2 : 0;
    if (d.value > 0) s += rect(x + gap / 2, Math.min(y(d.value), y(0) - 1.5), slot - gap, Math.max(1.5, y(0) - y(d.value)), d.fill || COLOR.diff);
    s += rect(x, top, slot, height - top - bottom, 'transparent', d.tip);
    if (i % every === 0 && d.label !== '') s += text(x + slot / 2, height - bottom + 20, d.label, 'middle', 'tick');
    if (showValues && d.value > 0) s += text(x + slot / 2, y(d.value) - 6, num(d.value), 'middle', 'value');
  });
  if (items.some(d => d.mark !== undefined)) {
    const at = items.map((d, i) => [left + (i + 0.5) * slot, y(d.mark || 0)]);
    s += `<polyline points="${at.map(q => q.map(v => v.toFixed(1)).join()).join(' ')}" fill="none" stroke="${COLOR.ink}" stroke-width="1.5" stroke-dasharray="5 4" pointer-events="none"/>`;
    s += at.map(q => `<circle cx="${q[0].toFixed(1)}" cy="${q[1].toFixed(1)}" r="4.5" fill="#fff" stroke="${COLOR.ink}" stroke-width="2" pointer-events="none"/>`).join('');
  }
  s += line(left, y(0), width - 10, y(0), COLOR.soft, 1.5);
  s += text((left + width) / 2, height - 10, xTitle, 'middle', 'axis') + text(left, 17, yTitle, 'start', 'axis');
  return svg(width, height, label, s);
}

// Bars side by side in groups. groups = [{ label, bars: [{ value, fill, tip }] }]
function groupChart({ groups, width = 1000, height = 316, xTitle, yTitle, label, left = 74 }) {
  const top = 40, bottom = 58, max = Math.max(1, ...groups.flatMap(g => g.bars.map(d => d.value))), ticks = niceTicks(max).filter(Number.isInteger), high = Math.max(max, ticks[ticks.length - 1]);
  const slot = (width - left - 10) / groups.length, y = v => top + (height - top - bottom) * (1 - v / high);
  let s = '';
  for (const t of ticks) s += line(left, y(t), width - 10, y(t)) + text(left - 8, y(t) + 5, num(t), 'end', 'tick');
  groups.forEach((g, i) => {
    const w = Math.min(46, (slot - 12) / g.bars.length), x0 = left + i * slot + (slot - w * g.bars.length) / 2;
    g.bars.forEach((d, k) => {
      if (d.value > 0) s += rect(x0 + k * w + 1, Math.min(y(d.value), y(0) - 1.5), w - 2, Math.max(1.5, y(0) - y(d.value)), d.fill);
      s += rect(x0 + k * w, top, w, height - top - bottom, 'transparent', d.tip);
      if (w >= 30 && d.value > 0) s += text(x0 + (k + 0.5) * w, y(d.value) - 6, num(d.value), 'middle', 'tick');
    });
    s += text(left + (i + 0.5) * slot, height - bottom + 20, g.label, 'middle', 'tick');
  });
  s += line(left, y(0), width - 10, y(0), COLOR.soft, 1.5);
  s += text((left + width) / 2, height - 10, xTitle, 'middle', 'axis') + text(left, 17, yTitle, 'start', 'axis');
  return svg(width, height, label, s);
}

// Horizontal bars with the number printed at the end. show = own text for the number, if it is not a plain count.
function rowChart({ items, width = 1000, rowHeight = 44, labelWidth = 250, valueWidth = 190, label, total, show }) {
  const max = Math.max(show ? 1e-9 : 1, ...items.map(d => d.value)), room = width - labelWidth - valueWidth;
  let s = '';
  items.forEach((d, i) => {
    const y = i * rowHeight + 6, w = room * d.value / max;
    s += text(labelWidth - 12, y + 21, d.label, 'end', 'value') + rect(labelWidth, y, d.value ? Math.max(2, w) : 0, rowHeight - 14, d.fill || COLOR.diff, d.tip);
    s += text(labelWidth + (d.value ? Math.max(2, w) : 0) + 10, y + 21, show ? show(d) : num(d.value) + (total ? ` (${pct(d.value / total, 1)})` : ''), 'start', 'value');
  });
  return svg(width, items.length * rowHeight + 6, label, line(labelWidth, 0, labelWidth, items.length * rowHeight, COLOR.soft, 1.5) + s);
}

// All pairs of genomes in one graph: a group for each category, and in the group one thin bar for each pair. One scale for all bars.
// groups = [{ label, note, bars: [{ pair: 'AC', value, words, fill, tip, mark, weak }] }]. pair = '' if there is only one pair.
// words = the number, in a column on the right. mark = the value that chance alone gives: a dashed line. weak = the number behind this bar is too small to judge: a white bar with a frame.
function pairRows({ groups, label, width = 480, labelWidth = 140, valueWidth = 128, max, H = 22 }) {
  const tag = groups.some(g => g.bars.some(d => d.pair)) ? 32 : 0, left = labelWidth + tag, room = width - left - valueWidth, high = max || Math.max(1e-9, ...groups.flatMap(g => g.bars.map(d => Math.max(d.value, d.mark || 0))));
  let s = '', y = 2;
  groups.forEach((g, i) => {
    const h = Math.max(g.bars.length * H, g.note ? 38 : 22);
    if (i) s += line(0, y - (H < 20 ? 6 : 7), width, y - (H < 20 ? 6 : 7));
    s += text(0, y + 15, g.label, 'start', 'strong') + (g.note ? text(0, y + 34, g.note, 'start', 'tick') : '');
    g.bars.forEach((d, n) => {
      const top = y + n * H, w = d.value > 0 ? Math.max(2, room * Math.min(1, d.value / high)) : 0, colour = d.fill || COLOR.diff;
      if (d.pair) s += `<text x="${labelWidth}" y="${top + H - 5}" class="tick strong">${[...d.pair].map((l, j) => `<tspan x="${labelWidth + j * 13}" style="fill:${COLOR[l]}">${l}</tspan>`).join('')}</text>`;
      s += rect(left, top + 2, w, H - 4, d.weak ? '#fff' : colour, '', d.weak && w ? `stroke="${colour.startsWith('url') ? COLOR.ink : colour}" stroke-width="1.5"` : '');
      s += text(left + room + 10, top + H - 5, d.words ?? num(d.value), 'start', 'tick strong');
      if (d.mark !== undefined && d.mark !== null) { const x = left + room * Math.min(1, d.mark / high); s += line(x, top, x, top + H - 1, '#fff', 5) + line(x, top, x, top + H - 1, COLOR.ink, 2, 'stroke-dasharray="4 2.5"'); }
      if (d.tip) s += rect(labelWidth, top, width - labelWidth, H, 'transparent', d.tip);
    });
    s += line(left, y, left, y + g.bars.length * H, COLOR.soft, 1.5);
    y += h + (H < 20 ? 11 : 14);
  });
  return svg(width, y - 8, label, s);
}
const chanceKey = words => `<span class="key"><i class="dashed"></i>${words}</span>`;

// The empty frame of a graph with two number axes. x and y = [smallest, largest]; a tick = [value, text].
// Gives back the grid (s) and the functions that turn a value into a place on the paper.
function frame({ width = 1000, height = 320, left = 74, right = 14, top = 26, bottom = 58, x, y, xTicks, yTicks, xTitle, yTitle }) {
  const X = v => left + (width - left - right) * (v - x[0]) / (x[1] - x[0]), Y = v => top + (height - top - bottom) * (1 - (v - y[0]) / (y[1] - y[0]));
  let s = '';
  for (const [v, name] of yTicks) s += line(left, Y(v), width - right, Y(v)) + text(left - 8, Y(v) + 5, name, 'end', 'tick');
  for (const [v, name] of xTicks) s += line(X(v), top, X(v), height - bottom) + text(X(v), height - bottom + 20, name, 'middle', 'tick');
  s += line(left, height - bottom, width - right, height - bottom, COLOR.soft, 1.5) + text((left + width - right) / 2, height - 10, xTitle, 'middle', 'axis') + text(left, 17, yTitle, 'start', 'axis');
  return { s, X, Y, width, height, end: body => svg(width, height, `${yTitle} against ${xTitle}`, s + body) };
}
const curve = (points, color, width = 3, extra = '') => `<polyline points="${points.map(q => `${q[0].toFixed(1)},${q[1].toFixed(1)}`).join(' ')}" fill="none" stroke="${color}" stroke-width="${width}" stroke-linejoin="round" ${extra}/>`;

// Which genomes share what: one column for each combination, with a filled dot for each genome in it (an "UpSet" graph).
// items = [{ key: 'AB', value }], labels = 'ABC', totals = { A: 5, ... }, noun = 'k-mers'
function upsetChart({ items, labels, totals, noun, width = 1000 }) {
  const sorted = [...items].sort((a, b) => b.value - a.value || a.key.length - b.key.length || (a.key < b.key ? -1 : 1)), all = items.reduce((q, d) => q + d.value, 0);
  const left = 300, top = 48, high = 210, row = 40, slot = (width - left - 10) / sorted.length, bar = Math.min(80, slot - 16), max = Math.max(1, ...sorted.map(d => d.value)), widest = Math.max(1, ...labels.map(l => totals[l]));
  const y = v => top + high * (1 - v / max), rowY = i => top + high + 34 + i * row;
  let s = '';
  for (const t of niceTicks(max, 4)) if (t <= max && Number.isInteger(t)) s += line(left, y(t), width - 10, y(t)) + text(left - 8, y(t) + 5, num(t), 'end', 'tick');
  labels.forEach((l, i) => {
    if (i % 2 === 0) s += rect(left, rowY(i) - row / 2, width - left - 10, row, '#F3F6FA');
    s += text(8, rowY(i) + 9, l, 'start', 'genome') + rect(40, rowY(i) - 11, 100 * totals[l] / widest, 22, fillOf(l), `Genome ${l}: ${num(totals[l])} ${noun}`) + text(148, rowY(i) + 6, num(totals[l]), 'start', 'value');
  });
  sorted.forEach((d, i) => {
    const x = left + (i + 0.5) * slot, own = d.key.length === 1, inside = labels.map((l, k) => (d.key.includes(l) ? k : -1)).filter(k => k >= 0);
    const name = d.key.length === labels.length ? (labels.length === 2 ? 'in both genomes' : 'in all three genomes') : own ? `only in genome ${d.key}` : `only in genomes ${d.key.split('').join(' and ')}`;
    if (d.value) s += rect(x - bar / 2, Math.min(y(d.value), y(0) - 1.5), bar, Math.max(1.5, y(0) - y(d.value)), own ? fillOf(d.key) : d.key.length === labels.length ? COLOR.same : '#8F9BAE');
    s += text(x, y(d.value) - 7, num(d.value), 'middle', 'value');
    if (inside.length > 1) s += line(x, rowY(inside[0]), x, rowY(inside[inside.length - 1]), COLOR.ink, 4);
    labels.forEach((l, k) => { s += `<circle cx="${x.toFixed(1)}" cy="${rowY(k)}" r="9" fill="${inside.includes(k) ? COLOR.ink : COLOR.line}"/>`; });
    s += rect(x - slot / 2, top, slot, high + 34 + labels.length * row, 'transparent', `${num(d.value)} ${noun} ${name} (${pct(d.value / Math.max(1, all), 1)} of all)`);
  });
  s += line(left, y(0), width - 10, y(0), COLOR.soft, 1.5) + text(left, 17, `Number of ${noun}`, 'start', 'axis') + text(40, top + high + 4, 'In each genome', 'start', 'axis');
  return svg(width, top + high + 34 + labels.length * row - 10, `Which genomes share ${noun}`, s);
}
