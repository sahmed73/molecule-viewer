// Publication-style charts as standalone SVG, with sizes in inches and points, plus PNG, CSV, and matplotlib export.
// No titles or notes inside the plot: left and bottom axes, outward ticks, frameless legend.
import {niceTicks} from './molecule-plots.mjs?v=3';

export const palettes = {
  house: ['#0F4D92', '#B64342', '#42949E', '#9A4D8E', '#8BCF8B', '#767676'],
  safe: ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9'],
  set2: ['#66C2A5', '#FC8D62', '#8DA0CB', '#E78AC3', '#A6D854', '#E5C494'],
  gray: ['#000000', '#7F7F7F', '#4D4D4D', '#A6A6A6', '#262626', '#BFBFBF'],
};
// Sizes: inches for the figure, points for text and lines.
export const chartStyles = {
  publication: {width: 7, height: 4.8, labelSize: 18, tickSize: 18, legendSize: 16, axisWidth: 2, tickLength: 6, lineWidth: 2.5, markerSize: 7},
  slides: {width: 6, height: 4, labelSize: 20, tickSize: 18, legendSize: 18, axisWidth: 1, tickLength: 4, lineWidth: 2, markerSize: 6},
  paper: {width: 3.125, height: 2.5, labelSize: 12, tickSize: 10, legendSize: 10, axisWidth: 1, tickLength: 4, lineWidth: 1.5, markerSize: 4},
};
const defaults = {...chartStyles.publication, font: 'Arial', palette: 'house', legend: 'above', minor: true, grid: false, transparent: false};

const escape = text => String(text).replace(/[&<>"']/g, c => `&#${c.charCodeAt(0)};`);
const superscript = n => String(n).replace(/-/g, '⁻').replace(/\d/g, d => '⁰¹²³⁴⁵⁶⁷⁸⁹'[d]);
const f = value => Number(value.toFixed(2));
const textWidth = (text, size) => [...String(text)].reduce((sum, c) => sum + (/[.,:;'|il ()]/.test(c) ? 0.28 : /[A-ZΔ÷−–mw%]/.test(c) ? 0.72 : /[⁰¹²³⁴⁵⁶⁷⁸⁹⁻]/.test(c) ? 0.35 : 0.556), 0) * size;

// The tick interval, or the one the person typed, and how to write the numbers.
export function axisTicks(low, high, {interval = null, count = 5} = {}) {
  let ticks = niceTicks(low, high, count);
  if (interval > 0 && (high - low) / interval <= 60) { ticks = []; for (let k = Math.ceil(low / interval - 1e-9); k * interval <= high + interval * 1e-9; k++) ticks.push(Number((k * interval).toPrecision(12))); }
  const step = ticks.length > 1 ? ticks[1] - ticks[0] : Math.abs(ticks[0]) || 1, most = Math.max(...ticks.map(Math.abs), 0);
  // 1,000,000 timesteps read better as 1 × 10⁶, but −131433.62 eV has to keep all its digits.
  let power = 0;
  if (most >= 1e5 && step >= most / 1000) power = Math.floor(Math.log10(most) / 3) * 3; else if (most > 0 && most < 1e-2) power = Math.floor(Math.log10(most));
  const scaled = step / 10 ** power, decimals = Math.max(0, Math.min(10, -Math.floor(Math.log10(scaled) + 1e-9)));
  const digits = [decimals, decimals + 1, decimals + 2].find(d => Math.abs(Number(scaled.toFixed(d)) - scaled) < scaled * 1e-6) ?? decimals;
  return {ticks, step, power, format: value => { const text = (value / 10 ** power).toFixed(digits); return Number(text) === 0 ? text.replace('-', '') : text.replace('-', '−'); }};
}
export const labelWithPower = (label, power) => !power ? label : /\([^()]*\)$/.test(label) ? label.replace(/\(([^()]*)\)$/, `(10${superscript(power)} $1)`) : `${label} (10${superscript(power)})`;

const bounds = values => { let low = Infinity, high = -Infinity; for (const v of values) if (Number.isFinite(v)) { if (v < low) low = v; if (v > high) high = v; } return [low, high]; };

// Keeps the lowest and highest point of every half-point of width, so spikes stay visible in long series.
export function thinLine(points, toX) {
  if (points.length < 4000) return points;
  const kept = []; let bucket = null, low, high, first, last;
  const flush = () => { if (bucket !== null) kept.push(...[...new Set([first, low, high, last])].sort((a, b) => a[2] - b[2])); };
  points.forEach((p, i) => {
    const point = [p[0], p[1], i], at = Math.floor(toX(p[0]) * 2);
    if (at !== bucket) { flush(); bucket = at; low = high = first = point; }
    if (point[1] < low[1]) low = point; if (point[1] > high[1]) high = point; last = point;
  });
  flush(); return kept;
}

export function runningAverage(values, window) {
  const half = Math.floor(window / 2), sums = [0], counts = [0];
  for (const v of values) { sums.push(sums.at(-1) + (Number.isFinite(v) ? v : 0)); counts.push(counts.at(-1) + (Number.isFinite(v) ? 1 : 0)); }
  return values.map((_, i) => { const from = Math.max(0, i - half), to = Math.min(values.length, i + half + 1), n = counts[to] - counts[from]; return n ? (sums[to] - sums[from]) / n : NaN; });
}

export function seriesStatistics(x, y) {
  let n = 0, mean = 0, square = 0, low = Infinity, high = -Infinity, meanX = 0, xx = 0, xy = 0, first = NaN, last = NaN;
  for (let i = 0; i < y.length; i++) {
    if (!Number.isFinite(y[i]) || !Number.isFinite(x[i])) continue;
    n++; const dy = y[i] - mean, dx = x[i] - meanX; mean += dy / n; meanX += dx / n;
    square += dy * (y[i] - mean); xx += dx * (x[i] - meanX); xy += dx * (y[i] - mean);
    low = Math.min(low, y[i]); high = Math.max(high, y[i]); if (n === 1) first = y[i]; last = y[i];
  }
  return {n, mean: n ? mean : NaN, deviation: n > 1 ? Math.sqrt(square / (n - 1)) : NaN, low, high, first, last, slope: xx > 0 ? xy / xx : NaN};
}

// chart: {series: [{name, x, y, color, scatter, faint}], xLabel, yLabel, logY, reverseX, zeroY, parity, reference, limits, intervals}
export function renderChart(chart, options = {}) {
  const style = {...defaults, ...options}, width = style.width * 72, height = style.height * 72, {limits = {}, intervals = {}, logY = false, reverseX = false} = chart;
  const series = chart.series.map((s, k) => ({...s, color: s.color || palettes[style.palette][k % palettes[style.palette].length]}));
  const usable = v => Number.isFinite(v) && (!logY || v > 0);
  const span = low => high => high > low;
  let [x0, x1] = bounds(series.flatMap(s => { const [a, b] = bounds(s.x); return [a, b]; }));
  if (!Number.isFinite(x0)) { x0 = 0; x1 = 1; }
  if (!span(x0)(x1)) { const pad = Math.abs(x0) * 0.05 || 0.5; x0 -= pad; x1 += pad; }
  else if (series.some(s => s.scatter || s.markers)) { const pad = (x1 - x0) * 0.03; x0 -= pad; x1 += pad; }
  if (Number.isFinite(limits.xMin)) x0 = limits.xMin; if (Number.isFinite(limits.xMax)) x1 = limits.xMax;
  let y0 = Infinity, y1 = -Infinity;
  for (const s of series) for (let i = 0; i < s.y.length; i++) if (usable(s.y[i]) && s.x[i] >= x0 && s.x[i] <= x1) { if (s.y[i] < y0) y0 = s.y[i]; if (s.y[i] > y1) y1 = s.y[i]; }
  if (chart.reference != null && (!logY || chart.reference > 0)) { y0 = Math.min(y0, chart.reference); y1 = Math.max(y1, chart.reference); }
  if (!Number.isFinite(y0)) { y0 = logY ? 0.1 : 0; y1 = 1; }
  if (logY) { const pad = Math.max(0.05, Math.log10(y1 / y0) * 0.05); y0 = 10 ** (Math.log10(y0) - pad); y1 = 10 ** (Math.log10(y1) + pad); }
  else { const pad = (y1 - y0) * 0.05 || Math.abs(y1) * 0.01 || 1, base = chart.zeroY && y0 >= 0; y1 += pad; y0 = base ? 0 : y0 - pad; }
  if (chart.parity) { x0 = y0 = Math.min(x0, y0); x1 = y1 = Math.max(x1, y1); if (Number.isFinite(limits.xMin)) x0 = y0 = limits.xMin; if (Number.isFinite(limits.xMax)) x1 = y1 = limits.xMax; }
  if (Number.isFinite(limits.yMin) && (!logY || limits.yMin > 0)) y0 = limits.yMin; if (Number.isFinite(limits.yMax) && (!logY || limits.yMax > 0)) y1 = limits.yMax;
  if (!(x1 > x0)) x1 = x0 + 1; if (!(y1 > y0)) y1 = logY ? y0 * 10 : y0 + 1;

  // Ticks first: their widths decide the margins.
  const {tickSize, labelSize, legendSize, axisWidth, tickLength} = style, room = Math.max(3, Math.floor((height - labelSize * 4) / (tickSize * 2.6)));
  const yAxis = logY ? null : axisTicks(y0, y1, {interval: intervals.y, count: Math.min(6, room)});
  const decades = []; if (logY) { const from = Math.ceil(Math.log10(y0) - 1e-9), to = Math.floor(Math.log10(y1) + 1e-9), stride = Math.max(1, Math.ceil((to - from + 1) / Math.min(7, room + 1))); for (let e = from; e <= to; e += stride) decades.push(e); }
  const plainLog = logY && decades.length < 2 ? niceTicks(y0, y1, 4).filter(t => t > 0) : [];
  const yTexts = logY ? decades.length >= 2 ? decades.map(e => `10${superscript(e)}`) : plainLog.map(t => String(Number(t.toPrecision(4)))) : yAxis.ticks.map(yAxis.format);
  const left = Math.ceil(labelSize * 1.55 + Math.max(...yTexts.map(t => textWidth(t, tickSize)), tickSize) + tickLength + tickSize * 0.45 + axisWidth);
  const shown = series.filter(s => s.name && !s.faint), legendRows = [];
  if (style.legend === 'above' && shown.length > 1) {
    let row = [], used = 0;
    for (const s of shown) { const w = legendSize * 2.6 + textWidth(s.name, legendSize); if (row.length && used + w > width - left - 8) { legendRows.push(row); row = []; used = 0; } row.push({...s, at: used, w}); used += w; }
    legendRows.push(row);
  }
  const top = Math.ceil(tickSize * 0.7 + legendRows.length * legendSize * 1.45), bottom = Math.ceil(tickLength + tickSize * 1.35 + labelSize * 1.6);
  const xCount = Math.max(2, Math.min(6, Math.floor((width - left) / (tickSize * 4))));
  let xAxis = axisTicks(x0, x1, {interval: intervals.x, count: xCount});
  const widest = Math.max(...xAxis.ticks.map(t => textWidth(xAxis.format(t), tickSize)), 0);
  if (!(intervals.x > 0) && widest * 1.35 * xAxis.ticks.length > width - left) xAxis = axisTicks(x0, x1, {count: Math.max(2, Math.floor((width - left) / (widest * 1.7)))});
  const right = Math.ceil(Math.max(axisWidth * 2, widest / 2 + 2)), plotWidth = Math.max(20, width - left - right), plotHeight = Math.max(20, height - top - bottom);
  const toX = x => { const part = (x - x0) / (x1 - x0); return left + (reverseX ? 1 - part : part) * plotWidth; };
  const toY = logY ? y => top + (Math.log10(y1) - Math.log10(y)) / (Math.log10(y1) - Math.log10(y0)) * plotHeight : y => top + (y1 - y) / (y1 - y0) * plotHeight;
  const fromX = px => { const part = (px - left) / plotWidth; return x0 + (reverseX ? 1 - part : part) * (x1 - x0); };

  const ink = '#1f1f1f', clip = `clip${Math.random().toString(36).slice(2, 9)}`, floor = height - bottom;
  let svg = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${f(width)} ${f(height)}" width="${f(width)}pt" height="${f(height)}pt" font-family="${escape(style.font)}, Helvetica, sans-serif" font-size="${tickSize}" fill="${ink}">`;
  if (!style.transparent) svg += `<rect width="${f(width)}" height="${f(height)}" fill="#ffffff"/>`;
  svg += `<defs><clipPath id="${clip}"><rect x="${left}" y="${top}" width="${f(plotWidth)}" height="${f(plotHeight)}"/></clipPath></defs>`;
  const yTicks = logY ? decades.length >= 2 ? decades.map(e => 10 ** e) : plainLog : yAxis.ticks;
  if (style.grid) svg += `<path d="${yTicks.map(t => `M${left} ${f(toY(t))}H${f(width - right)}`).join('')}${xAxis.ticks.map(t => `M${f(toX(t))} ${top}V${f(floor)}`).join('')}" stroke="#dddddd" stroke-width="${axisWidth / 2}" fill="none"/>`;
  svg += `<g clip-path="url(#${clip})">`;
  if (chart.parity) svg += `<path d="M${f(toX(x0))} ${f(toY(Math.max(x0, logY ? y0 : -Infinity)))}L${f(toX(x1))} ${f(toY(x1))}" stroke="#767676" stroke-width="${axisWidth}" stroke-dasharray="${axisWidth * 3} ${axisWidth * 2}" fill="none"/>`;
  if (chart.reference != null) svg += `<path d="M${left} ${f(toY(chart.reference))}H${f(width - right)}" stroke="#767676" stroke-width="${axisWidth}" stroke-dasharray="${axisWidth * 3} ${axisWidth * 2}" fill="none"/>`;
  for (const s of series) {
    const points = []; for (let i = 0; i < s.x.length; i++) points.push([s.x[i], s.y[i]]);
    const radius = style.markerSize / 2;
    if (!s.scatter) {
      const ordered = s.x.every((v, i) => !i || v >= s.x[i - 1]), runs = [[]];
      for (const p of points) if (Number.isFinite(p[0]) && usable(p[1])) runs.at(-1).push(p); else if (runs.at(-1).length) runs.push([]);
      for (const run of runs) if (run.length) svg += `<path fill="none" stroke="${s.color}" stroke-width="${s.faint ? style.lineWidth * 0.5 : style.lineWidth}"${s.faint ? ' stroke-opacity="0.35"' : ''} stroke-linejoin="round" stroke-linecap="round" d="M${(ordered ? thinLine(run, toX) : run).map(([x, y]) => `${f(toX(x))} ${f(toY(y))}`).join('L')}${run.length === 1 ? 'h0.01' : ''}"/>`;
    }
    if (s.scatter || (s.markers && points.length <= 400)) {
      // Points that would land on the same spot are drawn once.
      const cell = points.length > 5000 ? Math.max(0.6, radius / 3) : 0, taken = new Set(), many = points.length > 2000;
      let marks = '';
      for (const [x, y] of points) {
        if (!Number.isFinite(x) || !usable(y) || x < x0 || x > x1 || y < y0 || y > y1) continue;
        const px = toX(x), py = toY(y);
        if (cell) { const key = Math.round(px / cell) * 100003 + Math.round(py / cell); if (taken.has(key)) continue; taken.add(key); }
        marks += `<circle cx="${f(px)}" cy="${f(py)}" r="${f(many ? radius * 0.6 : radius)}"/>`;
      }
      svg += `<g fill="${s.color}"${s.scatter ? many ? ' fill-opacity="0.5"' : ` fill-opacity="0.65" stroke="#000000" stroke-width="${f(Math.max(0.4, axisWidth * 0.35))}"` : ''}>${marks}</g>`;
    }
  }
  svg += '</g>';
  // Axes and ticks.
  const major = [], minor = [];
  for (const t of xAxis.ticks) major.push(`M${f(toX(t))} ${f(floor)}v${tickLength}`);
  for (const t of yTicks) major.push(`M${left} ${f(toY(t))}h-${tickLength}`);
  if (style.minor) {
    const half = tickLength * 0.6, seen = (list, v, step) => list.some(t => Math.abs(t - v) < step * 1e-3);
    for (let k = Math.ceil(x0 / (xAxis.step / 2) - 1e-9); k * xAxis.step / 2 <= x1 + 1e-12; k++) { const v = k * xAxis.step / 2; if (!seen(xAxis.ticks, v, xAxis.step)) minor.push(`M${f(toX(v))} ${f(floor)}v${f(half)}`); }
    if (!logY) for (let k = Math.ceil(y0 / (yAxis.step / 2) - 1e-9); k * yAxis.step / 2 <= y1 + 1e-12; k++) { const v = k * yAxis.step / 2; if (!seen(yAxis.ticks, v, yAxis.step)) minor.push(`M${left} ${f(toY(v))}h-${f(half)}`); }
    else if (decades.length >= 2 && decades[1] - decades[0] === 1) for (let e = decades[0] - 1; e <= decades.at(-1); e++) for (let k = 2; k < 10; k++) { const v = k * 10 ** e; if (v >= y0 && v <= y1) minor.push(`M${left} ${f(toY(v))}h-${f(half)}`); }
  }
  svg += `<path d="M${left} ${top}V${f(floor)}H${f(width - right)}" fill="none" stroke="${ink}" stroke-width="${axisWidth}" stroke-linecap="square"/><path d="${major.join('')}${minor.join('')}" fill="none" stroke="${ink}" stroke-width="${axisWidth}"/>`;
  for (const t of xAxis.ticks) svg += `<text x="${f(toX(t))}" y="${f(floor + tickLength + tickSize * 1.05)}" text-anchor="middle">${xAxis.format(t)}</text>`;
  yTicks.forEach((t, k) => { svg += `<text x="${f(left - tickLength - tickSize * 0.3)}" y="${f(toY(t) + tickSize * 0.35)}" text-anchor="end">${yTexts[k]}</text>`; });
  svg += `<text x="${f(left + plotWidth / 2)}" y="${f(height - labelSize * 0.45)}" text-anchor="middle" font-size="${labelSize}">${escape(labelWithPower(chart.xLabel, xAxis.power))}</text>`;
  svg += `<text transform="translate(${f(labelSize * 1.05)} ${f(top + plotHeight / 2)}) rotate(-90)" text-anchor="middle" font-size="${labelSize}">${escape(labelWithPower(chart.yLabel, yAxis?.power || 0))}</text>`;
  const legendItem = (s, x, y) => `${s.scatter ? `<circle cx="${f(x + legendSize * 0.75)}" cy="${f(y - legendSize * 0.33)}" r="${f(style.markerSize / 2)}" fill="${s.color}"/>` : `<path d="M${f(x)} ${f(y - legendSize * 0.33)}h${f(legendSize * 1.5)}" stroke="${s.color}" stroke-width="${style.lineWidth}" fill="none"/>`}<text x="${f(x + legendSize * 1.9)}" y="${f(y)}" font-size="${legendSize}">${escape(s.name)}</text>`;
  legendRows.forEach((row, r) => { const used = row.at(-1).at + row.at(-1).w, start = left + Math.max(0, (plotWidth - used) / 2); for (const s of row) svg += legendItem(s, start + s.at, legendSize * (1.1 + r * 1.45)); });
  if (style.legend === 'inside' && shown.length > 1) { const w = Math.max(...shown.map(s => textWidth(s.name, legendSize))) + legendSize * 2.2; shown.forEach((s, r) => { svg += legendItem(s, width - right - w, top + legendSize * (1.1 + r * 1.35)); }); }
  svg += '</svg>';
  return {svg, width, height, plot: {left, top, width: plotWidth, height: plotHeight}, toX, toY, fromX, domain: {x0, x1, y0, y1}, colors: series.map(s => s.color)};
}

// PNG files say their resolution in a pHYs chunk; without it, 600 dpi images open at a huge size in Word and PowerPoint.
export function setPngDpi(bytes, dpi) {
  const table = Array.from({length: 256}, (_, n) => { for (let k = 0; k < 8; k++) n = n & 1 ? 0xedb88320 ^ n >>> 1 : n >>> 1; return n >>> 0; });
  const chunk = new Uint8Array(21), view = new DataView(chunk.buffer), perMeter = Math.round(dpi / 0.0254);
  view.setUint32(0, 9); chunk.set([112, 72, 89, 115], 4); view.setUint32(8, perMeter); view.setUint32(12, perMeter); chunk[16] = 1;
  let crc = 0xffffffff; for (let i = 4; i < 17; i++) crc = table[(crc ^ chunk[i]) & 255] ^ crc >>> 8; view.setUint32(17, (crc ^ 0xffffffff) >>> 0);
  const result = new Uint8Array(bytes.length + 21); result.set(bytes.subarray(0, 33)); result.set(chunk, 33); result.set(bytes.subarray(33), 54); return result;   // right after the header chunk
}
export async function chartPng(svg, width, height, dpi) {
  const scale = dpi / 72, canvas = document.createElement('canvas'), image = new Image(), url = URL.createObjectURL(new Blob([svg], {type: 'image/svg+xml'}));
  canvas.width = Math.round(width * scale); canvas.height = Math.round(height * scale);
  try {
    await new Promise((resolve, reject) => { image.onload = resolve; image.onerror = () => reject(new Error('The chart could not be drawn as an image.')); image.src = url; });
    canvas.getContext('2d').drawImage(image, 0, 0, canvas.width, canvas.height);
  } finally { URL.revokeObjectURL(url); }
  const blob = await new Promise(resolve => canvas.toBlob(resolve, 'image/png'));
  if (!blob) throw new Error('This image is too large for your browser. Choose a lower resolution.');
  return new Blob([setPngDpi(new Uint8Array(await blob.arrayBuffer()), dpi)], {type: 'image/png'});
}

// Columns of the CSV: one x and y pair per series, or one shared x when every series has the same.
export function chartTable(chart) {
  const {series} = chart, shared = series.every(s => s.x.length === series[0].x.length && s.x.every((v, i) => v === series[0].x[i])), name = s => series.length > 1 && s.name ? `${s.name}: ${chart.yLabel}` : chart.yLabel;
  const columns = shared ? [[chart.xLabel, series[0].x], ...series.map(s => [name(s), s.y])] : series.flatMap(s => [[`${s.name}: ${chart.xLabel}`, s.x], [name(s), s.y]]);
  const seen = new Map(), header = columns.map(([label]) => { const n = (seen.get(label) || 0) + 1; seen.set(label, n); return n > 1 ? `${label} (${n})` : label; }), length = Math.max(...columns.map(([, v]) => v.length));
  return {header, shared, rows: Array.from({length}, (_, i) => columns.map(([, v]) => Number.isFinite(v[i]) ? Number(v[i].toPrecision(12)) : ''))};
}

// A matplotlib script that redraws the chart from its CSV with the same sizes, colors, and limits.
export function chartPython(chart, options, csvName) {
  const style = {...defaults, ...options}, drawn = renderChart(chart, options), {domain} = drawn, {shared} = chartTable(chart), text = value => JSON.stringify(value), py = value => value ? 'True' : 'False', stem = csvName.replace(/\.csv$/, '');
  const lines = chart.series.map((s, k) => {
    const x = shared ? 0 : 2 * k, y = shared ? k + 1 : 2 * k + 1, name = s.name && chart.series.length > 1 ? text(s.name) : 'None';
    return s.scatter ? `ax.scatter(data[:, ${x}], data[:, ${y}], s=${style.markerSize ** 2}, color="${drawn.colors[k]}", edgecolor="black", linewidth=0.5, alpha=0.65, label=${name})`
      : `ax.plot(data[:, ${x}], data[:, ${y}], color="${drawn.colors[k]}", lw=${s.faint ? style.lineWidth / 2 : style.lineWidth}${s.faint ? ', alpha=0.35' : ''}${s.markers ? `, marker="o", ms=${style.markerSize}` : ''}, label=${s.faint ? 'None' : name})`;
  });
  return `"""Redraws ${stem} from ${csvName}. Written by https://shihabahmed.com/molecule-viewer/"""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": [${text(style.font)}, "Arial", "DejaVu Sans"],
    "axes.labelsize": ${style.labelSize}, "xtick.labelsize": ${style.tickSize}, "ytick.labelsize": ${style.tickSize}, "legend.fontsize": ${style.legendSize},
    "axes.linewidth": ${style.axisWidth}, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
    "xtick.major.size": ${style.tickLength}, "ytick.major.size": ${style.tickLength}, "xtick.minor.size": ${f(style.tickLength * 0.6)}, "ytick.minor.size": ${f(style.tickLength * 0.6)},
    "xtick.major.width": ${style.axisWidth}, "ytick.major.width": ${style.axisWidth}, "xtick.minor.width": ${style.axisWidth}, "ytick.minor.width": ${style.axisWidth},
    "xtick.minor.visible": ${py(style.minor)}, "ytick.minor.visible": ${py(style.minor)},
    "figure.constrained_layout.use": True, "pdf.fonttype": 42, "svg.fonttype": "none",
})

data = np.genfromtxt(${text(csvName)}, delimiter=",", skip_header=1, encoding="utf-8")
fig, ax = plt.subplots(figsize=(${style.width}, ${style.height}))
${lines.join('\n')}
${chart.parity ? `ax.axline((${domain.x0}, ${domain.x0}), slope=1, color="#767676", lw=${style.axisWidth}, ls="--")\n` : ''}${chart.reference != null ? `ax.axhline(${chart.reference}, color="#767676", lw=${style.axisWidth}, ls="--")\n` : ''}${chart.logY ? 'ax.set_yscale("log")\n' : ''}ax.set_xlim(${chart.reverseX ? `${domain.x1}, ${domain.x0}` : `${domain.x0}, ${domain.x1}`})
ax.set_ylim(${domain.y0}, ${domain.y1})
ax.set_xlabel(${text(chart.xLabel)})
ax.set_ylabel(${text(chart.yLabel)})
${style.grid ? 'ax.grid(True, color="#dddddd")\nax.set_axisbelow(True)\n' : ''}${chart.series.length > 1 && style.legend !== 'none' ? style.legend === 'above' ? 'ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)\n' : 'ax.legend(loc="upper right")\n' : ''}fig.savefig(${text(`${stem}.png`)}, dpi=600)
`;
}
