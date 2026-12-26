// Radial distribution functions, mean squared displacement, and the small charts that show them.
import {cellVolume, cellWidths, minimumImage, neighborPairs} from './molecule-bonds.mjs?v=1';

// g(r) between two groups of atoms, averaged over frames. frames: [{positions, cell}]; groupA/groupB: arrays of 0/1 per atom.
export function createRdf(groupA, groupB, {bins = 150, rMax = null} = {}) {
  let counts = new Float64Array(bins), frames = 0, density = 0, limit = rMax;
  const nA = groupA.reduce((s, x) => s + x, 0), nB = groupB.reduce((s, x) => s + x, 0);
  let both = 0; groupA.forEach((x, i) => { if (x && groupB[i]) both++; });
  // Ordered pairs of different atoms, one from each group.
  const pairs = nA * nB - both;
  if (pairs < 1) throw new Error('Choose groups with at least two different atoms.');
  return {
    add(positions, cell) {
      if (!cell || (cell.periodic && cell.periodic.some(p => !p))) throw new Error('g(r) needs a box that is periodic in all three directions.');
      const half = Math.min(...cellWidths(cell)) / 2;
      if (limit === null) limit = Math.min(half, 12);
      if (limit > half * 1.0001) throw new Error(`The largest distance must be at most half the box (${half.toFixed(1)}).`);
      neighborPairs(positions, cell, limit, (i, j, d) => {
        const weight = (groupA[i] && groupB[j] ? 1 : 0) + (groupA[j] && groupB[i] ? 1 : 0);
        if (weight) counts[Math.min(bins - 1, Math.floor(d / limit * bins))] += weight;
      });
      density += pairs / cellVolume(cell); frames++;
    },
    result() {
      const width = limit / bins;
      return Array.from(counts, (count, k) => {
        const shell = 4 / 3 * Math.PI * width ** 3 * ((k + 1) ** 3 - k ** 3);
        return [(k + 0.5) * width, count / (density * shell)];
      });
    },
    get frames() { return frames; },
  };
}

// Joins positions across the box edge between frames; right as long as no atom moves half a box between two frames.
export function unwrapFrames(frames) {
  const result = [frames[0].positions];
  for (let t = 1; t < frames.length; t++) {
    const before = frames[t - 1].positions, now = frames[t].positions, last = result[t - 1], cell = frames[t].cell;
    result.push(now.map((p, i) => { const d = minimumImage(cell, [p[0] - before[i][0], p[1] - before[i][1], p[2] - before[i][2]]); return [last[i][0] + d[0], last[i][1] + d[1], last[i][2] + d[2]]; }));
  }
  return result;
}

// MSD(lag) averaged over atoms and over all time origins, up to half the trajectory.
export function meanSquaredDisplacement(positions, times) {
  const n = positions.length;
  if (n < 3) throw new Error('MSD needs at least three frames.');
  const step = times[1] - times[0];
  if (!(step > 0) || times.some((t, i) => i && Math.abs(t - times[i - 1] - step) > 1e-6 * Math.abs(step))) throw new Error('MSD needs evenly spaced frames.');
  const result = [[0, 0]];
  for (let lag = 1; lag <= Math.floor(n / 2); lag++) {
    let sum = 0, count = 0;
    for (let t = 0; t + lag < n; t++) {
      const a = positions[t], b = positions[t + lag];
      for (let i = 0; i < a.length; i++) sum += (b[i][0] - a[i][0]) ** 2 + (b[i][1] - a[i][1]) ** 2 + (b[i][2] - a[i][2]) ** 2;
      count += a.length;
    }
    result.push([lag * step, sum / count]);
  }
  return result;
}

export function niceTicks(low, high, count = 5) {
  if (!(high > low)) { const pad = Math.abs(low) * 0.05 || 1; low -= pad; high += pad; }
  const rough = (high - low) / count, power = 10 ** Math.floor(Math.log10(rough));
  const step = [1, 2, 2.5, 5, 10].map(m => m * power).find(s => s >= rough * 0.999);
  const ticks = [];
  for (let k = Math.ceil(low / step - 1e-9); k * step <= high + step * 1e-9; k++) ticks.push(Number((k * step).toPrecision(12)));
  return ticks;
}

const escape = text => String(text).replace(/[&<>"']/g, c => `&#${c.charCodeAt(0)};`);

// A plain line chart as standalone SVG: left and bottom axes, outward ticks, no title.
export function lineChart(points, {xLabel, yLabel, width = 520, height = 340, zeroY = false, marker = null, reference = null}) {
  const left = 74, right = 16, top = 14, bottom = 56;
  let [x0, x1, y0, y1] = [Infinity, -Infinity, Infinity, -Infinity];
  for (const [x, y] of points) { x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); }
  if (zeroY) y0 = Math.min(0, y0);
  if (reference !== null) y1 = Math.max(y1, reference);
  if (!(x1 > x0)) x1 = x0 + 1;
  const pad = (y1 - y0) * 0.06 || Math.abs(y1) * 0.05 || 1;
  y1 += pad; if (!zeroY || y0 < 0) y0 -= pad;
  const px = x => left + (x - x0) / (x1 - x0) * (width - left - right), py = y => height - bottom - (y - y0) / (y1 - y0) * (height - top - bottom);
  const f = v => Number(v.toFixed(2)), show = v => Math.abs(v) >= 1e5 || (v && Math.abs(v) < 1e-3) ? v.toExponential(1) : String(v);
  let svg = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${width} ${height}" width="${width}" height="${height}" font-family="Arial, Helvetica, sans-serif" font-size="14" fill="#1f1f1f"><rect width="${width}" height="${height}" fill="#ffffff"/>`;
  if (reference !== null) svg += `<line x1="${left}" x2="${width - right}" y1="${f(py(reference))}" y2="${f(py(reference))}" stroke="#999999" stroke-dasharray="4 4"/>`;
  if (marker !== null && marker >= x0 && marker <= x1) svg += `<line id="chart-marker" x1="${f(px(marker))}" x2="${f(px(marker))}" y1="${top}" y2="${height - bottom}" stroke="#d2691e" stroke-width="1.5"/>`;
  svg += `<polyline fill="none" stroke="#1d4f91" stroke-width="2" stroke-linejoin="round" points="${points.map(([x, y]) => `${f(px(x))},${f(py(y))}`).join(' ')}"/>`;
  svg += `<path d="M${left} ${top}V${height - bottom}H${width - right}" fill="none" stroke="#1f1f1f"/>`;
  for (const t of niceTicks(x0, x1)) svg += `<path d="M${f(px(t))} ${height - bottom}v5" stroke="#1f1f1f"/><text x="${f(px(t))}" y="${height - bottom + 20}" text-anchor="middle">${show(t)}</text>`;
  for (const t of niceTicks(y0, y1)) svg += `<path d="M${left} ${f(py(t))}h-5" stroke="#1f1f1f"/><text x="${left - 9}" y="${f(py(t) + 5)}" text-anchor="end">${show(t)}</text>`;
  svg += `<text x="${(left + width - right) / 2}" y="${height - 12}" text-anchor="middle" font-size="16">${escape(xLabel)}</text><text transform="translate(18 ${(top + height - bottom) / 2}) rotate(-90)" text-anchor="middle" font-size="16">${escape(yLabel)}</text></svg>`;
  return {svg, frameAt: fraction => x0 + (fraction * width - left) / (width - left - right) * (x1 - x0)};
}

export function toCsv(header, rows) {
  const cell = value => /[",\n]/.test(String(value)) ? `"${String(value).replaceAll('"', '""')}"` : String(value);
  return [header, ...rows].map(row => row.map(cell).join(',')).join('\n') + '\n';
}

// Color scales. Viridis and a blue–white–red scale, sampled and interpolated.
export const colorScales = {
  viridis: ['#440154', '#482878', '#3e4989', '#31688e', '#26828e', '#1f9e89', '#35b779', '#6ece58', '#b5de2b', '#fde725'],
  coolwarm: ['#3b4cc0', '#6788ee', '#9abbff', '#c9d7f0', '#f2f2f2', '#f7c5aa', '#ef8a62', '#d6604d', '#b40426'],
};
export function scaleColor(name, fraction) {
  const stops = colorScales[name] || colorScales.viridis, at = Math.max(0, Math.min(1, Number.isFinite(fraction) ? fraction : 0)) * (stops.length - 1);
  const i = Math.min(stops.length - 2, Math.floor(at)), t = at - i;
  const channel = (hex, k) => parseInt(hex.slice(1 + 2 * k, 3 + 2 * k), 16);
  return `#${[0, 1, 2].map(k => Math.round(channel(stops[i], k) * (1 - t) + channel(stops[i + 1], k) * t).toString(16).padStart(2, '0')).join('')}`;
}
const categories = ['#4477aa', '#ee6677', '#228833', '#ccbb44', '#66ccee', '#aa3377', '#ee7733', '#44bb99', '#bb5566', '#7777cc', '#999933', '#777777'];
export const categoryColor = number => categories[((Math.round(number) - 1) % categories.length + categories.length) % categories.length];
