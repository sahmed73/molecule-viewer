// Radial distribution functions, mean squared displacement, tick values, CSV, and color scales.
import {cellVolume, cellWidths, minimumImage, neighborPairs} from './molecule-bonds.mjs?v=2';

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
