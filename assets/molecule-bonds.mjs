// Bonds from distances, periodic neighbor search, and bond changes along a trajectory.
import {cartesian, fractional} from './molecule-analysis.mjs?v=7';

// Covalent radii in Å (Cordero et al., Dalton Trans. 2008, 2832; single-bond values).
export const covalentRadius = {
  H: .31, He: .28, Li: 1.28, Be: .96, B: .84, C: .76, N: .71, O: .66, F: .57, Ne: .58, Na: 1.66, Mg: 1.41, Al: 1.21, Si: 1.11,
  P: 1.07, S: 1.05, Cl: 1.02, Ar: 1.06, K: 2.03, Ca: 1.76, Sc: 1.70, Ti: 1.60, V: 1.53, Cr: 1.39, Mn: 1.39, Fe: 1.32, Co: 1.26,
  Ni: 1.24, Cu: 1.32, Zn: 1.22, Ga: 1.22, Ge: 1.20, As: 1.19, Se: 1.20, Br: 1.20, Kr: 1.16, Rb: 2.20, Sr: 1.95, Y: 1.90, Zr: 1.75,
  Nb: 1.64, Mo: 1.54, Tc: 1.47, Ru: 1.46, Rh: 1.42, Pd: 1.39, Ag: 1.45, Cd: 1.44, In: 1.42, Sn: 1.39, Sb: 1.39, Te: 1.38, I: 1.39,
  Xe: 1.40, Cs: 2.44, Ba: 2.15, La: 2.07, Ce: 2.04, Pr: 2.03, Nd: 2.01, Sm: 1.98, Eu: 1.98, Gd: 1.96, Tb: 1.94, Dy: 1.92, Ho: 1.92,
  Er: 1.89, Tm: 1.90, Yb: 1.87, Lu: 1.87, Hf: 1.75, Ta: 1.70, W: 1.62, Re: 1.51, Os: 1.44, Ir: 1.41, Pt: 1.36, Au: 1.36, Hg: 1.32,
  Tl: 1.45, Pb: 1.46, Bi: 1.48, U: 1.96,
};

const cross = (u, v) => [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
const dot = (u, v) => u[0] * v[0] + u[1] * v[1] + u[2] * v[2];

export function cellVolume(cell) { return dot(cell.vectors[0], cross(cell.vectors[1], cell.vectors[2])); }

// Perpendicular distance between opposite faces, along each cell direction.
export function cellWidths(cell) {
  const [a, b, c] = cell.vectors, volume = cellVolume(cell);
  return [cross(b, c), cross(c, a), cross(a, b)].map(normal => volume / Math.hypot(...normal));
}

// Shortest periodic image of the vector d. A tilted cell also needs the neighboring images checked.
export function minimumImage(cell, d) {
  if (!cell) return d;
  const periodic = cell.periodic || [true, true, true];
  const f = fractional({...cell, origin: [0, 0, 0]}, d);
  const base = f.map((x, i) => periodic[i] ? x - Math.round(x) : x);
  const zero = {origin: [0, 0, 0], vectors: cell.vectors};
  const [a, b, c] = cell.vectors;
  if (!a[1] && !a[2] && !b[0] && !b[2] && !c[0] && !c[1]) return cartesian(zero, base);
  let best = null, bestLength = Infinity;
  const range = i => periodic[i] ? [-1, 0, 1] : [0];
  for (const i of range(0)) for (const j of range(1)) for (const k of range(2)) {
    const v = cartesian(zero, [base[0] + i, base[1] + j, base[2] + k]), length = dot(v, v);
    if (length < bestLength - 1e-12) { best = v; bestLength = length; }
  }
  return best;
}

// Moves each point to the image nearest the one before it, so distances, angles, and dihedrals cross the box edge correctly.
export function unwrapChain(cell, points) {
  if (!cell || !points.length) return points;
  const result = [points[0]];
  for (let i = 1; i < points.length; i++) {
    const previous = result[i - 1];
    result.push(minimumImage(cell, points[i].map((x, k) => x - previous[k])).map((x, k) => x + previous[k]));
  }
  return result;
}

// Calls visit(i, j, distance) once for every pair closer than cutoff, using the shortest periodic image.
export function neighborPairs(positions, cell, cutoff, visit) {
  const n = positions.length;
  if (!n || !(cutoff > 0)) return;
  const periodic = cell ? cell.periodic || [true, true, true] : [false, false, false];
  const [pa, pb, pc] = periodic, limitSquared = cutoff * cutoff;
  const widths = cell ? cellWidths(cell) : [1, 1, 1];
  // Coordinates along the cell vectors (or x, y, z without a cell), in flat arrays for speed.
  const u = new Float64Array(n), v = new Float64Array(n), w = new Float64Array(n);
  positions.forEach((p, i) => { [u[i], v[i], w[i]] = cell ? fractional(cell, p) : p; });
  const [[ax, ay, az], [bx, by, bz], [cx, cy, cz]] = cell ? cell.vectors : [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
  // A vector shorter than half of every box width has all fractional parts below 1/2, so rounding alone
  // finds it. Longer cutoffs in small boxes need the full image search.
  const roundingIsEnough = periodic.every((p, k) => !p || cutoff <= widths[k] / 2);
  const test = (i, j) => {
    let squared;
    if (roundingIsEnough) {
      let f = u[j] - u[i], g = v[j] - v[i], h = w[j] - w[i];
      if (pa) f -= Math.round(f);
      if (pb) g -= Math.round(g);
      if (pc) h -= Math.round(h);
      const x = f * ax + g * bx + h * cx, y = f * ay + g * by + h * cy, z = f * az + g * bz + h * cz;
      squared = x * x + y * y + z * z;
    } else {
      const p = positions[i], q = positions[j], d = minimumImage(cell, [q[0] - p[0], q[1] - p[1], q[2] - p[2]]);
      squared = dot(d, d);
    }
    if (squared < limitSquared) visit(i, j, Math.sqrt(squared));
  };
  const lows = [0, 0, 0], spans = [1, 1, 1];
  [u, v, w].forEach((values, k) => {
    if (periodic[k]) return;
    let low = Infinity, high = -Infinity;
    for (const x of values) { if (x < low) low = x; if (x > high) high = x; }
    lows[k] = low; spans[k] = Math.max(high - low, 1e-9) * (1 + 1e-9);
  });
  // No finer than the atoms need, so sparse structures do not allocate huge grids.
  const finest = Math.max(3, Math.ceil(Math.cbrt(n * 2)));
  const counts = spans.map((span, k) => Math.min(finest, Math.max(1, Math.floor(widths[k] * span / cutoff))));
  // A periodic direction needs three bins before the neighbors on both sides are distinct.
  if (counts.some((count, k) => periodic[k] && count < 3)) {
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) test(i, j);
    return;
  }
  const [nx, ny, nz] = counts;
  const head = new Int32Array(nx * ny * nz).fill(-1), next = new Int32Array(n), bins = new Int32Array(n * 3);
  for (let i = 0; i < n; i++) {
    [u[i], v[i], w[i]].forEach((value, k) => {
      let x = (value - lows[k]) / spans[k];
      if (periodic[k]) x -= Math.floor(x);
      bins[3 * i + k] = Math.min(counts[k] - 1, Math.max(0, Math.floor(x * counts[k])));
    });
    const bin = bins[3 * i] + nx * (bins[3 * i + 1] + ny * bins[3 * i + 2]);
    next[i] = head[bin]; head[bin] = i;
  }
  const step = (at, count, wraps) => at >= 0 && at < count ? at : wraps ? (at + count) % count : -1;
  for (let i = 0; i < n; i++) for (let dx = -1; dx <= 1; dx++) {
    const x = step(bins[3 * i] + dx, nx, pa); if (x < 0) continue;
    for (let dy = -1; dy <= 1; dy++) {
      const y = step(bins[3 * i + 1] + dy, ny, pb); if (y < 0) continue;
      for (let dz = -1; dz <= 1; dz++) {
        const z = step(bins[3 * i + 2] + dz, nz, pc); if (z < 0) continue;
        for (let j = head[x + nx * (y + ny * z)]; j >= 0; j = next[j]) if (j > i) test(i, j);
      }
    }
  }
}

const nonmetals = new Set('H He B C N O F Ne Si P S Cl Ar Ge As Se Br Kr Sb Te I Xe X'.split(' '));
const radiusOf = elem => covalentRadius[elem] ?? 0.77;

// Two atoms count as bonded when they are closer than the sum of their covalent radii plus a tolerance in Å.
// Metal–metal contacts are left out when other elements are present; in oxides and sulfides they are neighbors, not bonds.
export function guessBonds(elements, positions, cell, tolerance = 0.4) {
  const radii = elements.map(radiusOf), metal = elements.map(elem => !nonmetals.has(elem)), mixed = metal.includes(false);
  let largest = 0;
  for (const radius of radii) largest = Math.max(largest, radius);
  const pairs = [];
  neighborPairs(positions, cell, 2 * largest + tolerance, (i, j, d) => {
    if (d > 0.35 && d < radii[i] + radii[j] + tolerance && !(mixed && metal[i] && metal[j])) pairs.push([i, j]);
  });
  return pairs;
}

// Joins molecules that the periodic box cuts, by walking along the bonds.
export function wholeMolecules(positions, pairs, cell) {
  if (!cell) return positions;
  const near = positions.map(() => []);
  for (const [i, j] of pairs) { near[i].push(j); near[j].push(i); }
  const result = positions.map(p => [...p]), seen = new Uint8Array(positions.length);
  for (let start = 0; start < positions.length; start++) {
    if (seen[start]) continue;
    seen[start] = 1;
    const queue = [start];
    for (let head = 0; head < queue.length; head++) {
      const i = queue[head], p = result[i];
      for (const j of near[i]) {
        if (seen[j]) continue;
        seen[j] = 1;
        const d = minimumImage(cell, positions[j].map((x, k) => x - p[k]));
        result[j] = [p[0] + d[0], p[1] + d[1], p[2] + d[2]];
        queue.push(j);
      }
    }
  }
  return result;
}

// Number of each atom's connected molecule, from 1 in order of first appearance.
export function fragments(count, pairs) {
  const parent = Int32Array.from({length: count}, (_, i) => i);
  const root = i => { while (parent[i] !== i) i = parent[i] = parent[parent[i]]; return i; };
  for (const [i, j] of pairs) parent[root(i)] = root(j);
  const names = new Map();
  return Array.from({length: count}, (_, i) => { const r = root(i); if (!names.has(r)) names.set(r, names.size + 1); return names.get(r); });
}

export const pairKey = (i, j) => i < j ? `${i}-${j}` : `${j}-${i}`;
export const keyPair = key => key.split('-').map(Number);

// Follows bonds frame by frame. A change counts only after it has lasted `persist` frames, so vibrations are not reported as reactions.
export function createBondTracker(persist = 3) {
  let confirmed = null, frame = -1;
  const pending = new Map(), events = [];
  return {
    events,
    add(keys, info = {}) {
      frame++;
      if (!confirmed) { confirmed = new Set(keys); return; }
      for (const [key, start] of pending) if (keys.has(key) === confirmed.has(key)) pending.delete(key);
      const check = (key, type) => {
        if (!pending.has(key)) pending.set(key, {frame, info});
        const start = pending.get(key);
        if (frame - start.frame + 1 < persist) return;
        pending.delete(key);
        if (type === 'formed') confirmed.add(key); else confirmed.delete(key);
        const [i, j] = keyPair(key);
        events.push({type, i, j, frame: start.info.frame ?? start.frame, timestep: start.info.timestep});
      };
      for (const key of keys) if (!confirmed.has(key)) check(key, 'formed');
      for (const key of [...confirmed]) if (!keys.has(key)) check(key, 'broken');
      events.sort((a, b) => a.frame - b.frame);
    },
  };
}

// LAMMPS bond files: `fix reaxff/bonds` output, or `dump local` with two atom-ID columns.
// Returns Map(timestep → [[id, id], …]).
export function parseBondFile(text) {
  const steps = new Map();
  if (/^ITEM: TIMESTEP/m.test(text)) {
    const lines = text.split(/\r?\n/);
    for (let i = 0; i < lines.length; i++) {
      if (!lines[i].startsWith('ITEM: TIMESTEP')) continue;
      const step = Number(lines[++i]);
      while (i < lines.length && !lines[i].startsWith('ITEM: ENTRIES')) { if (lines[i].startsWith('ITEM: ATOMS')) throw new Error('This is an atom dump. Choose a bond file here.'); i++; }
      if (i >= lines.length) break;
      const columns = lines[i].slice(13).trim().split(/\s+/);
      const named = columns.map((name, k) => /batom\d|atom\d|id\d/i.test(name) ? k : -1).filter(k => k >= 0);
      // Without names, `compute property/local btype batom1 batom2` gives c_1[1] c_1[2] c_1[3]; the last two are the atoms.
      const local = columns.map((name, k) => /^c_/.test(name) ? k : -1).filter(k => k >= 0);
      const [first, second] = named.length >= 2 ? named : local.length === 2 ? local : local.length === 3 ? local.slice(1) : columns.length === 2 ? [0, 1] : [];
      if (second === undefined) throw new Error('Could not find the two atom-ID columns. Name them batom1 and batom2 in the dump.');
      const pairs = [];
      while (i + 1 < lines.length && !lines[i + 1].startsWith('ITEM:')) {
        const row = lines[++i].trim().split(/\s+/);
        const a = Number(row[first]), b = Number(row[second]);
        if (row.length < columns.length) continue;
        if (!Number.isSafeInteger(a) || !Number.isSafeInteger(b)) throw new Error('Atom IDs in the bond file must be whole numbers.');
        pairs.push([a, b]);
      }
      steps.set(step, pairs);
    }
  } else {
    let current = null, seen = null;
    for (const line of text.split(/\r?\n/)) {
      const step = line.match(/^#\s*Timestep\s+(\d+)/i);
      if (step) { current = []; seen = new Set(); steps.set(Number(step[1]), current); continue; }
      if (!current || !line.trim() || line.trim().startsWith('#')) continue;
      const row = line.trim().split(/\s+/).map(Number), id = row[0], count = row[2];
      if (!Number.isSafeInteger(id) || !Number.isSafeInteger(count) || count < 0 || row.length < 3 + count) throw new Error('Invalid row in the bond file.');
      // Row: id type nb id_1…id_nb mol bo_1…bo_nb abo nlp q
      for (let k = 0; k < count; k++) {
        const other = row[3 + k], order = row[4 + count + k], key = pairKey(id, other);
        if (!seen.has(key)) { seen.add(key); current.push(Number.isFinite(order) ? [id, other, order] : [id, other]); }
      }
    }
  }
  if (!steps.size) throw new Error('No bond frames found. Use fix reaxff/bonds output or a dump local file with batom1 and batom2.');
  return steps;
}

// Finds every step of a bond file without holding the file in memory. Returns {step, start, end} sorted by step; if a
// restarted run wrote a step twice, the later one counts.
export async function indexBondFile(file, progress = () => {}, chunkSize = 8 * 1024 * 1024) {
  const found = [], decoder = new TextDecoder('latin1');
  let tail = new Uint8Array(0), waiting = null;
  for (let start = 0; start < file.size; start += chunkSize) {
    const chunk = new Uint8Array(await file.slice(start, start + chunkSize).arrayBuffer());
    const bytes = new Uint8Array(tail.length + chunk.length); bytes.set(tail); bytes.set(chunk, tail.length);
    const base = start - tail.length, last = start + chunkSize >= file.size;
    const complete = last ? bytes.length : bytes.lastIndexOf(10) + 1;
    // Only lines that begin with # or I can start a step.
    for (const first of [35, 73]) {
      for (let i = bytes.indexOf(first); i >= 0 && i < complete; i = bytes.indexOf(first, i + 1)) {
        if (i > 0 && bytes[i - 1] !== 10) continue;
        const line = decoder.decode(bytes.subarray(i, Math.min(i + 80, complete)));
        const match = first === 35 ? line.match(/^#\s*Timestep\s+(\d+)/i) : line.match(/^ITEM: TIMESTEP\s*?\r?\n\s*(\d+)/);
        if (match) found.push({step: Number(match[1]), start: base + i});
        // The step number of a dump is on the next line, which may be in the next chunk.
        else if (first === 73 && /^ITEM: TIMESTEP\s*$/.test(line)) waiting = base + i;
      }
    }
    tail = bytes.slice(waiting === null ? complete : waiting - base); waiting = null;
    progress(Math.min(start + chunk.length, file.size), file.size);
  }
  if (!found.length) throw new Error('No bond frames found. Use fix reaxff/bonds output or a dump local file with batom1 and batom2.');
  found.sort((a, b) => a.start - b.start);
  const steps = new Map();
  found.forEach((frame, k) => steps.set(frame.step, {...frame, end: found[k + 1]?.start ?? file.size}));
  return [...steps.values()].sort((a, b) => a.step - b.step);
}

export async function readBondFrame(file, frame) {
  if (frame.end - frame.start > 100000000) throw new Error('A single step of the bond file exceeds 100 MB.');
  return parseBondFile(await file.slice(frame.start, frame.end).text()).get(frame.step);
}

// Which bond step belongs to a trajectory step. Bonds are often written less often than positions, so the latest
// earlier step is used, but never one that is older than the usual spacing. Returns an index, or -1.
export function bondStepFor(frames, step) {
  let low = 0, high = frames.length - 1, at = -1;
  while (low <= high) { const mid = (low + high) >> 1; if (frames[mid].step <= step) { at = mid; low = mid + 1; } else high = mid - 1; }
  if (at < 0 || frames[at].step === step) return at;
  if (at < frames.length - 1) return at;
  return frames.length > 1 && step - frames[at].step < frames[at].step - frames[at - 1].step ? at : -1;
}
