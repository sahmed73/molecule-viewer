// Cell vectors are the columns of an upper-triangular LAMMPS restricted cell.
export function cellFromBounds(bounds, tilt = [0, 0, 0]) {
  const [xy, xz, yz] = tilt;
  const [lx, ly, lz] = ['x', 'y', 'z'].map(axis => bounds[axis][1] - bounds[axis][0]);
  if (![lx, ly, lz, xy, xz, yz].every(Number.isFinite) || Math.min(lx, ly, lz) <= 0) throw new Error('Invalid simulation cell.');
  return {origin: [bounds.x[0], bounds.y[0], bounds.z[0]], vectors: [[lx, 0, 0], [xy, ly, 0], [xz, yz, lz]]};
}

export function cartesian(cell, fractional) {
  return cell.origin.map((origin, i) => origin + cell.vectors.reduce((sum, v, j) => sum + v[i] * fractional[j], 0));
}

export function fractional(cell, position) {
  const [a, b, c] = cell.vectors;
  if (![cell.origin, a, b, c, position].every(v => Array.isArray(v) && v.length === 3 && v.every(Number.isFinite))) throw new Error('Invalid simulation cell.');
  const p = position.map((x, i) => x - cell.origin[i]);
  const cross = (u, v) => [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
  const dot = (u, v) => u.reduce((s, x, i) => s + x * v[i], 0);
  const det = dot(a, cross(b, c));
  if (!Number.isFinite(det) || det < 1e-12) throw new Error('Invalid or left-handed simulation cell.');
  return [dot(p, cross(b, c)), dot(p, cross(c, a)), dot(p, cross(a, b))].map(x => x / det);
}

export function wrapPosition(cell, position) {
  return cartesian(cell, fractional(cell, position).map((x, i) => cell.periodic?.[i] === false ? x : x - Math.floor(x)));
}

export function measure(points) {
  if (points.length < 2 || points.length > 4) throw new Error('Select two, three, or four atoms.');
  const sub = (a, b) => a.map((v, i) => v - b[i]);
  const dot = (a, b) => a.reduce((sum, x, i) => sum + x * b[i], 0);
  const cross = (a, b) => [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]];
  const unit = v => { const n = Math.hypot(...v); if (n < 1e-12) throw new Error('Measurement is undefined for coincident or collinear atoms.'); return v.map(x => x / n); };
  if (points.length === 2) return Math.hypot(...sub(points[0], points[1]));
  const a = sub(points[0], points[1]), b = sub(points[2], points[1]);
  if (points.length === 3) return Math.acos(Math.max(-1, Math.min(1, dot(unit(a), unit(b))))) * 180 / Math.PI;
  const axis = unit(b), c = sub(points[3], points[2]);
  const v = sub(a, axis.map(x => x * dot(a, axis)));
  const w = sub(c, axis.map(x => x * dot(c, axis)));
  const vu = unit(v), wu = unit(w);
  return Math.atan2(dot(cross(axis, vu), wu), dot(vu, wu)) * 180 / Math.PI;
}

// Index byte offsets so large local dumps can be read one frame at a time.
export async function indexDump(file, progress = () => {}, chunkSize = 8 * 1024 * 1024) {
  const marker = new TextEncoder().encode('ITEM: TIMESTEP');
  const offsets = []; let tail = new Uint8Array(0);
  for (let start = 0; start < file.size; start += chunkSize) {
    const chunk = new Uint8Array(await file.slice(start, start + chunkSize).arrayBuffer());
    const bytes = new Uint8Array(tail.length + chunk.length); bytes.set(tail); bytes.set(chunk, tail.length);
    const base = start - tail.length;
    for (let i = bytes.indexOf(marker[0]); i >= 0; i = bytes.indexOf(marker[0], i + 1)) {
      const offset = base + i;
      if (offset <= (offsets.at(-1) ?? -1) || (offset !== 0 && (i === 0 || bytes[i-1] !== 10))) continue;
      if (i + marker.length >= bytes.length) continue;
      if (marker.every((value, j) => bytes[i+j] === value) && (bytes[i+marker.length] === 10 || bytes[i+marker.length] === 13)) offsets.push(offset);
    }
    tail = bytes.slice(-Math.min(bytes.length, marker.length + 1));
    progress(Math.min(start + chunk.length, file.size), file.size);
  }
  if (!offsets.length) throw new Error('No LAMMPS dump frames found.');
  return offsets;
}

export async function readDumpFrame(file, offsets, index) {
  if (!Number.isInteger(index) || index < 0 || index >= offsets.length) throw new Error('Invalid trajectory frame.');
  const start = offsets[index], end = offsets[index + 1] ?? file.size;
  // shortcut: bound a single frame's text allocation; use a streaming row parser for larger individual frames.
  if (end - start > 100000000) throw new Error('A single dump frame exceeds the 100 MB frame limit.');
  const frames = parseDump(await file.slice(start, end).text());
  if (frames.length !== 1) throw new Error('Invalid dump frame.');
  return frames[0];
}

export function parseDump(text) {
  const lines = text.trim().split(/\r?\n/); let i = 0; const frames = [];
  const next = () => { if (i >= lines.length) throw new Error('Incomplete LAMMPS dump.'); return lines[i++].trim(); };
  const expect = prefix => { const value = next(); if (!value.startsWith(prefix)) throw new Error(`Expected ${prefix} in LAMMPS dump.`); return value; };
  const number = value => { const n = Number(value); if (value === undefined || !Number.isFinite(n)) throw new Error('Invalid number in LAMMPS dump.'); return n; };
  let reference = null;
  while (i < lines.length) {
    expect('ITEM: TIMESTEP'); const timestep = number(next());
    expect('ITEM: NUMBER OF ATOMS'); const count = number(next());
    if (!Number.isSafeInteger(count) || count < 1 || count > 20000) throw new Error('Dump frames must contain 1–20,000 atoms.');
    const header = expect('ITEM: BOX BOUNDS');
    const general = header.includes('abc origin');
    const rows = [next(), next(), next()].map(row => row.split(/\s+/).map(number));
    const tilted = /\bxy\b/.test(header);
    if (rows.some(row => row.length < (general ? 4 : tilted ? 3 : 2))) throw new Error('Incomplete dump box bounds.');
    const [xy, xz, yz] = tilted ? rows.map(row => row[2]) : [0, 0, 0];
    const bounds = {x: [rows[0][0] - Math.min(0, xy, xz, xy+xz), rows[0][1] - Math.max(0, xy, xz, xy+xz)], y: [rows[1][0] - Math.min(0, yz), rows[1][1] - Math.max(0, yz)], z: rows[2].slice(0, 2)};
    const cell = general ? {vectors: rows.map(row => row.slice(0,3)), origin: rows.map(row => row[3])} : cellFromBounds(bounds, [xy, xz, yz]);
    fractional(cell, cell.origin);
    const boundary = header.split(/\s+/).filter(word => /^[pfsm]{2}$/.test(word));
    if (boundary.length !== 3) throw new Error('Dump must specify three boundary flags.');
    cell.periodic = boundary.map(value => value === 'pp');
    const columns = expect('ITEM: ATOMS ').slice(12).trim().split(/\s+/);
    const at = name => columns.indexOf(name);
    if (at('id') < 0 || at('type') < 0) throw new Error('Dump must include atom id and type.');
    const coords = [['xu','yu','zu'], ['x','y','z'], ['xsu','ysu','zsu'], ['xs','ys','zs']].find(names => names.every(name => at(name) >= 0));
    if (!coords) throw new Error('Dump must include x/y/z, xu/yu/zu, xs/ys/zs, or xsu/ysu/zsu.');
    const scaled = coords[0].startsWith('xs');
    const unwrapped = coords[0] === 'xu' || coords[0] === 'xsu';
    const hasImages = ['ix','iy','iz'].every(name => at(name) >= 0);
    const atoms = [];
    for (let j = 0; j < count; j++) {
      const row = next().split(/\s+/); if (row.length < columns.length) throw new Error('Incomplete atom row in dump.');
      const id = number(row[at('id')]), type = number(row[at('type')]);
      if (!Number.isSafeInteger(id) || id < 1 || !Number.isSafeInteger(type) || type < 1) throw new Error('Invalid atom ID or type in dump.');
      const values = coords.map(name => number(row[at(name)]));
      const position = scaled ? cartesian(cell, values) : values;
      const images = hasImages ? ['ix','iy','iz'].map(name => number(row[at(name)])) : null;
      if (images && images.some(n => !Number.isSafeInteger(n))) throw new Error('Invalid dump image flags.');
      const absolute = unwrapped ? position : images ? position.map((v, k) => v + cell.vectors.reduce((s, vector, n) => s + vector[k] * images[n], 0)) : null;
      atoms.push({id, type, wrapped: unwrapped ? wrapPosition(cell, position) : position, unwrapped: absolute});
    }
    atoms.sort((a,b) => a.id-b.id);
    if (new Set(atoms.map(a => a.id)).size !== count) throw new Error('Duplicate atom IDs in dump frame.');
    const signature = atoms.map(a => `${a.id}:${a.type}`).join(',');
    if (reference !== null && reference !== signature) throw new Error('Atom IDs and types must match across dump frames.');
    reference = signature;
    frames.push({timestep, cell, atoms});
    if (frames.length > 1000 || frames.length * count > 1000000) throw new Error('Dump is too large: maximum 1,000 frames and 1 million atom positions.');
    while (i < lines.length && !lines[i].trim()) i++;
  }
  if (!frames.length) throw new Error('No frames found in dump.');
  return frames;
}
