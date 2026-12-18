// Cartoon ball-and-stick drawings: the connectivity comes straight from the loaded structure,
// and only the positions are redrawn, as a clean 2D layout (RDKit) or a projection of the 3D view.
// Everything here is plain functions so it can be tested without a browser.

export const RDKIT_JS = 'https://cdn.jsdelivr.net/npm/@rdkit/rdkit@2026.9.3/dist/';
export const RDKIT_LAYOUT_LIMIT = 999;

// Covalent radii in Å (Cordero et al., 2008), used only to size the balls relative to carbon.
const covalent = {
  H: 0.31, He: 0.28, Li: 1.28, Be: 0.96, B: 0.84, C: 0.76, N: 0.71, O: 0.66, F: 0.57, Ne: 0.58,
  Na: 1.66, Mg: 1.41, Al: 1.21, Si: 1.11, P: 1.07, S: 1.05, Cl: 1.02, Ar: 1.06, K: 2.03, Ca: 1.76,
  Sc: 1.7, Ti: 1.6, V: 1.53, Cr: 1.39, Mn: 1.39, Fe: 1.32, Co: 1.26, Ni: 1.24, Cu: 1.32, Zn: 1.22,
  Ga: 1.22, Ge: 1.2, As: 1.19, Se: 1.2, Br: 1.2, Kr: 1.16, Rb: 2.2, Sr: 1.95, Y: 1.9, Zr: 1.75,
  Nb: 1.64, Mo: 1.54, Tc: 1.47, Ru: 1.46, Rh: 1.42, Pd: 1.39, Ag: 1.45, Cd: 1.44, In: 1.42, Sn: 1.39,
  Sb: 1.39, Te: 1.38, I: 1.39, Xe: 1.4, Cs: 2.44, Ba: 2.15, La: 2.07, Ce: 2.04, Gd: 1.96, Hf: 1.75,
  Ta: 1.7, W: 1.62, Re: 1.51, Os: 1.44, Ir: 1.41, Pt: 1.36, Au: 1.36, Hg: 1.32, Tl: 1.45, Pb: 1.46,
  Bi: 1.48, U: 1.96,
};
const symbol = elem => { const text = String(elem || ''); return text.charAt(0).toUpperCase() + text.slice(1).toLowerCase(); };

export function ballScale(elem) {
  const radius = covalent[symbol(elem)] ?? 1.3;
  return Math.min(1.6, Math.max(0.55, (radius / 0.76) ** 0.55));
}

// Bonds as unique pairs [i, j, order] from 3Dmol-style atoms (atom.bonds holds indices into the list).
export function bondList(atoms) {
  const bonds = [];
  atoms.forEach((atom, i) => (atom.bonds || []).forEach((j, k) => {
    if (j > i && j < atoms.length) bonds.push([i, j, Number(atom.bondOrder?.[k]) || 1]);
  }));
  return bonds;
}

function neighbours(count, bonds) {
  const list = Array.from({length: count}, () => []);
  for (const [i, j] of bonds) { list[i].push(j); list[j].push(i); }
  return list;
}

// Hydrogens with a single heavy neighbour are placed around it after the layout; every other atom is laid out.
export function splitHydrogens(atoms, bonds) {
  const near = neighbours(atoms.length, bonds);
  const isH = atoms.map(atom => symbol(atom.elem) === 'H');
  const parent = atoms.map((atom, i) => isH[i] && near[i].length === 1 && !isH[near[i][0]] ? near[i][0] : -1);
  return {near, parent, core: atoms.map((_, i) => i).filter(i => parent[i] < 0)};
}

// Cages and dense ring systems cannot be drawn flat without crossings; they read better as a projection.
export function preferProjection(atoms, bonds) {
  const {core} = splitHydrogens(atoms, bonds);
  if (core.length > RDKIT_LAYOUT_LIMIT) return true;
  const inCore = new Set(core);
  const coreBonds = bonds.filter(([i, j]) => inCore.has(i) && inCore.has(j)).length;
  const parentOf = new Map(core.map(i => [i, i]));
  const find = i => { while (parentOf.get(i) !== i) { parentOf.set(i, parentOf.get(parentOf.get(i))); i = parentOf.get(i); } return i; };
  for (const [i, j] of bonds) if (inCore.has(i) && inCore.has(j)) parentOf.set(find(i), find(j));
  const pieces = new Set(core.map(find)).size;
  const rings = coreBonds - core.length + pieces;
  return rings >= 6 && rings / core.length > 0.25;
}

const median = values => { const sorted = [...values].sort((a, b) => a - b); return sorted.length ? sorted[Math.floor(sorted.length / 2)] : NaN; };

// V2000 molblock of the laid-out atoms only, so RDKit computes 2D coordinates for exactly this graph.
export function layoutMolblock(atoms, bonds, core, knownElement = () => true) {
  const index = new Map(core.map((atom, i) => [atom, i + 1]));
  const coreBonds = bonds.filter(([i, j]) => index.has(i) && index.has(j));
  const pad = (value, width) => String(value).padStart(width);
  const lines = ['cartoon', '  molecule-viewer', '', `${pad(core.length, 3)}${pad(coreBonds.length, 3)}  0  0  0  0  0  0  0  0999 V2000`];
  for (const i of core) {
    const element = symbol(atoms[i].elem);
    lines.push(`${'0.0000'.padStart(10)}${'0.0000'.padStart(10)}${'0.0000'.padStart(10)} ${(knownElement(element) ? element : 'C').padEnd(3)} 0  0  0  0  0  0  0  0  0  0  0  0`);
  }
  for (const [i, j, order] of coreBonds) lines.push(`${pad(index.get(i), 3)}${pad(index.get(j), 3)}${pad(Math.min(3, Math.max(1, Math.round(order))), 3)}  0`);
  lines.push('M  END');
  return lines.join('\n');
}

export function molblockCoordinates(molblock) {
  const lines = molblock.split('\n');
  const count = Number(lines[3].slice(0, 3));
  return lines.slice(4, 4 + count).map(line => [Number(line.slice(0, 10)), Number(line.slice(10, 20))]);
}

// Places each hydrogen in the widest open angle around its parent. With depth, CH2 pairs splay in front of and
// behind the drawing plane, which gives the slightly 3D look of a hand-drawn model.
export function hydrogenDirections(neighbourAngles, count, totalDegree, depth) {
  if (!count) return [];
  const turn = 2 * Math.PI, deg = Math.PI / 180;
  if (!neighbourAngles.length) {
    if (count === 1) return [{angle: 0, z: 0}];
    if (count === 2) return [{angle: 90 * deg - 52 * deg, z: 0}, {angle: 90 * deg + 52 * deg, z: 0}];
    return Array.from({length: count}, (_, i) => ({angle: -90 * deg + i * turn / count + (count === 4 ? 45 * deg : 0), z: depth && count === 4 ? (i % 2 ? -0.5 : 0.5) : 0}));
  }
  const sorted = [...neighbourAngles].map(a => ((a % turn) + turn) % turn).sort((a, b) => a - b);
  const gaps = sorted.map((start, i) => ({start, width: i + 1 < sorted.length ? sorted[i + 1] - start : sorted[0] + turn - start, count: 0}));
  // All hydrogens share the widest gap when it has room for them (a CH2 in a chain keeps both on the outside);
  // otherwise each one goes to the gap with the most room per hydrogen.
  const room = gap => gap.width / (gap.count + 1);
  const widest = gaps.reduce((best, gap) => gap.width > best.width ? gap : best);
  if (widest.width / (count + 1) >= 55 * deg) widest.count = count;
  else for (let h = 0; h < count; h++) gaps.reduce((best, gap) => room(gap) > room(best) + 1e-6 || (Math.abs(room(gap) - room(best)) <= 1e-6 && gap.width > best.width) ? gap : best).count++;
  const result = [];
  for (const gap of gaps) {
    if (!gap.count) continue;
    const middle = gap.start + gap.width / 2;
    const space = gap.width / 2 - 28 * deg;
    if (depth && gap.count === 2 && totalDegree === 4 && space > 20 * deg) {
      const spread = Math.min(34 * deg, space);
      result.push({angle: middle - spread, z: 0.55}, {angle: middle + spread, z: -0.55});
    } else if (depth && gap.count === 3 && space > 40 * deg) {
      const spread = Math.min(62 * deg, space);
      result.push({angle: middle - spread, z: 0.35}, {angle: middle, z: 0}, {angle: middle + spread, z: -0.35});
    } else {
      for (let k = 0; k < gap.count; k++) result.push({angle: gap.start + gap.width * (k + 1) / (gap.count + 1), z: depth && gap.count > 1 && totalDegree === 4 ? (k % 2 ? -0.3 : 0.3) : 0});
    }
  }
  return result;
}

// Atoms on a ring (on a bond that is not a bridge of the graph), found with Tarjan's bridge search.
export function ringAtoms(near) {
  const order = new Array(near.length).fill(-1), low = new Array(near.length).fill(0), ring = new Array(near.length).fill(false);
  let time = 0;
  for (let root = 0; root < near.length; root++) {
    if (order[root] >= 0) continue;
    const stack = [[root, -1, 0]];
    order[root] = low[root] = time++;
    while (stack.length) {
      const top = stack[stack.length - 1], [atom, from] = top;
      if (top[2] < near[atom].length) {
        const next = near[atom][top[2]++];
        if (next === from) continue;
        if (order[next] < 0) { order[next] = low[next] = time++; stack.push([next, atom, 0]); }
        else low[atom] = Math.min(low[atom], order[next]);
      } else {
        stack.pop();
        if (from >= 0) {
          low[from] = Math.min(low[from], low[atom]);
          if (low[atom] <= order[from]) { ring[atom] = true; ring[from] = true; }
        }
      }
    }
  }
  return ring;
}

// Pushes atoms that overlap non-bonded atoms apart; hydrogens move around their parent, keeping bond length.
// Chain atoms give way a little when crowding persists; ring atoms stay put so rings keep their shape.
export function relaxOverlaps(points, radii, near, parent, hBond, iterations = 200) {
  const n = points.length;
  const ring = ringAtoms(near);
  const springs = [];
  near.forEach((list, i) => list.forEach(j => { if (j > i && parent[i] < 0 && parent[j] < 0) springs.push([i, j]); }));
  const cell = 1.2;
  for (let step = 0; step < iterations; step++) {
    const grid = new Map();
    points.forEach(([x, y], i) => { const key = `${Math.floor(x / cell)},${Math.floor(y / cell)}`; if (!grid.has(key)) grid.set(key, []); grid.get(key).push(i); });
    let moved = 0;
    const shift = points.map(() => [0, 0]);
    for (let i = 0; i < n; i++) {
      const [x, y] = points[i];
      const gx = Math.floor(x / cell), gy = Math.floor(y / cell);
      for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) for (const j of grid.get(`${gx + dx},${gy + dy}`) || []) {
        if (j <= i || near[i].includes(j)) continue;
        const ex = points[j][0] - x, ey = points[j][1] - y;
        const wanted = (radii[i] + radii[j]) * 1.2 + 0.05;
        let distance = Math.hypot(ex, ey);
        if (distance >= wanted) continue;
        // Atoms on the same spot separate in a fixed direction, so the result is repeatable.
        const ux = distance > 1e-6 ? ex / distance : Math.cos(i + j), uy = distance > 1e-6 ? ey / distance : Math.sin(i + j);
        distance = Math.max(distance, 1e-6);
        const push = (wanted - distance) / 2;
        const give = atom => parent[atom] >= 0 ? 1 : ring[atom] ? 0.02 : step < 40 ? 0.1 : 0.45;
        const wi = give(i), wj = give(j);
        shift[i][0] -= ux * push * wi; shift[i][1] -= uy * push * wi;
        shift[j][0] += ux * push * wj; shift[j][1] += uy * push * wj;
        moved++;
      }
    }
    if (!moved) break;
    points.forEach((point, i) => { point[0] += shift[i][0] * 0.6; point[1] += shift[i][1] * 0.6; });
    // Bonds between laid-out atoms spring back to one bond length, so moved atoms stay attached and to scale.
    for (let pass = 0; pass < 4; pass++) for (const [i, j] of springs) {
      const ex = points[j][0] - points[i][0], ey = points[j][1] - points[i][1];
      const length = Math.hypot(ex, ey) || 1e-6, error = (length - 1) / length;
      const wi = ring[i] ? 0.05 : 1, wj = ring[j] ? 0.05 : 1, share = 0.5 * error / Math.max(wi + wj, 1e-6);
      points[i][0] += ex * share * wi; points[i][1] += ey * share * wi;
      points[j][0] -= ex * share * wj; points[j][1] -= ey * share * wj;
    }
    points.forEach((point, i) => {
      if (parent[i] < 0) return;
      const [px, py] = points[parent[i]];
      const length = Math.hypot(point[0] - px, point[1] - py) || 1;
      point[0] = px + (point[0] - px) * hBond / length; point[1] = py + (point[1] - py) * hBond / length;
    });
  }
  return points;
}

// Turns a flat layout so its longest direction runs left to right, which suits a landscape page.
export function alignLongAxis(points) {
  if (points.length < 2) return points;
  const cx = points.reduce((sum, [x]) => sum + x, 0) / points.length, cy = points.reduce((sum, [, y]) => sum + y, 0) / points.length;
  let xx = 0, yy = 0, xy = 0;
  for (const [x, y] of points) { xx += (x - cx) ** 2; yy += (y - cy) ** 2; xy += (x - cx) * (y - cy); }
  const angle = 0.5 * Math.atan2(2 * xy, xx - yy);
  if (Math.abs(angle) < 0.03) return points;
  const cos = Math.cos(-angle), sin = Math.sin(-angle);
  return points.map(([x, y]) => [(x - cx) * cos - (y - cy) * sin, (x - cx) * sin + (y - cy) * cos]);
}

// Finishes a layout of the core atoms (positions in bond-length units, y pointing down) by adding hydrogens.
export function completeLayout(atoms, bonds, corePositions, {depth = true, hBond = 0.72} = {}) {
  const {near, parent, core} = splitHydrogens(atoms, bonds);
  const points = atoms.map(() => [0, 0]);
  const z = atoms.map(() => 0);
  core.forEach((atom, k) => { points[atom] = [...corePositions[k]]; });
  for (const atom of core) {
    const hydrogens = near[atom].filter(j => parent[j] === atom);
    if (!hydrogens.length) continue;
    const others = near[atom].filter(j => parent[j] !== atom);
    const angles = others.map(j => Math.atan2(points[j][1] - points[atom][1], points[j][0] - points[atom][0]));
    hydrogenDirections(angles, hydrogens.length, near[atom].length, depth).forEach((direction, k) => {
      points[hydrogens[k]] = [points[atom][0] + hBond * Math.cos(direction.angle), points[atom][1] + hBond * Math.sin(direction.angle)];
      z[hydrogens[k]] = direction.z;
    });
  }
  const radii = atoms.map(atom => 0.3 * ballScale(atom.elem));
  relaxOverlaps(points, radii, near, parent, hBond);
  return {points, z, depthScale: 1, method: 'rdkit'};
}

export function rotateByQuaternion([x, y, z], [qx, qy, qz, qw]) {
  const tx = 2 * (qy * z - qz * y), ty = 2 * (qz * x - qx * z), tz = 2 * (qx * y - qy * x);
  return [x + qw * tx + (qy * tz - qz * ty), y + qw * ty + (qz * tx - qx * tz), z + qw * tz + (qx * ty - qy * tx)];
}

// Projects the 3D coordinates as seen in the viewer (quaternion from 3Dmol's getView), scaled to bond-length units.
export function projectionLayout(atoms, bonds, quaternion = [0, 0, 0, 1]) {
  const center = [0, 1, 2].map(axis => atoms.reduce((sum, atom) => sum + [atom.x, atom.y, atom.z][axis], 0) / atoms.length);
  const rotated = atoms.map(atom => rotateByQuaternion([atom.x - center[0], atom.y - center[1], atom.z - center[2]], quaternion));
  const heavy = bonds.filter(([i, j]) => symbol(atoms[i].elem) !== 'H' && symbol(atoms[j].elem) !== 'H');
  const lengths = (heavy.length ? heavy : bonds).map(([i, j]) => Math.hypot(atoms[i].x - atoms[j].x, atoms[i].y - atoms[j].y, atoms[i].z - atoms[j].z));
  const unit = median(lengths.filter(length => length > 0.3)) || 1.5;
  const points = rotated.map(([x, y]) => [x / unit, -y / unit]);
  const z = rotated.map(position => position[2] / unit);
  const half = Math.max(1, ...z.map(Math.abs));
  return {points, z, depthScale: half, method: 'projection'};
}

const hex = value => /^#[\da-f]{6}$/i.test(value) ? value.toLowerCase() : '#808080';
function mix(color, target, amount) {
  const a = parseInt(hex(color).slice(1), 16), b = parseInt(hex(target).slice(1), 16);
  const channel = shift => Math.round(((a >> shift) & 255) * (1 - amount) + ((b >> shift) & 255) * amount);
  return `#${[16, 8, 0].map(channel).map(value => value.toString(16).padStart(2, '0')).join('')}`;
}
export function luminance(color) {
  const value = parseInt(hex(color).slice(1), 16);
  return (0.2126 * ((value >> 16) & 255) + 0.7152 * ((value >> 8) & 255) + 0.0722 * (value & 255)) / 255;
}
const escape = text => String(text).replace(/[&<>"']/g, c => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'}[c]));
const f = value => Number(value.toFixed(3));

// Builds the SVG. Atoms are shaded spheres, bonds are shaded rods, and everything is drawn back to front.
export function cartoonSvg(atoms, bonds, layout, options = {}) {
  const {
    visible = () => true, color = atom => '#909090', atomSize = 1, bondRadius = 0.14, bondMode = 'split', bondColor = '#b0b0b0',
    bondOrders = true, outline = true, gloss = 0.7, rotation = 0, mirror = false, labels = null, selected = -1,
    background = null, width = null, perspective = true, padding = 0.55,
  } = options;
  const shown = atoms.map((atom, i) => visible(atom, i));
  const angle = rotation * Math.PI / 180, cos = Math.cos(angle), sin = Math.sin(angle);
  const points = layout.points.map(([x, y]) => { const mx = mirror ? -x : x; return [mx * cos - y * sin, mx * sin + y * cos]; });
  const depth = i => perspective ? Math.max(-1, Math.min(1, layout.z[i] / (layout.depthScale || 1))) : 0;
  const radius = atoms.map((atom, i) => 0.3 * atomSize * ballScale(atom.elem) * (1 + 0.16 * depth(i)));
  const rod = Math.max(0.01, bondRadius * 0.62);
  const ids = atoms.map((_, i) => i).filter(i => shown[i]);
  if (!ids.length) return {svg: '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1 1"></svg>', width: 1, height: 1, bonds: 0, atoms: 0};
  let [minX, minY, maxX, maxY] = [Infinity, Infinity, -Infinity, -Infinity];
  for (const i of ids) {
    minX = Math.min(minX, points[i][0] - radius[i]); maxX = Math.max(maxX, points[i][0] + radius[i]);
    minY = Math.min(minY, points[i][1] - radius[i]); maxY = Math.max(maxY, points[i][1] + radius[i]);
  }
  minX -= padding; minY -= padding; maxX += padding; maxY += padding;
  const boxWidth = maxX - minX, boxHeight = maxY - minY;

  const gradients = new Map();
  const gradient = (kind, base) => {
    const key = `${kind}-${hex(base).slice(1)}`;
    if (!gradients.has(key)) {
      const light = mix(base, '#ffffff', 0.78 * gloss), soft = mix(base, '#ffffff', 0.25 * gloss), dark = mix(base, '#000000', 0.45), edge = mix(base, '#000000', 0.6);
      gradients.set(key, kind === 'ball'
        ? `<radialGradient id="${key}" cx="0.5" cy="0.5" r="0.5" fx="0.34" fy="0.3"><stop offset="0" stop-color="${light}"/><stop offset="0.22" stop-color="${soft}"/><stop offset="0.62" stop-color="${hex(base)}"/><stop offset="1" stop-color="${dark}"/></radialGradient>`
        : `<linearGradient id="${key}" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="${edge}"/><stop offset="0.28" stop-color="${light}"/><stop offset="0.5" stop-color="${soft}"/><stop offset="0.8" stop-color="${hex(base)}"/><stop offset="1" stop-color="${edge}"/></linearGradient>`);
    }
    return key;
  };
  const stroke = (base, size) => outline ? ` stroke="${mix(base, '#000000', 0.55)}" stroke-width="${f(Math.max(0.012, size * 0.07))}"` : '';

  const items = [];
  let drawnBonds = 0;
  for (const [i, j, order] of bonds) {
    if (!shown[i] || !shown[j]) continue;
    drawnBonds++;
    const [x1, y1] = points[i], [x2, y2] = points[j];
    const length = Math.hypot(x2 - x1, y2 - y1);
    // A bond pointing straight at the viewer stays in the drawing; its rod is hidden behind the nearer ball.
    if (length < 1e-6) { items.push({depth: Math.min(layout.z[i], layout.z[j]) - 1e-3, order: 0, svg: `<g data-bond="${i}-${j}"></g>`}); continue; }
    const turn = Math.atan2(y2 - y1, x2 - x1) * 180 / Math.PI;
    const lines = bondOrders ? Math.min(3, Math.max(1, Math.round(order))) : 1;
    const width = lines === 1 ? rod : lines === 2 ? rod * 0.62 : rod * 0.5;
    const offsets = lines === 1 ? [0] : lines === 2 ? [-rod * 0.72, rod * 0.72] : [-rod * 1.05, 0, rod * 1.05];
    const split = Math.min(0.9, Math.max(0.1, 0.5 + (radius[i] - radius[j]) / (2 * length)));
    let body = '';
    for (const offset of offsets) {
      const top = f(offset - width), size = f(2 * width);
      if (bondMode === 'solid') body += `<rect x="0" y="${top}" width="${f(length)}" height="${size}" rx="${f(width)}" fill="url(#${gradient('rod', bondColor)})"${stroke(bondColor, width)}/>`;
      else {
        const ci = color(atoms[i], i), cj = color(atoms[j], j), cut = f(length * split);
        body += `<rect x="0" y="${top}" width="${f(cut + width * 0.02)}" height="${size}" fill="url(#${gradient('rod', ci)})"/>`;
        body += `<rect x="${cut}" y="${top}" width="${f(length - cut)}" height="${size}" fill="url(#${gradient('rod', cj)})"/>`;
        if (outline) body += `<rect x="0" y="${top}" width="${f(length)}" height="${size}" fill="none"${stroke(mix(ci, cj, 0.5), width)}/>`;
      }
    }
    items.push({depth: Math.min(layout.z[i], layout.z[j]) - 1e-3, order: 0, svg: `<g data-bond="${i}-${j}" transform="translate(${f(x1)} ${f(y1)}) rotate(${f(turn)})">${body}</g>`});
  }
  for (const i of ids) {
    const base = color(atoms[i], i);
    let svg = `<circle data-atom="${i}" cx="${f(points[i][0])}" cy="${f(points[i][1])}" r="${f(radius[i])}" fill="url(#${gradient('ball', base)})"${stroke(base, radius[i] * 0.45)}/>`;
    if (i === selected) svg += `<circle cx="${f(points[i][0])}" cy="${f(points[i][1])}" r="${f(radius[i] + 0.07)}" fill="none" stroke="#e19a21" stroke-width="0.05"/>`;
    if (labels && labels.show(atoms[i], i)) {
      const size = Math.max(0.14, radius[i] * 0.95) * labels.scale;
      const fill = labels.color ? labels.color(atoms[i], i) : luminance(base) > 0.56 ? '#1a1a1a' : '#ffffff';
      svg += `<text x="${f(points[i][0])}" y="${f(points[i][1])}" dy="0.35em" text-anchor="middle" font-size="${f(size)}" font-family="${escape(labels.font)}" font-weight="${escape(labels.weight)}" fill="${fill}" pointer-events="none">${escape(symbol(atoms[i].elem))}</text>`;
    }
    items.push({depth: layout.z[i], order: 1, svg});
  }
  items.sort((a, b) => a.depth - b.depth || a.order - b.order);
  const sizeAttributes = width ? ` width="${Math.round(width)}" height="${Math.round(width * boxHeight / boxWidth)}"` : '';
  const backdrop = background ? `<rect x="${f(minX)}" y="${f(minY)}" width="${f(boxWidth)}" height="${f(boxHeight)}" fill="${hex(background)}"/>` : '';
  const svg = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="${f(minX)} ${f(minY)} ${f(boxWidth)} ${f(boxHeight)}"${sizeAttributes} role="img"><title>Cartoon ball-and-stick model</title><defs>${[...gradients.values()].join('')}</defs>${backdrop}${items.map(item => item.svg).join('')}</svg>`;
  return {svg, width: boxWidth, height: boxHeight, bonds: drawnBonds, atoms: ids.length};
}

// Loads RDKit.js (WebAssembly) once, on first use.
let rdkitModule = null;
export function loadRDKit(base = RDKIT_JS) {
  rdkitModule ??= new Promise((resolve, reject) => {
    const ready = () => window.initRDKitModule({locateFile: () => `${base}RDKit_minimal.wasm`}).then(module => { module.prefer_coordgen(true); resolve(module); }, reject);
    if (window.initRDKitModule) return ready();
    const script = document.createElement('script');
    script.src = `${base}RDKit_minimal.js`;
    script.onload = ready;
    script.onerror = () => reject(new Error('RDKit.js could not be downloaded.'));
    document.head.append(script);
  }).catch(error => { rdkitModule = null; throw error; });
  return rdkitModule;
}

// Crowding of a layout in bond lengths: how far non-bonded atom pairs sit inside 1.35 bond lengths of each other.
export function crowding(points, bonds) {
  const bonded = new Set(bonds.map(([i, j]) => `${i}-${j}`));
  let total = 0;
  for (let i = 0; i < points.length; i++) for (let j = i + 1; j < points.length; j++) {
    if (!bonded.has(`${i}-${j}`)) total += Math.max(0, 1.35 - Math.hypot(points[i][0] - points[j][0], points[i][1] - points[j][1])) ** 2;
  }
  return total;
}

// Number of bond pairs that cross each other (bonds sharing an atom are skipped).
export function crossings(points, bonds) {
  const side = (a, b, c) => Math.sign((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
  let count = 0;
  for (let k = 0; k < bonds.length; k++) for (let l = k + 1; l < bonds.length; l++) {
    const [a, b] = bonds[k], [c, d] = bonds[l];
    if (a === c || a === d || b === c || b === d) continue;
    const [p, q, r, t] = [points[a], points[b], points[c], points[d]];
    if (side(p, q, r) * side(p, q, t) < 0 && side(r, t, p) * side(r, t, q) < 0) count++;
  }
  return count;
}

// Clean 2D coordinates from RDKit for the core atoms, then hydrogens placed around them. Small structures try
// both CoordGen and RDKit's own depictor and keep the less crowded layout.
export function rdkitLayout(RDKit, atoms, bonds, {depth = true} = {}) {
  const {core} = splitHydrogens(atoms, bonds);
  if (!core.length || core.length > RDKIT_LAYOUT_LIMIT) throw new Error('Too many atoms for a 2D layout.');
  const molblock = layoutMolblock(atoms, bonds, core, element => element in covalent);
  const index = new Map(core.map((atom, k) => [atom, k]));
  const coreBonds = bonds.filter(([i, j]) => index.has(i) && index.has(j)).map(([i, j]) => [index.get(i), index.get(j)]).map(([i, j]) => i < j ? [i, j] : [j, i]);
  let best = null;
  for (const coordgen of core.length <= 250 ? [true, false] : [false]) {
    // Sanitized molecules get proper ring perception and much cleaner layouts; unusual valences fall back to the raw graph.
    const mol = RDKit.get_mol(molblock, JSON.stringify({removeHs: false})) || RDKit.get_mol(molblock, JSON.stringify({sanitize: false, removeHs: false}));
    if (!mol) throw new Error('RDKit could not read this structure.');
    try {
      RDKit.prefer_coordgen(coordgen);
      if (!mol.set_new_coords(coordgen)) continue;
      const coordinates = molblockCoordinates(mol.get_molblock());
      if (coordinates.length !== core.length || coordinates.some(point => !point.every(Number.isFinite))) continue;
      const unit = median(coreBonds.map(([i, j]) => Math.hypot(coordinates[i][0] - coordinates[j][0], coordinates[i][1] - coordinates[j][1]))) || 1;
      const points = coordinates.map(([x, y]) => [x / unit, -y / unit]);
      const crowd = crowding(points, coreBonds) + 10 * crossings(points, coreBonds);
      if (!best || crowd < best.crowd - 0.01) best = {points, crowd, crossed: crossings(points, coreBonds)};
    } finally { mol.delete(); }
  }
  RDKit.prefer_coordgen(true);
  if (!best) throw new Error('RDKit could not lay out this structure.');
  return {...completeLayout(atoms, bonds, alignLongAxis(best.points), {depth}), crossings: best.crossed};
}

// Molblock of a whole loaded structure (all atoms, positions, and bond orders), for files that have none of their own.
export function structureMolblock(atoms, bonds) {
  if (atoms.length > RDKIT_LAYOUT_LIMIT) throw new Error(`2D drawings are limited to ${RDKIT_LAYOUT_LIMIT} atoms.`);
  const pad = (value, width) => String(value).padStart(width);
  const lines = ['structure', '  molecule-viewer', '', `${pad(atoms.length, 3)}${pad(bonds.length, 3)}  0  0  0  0  0  0  0  0999 V2000`];
  for (const atom of atoms) {
    const element = symbol(atom.elem);
    lines.push(`${[atom.x, atom.y, atom.z].map(value => (Number(value) || 0).toFixed(4).padStart(10)).join('')} ${(element in covalent ? element : 'C').padEnd(3)} 0  0  0  0  0  0  0  0  0  0  0  0`);
  }
  for (const [i, j, order] of bonds) lines.push(`${pad(i + 1, 3)}${pad(j + 1, 3)}${pad(Math.min(3, Math.max(1, Math.round(order))), 3)}  0`);
  lines.push('M  END');
  return lines.join('\n');
}

// Element counts from a V2000 molblock with explicit hydrogens, as a formula string like C8H10N4O2.
export function molblockFormula(molblock) {
  const lines = molblock.split('\n');
  const count = Number(lines[3].slice(0, 3));
  const counts = {};
  for (const line of lines.slice(4, 4 + count)) { const element = line.slice(31, 34).trim(); counts[element] = (counts[element] || 0) + 1; }
  return Object.entries(counts).map(([element, n]) => `${element}${n > 1 ? n : ''}`).join('');
}

// A 2D structure drawing (SVG) with RDKit in the browser, from a SMILES string or a molblock.
export function rdkitDrawing(RDKit, {smiles, molblock}) {
  const mol = smiles ? RDKit.get_mol(smiles)
    : RDKit.get_mol(molblock, JSON.stringify({removeHs: true})) || RDKit.get_mol(molblock, JSON.stringify({sanitize: false, removeHs: true}));
  if (!mol) throw new Error(smiles ? 'RDKit could not parse this SMILES.' : 'RDKit could not read this structure.');
  try {
    RDKit.prefer_coordgen(true);
    mol.set_new_coords(true);
    const svg = mol.get_svg_with_highlights(JSON.stringify({width: 800, height: 600, addStereoAnnotation: true, bondLineWidth: 2, clearBackground: false, padding: 0.08}));
    let formula = '';
    try { formula = molblockFormula(mol.add_hs()); } catch { /* The facts panel then shows no formula. */ }
    return {svg, width: 800, height: 600, formula};
  } finally { mol.delete(); }
}
