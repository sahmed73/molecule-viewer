// Readers for XYZ and extended XYZ trajectories, CIF, POSCAR, and Gaussian cube files. All run in the browser.
import {atomicMass, cartesian, elementSymbol, fractional} from './molecule-analysis.mjs?v=7';

export const maxAtoms = 200000;
export const elementList = Object.keys(atomicMass);
const bohr = 0.529177210903;

export const knownElement = symbol => symbol in atomicMass;
// "CA1" or "Fe3+" → an element symbol, or X when nothing matches.
export function cleanElement(text) {
  const letters = String(text ?? '').match(/^[A-Za-z]{1,2}/)?.[0] || '';
  for (const guess of [elementSymbol(letters), elementSymbol(letters[0])]) if (knownElement(guess)) return guess;
  return 'X';
}
export function elementFromMass(mass) {
  let best = 'X', gap = 0.15;
  for (const [symbol, weight] of Object.entries(atomicMass)) if (Math.abs(weight - mass) < gap) { best = symbol; gap = Math.abs(weight - mass); }
  return best;
}
export const elementNumber = symbol => elementList.indexOf(symbol) + 1;
// By atomic number. The mass table skips elements without a standard weight, so its order cannot be used for this.
const symbols = 'H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U'.split(' ');
export const elementOfNumber = n => knownElement(symbols[n - 1]) ? symbols[n - 1] : 'X';

const finite = (value, what) => { const n = Number(value); if (value === undefined || value === '' || !Number.isFinite(n)) throw new Error(`Invalid number in ${what}: ${value}`); return n; };
const checkCount = n => { if (!Number.isSafeInteger(n) || n < 1) throw new Error('Invalid atom count.'); if (n > maxAtoms) throw new Error(`This viewer supports up to ${maxAtoms.toLocaleString('en-US')} atoms.`); };

// Turns row vectors in any orientation into a right-handed cell.
export function makeCell(vectors, origin = [0, 0, 0], periodic) {
  const cell = {origin, vectors, ...(periodic ? {periodic} : {})};
  fractional(cell, origin);
  return cell;
}

// The structure object the viewer's show() takes: atoms with elem, position, and optional extras.
export function structure(atoms, cell) {
  return {
    atoms: atoms.map((atom, index) => ({elem: atom.elem, serial: atom.id ?? index + 1, lammpsType: atom.type ?? null, moleculeId: atom.molecule ?? null, charge: atom.charge ?? null,
      wrapped: atom.position, unwrapped: atom.unwrapped ?? (cell ? null : atom.position), x: atom.position[0], y: atom.position[1], z: atom.position[2], bonds: [], bondOrder: []})),
    bounds: {}, cell, unknownTypes: [...new Set(atoms.filter(atom => atom.elem === 'X' && atom.type != null).map(atom => atom.type))], bondCount: 0,
  };
}

// XYZ with one or many frames, including extended XYZ Lattice and Properties. Frames use the same shape as LAMMPS dump frames.
const stepOf = comment => {
  const step = comment.match(/(?:^|\s)(?:step|timestep|time|frame)\s*[=:]?\s*(-?[\d.]+(?:e[-+]?\d+)?)/i)?.[1];
  return step === undefined ? null : Number(step);
};

// The key=value pairs of an extended XYZ comment line. Numbers become numbers, lists of numbers become arrays, and the
// energies that ORCA, xtb, and CP2K write in Hartree become eV.
const hartree = 27.211386245988;
export function parseComment(comment) {
  const info = {}, orca = comment.match(/^\s*Coordinates from ORCA-job\s.*\bE\s+(-?\d+\.\d+)/);
  if (orca) return {energy: Number(orca[1]) * hartree, hartree: true};
  const xtb = comment.match(/^\s*energy:\s*(-?\d+\.\d+)(?:\s+gnorm:\s*(\S+))?/);
  if (xtb) return {energy: Number(xtb[1]) * hartree, hartree: true};
  const cp2k = comment.match(/^\s*i\s*=\s*\d+,.*\bE\s*=\s*(-?\d+\.\d+)/);
  if (cp2k) { const time = comment.match(/\btime\s*=\s*([\d.]+)/); return {energy: Number(cp2k[1]) * hartree, hartree: true, ...(time ? {'time (fs)': Number(time[1])} : {})}; }
  for (const [, quoted, bare, double, single, plain] of comment.matchAll(/(?:"([^"]+)"|([^\s="',]+))\s*=\s*(?:"([^"]*)"|'([^']*)'|([^\s"']+))/g)) {
    const key = quoted ?? bare; if (/^(lattice|properties|pbc)$/i.test(key) || key === '__proto__') continue;
    const value = (double ?? single ?? plain).replace(/,$/, '').trim(), parts = value.replace(/^_JSON\s*/, '').replace(/[[\]{},]/g, ' ').trim().split(/\s+/).map(v => v === '' ? NaN : Number(v));
    info[key] = parts.every(Number.isFinite) ? parts.length === 1 ? parts[0] : parts : value;
  }
  return info;
}

export function parseXyz(text) {
  const lines = text.split(/\r?\n/), frames = [];
  let elements = null, total = 0, i = 0, mixed = false;
  while (i < lines.length) {
    if (!lines[i].trim()) { i++; continue; }
    const count = Number(lines[i].trim()); checkCount(count);
    const comment = lines[i + 1] ?? ''; i += 2;
    if (i + count > lines.length) throw new Error('Incomplete XYZ frame.');
    const lattice = comment.match(/Lattice\s*=\s*"([^"]+)"/i)?.[1].trim().split(/\s+/).map(v => finite(v, 'Lattice'));
    if (lattice && lattice.length !== 9) throw new Error('Lattice must have nine numbers.');
    const pbc = comment.match(/pbc\s*=\s*"([^"]+)"/i)?.[1].trim().split(/\s+/).map(v => /^(t|true|1)$/i.test(v));
    const cell = lattice ? makeCell([lattice.slice(0, 3), lattice.slice(3, 6), lattice.slice(6, 9)], [0, 0, 0], pbc?.length === 3 ? pbc : undefined) : null;
    const spec = comment.match(/Properties\s*=\s*"?([^\s"]+)/i)?.[1].split(':');
    let symbolAt = 0, xyzAt = 1; const extras = [];
    if (spec) {
      let column = 0;
      for (let k = 0; k + 2 < spec.length; k += 3) {
        const [name, kind, width] = [spec[k], spec[k + 1], Number(spec[k + 2])];
        if (/^species$/i.test(name)) symbolAt = column;
        else if (/^pos$/i.test(name)) xyzAt = column;
        else if (/^[RI]$/i.test(kind)) for (let c = 0; c < width; c++) extras.push([width === 1 ? name : width === 3 ? `${name}_${'xyz'[c]}` : `${name}_${c + 1}`, column + c]);
        // ASE marks atoms that may move with T; as 1 and 0 it works like any other column.
        else if (/^move_mask$/i.test(name) && width === 1) extras.push(['move_mask', column]);
        column += width;
      }
    }
    const names = [], atoms = [], props = Object.fromEntries(extras.map(([name]) => [name, new Float64Array(count)]));
    for (let k = 0; k < count; k++) {
      const row = lines[i + k].trim().split(/\s+/);
      const token = row[symbolAt];
      const elem = /^\d+$/.test(token) ? elementOfNumber(Number(token)) : cleanElement(token);
      const position = [0, 1, 2].map(c => finite(row[xyzAt + c], 'XYZ file'));
      names.push(elem);
      atoms.push({id: k + 1, type: elementNumber(elem) || 119, wrapped: position, unwrapped: cell ? null : position});
      for (const [name, at] of extras) props[name][k] = name === 'move_mask' ? Number(/^(t|true|1)$/i.test(row[at])) : finite(row[at], 'XYZ file');
    }
    i += count;
    // Frames of a trajectory share one list of elements; a dataset can have different molecules.
    const same = elements && elements.length === count && elements.every((elem, k) => elem === names[k]);
    if (elements && !same) mixed = true;
    if (!same) elements = names;
    total += count;
    if (total > 20e6) throw new Error('This XYZ trajectory is too large to hold in memory.');
    frames.push({timestep: stepOf(comment) ?? frames.length, cell, atoms, props, elements, info: parseComment(comment)});
  }
  if (!frames.length) throw new Error('No atoms found in this XYZ file.');
  return {elements: frames[0].elements, frames, mixed};
}

// Start of every frame of an XYZ trajectory, found without holding the file in memory.
export async function indexXyz(file, progress = () => {}, chunkSize = 8 * 1024 * 1024) {
  const offsets = [], decoder = new TextDecoder('latin1');
  offsets.comments = []; offsets.counts = [];
  let skip = 0, line = '', start = 0, isComment = false, comment = '';                          // lines left in this frame; start of an unfinished count line
  for (let from = 0; from < file.size; from += chunkSize) {
    const bytes = new Uint8Array(await file.slice(from, from + chunkSize).arrayBuffer());
    let at = 0;
    while (at < bytes.length) {
      const newline = bytes.indexOf(10, at), end = newline < 0 ? bytes.length : newline;
      if (skip) {
        if (isComment) {
          comment += decoder.decode(bytes.subarray(at, end));
          if (comment.length > 1e6) throw new Error('A comment line of this XYZ file is too long.');
          if (newline >= 0) { offsets.comments.push(parseComment(comment)); comment = ''; isComment = false; }
        }
        if (newline >= 0) skip--;
      }
      else {
        if (!line) start = from + at;
        line += decoder.decode(bytes.subarray(at, end));
        if (line.length > 1000) throw new Error('Invalid atom count in the XYZ file.');
        if (newline >= 0) {
          if (line.trim()) { const count = Number(line.trim()); checkCount(count); offsets.push(start); offsets.counts.push(count); skip = count + 1; isComment = true; }
          line = '';
        }
      }
      at = end + 1;
    }
    progress(Math.min(from + bytes.length, file.size), file.size);
  }
  // A last frame that was cut off, as in a run that is still going, is left out. Its last line may lack a newline.
  if (skip > 1 || (skip === 1 && (await file.slice(-1).text()) === '\n')) { offsets.pop(); offsets.counts.pop(); }
  offsets.comments.length = Math.min(offsets.comments.length, offsets.length);
  if (!offsets.length) throw new Error('No complete frames found in this XYZ file.');
  return offsets;
}

export async function readXyzFrame(file, offsets, index) {
  const start = offsets[index], end = offsets[index + 1] ?? file.size;
  let text = await file.slice(start, Math.min(end, start + 100000000)).text();
  const count = Number(text.slice(0, text.indexOf('\n')).trim());
  if (index === offsets.length - 1) text = text.split('\n', count + 2).join('\n');
  const {elements, frames: [frame]} = parseXyz(text);
  // Without a step in the comment line, frames are numbered.
  const step = stepOf(text.split('\n', 2)[1]);
  return {...frame, elements, timestep: step ?? index};
}

export function cellFromParameters(a, b, c, alpha, beta, gamma) {
  const rad = Math.PI / 180, ca = Math.cos(alpha * rad), cb = Math.cos(beta * rad), cg = Math.cos(gamma * rad), sg = Math.sin(gamma * rad);
  const clean = x => Math.abs(x) < 1e-10 ? 0 : x;
  const cy = (ca - cb * cg) / sg, square = 1 - cb * cb - cy * cy;
  if (!(square > 0) || ![a, b, c].every(x => x > 0)) throw new Error('Invalid cell parameters.');
  return makeCell([[a, 0, 0], [clean(b * cg), b * sg, 0], [clean(c * cb), clean(c * cy), c * Math.sqrt(square)]]);
}

// "x+1/2, -y, z" → a function on fractional coordinates.
export function symmetryOperation(text) {
  const rows = text.replace(/['"\s]/g, '').toLowerCase().split(',');
  if (rows.length !== 3) throw new Error(`Invalid symmetry operation: ${text}`);
  const parsed = rows.map(row => {
    const factors = [0, 0, 0]; let shift = 0, matched = '';
    for (const match of row.matchAll(/([+-]?)(?:(\d+(?:\.\d+)?|\.\d+)(?:\/(\d+))?\*?)?([xyz])?/g)) {
      if (!match[0]) continue;
      matched += match[0];
      const value = (match[1] === '-' ? -1 : 1) * (match[2] === undefined ? 1 : Number(match[2]) / Number(match[3] || 1));
      if (match[4]) factors['xyz'.indexOf(match[4])] += value;
      else if (match[2] !== undefined) shift += value;
      else throw new Error(`Invalid symmetry operation: ${text}`);
    }
    if (matched !== row) throw new Error(`Invalid symmetry operation: ${text}`);
    return {factors, shift};
  });
  return p => parsed.map(({factors, shift}) => factors[0] * p[0] + factors[1] * p[1] + factors[2] * p[2] + shift);
}

function cifTokens(text) {
  const tokens = [], lines = text.split(/\r?\n/);
  for (let i = 0; i < lines.length; i++) {
    if (lines[i].startsWith(';')) {
      let value = lines[i].slice(1);
      while (++i < lines.length && !lines[i].startsWith(';')) value += `\n${lines[i]}`;
      tokens.push({value, quoted: true});
      continue;
    }
    for (const match of lines[i].matchAll(/'((?:[^']|'(?=\S))*)'(?=\s|$)|"((?:[^"]|"(?=\S))*)"(?=\s|$)|#.*$|(\S+)/g)) {
      if (match[0].startsWith('#')) break;
      tokens.push(match[3] !== undefined ? {value: match[3], quoted: false} : {value: match[1] ?? match[2], quoted: true});
    }
  }
  return tokens;
}

// Small-molecule and crystal CIF: expands the asymmetric unit with the listed symmetry operations.
export function parseCif(text) {
  const tokens = cifTokens(text), values = {}, loops = [];
  const isKey = token => token && !token.quoted && token.value.startsWith('_');
  const isWord = token => token && !token.quoted && /^(loop_|data_|save_|stop_|global_)/i.test(token.value);
  let blocks = 0;
  for (let i = 0; i < tokens.length;) {
    if (!tokens[i].quoted && /^data_/i.test(tokens[i].value) && ++blocks > 1 && values._cell_length_a) break;
    if (!tokens[i].quoted && /^loop_$/i.test(tokens[i].value)) {
      const keys = []; i++;
      while (isKey(tokens[i])) keys.push(tokens[i++].value.toLowerCase());
      const cells = [];
      while (i < tokens.length && !isKey(tokens[i]) && !isWord(tokens[i])) cells.push(tokens[i++].value);
      const rows = [];
      for (let k = 0; keys.length && k + keys.length <= cells.length; k += keys.length) rows.push(Object.fromEntries(keys.map((key, c) => [key, cells[k + c]])));
      loops.push({keys, rows});
    } else if (isKey(tokens[i])) { values[tokens[i].value.toLowerCase()] = tokens[i + 1]?.value; i += 2; } else i++;
  }
  const number = value => finite(String(value).replace(/\(.*\)$/, ''), 'CIF file');
  const parameters = ['length_a', 'length_b', 'length_c', 'angle_alpha', 'angle_beta', 'angle_gamma'].map(key => values[`_cell_${key}`]);
  if (parameters.some(value => value === undefined)) throw new Error('This CIF has no unit cell.');
  const cell = cellFromParameters(...parameters.map(number));
  const sites = loops.find(loop => loop.keys.includes('_atom_site_fract_x'));
  if (!sites) throw new Error('This CIF has no fractional atom coordinates.');
  const symmetry = loops.map(loop => ({loop, key: loop.keys.find(key => /_symop_operation_xyz$|_equiv_pos_as_xyz$/.test(key))})).find(item => item.key);
  const single = values._space_group_symop_operation_xyz || values._symmetry_equiv_pos_as_xyz;
  const operations = (symmetry ? symmetry.loop.rows.map(row => row[symmetry.key]) : [single || 'x,y,z']).map(symmetryOperation);
  const group = values['_symmetry_space_group_name_h-m'] || values['_space_group_name_h-m_alt'] || '';
  const missingSymmetry = !symmetry && !single && group && !/^p\s*1$/i.test(group.trim());
  const atoms = []; let disordered = false;
  for (const row of sites.rows) {
    const elem = cleanElement(row._atom_site_type_symbol ?? row._atom_site_label);
    const occupancy = parseFloat(row._atom_site_occupancy);
    if (occupancy < 0.999) disordered = true;
    const site = ['x', 'y', 'z'].map(axis => number(row[`_atom_site_fract_${axis}`])), images = [];
    for (const operation of operations) {
      const image = operation(site).map(x => { const w = x - Math.floor(x); return w > 1 - 1e-6 ? 0 : w; });
      const repeated = images.some(other => Math.hypot(...cartesian({origin: [0, 0, 0], vectors: cell.vectors}, image.map((x, k) => { const d = x - other[k]; return d - Math.round(d); }))) < 0.05);
      if (!repeated) images.push(image);
    }
    for (const image of images) atoms.push({elem, position: cartesian(cell, image)});
    checkCount(atoms.length);
  }
  if (!atoms.length) throw new Error('No atoms found in this CIF.');
  return {...structure(atoms, cell), note: [missingSymmetry && `The file names space group ${group} but lists no symmetry operations, so only the listed atoms are shown.`, disordered && 'Partly occupied sites are all shown.'].filter(Boolean).join(' ')};
}

// VASP 5 POSCAR/CONTCAR, or VASP 4 when the comment line names the elements.
export function parsePoscar(text) {
  const lines = text.split(/\r?\n/);
  const scaleValues = lines[1]?.trim().split(/\s+/).map(v => finite(v, 'POSCAR'));
  let vectors = [2, 3, 4].map(k => lines[k].trim().split(/\s+/).slice(0, 3).map(v => finite(v, 'POSCAR')));
  if (vectors.some(v => v.length !== 3)) throw new Error('Invalid POSCAR lattice.');
  const [a, b, c] = vectors, volume = Math.abs(a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]));
  const scale = scaleValues.length === 3 ? scaleValues : Array(3).fill(scaleValues[0] < 0 ? Math.cbrt(-scaleValues[0] / volume) : scaleValues[0]);
  vectors = vectors.map(v => v.map((x, k) => x * scale[k]));
  let at = 5, names = lines[at].trim().split(/\s+/);
  if (/^\d+$/.test(names[0])) names = lines[0].trim().split(/\s+/); else at++;
  const counts = lines[at++].trim().split(/\s+/).map(Number);
  if (!counts.every(n => Number.isSafeInteger(n) && n > 0) || names.length < counts.length) throw new Error('POSCAR needs element names and counts (VASP 5 format).');
  const total = counts.reduce((s, n) => s + n, 0); checkCount(total);
  if (/^\s*s/i.test(lines[at])) at++;
  const direct = !/^\s*[ck]/i.test(lines[at++]);
  const cell = makeCell(vectors), atoms = [];
  counts.forEach((count, type) => {
    for (let k = 0; k < count; k++) {
      const p = (lines[at++] || '').trim().split(/\s+/).slice(0, 3).map(v => finite(v, 'POSCAR'));
      if (p.length !== 3) throw new Error('Incomplete POSCAR coordinates.');
      atoms.push({elem: cleanElement(names[type]), type: type + 1, position: direct ? cartesian(cell, p) : p.map((x, i) => x * scale[i])});
    }
  });
  return structure(atoms, cell);
}

// Gaussian cube: atoms here, in Å; the grid itself goes to 3Dmol as text. Also returns the value range for the isosurface slider.
export function parseCube(text) {
  const lines = text.split(/\r?\n/);
  const header = lines[2].trim().split(/\s+/).map(v => finite(v, 'cube file')), count = Math.abs(header[0]);
  checkCount(count);
  const axes = [3, 4, 5].map(k => lines[k].trim().split(/\s+/).map(v => finite(v, 'cube file')));
  // Negative voxel counts mean the header is already in Å.
  const unit = axes[0][0] < 0 ? 1 : bohr;
  const atoms = lines.slice(6, 6 + count).map(line => {
    const row = line.trim().split(/\s+/).map(v => finite(v, 'cube file'));
    return {elem: elementList[row[0] - 1] || 'X', position: row.slice(2, 5).map(x => x * unit)};
  });
  const points = Math.abs(axes[0][0] * axes[1][0] * axes[2][0]);
  let at = 6 + count, sets = 1;
  if (header[0] < 0) { sets = Number(lines[at].trim().split(/\s+/)[0]); at++; }
  if (sets !== 1) throw new Error('This cube file holds several orbitals. Save one orbital per file.');
  let largest = 0, negative = false, found = 0;
  for (; at < lines.length; at++) for (const value of lines[at].trim().split(/\s+/)) {
    if (!value) continue;
    const x = finite(value, 'cube file'); found++;
    if (Math.abs(x) > largest) largest = Math.abs(x);
    if (x < -1e-6) negative = true;
  }
  if (found !== points) throw new Error(`The cube grid should have ${points.toLocaleString('en-US')} values; found ${found.toLocaleString('en-US')}.`);
  return {...structure(atoms, null), cube: {text, largest, negative}};
}

// A LAMMPS dump opened on its own: elements come from the element column, then the mass column, then the type → element table.
export function structureFromFrame(frame, typeElements = new Map()) {
  return structure(frame.atoms.map((atom, row) => ({
    id: atom.id, type: atom.type, position: atom.wrapped, unwrapped: atom.unwrapped,
    elem: frame.elements?.[row] ? cleanElement(frame.elements[row]) : frame.props?.mass ? elementFromMass(frame.props.mass[row]) : typeElements.get(atom.type) || 'X',
    molecule: frame.props?.mol ? frame.props.mol[row] : null, charge: frame.props?.q ? frame.props.q[row] : null,
  })), frame.cell);
}

// Decides how to read a file from its name, then from its first lines.
export function detectFormat(name, head) {
  const base = name.split('/').pop().toLowerCase(), extension = base.includes('.') ? base.split('.').pop() : '';
  if (/^ITEM: TIMESTEP/m.test(head)) return /^ITEM: ENTRIES/m.test(head) ? 'bonds' : 'dump';
  if (/^#\s*Timestep\s+\d+/i.test(head)) return 'bonds';
  if (['mol', 'sdf'].includes(extension)) return 'sdf';
  if (['pdb', 'ent'].includes(extension)) return 'pdb';
  if (['xyz', 'extxyz'].includes(extension)) return 'xyz';
  if (['cif', 'mmcif'].includes(extension)) return 'cif';
  if (['cube', 'cub'].includes(extension)) return 'cube';
  if (extension === 'json') return 'scene';
  if (['poscar', 'contcar', 'vasp'].includes(extension) || /^(poscar|contcar)/.test(base)) return 'poscar';
  if (['data', 'lmp', 'lammps'].includes(extension) || /^data\./.test(base) || /^\s*\d+\s+atoms\s*$/m.test(head)) return 'lammps';
  return null;
}

// GitHub file pages become their raw file address; everything else must already be https.
export function fileAddress(text) {
  let url;
  try { url = new URL(text.trim()); } catch { throw new Error('Enter a full web address, starting with https://.'); }
  if (url.protocol !== 'https:') throw new Error('Only https:// addresses can be opened.');
  const github = url.hostname === 'github.com' && url.pathname.match(/^\/([^/]+)\/([^/]+)\/(?:blob|raw)\/(.+)$/);
  if (github) return `https://raw.githubusercontent.com/${github[1]}/${github[2]}/${github[3]}`;
  return url.href;
}
