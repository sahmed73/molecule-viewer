// Checks for bonds, periodic geometry, file formats, and analysis. Run: node scripts/test_simulation_tools.mjs
import assert from 'node:assert/strict';
import {readFileSync, existsSync} from 'node:fs';
import {cellFromBounds, cartesian, measure, parseDump} from '../assets/molecule-analysis.mjs?v=7';
import {cellVolume, cellWidths, minimumImage, unwrapChain, neighborPairs, guessBonds, wholeMolecules, fragments, createBondTracker, pairKey, parseBondFile, indexBondFile, readBondFrame, bondStepFor} from '../assets/molecule-bonds.mjs?v=2';
import {parseXyz, indexXyz, readXyzFrame, parseCif, parsePoscar, parseCube, symmetryOperation, cellFromParameters, structureFromFrame, elementFromMass, cleanElement} from '../assets/molecule-formats.mjs?v=3';
import {createRdf, unwrapFrames, meanSquaredDisplacement, niceTicks, toCsv, scaleColor, categoryColor} from '../assets/molecule-plots.mjs?v=3';

const near = (a, b, e = 1e-9) => assert.ok(Math.abs(a - b) < e, `${a} is not close to ${b}`);
let seed = 7; const random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;

// Periodic geometry.
const cube = cellFromBounds({x: [0, 10], y: [0, 10], z: [0, 10]});
const tilted = cellFromBounds({x: [0, 14], y: [0, 13], z: [0, 12]}, [5, -4, 3]);
near(cellVolume(tilted), 14 * 13 * 12);
minimumImage(cube, [9, 0, -6]).forEach((x, k) => near(x, [-1, 0, 4][k]));
minimumImage({...cube, periodic: [false, true, true]}, [9, 0, -6]).forEach((x, k) => near(x, [9, 0, 4][k]));
near(measure(unwrapChain(cube, [[9.5, 5, 5], [0.5, 5, 5]])), 1);
near(measure(unwrapChain(cube, [[9, 5, 5], [0, 5, 5], [0, 6, 5]])), 90);
assert.ok(cellWidths(tilted)[0] < 14);

// The cell list finds the same pairs as checking every pair and many images, in square, tilted, open, and slab boxes.
for (const cell of [cube, tilted, null, {...tilted, periodic: [true, true, false]}]) for (const cutoff of [1.7, 3.1, 5.5]) {
  const points = Array.from({length: 220}, () => cartesian(cell || cube, [random(), random(), random()]));
  const found = new Map(); neighborPairs(points, cell, cutoff, (i, j, d) => { assert.ok(!found.has(pairKey(i, j))); found.set(pairKey(i, j), d); });
  const range = k => cell && (cell.periodic?.[k] ?? true) ? [-2, -1, 0, 1, 2] : [0], shifts = [];
  for (const a of range(0)) for (const b of range(1)) for (const c of range(2)) shifts.push([0, 1, 2].map(k => cell ? a * cell.vectors[0][k] + b * cell.vectors[1][k] + c * cell.vectors[2][k] : 0));
  let expected = 0;
  for (let i = 0; i < points.length; i++) for (let j = i + 1; j < points.length; j++) {
    const p = points[i], q = points[j], x = q[0] - p[0], y = q[1] - p[1], z = q[2] - p[2]; let best = Infinity;
    for (const s of shifts) best = Math.min(best, (x + s[0]) ** 2 + (y + s[1]) ** 2 + (z + s[2]) ** 2);
    if (best < cutoff * cutoff) { expected++; near(found.get(pairKey(i, j)), Math.sqrt(best), 1e-8); }
  }
  assert.equal(found.size, expected);
}

// Distance bonds reproduce the bonds stored in every example molecule except metal–sulfur contacts.
for (const file of ['caffeine', 'aspirin', 'atp', 'cholesterol', 'adpa-dioctyl', 'buckminsterfullerene', 'penicillin-g', 'n-hexadecane']) {
  const lines = readFileSync(new URL(`../assets/examples/${file}.mol`, import.meta.url), 'utf8').split('\n');
  const n = Number(lines[3].slice(0, 3)), m = Number(lines[3].slice(3, 6));
  const atoms = lines.slice(4, 4 + n), listed = lines.slice(4 + n, 4 + n + m).map(l => pairKey(Number(l.slice(0, 3)) - 1, Number(l.slice(3, 6)) - 1)).sort();
  const pairs = guessBonds(atoms.map(l => l.slice(31, 34).trim()), atoms.map(l => [0, 10, 20].map(k => Number(l.slice(k, k + 10)))), null);
  assert.deepEqual(pairs.map(([i, j]) => pairKey(i, j)).sort(), listed, file);
}

// A molecule cut by the box edge is one fragment and becomes whole again.
const cut = [[9.8, 5, 5], [0.6, 5, 5], [5, 5, 5]];
const cutBonds = guessBonds(['O', 'H', 'O'], cut, cube);
assert.deepEqual(cutBonds, [[0, 1]]);
near(wholeMolecules(cut, cutBonds, cube)[1][0], 10.6);
assert.deepEqual(fragments(3, cutBonds), [1, 1, 2]);

// Bond changes: a two-frame flicker is ignored; a lasting transfer is reported at the frame it started.
const tracker = createBondTracker(3);
const [before, after] = [['0-1'], ['1-2']];
[before, before, after, after, before, before, before, after, after, after, after].forEach((keys, frame) => tracker.add(new Set(keys), {frame, timestep: frame * 10}));
assert.deepEqual(tracker.events.map(e => `${e.type} ${e.i}-${e.j} @${e.frame} t${e.timestep}`).sort(), ['broken 0-1 @7 t70', 'formed 1-2 @7 t70']);

// Bond files.
const reaxText = '# Timestep 0\n#\n# Number of particles 3\n# id type nb id_1...id_nb mol bo_1...bo_nb abo nlp q\n1 1 1 2 0 0.9 0.9 0 0\n2 2 2 1 3 0 0.9 0.8 1.7 0 0\n3 1 1 2 0 0.8 0.8 0 0\n# Timestep 100\n1 1 0 0 0 0 0\n2 2 1 3 0 0.8 0.8 0 0\n3 1 1 2 0 0.8 0.8 0 0\n', reax = parseBondFile(reaxText);
assert.deepEqual([...reax], [[0, [[1, 2, 0.9], [2, 3, 0.8]]], [100, [[2, 3, 0.8]]]]);
const local = parseBondFile('ITEM: TIMESTEP\n5\nITEM: NUMBER OF ENTRIES\n2\nITEM: BOX BOUNDS pp pp pp\n0 1\n0 1\n0 1\nITEM: ENTRIES index c_1[1] c_1[2] c_1[3]\n1 1 4 5\n2 1 6 7\n');
assert.deepEqual([...local], [[5, [[4, 5], [6, 7]]]]);
assert.throws(() => parseBondFile('hello'), /No bond frames/);
// Reading by step gives the same bonds, wherever the file happens to be cut into chunks.
const localText = [5, 10].map(step => `ITEM: TIMESTEP\n${step}\nITEM: NUMBER OF ENTRIES\n1\nITEM: BOX BOUNDS pp pp pp\n0 1\n0 1\n0 1\nITEM: ENTRIES batom1 batom2\n1 ${step}\n`).join('');
for (const text of [reaxText, reaxText.replaceAll('\n', ' \r\n'), localText]) {
  const file = new Blob([text]), whole = parseBondFile(text);
  for (const size of [7, 16, 33, 50, 1000]) {
    const frames = await indexBondFile(file, () => {}, size), read = new Map();
    for (const frame of frames) read.set(frame.step, await readBondFrame(file, frame));
    assert.deepEqual([...read], [...whole]);
  }
}
await assert.rejects(indexBondFile(new Blob(['hello'])), /No bond frames/);
const sparse = [0, 1000, 2000].map(step => ({step}));
assert.deepEqual([-5, 0, 250, 1000, 2250, 3000].map(step => bondStepFor(sparse, step)), [-1, 0, 0, 1, 2, -1]);

// Large XYZ files are read by frame and give the same result as reading them whole.
const movie = [0, 1, 2].map(k => `2\nLattice="9 0 0 0 9 0 0 0 9" Properties=species:S:1:pos:R:3:q:R:1${k ? ` step=${k * 50}` : ''}\nO 1 1 ${k} -0.${k}\nH 1 2 ${k} 0.${k}\n`);
for (const text of [movie.join(''), movie.join('\n').replaceAll('\n', '\r\n'), movie.join('').trimEnd(), movie.join('') + '2\ncut off\nO 1 1 1 0\n']) {
  const whole = parseXyz(movie.join(''));
  for (const size of [5, 17, 64, 5000]) {
    const file = new Blob([text]), offsets = await indexXyz(file, () => {}, size);
    assert.equal(offsets.length, 3);
    for (const k of [0, 1, 2]) { assert.deepEqual(await readXyzFrame(file, offsets, k), whole.frames[k]); assert.deepEqual(whole.frames[k].elements, whole.elements); }
    assert.deepEqual(offsets.comments, whole.frames.map(frame => frame.info)); assert.deepEqual(offsets.counts, [2, 2, 2]);
  }
}
await assert.rejects(indexXyz(new Blob(['hello\nthere\n'])), /count|atoms/i);

// Dump columns, with or without a type column, and opening a dump alone.
const dump = (columns, rows) => parseDump(`ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n${rows.length}\nITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\nITEM: ATOMS ${columns}\n${rows.join('\n')}\n`)[0];
const colored = dump('id type element x y z q mol vx', ['2 2 H 1 1 1 0.5 1 -3', '1 1 O 2 2 2 -1 1 4']);
assert.deepEqual([...colored.props.q], [-1, 0.5]); assert.deepEqual([...colored.props.vx], [4, -3]);
assert.deepEqual(structureFromFrame(colored).atoms.map(a => [a.elem, a.serial, a.moleculeId, a.charge]), [['O', 1, 1, -1], ['H', 2, 1, 0.5]]);
assert.equal(structureFromFrame(dump('id element x y z', ['1 Zn 1 1 1'])).atoms[0].elem, 'Zn');
assert.equal(structureFromFrame(dump('id type mass x y z', ['1 1 65.38 1 1 1'])).atoms[0].elem, 'Zn');
assert.deepEqual(structureFromFrame(dump('id type x y z', ['1 3 1 1 1'])).unknownTypes, [3]);
assert.equal(structureFromFrame(dump('id type x y z', ['1 3 1 1 1']), new Map([[3, 'S']])).atoms[0].elem, 'S');
assert.equal(elementFromMass(55.845), 'Fe'); assert.equal(elementFromMass(200), 'X');
assert.equal(cleanElement('<img src=x>'), 'X'); assert.equal(cleanElement('CL2'), 'Cl'); assert.equal(cleanElement('C12'), 'C');

// XYZ.
const xyz = parseXyz('2\nstep=0\nO 0 0 0\nH 0 0 1\n2\nstep=5\nO 0 0 0\nH 0 0 2\n');
assert.deepEqual([xyz.frames.length, xyz.frames[1].timestep, xyz.frames[1].atoms[1].unwrapped, xyz.elements], [2, 5, [0, 0, 2], ['O', 'H']]);
const ext = parseXyz('1\nLattice="4 0 0 0 5 0 0 0 6" Properties=species:S:1:pos:R:3:forces:R:3:charge:R:1 pbc="T T F"\nFe 1 2 3 7 8 9 0.5\n').frames[0];
assert.deepEqual([ext.cell.periodic, ext.props.forces_y[0], ext.props.charge[0], ext.atoms[0].unwrapped], [[true, true, false], 8, 0.5, null]);
// Frames may hold different molecules, as in MLIP training sets.
const different = parseXyz('1\n\nO 0 0 0\n2\n\nN 0 0 0\nH 0 0 1\n');
assert.deepEqual([different.mixed, different.frames.map(frame => frame.elements.join(''))], [true, ['O', 'NH']]); assert.ok(!xyz.mixed);
assert.throws(() => parseXyz('3\n\nO 0 0 0\n'), /Incomplete/);

// CIF: rock salt from two sites and Fm-3m face centering, hexagonal cell, uncertainties, and symmetry text.
assert.deepEqual(symmetryOperation("'-x+1/2, y-x, .25+z'")([0.1, 0.3, 0.5]).map(v => Number(v.toFixed(6))), [0.4, 0.2, 0.75]);
assert.throws(() => symmetryOperation('x,y'), /Invalid symmetry/); assert.throws(() => symmetryOperation('x,y,q'), /Invalid symmetry/);
const cif = parseCif(`data_salt\n_cell_length_a 5.6402(2)\n_cell_length_b 5.6402\n_cell_length_c 5.6402\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\nloop_\n_space_group_symop_operation_xyz\n'x, y, z'\n'x, y+1/2, z+1/2'\n'x+1/2, y, z+1/2'\n'x+1/2, y+1/2, z'\n'-x, -y, -z'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nNa1 Na1+ 0 0 0\nCl1 Cl1- 0.5 0.5 0.5\n`);
assert.equal(cif.atoms.length, 8); assert.deepEqual(cif.atoms.map(a => a.elem).sort().join(''), 'ClClClClNaNaNaNa');
let shortest = Infinity; neighborPairs(cif.atoms.map(a => [a.x, a.y, a.z]), cif.cell, 5, (i, j, d) => { shortest = Math.min(shortest, d); }); near(shortest, 2.8201, 1e-6);
const hexagonal = cellFromParameters(3.16, 3.16, 12.3, 90, 90, 120); near(cellVolume(hexagonal), 3.16 ** 2 * 12.3 * Math.sin(Math.PI / 3), 1e-9);
assert.throws(() => parseCif('data_x\n_cell_length_a 1\n'), /no unit cell/);

// POSCAR: direct and Cartesian coordinates, scale factor, selective dynamics.
const poscar = parsePoscar('MoS2\n1.0\n3 0 0\n0 4 0\n0 0 5\nMo S\n1 2\nSelective dynamics\nDirect\n0 0 0 T T T\n0.5 0.5 0.5 F F F\n0 0.5 0 T T T\n');
assert.deepEqual(poscar.atoms.map(a => [a.elem, a.x, a.y, a.z]), [['Mo', 0, 0, 0], ['S', 1.5, 2, 2.5], ['S', 0, 2, 0]]);
near(parsePoscar('Fe\n2.0\n1 0 0\n0 1 0\n0 0 1\nFe\n1\nCartesian\n0.5 0 0\n').atoms[0].x, 1);
near(cellVolume(parsePoscar('Fe\n-27\n1 0 0\n0 1 0\n0 0 1\nFe\n1\nDirect\n0 0 0\n').cell), 27);

// Cube.
const cubeText = 'a\nb\n1 0 0 0\n2 1 0 0\n2 0 1 0\n2 0 0 1\n8 8.0 1.0 0 0\n1 2 3 4 5 6\n-7 0\n';
const cubeFile = parseCube(cubeText); near(cubeFile.atoms[0].x, 0.529177210903); assert.deepEqual([cubeFile.atoms[0].elem, cubeFile.cube.largest, cubeFile.cube.negative], ['O', 7, true]);
assert.throws(() => parseCube(cubeText.replace(' 0\n', '\n').replace('-7 0', '-7')), /grid should have/);

// g(r): an ideal gas is flat at 1; a simple cubic lattice has 6 neighbors at a, 12 at √2 a.
for (const cell of [cellFromBounds({x: [0, 30], y: [0, 30], z: [0, 30]}), cellFromBounds({x: [0, 34], y: [0, 33], z: [0, 32]}, [8, -6, 5])]) {
  const gas = Array.from({length: 6000}, (_, i) => cartesian(cell, [random(), random(), random()])), a = gas.map((_, i) => i % 3 ? 0 : 1), b = gas.map((_, i) => i % 3 ? 1 : 0);
  for (const [A, B] of [[a, b], [a.map(() => 1), a.map(() => 1)]]) {
    const rdf = createRdf(A, B, {bins: 10, rMax: 10}); rdf.add(gas, cell);
    for (const [r, g] of rdf.result()) if (r > 3) near(g, 1, 0.05);
  }
}
const lattice = []; for (let x = 0; x < 8; x++) for (let y = 0; y < 8; y++) for (let z = 0; z < 8; z++) lattice.push([x * 2, y * 2, z * 2]);
const latticeCell = cellFromBounds({x: [0, 16], y: [0, 16], z: [0, 16]}), all = lattice.map(() => 1), rdf = createRdf(all, all, {bins: 80, rMax: 4});
rdf.add(lattice, latticeCell);
const coordination = (low, high) => rdf.result().reduce((s, [r, g], k) => r > low && r < high ? s + g * 511 / 4096 * 4 / 3 * Math.PI * 0.05 ** 3 * ((k + 1) ** 3 - k ** 3) : s, 0);
near(coordination(1.8, 2.3), 6, 1e-6); near(coordination(2.6, 3.1), 12, 1e-6);
assert.throws(() => createRdf(all, all, {rMax: 9}).add(lattice, latticeCell), /half the box/);
assert.throws(() => createRdf(all, all).add(lattice, null), /periodic/);

// MSD: constant velocity gives (vt)², and wrapped coordinates give the same answer.
const flight = Array.from({length: 21}, (_, t) => ({positions: [[1 + 0.9 * t, 2, 3], [4, 5 - 0.9 * t, 6]], cell: cube}));
const wrapped = flight.map(frame => ({...frame, positions: frame.positions.map(p => p.map(x => ((x % 10) + 10) % 10))}));
const msd = meanSquaredDisplacement(unwrapFrames(wrapped), flight.map((_, t) => t * 100));
assert.equal(msd.length, 11); for (const [lag, value] of msd) near(value, (0.9 * lag / 100) ** 2, 1e-9);
assert.throws(() => meanSquaredDisplacement(flight.map(f => f.positions), flight.map((_, t) => t * t)), /evenly spaced/);

// Ticks, CSV, colors.
assert.deepEqual(niceTicks(0, 10), [0, 2, 4, 6, 8, 10]);
assert.equal(toCsv(['a', 'b,c'], [[1, 2]]), 'a,"b,c"\n1,2\n');
assert.equal(scaleColor('viridis', 0), '#440154'); assert.equal(scaleColor('viridis', 9), '#fde725'); assert.match(scaleColor('coolwarm', .37), /^#[\da-f]{6}$/); assert.equal(categoryColor(1), categoryColor(13));

// Demo files: the made-up reaction moves exactly one hydrogen, atoms never collide, and no other bond changes.
const demo = name => readFileSync(new URL(`../assets/demos/${name}`, import.meta.url), 'utf8');
const demoFrames = parseDump(demo('hydrogen-transfer.lammpstrj')), demoTracker = createBondTracker(3);
demoFrames.forEach((frame, k) => {
  const positions = frame.atoms.map(a => a.unwrapped), elements = frame.elements;
  neighborPairs(positions, frame.cell, 0.85, (i, j, d) => assert.fail(`atoms ${i + 1} and ${j + 1} are ${d.toFixed(2)} Å apart in frame ${k}`));
  demoTracker.add(new Set(guessBonds(elements, positions, frame.cell).map(([i, j]) => pairKey(i, j))), {frame: k});
});
assert.deepEqual(demoTracker.events.map(e => `${e.type} ${e.i + 1}-${e.j + 1}`).sort(), ['broken 1-2', 'formed 2-14']);
const mos2 = parsePoscar(demo('mos2.poscar')), mos2Bonds = guessBonds(mos2.atoms.map(a => a.elem), mos2.atoms.map(a => [a.x, a.y, a.z]), mos2.cell);
assert.equal(mos2Bonds.length, 25 * 6, 'every Mo has six S neighbors');
assert.equal(parseCube(demo('benzene-pi.cube')).atoms.length, 12);

// Optional local check against a real trajectory: node scripts/test_simulation_tools.mjs path/to/file.lammpstrj
if (process.argv[2] && existsSync(process.argv[2])) {
  const text = readFileSync(process.argv[2], 'utf8'), types = JSON.parse(process.argv[3] || '{}');
  const starts = [...text.matchAll(/ITEM: TIMESTEP/g)].map(m => m.index), real = createBondTracker(3); let ids;
  starts.forEach((start, k) => {
    const frame = parseDump(text.slice(start, starts[k + 1]))[0]; ids = frame.atoms.map(a => a.id);
    const s = structureFromFrame(frame, new Map(Object.entries(types).map(([t, e]) => [Number(t), e])));
    real.add(new Set(guessBonds(s.atoms.map(a => a.elem), s.atoms.map(a => a.wrapped), s.cell).map(([i, j]) => pairKey(i, j))), {frame: k, timestep: frame.timestep});
  });
  for (const e of real.events) console.log(`${e.type} ${ids[e.i]}-${ids[e.j]} at frame ${e.frame}, step ${e.timestep}`);
}
console.log('Bonds, periodic geometry, formats, and analysis checks passed');

// Feature counts: only fixed names leave the page, never the page query, the referrer, or unknown names.
{
  const {countOpened, countUse} = await import('../assets/molecule-usage.mjs');
  const sent = [], before = Object.getOwnPropertyDescriptor(globalThis, 'navigator');
  Object.defineProperty(globalThis, 'navigator', {configurable: true, value: {sendBeacon: url => sent.push(new URL(url))}});
  globalThis.window = {};
  countOpened(['orca']); assert.equal(sent.length, 0);
  let blocked = 'localhost';
  window.goatcounter = {filter: () => blocked, url: vars => `https://counter.test/count?${new URLSearchParams({p: vars.path, t: vars.title, e: vars.event, q: '?smiles=SECRET', r: 'https://secret.test/'})}`};
  countOpened(['orca']); assert.equal(sent.length, 0);
  blocked = false;
  countOpened(['orca', 'orca', 'secret-file.out']); countUse('save-png'); countUse('save-png');
  assert.deepEqual(sent.map(url => url.searchParams.get('p')), ['viewer-open-orca', 'viewer-save-png']);
  assert.ok(sent.every(url => !/secret/i.test(url.href) && url.searchParams.get('e') === 'true'));
  delete globalThis.window; if (before) Object.defineProperty(globalThis, 'navigator', before); else delete globalThis.navigator;
}
