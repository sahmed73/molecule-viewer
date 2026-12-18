import assert from 'node:assert/strict';
import {readFileSync, readdirSync} from 'node:fs';
import {bondList, splitHydrogens, projectionLayout, completeLayout, cartoonSvg, preferProjection, hydrogenDirections, ballScale, layoutMolblock} from '../assets/molecule-cartoon.mjs';
import {parseLammps, moleculeStyle, boxEdges, exportDimensions, pngDimensions, imageSvg, animationAngle, videoBitrate, animationWidths, gifMaxWidth, copyPngToClipboard} from '../assets/molecule-viewer.mjs';
import {moleculeGeometry, lightDirection} from '../assets/molecule-scene.mjs';
import {GIFEncoder, quantize, applyPalette} from '../assets/gifenc.mjs';
import {cellFromBounds, cartesian, fractional, wrapPosition, measure, parseDump, indexDump, readDumpFrame, structureFacts, hillFormula, formulaCounts, formulaMass} from '../assets/molecule-analysis.mjs';

globalThis.ClipboardItem = class { constructor(types) { this.types = types; } };
let copiedItem, rendered = false;
const copied = copyPngToClipboard(() => {
  rendered = true;
  return {uri: 'data:image/png;base64,aGVsbG8=', width: 7000, height: 4000};
}, {write(items) { copiedItem = items[0]; assert.equal(rendered, false); return Promise.resolve(); }});
const copiedImage = await copied;
assert.equal(copiedImage.width, 7000);
const copiedBlob = await copiedItem.types['image/png'];
assert.equal(copiedBlob.type, 'image/png');
assert.equal(await copiedBlob.text(), 'hello');
assert.throws(() => copyPngToClipboard(() => {}, null), /not available/);
await assert.rejects(copyPngToClipboard(() => { throw new Error('render failed'); }, {write: () => Promise.resolve()}), /render failed/);
await assert.rejects(copyPngToClipboard(() => ({uri: 'data:image/png;base64,aA=='}), {write: () => Promise.reject(new Error('permission denied'))}), /permission denied/);
delete globalThis.ClipboardItem;

const data = `LAMMPS data file

2 atoms
1 bonds

0 10 xlo xhi
0 10 ylo yhi
0 10 zlo zhi

Masses

1 12.011 # C
2 1.008 # H

Atoms # full

7 1 1 0 9.8 5 5 # C
2 1 2 0 0.2 5 5 # H

Bonds

1 1 7 2
`;

const parsed = parseLammps(data);
assert.equal(parsed.atoms.length, 2);
assert.equal(parsed.bondCount, 1);
assert.deepEqual(parsed.atoms.map(atom => atom.elem), ['C', 'H']);
assert.ok(Math.abs(parsed.atoms[1].x - parsed.atoms[0].x - 0.4) < 1e-9);
assert.deepEqual(parsed.atoms[0].bonds, [1]);
assert.equal(parsed.atoms[0].serial, 7);
assert.equal(parsed.atoms[0].moleculeId, 1);
assert.equal(parsed.atoms[0].lammpsType, 1);
assert.equal(parsed.atoms[0].charge, 0);
const tilted = parseLammps(data.replace('0 10 zlo zhi', '0 10 zlo zhi\n2 1 3 xy xz yz'));
assert.deepEqual(tilted.cell.vectors, [[10,0,0],[2,10,0],[1,3,10]]);
const tiltedEdges = boxEdges({...tilted.bounds, cell: tilted.cell});
assert.deepEqual(tiltedEdges[0], {start:{x:0,y:0,z:0},end:{x:10,y:0,z:0}});
assert.ok(tiltedEdges.some(edge => edge.start.x === 0 && edge.end.x === 2 && edge.end.y === 10));
const cell = cellFromBounds({x:[0,10],y:[0,10],z:[0,10]}, [2,1,3]);
assert.deepEqual(cartesian(cell, [.5,.5,.5]), [6.5,6.5,5]);
assert.deepEqual(fractional(cell, [6.5,6.5,5]), [.5,.5,.5]);
assert.deepEqual(wrapPosition(cell, cartesian(cell, [1.2,-.5,.5])).map(x=>Math.round(x*10)/10), [3.5,6.5,5]);
assert.equal(measure([[0,0,0],[3,4,0]]), 5);
assert.equal(measure([[1,0,0],[0,0,0],[0,1,0]]), 90);
assert.ok(Math.abs(Math.abs(measure([[1,0,0],[0,0,0],[0,1,0],[0,1,1]]))-90) < 1e-9);
assert.throws(() => measure([[0,0,0],[0,0,0],[1,0,0]]), /undefined/);
const dump = `ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS xy xz yz pp pp pp\n0 13 2\n0 13 1\n0 10 3\nITEM: ATOMS id type xs ys zs ix iy iz\n2 2 0.02 0.5 0.5 1 0 0\n7 1 0.98 0.5 0.5 0 0 0\nITEM: TIMESTEP\n10\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS xy xz yz pp pp pp\n0 13 2\n0 13 1\n0 10 3\nITEM: ATOMS id type xs ys zs ix iy iz\n7 1 0.9 0.5 0.5 0 0 0\n2 2 0.1 0.5 0.5 1 0 0\n`;
const frames = parseDump(dump);
const indexed = new Blob([dump.repeat(1100)]);
const offsets = await indexDump(indexed, () => {}, 101);
assert.equal(offsets.length, 2200);
assert.deepEqual(await readDumpFrame(indexed, offsets, 1), frames[1]);
assert.deepEqual(await readDumpFrame(indexed, offsets, 2199), frames[1]);
await assert.rejects(() => readDumpFrame(indexed, offsets, 2200), /Invalid trajectory frame/);
const largeDump = new Blob(['\n'.repeat(26000000), dump]);
const largeOffsets = await indexDump(largeDump);
assert.equal(largeOffsets.length, 2);
assert.deepEqual(await readDumpFrame(largeDump, largeOffsets, 1), frames[1]);
assert.equal(frames.length, 2);
assert.deepEqual(frames[0].atoms.map(a => a.id), [2,7]);
assert.deepEqual(frames[0].cell.vectors, [[10,0,0],[2,10,0],[1,3,10]]);
assert.deepEqual(frames[0].atoms[0].wrapped, [1.7,6.5,5]);
assert.deepEqual(frames[0].atoms[0].unwrapped, [11.7,6.5,5]);
assert.throws(() => parseDump(dump.replace('7 1 0.9', '8 1 0.9')), /IDs and types must match/);
assert.throws(() => parseDump(dump.replace('ITEM: ATOMS id type xs ys zs ix iy iz', 'ITEM: ATOMS id type vx vy vz ix iy iz')), /must include x\/y\/z/);
const noImages = parseDump(dump.replaceAll(' xs ys zs ix iy iz', ' xs ys zs').replaceAll(/ (?:0|1) 0 0\n/g, '\n'));
assert.equal(noImages[0].atoms[0].unwrapped, null);
const mixedCell = {...cell, periodic:[true, false, true]};
const mixedPosition = cartesian(mixedCell, [1.2, 1.2, 0.5]);
assert.ok(Math.abs(fractional(mixedCell, wrapPosition(mixedCell, mixedPosition))[1] - 1.2) < 1e-9);
const generalDump = dump.replaceAll('ITEM: BOX BOUNDS xy xz yz pp pp pp\n0 13 2\n0 13 1\n0 10 3', 'ITEM: BOX BOUNDS abc origin pp pp pp\n10 0 0 0\n2 10 0 0\n1 3 10 0');
assert.deepEqual(parseDump(generalDump)[0].cell.vectors, cell.vectors);
const generalData = data.replace('0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi', '10 0 0 avec\n2 10 0 bvec\n1 3 10 cvec\n0 0 0 abc origin');
assert.deepEqual(parseLammps(generalData).cell.vectors, cell.vectors);
assert.throws(() => parseLammps(generalData.replace('1 3 10 cvec', '1 3 -10 cvec')), /left-handed/);
const edges = boxEdges(parsed.bounds);
assert.equal(edges.length, 12);
assert.deepEqual(edges[0], {start: {x: 0, y: 0, z: 0}, end: {x: 10, y: 0, z: 0}});
assert.equal(new Set(edges.flatMap(edge => [edge.start, edge.end].map(point => `${point.x},${point.y},${point.z}`))).size, 8);
assert.throws(() => parseLammps(data.replace('1 1 7 2', '1 1 7 99')), /invalid atom/);
assert.throws(() => parseLammps(data.replace('2 atoms', '3 atoms')), /Header says 3 atoms/);
assert.throws(() => parseLammps(data.replace('Atoms # full', 'Atoms # hybrid')), /Unsupported atom style/);

const atomic = parseLammps(`1 atoms\n\nMasses\n\n1 15.999\n\nAtoms # atomic\n\n1 1 0 0 0`);
assert.equal(atomic.atoms[0].elem, 'O');
assert.deepEqual(moleculeStyle('ball-stick', 1, 0.14, 'split', '#123456'), {stick: {radius: 0.14}, sphere: {scale: 0.28}});
assert.deepEqual(moleculeStyle('stick', 1.5, 0.2, 'solid', '#123456'), {stick: {radius: 0.2, color: '#123456'}});
assert.deepEqual(moleculeStyle('sphere', 2, 0.2, 'solid', '#123456'), {sphere: {scale: 1.3}});
assert.deepEqual(exportDimensions(800, 500, 4000), {width: 4000, height: 2500});
assert.throws(() => exportDimensions(0, 500, 4000), /Invalid export dimensions/);
const pngHeader = Buffer.alloc(24);
Buffer.from([137, 80, 78, 71, 13, 10, 26, 10]).copy(pngHeader);
pngHeader.writeUInt32BE(13, 8);
pngHeader.write('IHDR', 12);
pngHeader.writeUInt32BE(6992, 16);
pngHeader.writeUInt32BE(4744, 20);
assert.deepEqual(pngDimensions(`data:image/png;base64,${pngHeader.toString('base64')}`), {width: 6992, height: 4744});
assert.throws(() => pngDimensions('data:image/png;base64,AAAA'), /PNG export failed/);
const png = {uri: 'data:image/png;base64,AAAA', width: 4000, height: 2700};
const svg = imageSvg(png);
assert.match(svg, /<image[^>]+href="data:image\/png;base64,AAAA"/);
assert.match(svg, /width="4000" height="2700"/);
assert.doesNotMatch(svg, /<circle|<line/);
assert.throws(() => imageSvg({...png, uri: 'https://example.com/image.png'}), /Invalid PNG/);
const oscillate = {from: 0, to: 30, motion: 'oscillate'};
assert.deepEqual([0, .25, .5, .75, 1].map(progress => animationAngle(progress, oscillate)), [0, 15, 30, 15, 0]);
assert.deepEqual([0, .5, 1].map(progress => animationAngle(progress, {from: -20, to: 40, motion: 'one-way'})), [-20, 10, 40]);
const ethene = [
  {index: 0, elem: 'C', x: 0, y: 0, z: 0, color: '#909090', bonds: [1, 2], bondOrder: [2, 1]},
  {index: 1, elem: 'C', x: 1.34, y: 0, z: 0, color: '#909090', bonds: [0], bondOrder: [2]},
  {index: 2, elem: 'O', x: -0.7, y: 1.2, z: 0, color: '#ff0d0d', bonds: [0], bondOrder: [1]},
];
const ballStick = moleculeGeometry(ethene, {kind: 'ball-stick', atomSize: 1, bondRadius: 0.14, bondMode: 'split', bondColor: '#b0b0b0'}, {C: 1.7, O: 1.52});
assert.equal(ballStick.spheres.length, 3);
assert.ok(Math.abs(ballStick.spheres[0].radius - 1.7 * 0.28) < 1e-12);
assert.equal(ballStick.cylinders.length, 4); // double C=C as two same-color sticks, C–O split into two colors
const doubleBond = ballStick.cylinders.filter(cylinder => cylinder.color === '#909090' && Math.abs(cylinder.radius - 0.14 / 2.5) < 1e-12);
assert.equal(doubleBond.length, 2);
assert.ok(Math.abs(Math.abs(doubleBond[0].start[1] - doubleBond[1].start[1]) - 2 * 0.14 / 2.5 * 1.5) < 1e-9); // offset in the molecular plane
const solidSticks = moleculeGeometry(ethene, {kind: 'stick', atomSize: 1, bondRadius: 0.2, bondMode: 'solid', bondColor: '#123456'}, {});
assert.ok(solidSticks.cylinders.every(cylinder => cylinder.color === '#123456'));
assert.equal(solidSticks.spheres.length, 3);
assert.equal(moleculeGeometry(ethene, {kind: 'sphere', atomSize: 2, bondRadius: 0.14, bondMode: 'split', bondColor: '#b0b0b0'}, {}).cylinders.length, 0);
assert.deepEqual(lightDirection(0, 0).map(v => Math.round(v * 1e12) / 1e12), [0, 0, 1]);
assert.deepEqual(lightDirection(90, 0).map(v => Math.round(v * 1e12) / 1e12), [1, 0, 0]);
assert.deepEqual(lightDirection(0, 90).map(v => Math.round(v * 1e12) / 1e12), [0, 1, 0]);
assert.equal(videoBitrate(640, 360, 24), 8e6);
assert.equal(videoBitrate(3840, 2160, 30), 37324800);
assert.equal(videoBitrate(3840, 2160, 60), 74649600);
assert.equal(videoBitrate(7680, 4320, 60), 80e6);
assert.ok(animationWidths.includes(3840) && animationWidths.includes(gifMaxWidth));
const rgba = new Uint8ClampedArray([255, 255, 255, 255, 0, 0, 0, 255]);
const palette = quantize(rgba, 256);
const gif = GIFEncoder();
gif.writeFrame(applyPalette(rgba, palette), 2, 1, {palette, delay: 100});
gif.writeFrame(applyPalette(rgba, palette), 2, 1, {palette, delay: 100});
gif.finish();
assert.equal(Buffer.from(gif.bytes().subarray(0, 6)).toString(), 'GIF89a');
assert.equal(gif.bytes().at(-1), 0x3b);
// Every example in the dropdown has a readable V2000 MOL file with matching counts.
const page = readFileSync(new URL('../index.html', import.meta.url), 'utf8');
const exampleFiles = [...page.matchAll(/<option value="([^"]+\.mol)"/g)].map(match => match[1]);
assert.ok(exampleFiles.length >= 20);
for (const file of exampleFiles) {
  const lines = readFileSync(new URL(`../assets/examples/${file}`, import.meta.url), 'utf8').split('\n');
  assert.match(lines[3], /V2000/, file);
  const [atoms, bonds] = [Number(lines[3].slice(0, 3)), Number(lines[3].slice(3, 6))];
  assert.ok(atoms > 0, file);
  for (const line of lines.slice(4, 4 + atoms)) assert.match(line.slice(31, 34).trim(), /^[A-Z][a-z]?$/, file);
  assert.equal(lines[4 + atoms + bonds].startsWith('M  ') || lines[4 + atoms + bonds] === '', true, file);
}

// Formula, mass and molecule counts.
const water = [{elem: 'O', bonds: [1, 2]}, {elem: 'H', bonds: [0]}, {elem: 'H', bonds: [0]}];
assert.deepEqual(structureFacts(water), {formula: 'H2O', mass: 1.008 * 2 + 15.999, atoms: 3, heavyAtoms: 1, bonds: 2, molecules: 1});
assert.equal(structureFacts([...water, {elem: 'Na', bonds: []}]).molecules, 2);
assert.equal(structureFacts([{elem: 'CL', bonds: []}]).formula, 'Cl');
assert.equal(structureFacts([{elem: 'X', bonds: []}]).mass, null);
assert.equal(hillFormula(formulaCounts('O2C13H18')), 'C13H18O2');
assert.equal(hillFormula(formulaCounts('ClNa')), 'ClNa');
assert.equal(formulaMass(formulaCounts('C13H18O2')).toFixed(2), '206.28');
assert.equal(hillFormula(formulaCounts('C2H3O2-')), 'C2H3O2');

// Cartoon ball-and-stick: connectivity is copied exactly, hydrogens sit outside chains, and cages use the projection.
function molAtoms(text) {
  const lines = text.split('\n');
  const n = Number(lines[3].slice(0, 3)), m = Number(lines[3].slice(3, 6));
  const atoms = lines.slice(4, 4 + n).map(line => ({elem: line.slice(31, 34).trim(), x: Number(line.slice(0, 10)), y: Number(line.slice(10, 20)), z: Number(line.slice(20, 30)), bonds: [], bondOrder: []}));
  for (const line of lines.slice(4 + n, 4 + n + m)) {
    const a = Number(line.slice(0, 3)) - 1, b = Number(line.slice(3, 6)) - 1, order = Number(line.slice(6, 9));
    atoms[a].bonds.push(b); atoms[a].bondOrder.push(order); atoms[b].bonds.push(a); atoms[b].bondOrder.push(order);
  }
  return atoms;
}
for (const file of readdirSync(new URL('../assets/examples/', import.meta.url)).filter(name => name.endsWith('.mol'))) {
  const atoms = molAtoms(readFileSync(new URL(`../assets/examples/${file}`, import.meta.url), 'utf8'));
  const bonds = bondList(atoms);
  const projected = projectionLayout(atoms, bonds);
  const {core} = splitHydrogens(atoms, bonds);
  const layout = completeLayout(atoms, bonds, core.map(i => projected.points[i]));
  const {svg, atoms: drawnAtoms, bonds: drawnBonds} = cartoonSvg(atoms, bonds, layout, {color: () => '#808080'});
  const pairs = [...svg.matchAll(/data-bond="(\d+)-(\d+)"/g)].map(match => `${match[1]}-${match[2]}`).sort();
  assert.deepEqual(pairs, bonds.map(([i, j]) => `${i}-${j}`).sort(), file);
  assert.equal(drawnAtoms, atoms.length, file);
  assert.equal(drawnBonds, bonds.length, file);
  assert.equal([...svg.matchAll(/data-atom=/g)].length, atoms.length, file);
  const noHydrogen = cartoonSvg(atoms, bonds, layout, {visible: atom => atom.elem !== 'H'});
  assert.equal(noHydrogen.atoms, atoms.filter(atom => atom.elem !== 'H').length, file);
}
const fullerene = molAtoms(readFileSync(new URL('../assets/examples/buckminsterfullerene.mol', import.meta.url), 'utf8'));
assert.equal(preferProjection(fullerene, bondList(fullerene)), true);
const cholesterol = molAtoms(readFileSync(new URL('../assets/examples/cholesterol.mol', import.meta.url), 'utf8'));
assert.equal(preferProjection(cholesterol, bondList(cholesterol)), false);
const chain = hydrogenDirections([Math.PI * 7 / 6, -Math.PI / 6], 2, 4, true);
assert.ok(chain.every(({angle}) => Math.sin(angle) > 0), 'CH2 hydrogens stay outside a zigzag chain');
assert.deepEqual(chain.map(({z}) => Math.sign(z)).sort(), [-1, 1]);
assert.equal(hydrogenDirections([0], 3, 4, true).length, 3);
assert.ok(ballScale('H') < ballScale('C') && ballScale('C') < ballScale('Zn'));
assert.equal(layoutMolblock([{elem: 'C'}, {elem: 'Q'}], [[0, 1, 2]], [0, 1], element => element !== 'Q').split('\n')[5].slice(31, 34).trim(), 'C');
const flatSvg = cartoonSvg([{elem: 'C'}, {elem: 'O'}], [[0, 1, 2]], {points: [[0, 0], [1, 0]], z: [0, 0]}, {width: 800, background: '#ffffff'}).svg;
assert.match(flatSvg, /width="800"/);
assert.equal([...flatSvg.matchAll(/<rect x="0"/g)].length >= 2, true, 'a double bond draws two rods');
console.log('Molecule parser, style, export, example, and cartoon checks passed');
