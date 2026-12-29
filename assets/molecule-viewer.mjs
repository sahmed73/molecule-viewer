import {GIFEncoder, quantize, applyPalette} from './gifenc.mjs';
import {Muxer, ArrayBufferTarget} from './mp4-muxer.mjs';
import {drawLabelCanvas, labelFonts} from './molecule-labels.mjs';
import {bondList, preferProjection, projectionLayout, rdkitLayout, cartoonSvg, loadRDKit, rdkitDrawing, structureMolblock} from './molecule-cartoon.mjs?v=4';
import {moleculeGeometry, lightDirection, atomAt} from './molecule-scene.mjs?v=2';
import {cellFromBounds, cartesian, fractional, wrapPosition, measure, indexDump, readDumpFrame, structureFacts, formulaCounts, formulaMass, hillFormula, elementSymbol} from './molecule-analysis.mjs?v=7';
import {guessBonds, wholeMolecules, fragments, unwrapChain, minimumImage, createBondTracker, pairKey, keyPair, indexBondFile, readBondFrame, bondStepFor} from './molecule-bonds.mjs?v=2';
import {parseXyz, indexXyz, readXyzFrame, parseCif, parsePoscar, parseCube, structure, structureFromFrame, elementFromMass, knownElement, cleanElement, detectFormat, fileAddress, maxAtoms} from './molecule-formats.mjs?v=3';
import {createRdf, meanSquaredDisplacement, toCsv, scaleColor, colorScales, categoryColor} from './molecule-plots.mjs?v=3';
import {createPlotter} from './molecule-plotter.mjs?v=3';
import {detectResult, looksLikeTable, hasStructure, readResult, xyzResult, vibrationFrames, comparePair, column} from './molecule-results.mjs?v=2';
import {countOpened, countUse, watchUse} from './molecule-usage.mjs?v=1';

export const animationWidths = [640, 960, 1280, 1920, 2560, 3840];
export const videoFrameRates = [24, 30, 60];
export const gifMaxWidth = 1920;
const gifFrameRate = 12;
// Above this size the standard renderer is too slow, so the fast one takes over.
const standardLimit = 20000;

const massElements = [
  [1.008, 'H'], [12.011, 'C'], [14.007, 'N'], [15.999, 'O'],
  [18.998, 'F'], [30.974, 'P'], [32.06, 'S'], [35.45, 'Cl'],
  [79.904, 'Br'], [126.904, 'I'], [28.085, 'Si'], [22.990, 'Na'],
];

const sectionNames = new Set([
  'Masses', 'Atoms', 'Bonds', 'Velocities', 'Angles', 'Dihedrals', 'Impropers',
  'Pair Coeffs', 'Bond Coeffs', 'Angle Coeffs', 'Dihedral Coeffs',
  'Improper Coeffs', 'PairIJ Coeffs', 'Atom Type Labels', 'Bond Type Labels',
]);

function positiveInt(value, label) {
  const number = Number(value);
  if (!Number.isSafeInteger(number) || number < 1) throw new Error(`Invalid ${label}: ${value}`);
  return number;
}

function nonnegativeInt(value, label) {
  const number = Number(value);
  if (!Number.isSafeInteger(number) || number < 0) throw new Error(`Invalid ${label}: ${value}`);
  return number;
}

function finiteNumber(value, label) {
  const number = Number(value);
  if (value === undefined || !Number.isFinite(number)) throw new Error(`Invalid ${label}: ${value}`);
  return number;
}

export function parseLammps(text) {
  const atoms = new Map();
  const bonds = [];
  const masses = new Map();
  const bounds = {};
  let tilt = [0, 0, 0];
  const general = {};
  let section = '';
  let style = 'full';
  let declaredAtoms;
  let declaredBonds;

  for (const [index, raw] of text.split(/\r?\n/).entries()) {
    const [body, comment = ''] = raw.split('#', 2);
    const line = body.trim();
    if (!line) continue;
    const sectionName = [...sectionNames].find(name => line === name);
    if (sectionName) {
      section = sectionName;
      if (section === 'Atoms') {
        // Accelerated styles write a suffix, as in full/kk.
        style = (comment.trim().split(/\s+/)[0] || 'full').replace(/\/(kk|omp|intel|gpu|opt)$/, '');
        if (!['full', 'molecular', 'atomic', 'charge'].includes(style)) {
          throw new Error(`Unsupported atom style “${style}”. Use full, molecular, atomic, or charge.`);
        }
      }
      continue;
    }
    const columns = line.split(/\s+/);
    const where = `line ${index + 1}`;
    if (/^\d+ atoms$/.test(line)) declaredAtoms = positiveInt(columns[0], 'atom count');
    else if (/^\d+ bonds$/.test(line)) declaredBonds = Number(columns[0]);
    else if (/^[-+\d.eE]+\s+[-+\d.eE]+\s+[xyz]lo\s+[xyz]hi$/.test(line)) {
      const axis = columns[2][0];
      bounds[axis] = [finiteNumber(columns[0], where), finiteNumber(columns[1], where)];
    } else if (/^[-+\d.eE]+\s+[-+\d.eE]+\s+[-+\d.eE]+\s+xy\s+xz\s+yz$/.test(line)) {
      tilt = columns.slice(0, 3).map(value => finiteNumber(value, where));
    } else if (/\b(?:avec|bvec|cvec|abc origin)$/.test(line)) {
      const key = columns.slice(3).join(' ');
      if (!['avec', 'bvec', 'cvec', 'abc origin'].includes(key) || general[key]) throw new Error(`Invalid cell definition on ${where}`);
      general[key] = columns.slice(0, 3).map(value => finiteNumber(value, where));
    } else if (section === 'Masses' && /^\d+\s/.test(line)) {
      const type = positiveInt(columns[0], 'atom type');
      const mass = finiteNumber(columns[1], where);
      if (mass <= 0) throw new Error(`Invalid mass on ${where}`);
      const symbol = comment.trim().match(/(?:^|\/\s*)(Cl|Br|Si|Na|[HCNOFPSI])(?:\b|\d|[_-])/i)?.[1];
      const closest = massElements.reduce((a, b) => Math.abs(b[0] - mass) < Math.abs(a[0] - mass) ? b : a);
      masses.set(type, symbol ? symbol[0].toUpperCase() + symbol.slice(1).toLowerCase() : Math.abs(closest[0] - mass) < 0.5 ? closest[1] : elementFromMass(mass));
    } else if (section === 'Atoms' && /^\d+\s/.test(line)) {
      const layouts = {full: [7, 2, 4], molecular: [6, 2, 3], atomic: [5, 1, 2], charge: [6, 1, 3]};
      const [length, typeAt, xyzAt] = layouts[style];
      if (columns.length !== length && columns.length !== length + 3) throw new Error(`Invalid ${style} atom on ${where}`);
      const id = positiveInt(columns[0], 'atom ID');
      if (atoms.has(id)) throw new Error(`Duplicate atom ID ${id}`);
      const type = positiveInt(columns[typeAt], 'atom type');
      const xyz = columns.slice(xyzAt, xyzAt + 3).map(value => finiteNumber(value, where));
      const image = columns.length === length + 3 ? columns.slice(length).map(Number) : null;
      if (image?.some(value => !Number.isSafeInteger(value))) throw new Error(`Invalid image flags on ${where}`);
      const symbol = comment.trim().match(/(?:^|\/\s*)(Cl|Br|Si|Na|[HCNOFPSI])(?:\b|\d|[_-])/i)?.[1];
      atoms.set(id, {id, type, molId: ['full', 'molecular'].includes(style) ? nonnegativeInt(columns[1], 'molecule ID') : null, charge: ['full', 'charge'].includes(style) ? finiteNumber(columns[style === 'full' ? 3 : 2], where) : null, xyz, image, symbol: symbol ? symbol[0].toUpperCase() + symbol.slice(1).toLowerCase() : null});
    } else if (section === 'Bonds' && /^\d+\s/.test(line)) {
      if (columns.length !== 4) throw new Error(`Invalid bond on ${where}`);
      bonds.push([positiveInt(columns[2], 'bond atom ID'), positiveInt(columns[3], 'bond atom ID')]);
    } else if (/^[A-Za-z][A-Za-z\s]*$/.test(line)) {
      section = '';
    }
  }

  if (!atoms.size) throw new Error('No atoms found. Check the Atoms section and atom style.');
  if (atoms.size > maxAtoms) throw new Error(`This viewer supports up to ${maxAtoms.toLocaleString('en-US')} atoms per file.`);
  if (declaredAtoms !== undefined && declaredAtoms !== atoms.size) throw new Error(`Header says ${declaredAtoms} atoms; found ${atoms.size}.`);
  if (declaredBonds !== undefined && declaredBonds !== bonds.length) throw new Error(`Header says ${declaredBonds} bonds; found ${bonds.length}.`);
  for (const [a, b] of bonds) if (!atoms.has(a) || !atoms.has(b) || a === b) throw new Error(`Bond refers to an invalid atom: ${a}–${b}`);

  const dimensions = ['x', 'y', 'z'].map(axis => {
    if (!bounds[axis]) return null;
    const size = bounds[axis][1] - bounds[axis][0];
    if (size <= 0) throw new Error(`Invalid ${axis} box bounds.`);
    return size;
  });
  if (dimensions.some(size => size === null) && dimensions.some(size => size !== null)) throw new Error('Incomplete simulation box bounds.');
  if (Object.keys(general).length && (dimensions.some(size => size !== null) || tilt.some(Boolean))) throw new Error('Cannot mix general and restricted cell definitions.');
  const cell = Object.keys(general).length ? {origin:general['abc origin'] || [0,0,0], vectors:[general.avec || [1,0,0], general.bvec || [0,1,0], general.cvec || [0,0,1]]} : dimensions.every(size => size !== null) ? cellFromBounds(bounds, tilt) : null;
  if (cell) fractional(cell, cell.origin);
  if (!cell && tilt.some(Boolean)) throw new Error('Tilt factors require box bounds.');
  for (const atom of atoms.values()) {
    atom.elem = atom.symbol || masses.get(atom.type) || 'X';
    atom.wrapped = cell ? wrapPosition(cell, atom.xyz) : [...atom.xyz];
    if (atom.image && cell) {
      atom.xyz = atom.xyz.map((value, axis) => value + cell.vectors.reduce((sum, vector, i) => sum + vector[axis] * atom.image[i], 0));
    }
  }

  // shortcut: bond unwrapping assumes each fractional span is below half a cell; use image flags for longer bonds.
  if (cell && bonds.length && ![...atoms.values()].some(atom => atom.image)) {
    const adjacent = new Map([...atoms.keys()].map(id => [id, []]));
    for (const [a, b] of bonds) { adjacent.get(a).push(b); adjacent.get(b).push(a); }
    const seen = new Set();
    for (const start of atoms.keys()) {
      if (seen.has(start)) continue;
      seen.add(start);
      const queue = [start];
      for (let head = 0; head < queue.length; head++) {
        const current = atoms.get(queue[head]);
        for (const id of adjacent.get(current.id)) {
          if (seen.has(id)) continue;
          const next = atoms.get(id);
          const from = fractional(cell, current.xyz), to = fractional(cell, next.xyz);
          next.xyz = cartesian(cell, to.map((value, axis) => value - Math.round(value - from[axis])));
          seen.add(id);
          queue.push(id);
        }
      }
    }
  }

  const list = [...atoms.values()];
  const positions = new Map(list.map((atom, index) => [atom.id, index]));
  const modelAtoms = list.map(atom => ({elem: atom.elem, serial: atom.id, lammpsType: atom.type, moleculeId: atom.molId, charge: atom.charge, wrapped: atom.wrapped, unwrapped: atom.xyz, x: atom.xyz[0], y: atom.xyz[1], z: atom.xyz[2], bonds: [], bondOrder: []}));
  for (const [a, b] of bonds) {
    const i = positions.get(a), j = positions.get(b);
    modelAtoms[i].bonds.push(j); modelAtoms[i].bondOrder.push(1);
    modelAtoms[j].bonds.push(i); modelAtoms[j].bondOrder.push(1);
  }
  return {atoms: modelAtoms, bounds, cell, unknownTypes: [...new Set(list.filter(atom => atom.elem === 'X').map(atom => atom.type))], bondCount: bonds.length};
}

export function moleculeStyle(kind, atomSize, bondRadius, bondMode, bondColor) {
  const stick = {radius: bondRadius};
  if (bondMode === 'solid') stick.color = bondColor;
  if (kind === 'sphere') return {sphere: {scale: 0.65 * atomSize}};
  if (kind === 'stick') return {stick};
  return {stick, sphere: {scale: 0.28 * atomSize}};
}

export function boxEdges(bounds) {
  if (bounds.cell) {
    const point = fractional => { const p = cartesian(bounds.cell, fractional); return {x: p[0], y: p[1], z: p[2]}; };
    const edges = [];
    for (let axis = 0; axis < 3; axis++) for (let first = 0; first <= 1; first++) for (let second = 0; second <= 1; second++) {
      const start = [0, 0, 0], other = [0, 1, 2].filter(i => i !== axis); start[other[0]] = first; start[other[1]] = second;
      const end = [...start]; end[axis] = 1; edges.push({start: point(start), end: point(end)});
    }
    return edges;
  }
  const edges = [];
  for (const axis of ['x', 'y', 'z']) {
    const [a, b] = ['x', 'y', 'z'].filter(key => key !== axis);
    for (const first of [0, 1]) for (const second of [0, 1]) {
      const start = {x: bounds.x[0], y: bounds.y[0], z: bounds.z[0]};
      start[a] = bounds[a][first];
      start[b] = bounds[b][second];
      edges.push({start, end: {...start, [axis]: bounds[axis][1]}});
    }
  }
  return edges;
}

export function exportDimensions(viewWidth, viewHeight, outputWidth) {
  if (![viewWidth, viewHeight, outputWidth].every(value => Number.isFinite(value) && value > 0)) throw new Error('Invalid export dimensions.');
  return {width: Math.round(outputWidth), height: Math.round(outputWidth * viewHeight / viewWidth)};
}

export function videoBitrate(width, height, fps) {
  return Math.round(Math.min(80e6, Math.max(8e6, width * height * fps * 0.15)));
}

export function animationAngle(progress, {from, to, motion}) {
  const position = Math.max(0, Math.min(1, progress));
  return from + (to - from) * (motion === 'oscillate' ? 1 - Math.abs(2 * position - 1) : position);
}

export function pngDimensions(uri) {
  const prefix = 'data:image/png;base64,';
  if (typeof uri !== 'string' || !uri.startsWith(prefix)) throw new Error('PNG export failed.');
  const header = atob(uri.slice(prefix.length, prefix.length + 32));
  if (header.length < 24 || header.charCodeAt(0) !== 137 || header.slice(1, 4) !== 'PNG' || header.slice(12, 16) !== 'IHDR') throw new Error('PNG export failed.');
  const read32 = offset => header.charCodeAt(offset) * 2 ** 24 + header.charCodeAt(offset + 1) * 2 ** 16 + header.charCodeAt(offset + 2) * 256 + header.charCodeAt(offset + 3);
  const width = read32(16), height = read32(20);
  if (!width || !height) throw new Error('PNG export failed.');
  return {width, height};
}

export function copyPngToClipboard(render, clipboard) {
  if (!clipboard?.write || typeof ClipboardItem !== 'function') throw new Error('Image copying is not available in this browser. Save the PNG instead.');
  const image = Promise.resolve().then(render);
  const blob = image.then(async result => (await fetch(result.uri)).blob());
  try {
    const copy = clipboard.write([new ClipboardItem({'image/png': blob})]);
    return Promise.all([image, blob, copy]).then(([result]) => result);
  } catch (error) {
    blob.catch(() => {});
    throw error;
  }
}

export function imageSvg({uri, width, height}) {
  if (!uri.startsWith('data:image/png;base64,') || ![width, height].every(value => Number.isSafeInteger(value) && value > 0)) throw new Error('Invalid PNG for SVG export.');
  return `<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}"><image width="${width}" height="${height}" href="${uri}"/></svg>`;
}

export async function imagePdf({uri, width, height}) {
  if (!uri.startsWith('data:image/png;base64,') || ![width, height].every(value => Number.isSafeInteger(value) && value > 0)) throw new Error('Invalid PNG for PDF export.');
  if (typeof CompressionStream === 'undefined') throw new Error('This browser cannot create lossless PDFs.');
  const image = new Image();
  image.src = uri;
  await image.decode();
  const canvas = document.createElement('canvas');
  canvas.width = width;
  canvas.height = height;
  const context = canvas.getContext('2d', {willReadFrequently: true});
  if (!context) throw new Error('Could not read the PNG image.');
  context.fillStyle = '#ffffff';
  context.fillRect(0, 0, width, height);
  context.drawImage(image, 0, 0);
  const rgba = context.getImageData(0, 0, width, height).data;
  const rgb = new Uint8Array(width * height * 3);
  for (let source = 0, target = 0; source < rgba.length; source += 4) {
    rgb[target++] = rgba[source];
    rgb[target++] = rgba[source + 1];
    rgb[target++] = rgba[source + 2];
  }
  const compressed = new Uint8Array(await new Response(new Blob([rgb]).stream().pipeThrough(new CompressionStream('deflate'))).arrayBuffer());
  const pageWidth = 792;
  const pageHeight = Math.round(pageWidth * height / width);
  const commands = `q\n${pageWidth} 0 0 ${pageHeight} 0 0 cm\n/Im0 Do\nQ\n`;
  const encoder = new TextEncoder();
  const chunks = [];
  const offsets = [0];
  let length = 0;
  const write = value => {
    const bytes = typeof value === 'string' ? encoder.encode(value) : value;
    chunks.push(bytes);
    length += bytes.length;
  };
  const object = (number, values) => {
    offsets.push(length);
    write(`${number} 0 obj\n`);
    values.forEach(write);
    write('\nendobj\n');
  };
  write('%PDF-1.4\n');
  object(1, ['<< /Type /Catalog /Pages 2 0 R >>']);
  object(2, ['<< /Type /Pages /Kids [3 0 R] /Count 1 >>']);
  object(3, [`<< /Type /Page /Parent 2 0 R /MediaBox [0 0 ${pageWidth} ${pageHeight}] /Resources << /XObject << /Im0 5 0 R >> >> /Contents 4 0 R >>`]);
  object(4, [`<< /Length ${commands.length} >>\nstream\n`, commands, 'endstream']);
  object(5, [`<< /Type /XObject /Subtype /Image /Width ${width} /Height ${height} /ColorSpace /DeviceRGB /BitsPerComponent 8 /Filter /FlateDecode /Length ${compressed.length} >>\nstream\n`, compressed, '\nendstream']);
  const xref = length;
  write(`xref\n0 ${offsets.length}\n0000000000 65535 f \n`);
  offsets.slice(1).forEach(offset => write(`${String(offset).padStart(10, '0')} 00000 n \n`));
  write(`trailer\n<< /Root 1 0 R /Size ${offsets.length} >>\nstartxref\n${xref}\n%%EOF\n`);
  return new Blob(chunks, {type: 'application/pdf'});
}

if (typeof document !== 'undefined') {
  const $ = id => document.getElementById(id);
  const params = new URLSearchParams(location.search);
  const embedded = params.get('embed') === '1';
  document.body.classList.toggle('is-embed', embedded);
  const formedColor = '#1a9850', brokenColor = '#d73027';
  let autoFast = false;
  const status = $('molecule-status');
  const viewer = window.$3Dmol?.createViewer('molecule-canvas', {backgroundColor: 'white'});
  let hasModel = false;
  let box = null;
  let loadId = 0;
  let modelAtoms = [];
  let measurements = [];
  let trajectory = [];
  let indexedDump = null;
  let frameRequest = 0;
  let frameLoading = false;
  let displayedFrame = 0;
  let trajectoryTimer = null;
  let currentLabel = '';
  let shareSource = null;
  let drawing2d = null;
  let rdkitReady = false;
  let rdkitPing = null;
  let rdkitPingedAt = 0;
  let structureVersion = 0;
  let cartoonState = {key: '', layout: null, note: '', request: 0};
  let cartoonSourceNote = '';
  let currentMolblock = null;
  // Bonds: basePairs come from the file; bondPairs are the ones for the current frame, including any that cross the box edge.
  let basePairs = [], bondPairs = [], bondFile = null, referenceKeys = null, bondChanges = {formed: [], broken: []}, bondEvents = [];
  let fromDataFile = false, currentStep = null, fragmentIds = null, overlayShapes = [], cubeData = null, cubeShapes = [], exportLabels = null;
  // Calculation output: what was read, the elements on screen, and the frames set aside while a vibration plays.
  let results = [], frameElements = null, mixedFrames = false, rebuilding = false, vibration = null, arrows = null;
  // The structure gets narrower or wider when the plot opens or closes.
  let layoutRequest = null;
  const fitLayout = () => { cancelAnimationFrame(layoutRequest); layoutRequest = requestAnimationFrame(() => { if (exporting || !viewer) return; viewer.resize(); sizeStudio(); if (hasModel) { fitView(); viewer.render(); } drawLegend(); updateAtomLabels(); }); };
  const plotter = createPlotter({$, layoutChanged: fitLayout, message, download: downloadBlob, currentFrame: () => displayedFrame, showFrame: async frame => { stopTrajectory(); await stopVibration(); setFrame(frame); }});
  const elementColors = new Map();
  const colorPresets = {
    classic: {C: '#909090', H: '#ffffff', O: '#ff0d0d', N: '#3050f8'},
    soft: {C: '#65717d', H: '#f2f2f2', O: '#df7979', N: '#729ce8'},
    contrast: {C: '#222222', H: '#f5f5f5', O: '#d91e18', N: '#0057d9'},
    vibrant: {C: '#4b5563', H: '#ffe599', O: '#ff3b30', N: '#00a6fb'},
    earth: {C: '#795548', H: '#fff1d6', O: '#d76742', N: '#477b93'},
    'deep-blue': {C: '#2b4965', H: '#e1ecf8', O: '#e97373', N: '#3d87bd'},
    'sea-glass': {C: '#286267', H: '#ddf4ef', O: '#ed8d79', N: '#48a9a6'},
    forest: {C: '#36543e', H: '#e9f2d9', O: '#d67a55', N: '#71a875'},
    sage: {C: '#606d56', H: '#f1f4e7', O: '#d88b72', N: '#9aaf7b'},
    lavender: {C: '#5d5579', H: '#f0eafa', O: '#db799f', N: '#8c8fe1'},
    neon: {C: '#25243a', H: '#e8ff54', O: '#ff2e91', N: '#1bdbe5'},
    grayscale: {C: '#2b2b2b', H: '#f2f2f2', O: '#686868', N: '#b5b5b5'},
    sunset: {C: '#54345f', H: '#ffe1b8', O: '#fa6a3c', N: '#a755ae'},
    citrus: {C: '#556126', H: '#fff6b5', O: '#ff981f', N: '#a6cb26'},
    berry: {C: '#5c2445', H: '#fce0ed', O: '#df2f6a', N: '#8442a9'},
    glacier: {C: '#355666', H: '#ecfbff', O: '#8ad4e4', N: '#456bd0'},
    desert: {C: '#806348', H: '#f7e9c9', O: '#cc794b', N: '#a6a063'},
    tropical: {C: '#15594b', H: '#eaffdf', O: '#f05f45', N: '#49b77e'},
    primary: {C: '#243b6b', H: '#fff9d6', O: '#e53935', N: '#f4c20d'},
    candy: {C: '#7f6384', H: '#fff3f8', O: '#ff729c', N: '#55b8e5'},
  };
  const materialPresets = {
    matte: {roughness: 0.9, metalness: 0, clearcoat: 0, reflections: 0.05},
    satin: {roughness: 0.5, metalness: 0, clearcoat: 0.2, reflections: 0.08},
    plastic: {roughness: 0.35, metalness: 0, clearcoat: 0.5, reflections: 0.12},
    glossy: {roughness: 0.18, metalness: 0, clearcoat: 1, reflections: 0.2},
    mirror: {roughness: 0.05, metalness: 0, clearcoat: 1, reflections: 0.5},
    metallic: {roughness: 0.3, metalness: 0.85, clearcoat: 0.3, reflections: 0.6},
  };
  const atomOverrides = new Map();
  const labelColors = new Map();
  const hiddenLabelElements = new Set();
  let studio = null;
  let studioKind = '';
  let studioRequest = null;
  let studioDirty = false;
  let lastStudioKey = '';
  let selectedAtom = -1;
  let animationBusy = false;
  let exporting = false;
  let cancelPreview = null;
  const webCodecs = typeof VideoEncoder === 'function' && typeof VideoFrame === 'function';
  const videoFormat = typeof MediaRecorder === 'function' && typeof MediaRecorder.isTypeSupported === 'function' && typeof HTMLCanvasElement.prototype.captureStream === 'function'
    ? [['video/mp4;codecs=avc1.42E01E', 'mp4'], ['video/webm;codecs=vp9', 'webm'], ['video/webm;codecs=vp8', 'webm'], ['video/webm', 'webm']].find(([mime]) => MediaRecorder.isTypeSupported(mime))
    : null;
  if (!webCodecs && !videoFormat) $('molecule-save-video').title = 'Video recording is unavailable in this browser.';

  function message(text, error = false) {
    status.textContent = text;
    status.classList.toggle('error', error);
  }

  function colorHex(value) {
    if (typeof value === 'string' && /^#[\da-f]{6}$/i.test(value)) return value;
    const number = Number(value);
    return `#${(Number.isFinite(number) ? number : 0xff1493).toString(16).padStart(6, '0').slice(-6)}`;
  }

  function updatePickedAtom() {
    const atom = modelAtoms[selectedAtom];
    $('molecule-selected-label').textContent = atom ? `Selected atom: ${atom.elem} ${atom.serial ?? selectedAtom + 1}` : 'Selected atom: none';
    $('molecule-atom-info').hidden = !atom; $('molecule-atom-info').textContent = atom ? [atom.elem, `ID ${atom.serial ?? selectedAtom + 1}`, atom.lammpsType != null && `type ${atom.lammpsType}`, atom.moleculeId != null && `molecule ${atom.moleculeId}`, atom.charge != null && `charge ${atom.charge}`].filter(Boolean).join(' · ') : 'No atom selected.';
    $('molecule-picked-color').disabled = !atom;
    $('molecule-picked-reset').disabled = !atom || !atomOverrides.has(selectedAtom);
    if (atom) $('molecule-picked-color').value = atomOverrides.get(selectedAtom) || elementColors.get(atom.elem);
  }

  function labelColor(atom) {
    const mode = $('molecule-label-color-mode').value;
    if (mode === 'atom') return colorHex(atom.color);
    if (mode === 'element') return labelColors.get(atom.elem) || colorHex(atom.color);
    return $('molecule-label-text-color').value;
  }

  function labelEntries() {
    const enabled = $('molecule-labels').getAttribute('aria-pressed') === 'true';
    const atoms = modelAtoms.map((atom, index) => ({atom, index})).filter(({atom}) => visibleAtom(atom));
    const heavyAtoms = atoms.filter(({atom}) => atom.elem !== 'H');
    const scoped = $('molecule-label-scope').value === 'all' || !heavyAtoms.length ? atoms : heavyAtoms;
    const perElement = $('molecule-label-color-mode').value === 'element';
    const eligible = perElement ? scoped.filter(({atom}) => !hiddenLabelElements.has(atom.elem)) : scoped;
    // shortcut: sample labels above 120 atoms; use viewport culling if dense structures need every label.
    const stride = Math.max(1, Math.ceil(eligible.length / 120));
    const entries = [];
    if (enabled) for (let position = 0; position < eligible.length; position += stride) {
      const {atom, index} = eligible[position];
      if (index !== selectedAtom) entries.push({text: atom.elem, atom});
    }
    if (selectedAtom >= 0 && visibleAtom(modelAtoms[selectedAtom]) && !(measurements.length === Number($('molecule-measure').value) && measurements.at(-1) === selectedAtom)) {
      const atom = modelAtoms[selectedAtom];
      entries.push({text: `${atom.elem} ${atom.serial ?? selectedAtom + 1}`, atom});
    }
    const count = Number($('molecule-measure').value);
    if (count && measurements.length === count) {
      try {
        const value = measure(measuredPoints());
        entries.push({text: `${value.toFixed(3)}${count === 2 ? ' (input units)' : '°'}`, atom: modelAtoms[measurements[count - 1]]});
      } catch { /* Degenerate geometry has no measurement label. */ }
    }
    $('molecule-label-note').hidden = !enabled || eligible.length <= 120;
    return entries;
  }

  function measuredPoints() {
    const points = measurements.map(index => { const atom = modelAtoms[index]; return [atom.x, atom.y, atom.z]; });
    return box?.cell && $('molecule-periodic').checked ? unwrapChain(box.cell, points) : points;
  }

  // Label sizes in output pixels; scale is output pixels per CSS pixel.
  function labelDrawStyle(scale) {
    return {
      fontSize: Number($('molecule-label-size').value) * scale,
      fontFamily: $('molecule-label-font').value,
      fontWeight: Number($('molecule-label-weight').value),
      background: $('molecule-label-bg-color').value,
      backgroundOpacity: Number($('molecule-label-opacity').value),
      padding: 4 * scale,
      outlineWidth: Number($('molecule-label-outline').value) * scale,
      outlineColor: $('molecule-label-outline-color').value,
      offset: 10 * scale,
    };
  }

  const viewerPixelRatio = () => viewer.getCanvas().width / viewer.getCanvas().clientWidth;
  const screenScale = () => studioOn() ? window.devicePixelRatio || 1 : viewerPixelRatio();

  // Labels are drawn at output resolution (sharp on screen and in exports); pixelRatio is the 3Dmol renderer's, which sizes its sprites.
  function updateAtomLabels(scale = exportLabels?.scale ?? screenScale(), pixelRatio = exportLabels?.pixelRatio ?? viewerPixelRatio()) {
    viewer.removeAllLabels();
    const entries = labelEntries();
    const style = labelDrawStyle(scale);
    if (studioOn()) {
      studio.setLabels(entries.map(({text, atom}) => ({text, position: [atom.x, atom.y, atom.z], color: labelColor(atom)})), style);
      studioDirty = true;
    } else {
      for (const {text, atom} of entries) {
        const label = viewer.addLabel(text, {position: atom, alignment: 'bottomCenter', screenOffset: {x: 0, y: -style.offset}, inFront: true}, undefined, true);
        drawLabelCanvas(label.canvas, text, {...style, color: labelColor(atom)});
        label.sprite.material.map.needsUpdate = true;
        label.sprite.scale.set(1 / pixelRatio, 1 / pixelRatio, 1);
      }
    }
    viewer.render();
  }

  function showLabelColors() {
    const mode = $('molecule-label-color-mode').value;
    const list = $('molecule-label-element-colors');
    $('molecule-label-text-color-row').hidden = mode !== 'solid';
    list.hidden = mode !== 'element';
    list.replaceChildren();
    if (mode !== 'element') return;
    const elements = [...new Set(modelAtoms.map(atom => atom.elem))].sort();
    if (!elements.length) list.textContent = 'Load a molecule to choose label colors.';
    for (const elem of elements) {
      if (!labelColors.has(elem)) labelColors.set(elem, elementColors.get(elem));
      const row = document.createElement('span');
      const show = document.createElement('input');
      const input = document.createElement('input');
      show.type = 'checkbox';
      show.checked = !hiddenLabelElements.has(elem);
      show.setAttribute('aria-label', `Show ${elem} labels`);
      show.title = `Show ${elem} labels`;
      input.type = 'color';
      input.value = labelColors.get(elem);
      input.disabled = !show.checked;
      input.setAttribute('aria-label', `${elem} label text color`);
      show.addEventListener('change', () => {
        if (show.checked) hiddenLabelElements.delete(elem);
        else hiddenLabelElements.add(elem);
        input.disabled = !show.checked;
        if (hasModel) updateAtomLabels();
      });
      input.addEventListener('input', () => {
        labelColors.set(elem, input.value);
        if (hasModel) updateAtomLabels();
      });
      const name = document.createElement('label');
      name.textContent = elem;
      name.prepend(show);
      row.append(name, input);
      list.append(row);
    }
  }

  function showElementColors() {
    const list = $('molecule-element-colors');
    list.replaceChildren();
    for (const elem of [...new Set(modelAtoms.map(atom => atom.elem))].sort()) {
      const label = document.createElement('label');
      const input = document.createElement('input');
      label.textContent = elem;
      input.type = 'color';
      input.value = elementColors.get(elem);
      input.setAttribute('aria-label', `${elem} atom color`);
      input.addEventListener('input', () => {
        elementColors.set(elem, input.value);
        $('molecule-element-preset').value = '';
        if (hasModel) applyStyle(viewer.getModel());
        updatePickedAtom();
      });
      label.append(input);
      list.append(label);
    }
  }

  function applyStyle(model) {
    fragmentIds = null;
    modelAtoms.forEach((atom, index) => { atom.color = atomColor(atom, index); });
    // The fast renderer draws everything itself, so 3Dmol only keeps the camera and the atoms.
    model.setStyle({}, rendererMode() === 'fast' ? {} : moleculeStyle($('molecule-style').value, Number($('molecule-atom-size').value), Number($('molecule-bond-radius').value), $('molecule-bond-mode').value, $('molecule-bond-color').value));
    const hidden = modelAtoms.filter(atom => !visibleAtom(atom)).map(atom => atom.index);
    if (hidden.length && rendererMode() !== 'fast') model.setStyle({index: hidden}, {});
    syncStudioScene();
    drawLegend();
    if ($('molecule-label-color-mode').value === 'atom') updateAtomLabels();
    else viewer.render();
    syncCartoon();
  }

  // Lines drawn on top of the atoms: the box, the measurement, and bonds that formed or broke.
  function overlayCylinders() {
    const result = [], position = atom => [atom.x, atom.y, atom.z];
    if (box && $('molecule-box').checked) {
      const radius = Number($('molecule-box-radius').value), color = $('molecule-box-color').value;
      for (const {start, end} of boxEdges(box)) result.push({start: [start.x, start.y, start.z], end: [end.x, end.y, end.z], radius, color});
    }
    result.push(...arrowCylinders());
    const points = measuredPoints();
    for (let i = 1; i < points.length; i++) result.push({start: points[i - 1], end: points[i], radius: 0.06, color: '#e19a21'});
    if (changesOn()) {
      const thickness = Number($('molecule-bond-radius').value), kind = $('molecule-style').value;
      const wide = kind === 'sphere' ? 0.3 : thickness * 1.5;
      const ends = ([i, j]) => {
        if (!visibleAtom(modelAtoms[i]) || !visibleAtom(modelAtoms[j])) return null;
        const a = position(modelAtoms[i]), b = position(modelAtoms[j]);
        return box?.cell ? unwrapChain(box.cell, [a, b]) : [a, b];
      };
      for (const pair of bondChanges.formed) { const e = ends(pair); if (e) result.push({start: e[0], end: e[1], radius: wide, color: formedColor}); }
      for (const pair of bondChanges.broken) {
        const e = ends(pair); if (!e) continue;
        const at = f => e[0].map((x, k) => x + (e[1][k] - x) * f);
        for (let k = 0; k < 5; k++) result.push({start: at((k + 0.2) / 5), end: at((k + 0.8) / 5), radius: thickness * 0.6, color: brokenColor});
      }
    }
    return result;
  }

  function drawBox() {
    for (const shape of overlayShapes) viewer.removeShape(shape);
    const point = ([x, y, z]) => ({x, y, z});
    overlayShapes = overlayCylinders().map(({start, end, radius, color}) => viewer.addCylinder({start: point(start), end: point(end), radius, color}));
    syncStudioScene();
    viewer.render();
  }

  function renderSettings() {
    const number = id => Number($(id).value);
    return {
      material: {roughness: number('molecule-roughness'), metalness: number('molecule-metalness'), clearcoat: number('molecule-clearcoat'), reflections: number('molecule-reflections')},
      key: {brightness: number('molecule-light-brightness'), azimuth: number('molecule-light-azimuth'), elevation: number('molecule-light-elevation'), color: $('molecule-light-color').value},
      fill: number('molecule-fill-light'),
      rim: number('molecule-rim-light'),
      ambient: number('molecule-ambient-light'),
      shadows: {enabled: $('molecule-shadows').checked, softness: number('molecule-shadow-softness'), strength: number('molecule-shadow-strength'), backdrop: $('molecule-backdrop-shadow').checked},
      ao: {enabled: $('molecule-ao').checked, radius: number('molecule-ao-radius'), intensity: number('molecule-ao-strength')},
      toneMapping: $('molecule-tone-mapping').value,
      exposure: number('molecule-exposure'),
      fog: $('molecule-fog').checked,
      fov: number('molecule-fov'),
      projection: $('molecule-projection').value,
      background: {color: $('molecule-background').value, transparent: $('molecule-transparent').checked},
      outline: {enabled: $('molecule-outline').checked, width: number('molecule-outline-width'), color: $('molecule-outline-color').value},
    };
  }

  // Light direction, brightness, and color, camera, fog, background, and outline also drive the standard 3Dmol renderer.
  function applyRenderSettings() {
    if (!viewer) return;
    const settings = renderSettings();
    const light = viewer.scene?.children.find(child => child.intensity !== undefined && child.color && child.position);
    if (light) {
      light.position.set(...lightDirection(settings.key.azimuth, settings.key.elevation));
      light.intensity = settings.key.brightness;
      const value = parseInt(settings.key.color.slice(1), 16);
      Object.assign(light.color, {r: (value >> 16 & 255) / 255, g: (value >> 8 & 255) / 255, b: (value & 255) / 255});
    }
    viewer.setCameraParameters({fov: settings.fov});
    viewer.setProjection(settings.projection);
    viewer.config.disableFog = !settings.fog;
    viewer.setBackgroundColor(settings.background.color, settings.background.transparent ? 0 : 1);
    viewer.setViewStyle(settings.outline.enabled ? {style: 'outline', color: settings.outline.color, width: settings.outline.width} : {style: 'none'});
    viewer.render();
    if (studio) {
      studio.setSettings(settings);
      studioDirty = true;
    }
  }

  const rendererMode = () => $('molecule-renderer').value;
  // True while three.js draws the view, with either the studio or the fast renderer.
  function studioOn() {
    return !!studio && studioKind === rendererMode();
  }

  function cameraState() {
    const camera = viewer.camera;
    return {
      view: viewer.getView(), cameraZ: camera.position.z, projection: Array.from(camera.projectionMatrix.elements),
      near: camera.near, far: camera.far, ortho: !!camera.ortho, fogNear: viewer.scene.fog.near, fogFar: viewer.scene.fog.far,
    };
  }

  function studioFrame() {
    if (!studioOn()) {
      studioRequest = null;
      return;
    }
    if (!exporting && hasModel) {
      const state = cameraState();
      const key = `${state.view.join()}|${state.projection.join()}|${state.fogNear}`;
      if (studioDirty || key !== lastStudioKey) {
        studio.render(state);
        lastStudioKey = key;
        studioDirty = false;
      }
    }
    studioRequest = requestAnimationFrame(studioFrame);
  }

  function syncStudioScene() {
    if (!studioOn()) return;
    const geometry = moleculeGeometry(modelAtoms.filter(visibleAtom), {
      kind: $('molecule-style').value, atomSize: Number($('molecule-atom-size').value), bondRadius: Number($('molecule-bond-radius').value),
      bondMode: $('molecule-bond-mode').value, bondColor: $('molecule-bond-color').value,
    }, window.$3Dmol?.GLModel?.vdwRadii || {});
    geometry.cylinders.push(...overlayCylinders());
    studio.setScene(geometry);
    studioDirty = true;
  }

  function sizeStudio() {
    if (!studioOn()) return;
    const container = $('molecule-canvas');
    studio.setSize(container.clientWidth, container.clientHeight, window.devicePixelRatio || 1);
    studioDirty = true;
  }

  async function setRenderer() {
    if (rendererMode() === 'standard' && modelAtoms.length > standardLimit) {
      $('molecule-renderer').value = 'fast';
      message(`Structures above ${standardLimit.toLocaleString('en-US')} atoms use the fast renderer.`);
    }
    if (cubeData && rendererMode() !== 'standard') {
      $('molecule-renderer').value = 'standard';
      message('Orbital surfaces need the standard renderer.');
    }
    const mode = rendererMode();
    for (const element of document.querySelectorAll('.molecule-studio-only')) element.hidden = mode !== 'studio';
    if (mode !== 'standard' && studioKind !== mode) {
      try {
        const create = mode === 'fast' ? (await import('./molecule-fast.mjs?v=1')).createFast : (await import('./molecule-studio.mjs')).createStudio;
        if (rendererMode() !== mode) return;
        studio?.dispose();
        studio = create($('molecule-canvas'));
        studioKind = mode;
      } catch (error) {
        $('molecule-renderer').value = 'standard';
        message(`The ${mode} renderer could not load: ${error.message}`, true);
        if (modelAtoms.length <= standardLimit) return setRenderer();
        return;
      }
    }
    const drawn = mode !== 'standard';
    viewer.getCanvas().style.opacity = drawn ? '0' : '';
    // three.js sets an inline display on its canvas, which would override the hidden attribute.
    if (studio) studio.canvas.style.display = drawn ? 'block' : 'none';
    applyRenderSettings();
    sizeStudio();
    if (hasModel) { applyStyle(viewer.getModel()); updateAtomLabels(); }
    if (drawn && !studioRequest) studioRequest = requestAnimationFrame(studioFrame);
  }

  // Renders the WebGL canvas itself at the output size (not an upscaled screen copy), keeps its on-screen size, and scales labels to match.
  async function withExportSize(outputWidth, render) {
    stopTrajectory();
    const canvas = viewer.getCanvas();
    const cssWidth = canvas.clientWidth;
    const cssHeight = canvas.clientHeight;
    const size = exportDimensions(cssWidth, cssHeight, outputWidth);
    const pixelRatio = canvas.width / cssWidth;
    const view = viewer.getView();
    exporting = true;
    try {
      viewer.setWidth(Math.round(size.width / pixelRatio));
      viewer.setHeight(Math.round(size.height / pixelRatio));
      canvas.style.width = `${cssWidth}px`;
      canvas.style.height = `${cssHeight}px`;
      if (studioOn()) studio.setSize(size.width, size.height, 1);
      exportLabels = {scale: size.width / cssWidth, pixelRatio};
      updateAtomLabels();
      viewer.setView(view);
      viewer.render();
      if (studioOn()) studio.render(cameraState());
      return await render(studioOn() ? studio.canvas : canvas, size);
    } finally {
      exporting = false;
      exportLabels = null;
      viewer.resize();
      viewer.setView(view);
      sizeStudio();
      updateAtomLabels();
    }
  }

  function renderPng(outputWidth) {
    return withExportSize(outputWidth, async (source, size) => {
      const uri = studioOn() ? studio.snapshot().toDataURL('image/png') : viewer.pngURI();
      const dimensions = pngDimensions(uri);
      if (!legendInExports()) return {uri, ...dimensions};
      const image = new Image(); image.src = uri; await image.decode();
      const canvas = document.createElement('canvas'); canvas.width = dimensions.width; canvas.height = dimensions.height;
      const context = canvas.getContext('2d'); context.drawImage(image, 0, 0);
      paintLegend(context, canvas.width, canvas.height, canvas.width / viewer.getCanvas().clientWidth);
      const combined = canvas.toDataURL('image/png');
      return {uri: combined, ...pngDimensions(combined)};
    });
  }

  function download(uri, filename) {
    const link = document.createElement('a');
    link.href = uri;
    link.download = filename;
    link.click();
  }

  function downloadBlob(blob, filename) {
    const uri = URL.createObjectURL(blob);
    download(uri, filename);
    setTimeout(() => URL.revokeObjectURL(uri), 60000);
  }

  function animationSettings() {
    const from = Number($('molecule-animation-from').value);
    const to = Number($('molecule-animation-to').value);
    const motion = $('molecule-animation-motion').value;
    const duration = Number($('molecule-animation-duration').value);
    const width = Number($('molecule-animation-width').value);
    const fps = Number($('molecule-animation-fps').value);
    const content = frameCount() > 1 ? $('molecule-animation-content').value : 'rotation';
    if ([$('molecule-animation-from'), $('molecule-animation-to'), $('molecule-animation-duration')].some(input => !input.value.trim()) ||
        ![from, to].every(angle => Number.isFinite(angle) && angle >= -720 && angle <= 720) ||
        !['one-way', 'oscillate'].includes(motion) || !Number.isFinite(duration) || duration < 1 || duration > 60 ||
        !animationWidths.includes(width) || !videoFrameRates.includes(fps)) {
      throw new Error('Choose angles from −720° to 720°, a duration of 1–60 seconds, and a valid width and frame rate.');
    }
    return {from: content === 'trajectory' ? 0 : from, to: content === 'trajectory' ? 0 : to, motion, duration, width, fps, frames: content === 'rotation' ? 0 : frameCount()};
  }

  function animationCanvas(source, size, readPixels) {
    const canvas = document.createElement('canvas');
    canvas.width = 2 * Math.round(size.width / 2);
    canvas.height = 2 * Math.round(size.height / 2);
    const context = canvas.getContext('2d', {willReadFrequently: readPixels});
    if (!context) throw new Error('Could not create an animation canvas.');
    return {source, canvas, context};
  }

  async function videoEncoding(width, height, fps) {
    if (!webCodecs) return null;
    const base = {width, height, framerate: fps, bitrate: videoBitrate(width, height, fps), latencyMode: 'quality'};
    const candidates = [
      ...['avc1.640034', 'avc1.640033', 'avc1.64002a', 'avc1.640028', 'avc1.4d0034', 'avc1.4d0033', 'avc1.4d0028'].map(codec => ({muxCodec: 'avc', config: {...base, codec, avc: {format: 'avc'}}})),
      ...['vp09.00.51.08', 'vp09.00.41.08'].map(codec => ({muxCodec: 'vp9', config: {...base, codec}})),
    ];
    for (const candidate of candidates) {
      try { if ((await VideoEncoder.isConfigSupported(candidate.config)).supported) return candidate; } catch { /* try the next codec */ }
    }
    return null;
  }

  async function animationFrame(view, progress, settings, output) {
    if (settings.frames) {
      const index = Math.round(progress * (settings.frames - 1));
      if (index !== displayedFrame && !await setFrame(index)) throw new Error('A trajectory frame could not be read.');
    }
    const angle = animationAngle(progress, settings);
    viewer.setView(view);
    viewer.rotate(-angle, 'vy');
    viewer.render();
    if (studioOn()) studio.render(cameraState());
    if (output) {
      output.context.fillStyle = $('molecule-background').value;
      output.context.fillRect(0, 0, output.canvas.width, output.canvas.height);
      output.context.drawImage(output.source, 0, 0, output.canvas.width, output.canvas.height);
      if (legendInExports()) paintLegend(output.context, output.canvas.width, output.canvas.height, output.canvas.width / viewer.getCanvas().clientWidth);
    }
  }

  async function renderPreview(view, settings) {
    await animationFrame(view, 0, settings);
    return new Promise((resolve, reject) => {
      let started, frameId;
      let stopped = false;
      cancelPreview = () => { stopped = true; cancelAnimationFrame(frameId); resolve(false); };
      const frame = async now => {
        try {
          if (started === undefined) started = now;
          const progress = Math.min((now - started) / (settings.duration * 1000), 1);
          await animationFrame(view, progress, settings);
          if (stopped) return;
          if (progress < 1) frameId = requestAnimationFrame(frame);
          else resolve(true);
        } catch (error) { reject(error); }
      };
      frameId = requestAnimationFrame(frame);
    });
  }

  async function renderGif(view, settings, output) {
    const {duration} = settings;
    const gif = GIFEncoder();
    const frames = Math.round(duration * gifFrameRate);
    for (let index = 0; index < frames; index++) {
      await animationFrame(view, index / (frames - 1), settings, output);
      const rgba = output.context.getImageData(0, 0, output.canvas.width, output.canvas.height).data;
      const palette = quantize(rgba, 256);
      const pixels = applyPalette(rgba, palette);
      const delay = Math.round((index + 1) * duration * 100 / frames) * 10 - Math.round(index * duration * 100 / frames) * 10;
      gif.writeFrame(pixels, output.canvas.width, output.canvas.height, {palette, delay, repeat: 0});
      if (index % 6 === 0) {
        message(`Creating GIF: ${Math.round((index + 1) / frames * 100)}%…`);
        await new Promise(resolve => setTimeout(resolve, 0));
      }
    }
    gif.finish();
    return new Blob([gif.bytes()], {type: 'image/gif'});
  }

  // Encodes every frame at the chosen frame rate, so the result is smooth however long each high-resolution frame takes to render.
  async function encodeVideo(view, settings, output, encoding) {
    const {duration, fps} = settings;
    const {width, height} = output.canvas;
    const muxer = new Muxer({target: new ArrayBufferTarget(), video: {codec: encoding.muxCodec, width, height, frameRate: fps}, fastStart: 'in-memory'});
    let failure = null;
    const encoder = new VideoEncoder({output: (chunk, meta) => muxer.addVideoChunk(chunk, meta), error: error => { failure = error; }});
    encoder.configure(encoding.config);
    const frames = Math.max(2, Math.round(duration * fps));
    try {
      for (let index = 0; index < frames; index++) {
        if (failure) throw failure;
        await animationFrame(view, index / (frames - 1), settings, output);
        const frame = new VideoFrame(output.canvas, {timestamp: Math.round(index * 1e6 / fps), duration: Math.round(1e6 / fps)});
        encoder.encode(frame, {keyFrame: index % (2 * fps) === 0});
        frame.close();
        while (encoder.encodeQueueSize > 4) await new Promise(resolve => setTimeout(resolve, 2));
        if (index % 10 === 0) {
          message(`Encoding video: ${Math.round((index + 1) / frames * 100)}%…`);
          await new Promise(resolve => setTimeout(resolve, 0));
        }
      }
      await encoder.flush();
      if (failure) throw failure;
      muxer.finalize();
      return new Blob([muxer.target.buffer], {type: 'video/mp4'});
    } finally {
      if (encoder.state !== 'closed') encoder.close();
    }
  }

  // Fallback for browsers without WebCodecs: records in real time, so very large frames may play back unevenly.
  async function recordVideo(view, settings, output) {
    const {duration, fps} = settings;
    await animationFrame(view, 0, settings, output);
    const stream = output.canvas.captureStream(fps);
    try {
      const recorder = new MediaRecorder(stream, {mimeType: videoFormat[0], videoBitsPerSecond: videoBitrate(output.canvas.width, output.canvas.height, fps)});
      return await new Promise((resolve, reject) => {
        const chunks = [];
        recorder.ondataavailable = event => { if (event.data.size) chunks.push(event.data); };
        recorder.onerror = event => reject(event.error || new Error('Video recording failed.'));
        recorder.onstop = () => resolve(new Blob(chunks, {type: videoFormat[0]}));
        recorder.start();
        let started;
        const frame = async now => {
          if (recorder.state === 'inactive') return;
          try {
            if (started === undefined) started = now;
            const progress = Math.min((now - started) / (duration * 1000), 1);
            await animationFrame(view, progress, settings, output);
            if (progress < 1) requestAnimationFrame(frame);
            else setTimeout(() => recorder.stop(), 50);
          } catch (error) { recorder.stop(); reject(error); }
        };
        requestAnimationFrame(frame);
      });
    } finally { stream.getTracks().forEach(track => track.stop()); }
  }

  function visibleAtom(atom) {
    if ($('molecule-hide-h').checked && atom.elem === 'H') return false;
    const type = $('molecule-filter-type').value, molecule = $('molecule-filter-id').value;
    return (!type || String(atom.lammpsType) === type) && (!molecule || String(atom.moleculeId) === molecule);
  }

  function updateFilters() {
    const fill = (id, values, text) => {
      const select = $(id); select.replaceChildren(new Option(text, ''));
      for (const value of [...new Set(values.filter(v => v != null))].sort((a,b) => a-b)) select.add(new Option(String(value), String(value)));
    };
    fill('molecule-filter-type', modelAtoms.map(a => a.lammpsType), 'All types');
    fill('molecule-filter-id', modelAtoms.map(a => a.moleculeId), 'All molecules');
    $('molecule-filter-controls').hidden = !modelAtoms.some(a => a.lammpsType != null || a.moleculeId != null);
  }

  function measureHint() {
    const count = Number($('molecule-measure').value), left = count - measurements.length;
    return !count ? 'Click an atom to see what it is, or choose a measurement.' : measurements.length ? `Click ${left} more ${left === 1 ? 'atom' : 'atoms'}.` : `Click ${count} atoms in the molecule.`;
  }
  function updateMeasurement() {
    const count = Number($('molecule-measure').value);
    let text = measureHint();
    if (count && measurements.length === count) {
      try {
        const value = measure(measuredPoints());
        text = `${['', '', 'Distance', 'Angle', 'Dihedral'][count]}: ${value.toFixed(3)} ${count === 2 ? '(input units)' : '°'}`;
      } catch (error) { text = error.message; }
    }
    $('molecule-measure-result').textContent = text;
    for (const button of document.querySelectorAll('[data-measure]')) button.setAttribute('aria-pressed', String(Number(button.dataset.measure) === count));
    $('molecule-measure-clear').hidden = !measurements.length;
    $('molecule-measure-plot').hidden = !(count && measurements.length === count && frameCount() > 1);
    if (hasModel) { drawBox(); updateAtomLabels(); }
  }

  function pickAtom(index) {
    const atom = modelAtoms[index]; if (!atom || !visibleAtom(atom)) return;
    const count = Number($('molecule-measure').value);
    if (count) {
      if (measurements.length >= count) measurements = [];
      if (!measurements.includes(index)) measurements.push(index);
      updateMeasurement();
    }
    selectedAtom = selectedAtom === index ? -1 : index;
    updatePickedAtom(); updateAtomLabels();
    if (cartoonOn()) drawCartoon();
  }

  function stopTrajectory() {
    if (trajectoryTimer) clearInterval(trajectoryTimer);
    trajectoryTimer = null;
    $('molecule-play').textContent = 'Play';
    $('molecule-play').setAttribute('aria-pressed', 'false');
  }

  const frameCount = () => indexedDump ? indexedDump.offsets.length : trajectory.length;
  const readFrame = (index, source = indexedDump) => source ? (source.xyz ? readXyzFrame : readDumpFrame)(source.file, source.offsets, index) : trajectory[index];
  // Jmol colors for metals that 3Dmol leaves in its “unknown” pink.
  const metalColors = {Al: 0xbfa6a6, Sc: 0xe6e6e6, V: 0xa6a6ab, Co: 0xf090a0, Ga: 0xc28f8f, Ge: 0x668f8f, As: 0xbd80e3, Se: 0xffa100, Y: 0x94ffff, Zr: 0x94e0e0, Nb: 0x73c2c9, Mo: 0x54b5b5, Ru: 0x248f8f, Rh: 0x0a7d8c, Pd: 0x006985, Cd: 0xffd98f, In: 0xa67573, Sn: 0x668080, Sb: 0x9e63b5, Te: 0xd47a00, La: 0x70d4ff, Ce: 0xffffc7, Hf: 0x4dc2ff, Ta: 0x4da6ff, W: 0x2194d6, Re: 0x267dab, Os: 0x266696, Ir: 0x175487, Pt: 0xd0d0e0, Hg: 0xb8b8d0, Pb: 0x575961, Bi: 0x9e4fb5, U: 0x008fff};
  const defaultColor = elem => colorHex(window.$3Dmol?.elementColors?.defaultColors?.[elementSymbol(elem)] ?? metalColors[elementSymbol(elem)] ?? 0xff1493);
  // 3Dmol fits the height only, so a view that is taller than wide needs to step back.
  const portraitZoom = () => { const {clientWidth, clientHeight} = $('molecule-canvas'); return Math.min(1, clientWidth / clientHeight || 1); };
  // Fits the box and atoms, or only the atoms when they fill a small part of a large box.
  function fitView() {
    const span = points => Math.max(...[0, 1, 2].map(k => { let low = Infinity, high = -Infinity; for (const p of points) { low = Math.min(low, p[k]); high = Math.max(high, p[k]); } return high - low; }));
    const small = box && span(modelAtoms.map(a => [a.x, a.y, a.z])) < 0.4 * span(boxEdges(box).map(({start}) => [start.x, start.y, start.z]));
    if (small) { viewer.zoomTo({index: modelAtoms.map((_, index) => index)}); viewer.zoom(0.85 * portraitZoom()); } else { viewer.zoomTo(); viewer.zoom(portraitZoom()); }
  }

  // Bonds of one frame, as [i, j, order]. Positions may be wrapped; distances use the nearest periodic image.
  function pairsFor(positions, cell, step) {
    const mode = $('molecule-bonds').value;
    if (mode === 'distance') {
      const orders = new Map(basePairs.map(([i, j, order]) => [pairKey(i, j), order]));
      return guessBonds(modelAtoms.map(atom => elementSymbol(atom.elem)), positions, cell, Number($('molecule-bond-tolerance').value)).map(([i, j]) => [i, j, orders.get(pairKey(i, j)) ?? 1]);
    }
    if (mode === 'bondfile' && bondFile) {
      const listed = bondFile.loaded.get(bondIndex(step));
      if (!listed) throw new Error('the bonds of this step are not loaded.');
      return bondFilePairs(listed);
    }
    return basePairs;
  }

  // The step of the bond file that goes with a step of the trajectory.
  function bondIndex(step) {
    const index = step == null ? 0 : bondStepFor(bondFile.frames, step);
    if (index < 0) throw new Error(`the bond file has no bonds for step ${step}. It covers steps ${bondFile.frames[0].step} to ${bondFile.frames.at(-1).step}.`);
    return index;
  }
  // Bond files are read one step at a time; pairsFor needs its step loaded first.
  async function loadBondStep(step) {
    if ($('molecule-bonds').value !== 'bondfile' || !bondFile) return;
    const source = bondFile, index = bondIndex(step);
    if (source.loaded.has(index)) return;
    const pairs = await readBondFrame(source.file, source.frames[index]);
    if (source.loaded.size >= 8) source.loaded.delete(source.loaded.keys().next().value);
    source.loaded.set(index, pairs);
  }
  function bondFilePairs(listed) {
    const at = new Map(modelAtoms.map((atom, index) => [atom.serial, index])), least = Number($('molecule-bond-order').value);
    // Bond files without orders (dump local) are never filtered. Orders set only what is drawn as connected, not double bonds.
    return listed.filter(([, , order]) => order === undefined || order >= least).map(([a, b]) => {
      const i = at.get(a), j = at.get(b);
      if (i === undefined || j === undefined) throw new Error('the bond file has atom IDs that are not in this structure.');
      return [i, j, 1];
    });
  }

  // Puts one frame on screen: its bonds, then the chosen coordinates. Bonds that would cross the whole box are not drawn.
  function placeAtoms({cell, wrapped, unwrapped, step}) {
    bondPairs = pairsFor(wrapped, cell, step);
    const positions = $('molecule-wrap').value === 'wrapped' ? wrapped : unwrapped || wholeMolecules(wrapped, bondPairs, cell);
    modelAtoms.forEach((atom, index) => { [atom.x, atom.y, atom.z] = positions[index]; atom.bonds = []; atom.bondOrder = []; });
    for (const [i, j, order] of bondPairs) {
      if (cell) {
        const d = [0, 1, 2].map(k => positions[j][k] - positions[i][k]), nearest = minimumImage(cell, d);
        if (Math.hypot(...d) - Math.hypot(...nearest) > 0.05) continue;
      }
      modelAtoms[i].bonds.push(j); modelAtoms[i].bondOrder.push(order);
      modelAtoms[j].bonds.push(i); modelAtoms[j].bondOrder.push(order);
    }
  }

  function currentFacts() {
    const atoms = modelAtoms.map(atom => ({elem: atom.elem, bonds: []}));
    for (const [i, j] of bondPairs) { atoms[i].bonds.push(j); atoms[j].bonds.push(i); }
    return structureFacts(atoms);
  }

  // A frame's atoms in the order of the loaded structure.
  function frameRows(frame) {
    const rows = new Map(frame.atoms.map((atom, row) => [atom.id, row]));
    if (rows.size !== modelAtoms.length) throw new Error('Dump atom IDs and types must match the loaded structure in every frame.');
    return modelAtoms.map(atom => {
      const row = rows.get(atom.serial);
      if (row === undefined || frame.atoms[row].type !== atom.lammpsType) throw new Error('Dump atom IDs and types must match the loaded structure in every frame.');
      return row;
    });
  }
  const keysOf = pairs => new Set(pairs.map(([i, j]) => pairKey(i, j)));
  const reactive = () => $('molecule-bonds').value !== 'file';
  const changesOn = () => reactive() && frameCount() > 1 && !mixedFrames && !vibration && $('molecule-bond-changes').checked;
  function resetReference() { referenceKeys = null; bondChanges = {formed: [], broken: []}; }

  async function setFrame(index) {
    const request = ++frameRequest, source = indexedDump;
    try {
      const frame = await readFrame(index, source);
      if (request !== frameRequest || source !== indexedDump || !frame) return false;
      if (frameElements && frame.elements && frame.elements !== frameElements && (frame.elements.length !== frameElements.length || frame.elements.some((elem, i) => elem !== frameElements[i]))) return await showOtherAtoms(frame, index);
      const rows = frameRows(frame), wrapped = rows.map(row => frame.atoms[row].wrapped);
      if (changesOn() && !referenceKeys) {
        const first = index === 0 ? frame : await readFrame(0, source);
        if (request !== frameRequest || source !== indexedDump) return false;
        const firstRows = frameRows(first);
        await loadBondStep(first.timestep);
        if (request !== frameRequest || source !== indexedDump) return false;
        referenceKeys = keysOf(pairsFor(firstRows.map(row => first.atoms[row].wrapped), first.cell, first.timestep));
      }
      await loadBondStep(frame.timestep);
      if (request !== frameRequest || source !== indexedDump) return false;
      placeAtoms({cell: frame.cell, wrapped, unwrapped: frame.atoms.every(atom => atom.unwrapped) ? rows.map(row => frame.atoms[row].unwrapped) : null, step: frame.timestep});
      if (changesOn()) {
        const now = keysOf(bondPairs);
        bondChanges = {formed: [...now].filter(key => !referenceKeys.has(key)).map(keyPair), broken: [...referenceKeys].filter(key => !now.has(key)).map(keyPair)};
      } else bondChanges = {formed: [], broken: []};
      const props = Object.entries(frame.props || {});
      modelAtoms.forEach((atom, i) => { atom.props = Object.fromEntries(props.map(([name, values]) => [name, values[rows[i]]])); });
      addVectorSizes();
      box = frame.cell ? {cell: frame.cell} : null;
      structureVersion++;
      displayedFrame = index;
      currentStep = frame.timestep;
      $('molecule-frame').value = index;
      const {formed, broken} = bondChanges;
      $('molecule-frame-value').textContent = `${index + 1} / ${frameCount()} · step ${frame.timestep}`;
      const bondStep = $('molecule-bonds').value === 'bondfile' && bondFile ? bondFile.frames[bondIndex(frame.timestep)].step : frame.timestep;
      $('molecule-frame-value').textContent += bondStep === frame.timestep ? '' : ` (bonds from step ${bondStep})`;
      $('molecule-change-count').textContent = changesOn() && formed.length + broken.length ? `${formed.length} ${formed.length === 1 ? 'bond' : 'bonds'} formed · ${broken.length} broken` : '';
      applyStyle(viewer.getModel()); updateMeasurement(); if (!vibration) plotter.moveMarker();
      if (reactive() && (!trajectoryTimer || modelAtoms.length <= 5000)) showFacts(currentFacts());
      return true;
    } catch (error) {
      if (request === frameRequest) { stopTrajectory(); $('molecule-frame').value = displayedFrame; message(`Could not show frame ${index + 1}: ${error.message}`, true); }
      return false;
    }
  }

  // Vector columns of a frame, such as forces_x, forces_y, forces_z or fx, fy, fz, by the name they share.
  function vectorNames(props = modelAtoms[0]?.props || {}) {
    return Object.keys(props).flatMap(name => /_x$/.test(name) && `${name.slice(0, -2)}_y` in props && `${name.slice(0, -2)}_z` in props ? [[name.slice(0, -2), ['_x', '_y', '_z'].map(c => name.slice(0, -2) + c)]]
      : /^[fv]x$/.test(name) && `${name[0]}y` in props && `${name[0]}z` in props ? [[name[0] === 'f' ? 'force' : 'velocity', ['x', 'y', 'z'].map(c => name[0] + c)]] : []);
  }
  // Adds the length of every vector, and the force error when a model and a reference are both there, so atoms can be colored by them.
  function addVectorSizes() {
    const vectors = vectorNames(), pair = comparePair(vectors.map(([name]) => name).filter(name => /force/i.test(name))), keys = name => vectors.find(([other]) => other === name)[1];
    for (const {props} of modelAtoms) {
      for (const [name, parts] of vectors) props[`${name} (size)`] = Math.hypot(...parts.map(part => props[part]));
      if (pair) props['force error (size)'] = Math.hypot(...keys(pair[0]).map((part, c) => props[keys(pair[1])[c]] - props[part]));
    }
  }

  // The next frame of a dataset is a different molecule: build it, and keep the frames, colors, and playback.
  async function showOtherAtoms(frame, index) {
    const kept = {trajectory, indexedDump}, playing = !!trajectoryTimer, colors = ['molecule-color-by', 'molecule-color-min', 'molecule-color-max', 'molecule-color-scale'].map(id => [id, $(id).value]), label = currentLabel;
    mixedFrames = true; rebuilding = true;
    try { showXyz(frame, frame.elements, label); } finally { rebuilding = false; }
    ({trajectory, indexedDump} = kept); showPlayback(frameCount());
    if (!await setFrame(index)) return false;
    updateColorOptions();
    for (const [id, value] of colors) if (id !== 'molecule-color-by' || [...$(id).options].some(option => option.value === value)) $(id).value = value;
    syncColorControls(); applyStyle(viewer.getModel());
    message(`${label}: frame ${index + 1} of ${frameCount().toLocaleString()}, ${modelAtoms.length.toLocaleString()} atom${modelAtoms.length === 1 ? '' : 's'}.${factsSummary(currentFacts())}`);
    if (playing) startTrajectory();
    return true;
  }

  // Applies a change of bond rule, coordinates, or elements to whatever is on screen.
  async function refreshStructure({sameBonds = false} = {}) {
    if (!hasModel) return;
    if (!sameBonds) { resetReference(); bondEvents = []; showBondEvents(); }
    if (frameCount()) return setFrame(displayedFrame);
    try {
      const cell = box?.cell || null, current = loadId;
      await loadBondStep(null);
      if (current !== loadId) return;
      placeAtoms({cell, wrapped: modelAtoms.map(a => a.wrapped || [a.x, a.y, a.z]), unwrapped: modelAtoms.every(a => a.unwrapped) ? modelAtoms.map(a => a.unwrapped) : null, step: null});
      structureVersion++;
      applyStyle(viewer.getModel()); updateMeasurement(); showFacts(currentFacts());
    } catch (error) { message(`Could not update the bonds: ${error.message}`, true); }
  }

  function showPlayback(count) {
    $('molecule-frame').max = count - 1;
    $('molecule-playback').hidden = count < 2;
    $('molecule-box-controls').hidden = !(box || trajectory[0]?.cell || indexedDump);
    for (const id of ['molecule-animation-content-row']) $(id).hidden = count < 2;
    if (count < 2) $('molecule-animation-content').value = 'rotation';
    updateAnalysis();
  }

  function loadTrajectory(frames) {
    if (!hasModel || !modelAtoms.every(a => Number.isSafeInteger(a.serial) && a.lammpsType != null)) throw new Error('Load the matching structure first.');
    indexedDump = null; trajectory = frames; frameRows(frames[0]);
    resetReference(); displayedFrame = 0;
    showPlayback(frames.length);
    return setFrame(0).then(() => { updateColorOptions(); });
  }

  // Everything tied to the previous structure is cleared before a new one loads.
  function resetStructureTools() {
    basePairs = []; bondPairs = []; bondFile = null; bondEvents = []; cubeData = null; fromDataFile = false; currentStep = null; displayedFrame = 0; frameElements = null;
    // Logs and tables stay; whatever belonged to the previous structure goes.
    if (!rebuilding) {
      mixedFrames = false; vibration = null; arrows = null; $('molecule-arrows').value = ''; $('molecule-workspace').classList.remove('is-plot-only');
      results = results.filter(result => result.standalone); plotter.remove(dataset => !dataset.standalone); showResults();
    }
    resetReference();
    $('molecule-bonds').querySelector('option[value="bondfile"]').disabled = true;
    $('molecule-playback').hidden = true; $('molecule-animation-content-row').hidden = true; $('molecule-animation-content').value = 'rotation';
    $('molecule-cube-controls').hidden = true; $('molecule-type-elements').hidden = true;
    $('molecule-color-by').value = 'element'; syncColorControls();
    showBondEvents(); updateAnalysis();
  }

  // Elements for LAMMPS atom types, for files that only number them.
  function updateTypeElements() {
    const types = new Map(); for (const atom of modelAtoms) if (atom.lammpsType != null && !types.has(atom.lammpsType)) types.set(atom.lammpsType, atom.elem);
    const panel = $('molecule-type-elements'); panel.hidden = !types.size || $('molecule-file-kind').value !== 'lammps';
    panel.open = [...types.values()].includes('X');
    $('molecule-type-list').replaceChildren(...[...types].sort((a, b) => a[0] - b[0]).map(([type, elem]) => {
      const label = document.createElement('label'), input = document.createElement('input');
      input.type = 'text'; input.maxLength = 2; input.value = elem === 'X' ? '' : elementSymbol(elem); input.placeholder = '?'; input.setAttribute('aria-label', `Element for atom type ${type}`);
      input.addEventListener('change', () => {
        const symbol = elementSymbol(input.value.trim());
        if (symbol && !knownElement(symbol)) { message(`“${input.value}” is not an element symbol.`, true); return; }
        input.value = symbol;
        for (const atom of modelAtoms) if (atom.lammpsType === type) atom.elem = symbol || 'X';
        if (!elementColors.has(symbol || 'X')) elementColors.set(symbol || 'X', defaultColor(symbol || 'X'));
        showElementColors(); showLabelColors(); updateGroups(); refreshStructure().then(() => showFacts(currentFacts()));
      });
      label.append(`Type ${type}`, input);
      return label;
    }));
  }

  // Coloring by element, category, or any numeric column.
  const categorical = {type: atom => atom.lammpsType, molecule: atom => atom.moleculeId, fragment: (atom, index) => { fragmentIds ??= fragments(modelAtoms.length, bondPairs); return fragmentIds[index]; }};
  const colorValue = atom => { const mode = $('molecule-color-by').value; return mode === 'charge' ? atom.charge : atom.props?.[mode.slice(5)]; };
  const numericColor = () => { const mode = $('molecule-color-by').value; return mode === 'charge' || mode.startsWith('prop:'); };
  function atomColor(atom, index) {
    const override = atomOverrides.get(index); if (override) return override;
    const mode = $('molecule-color-by').value;
    if (categorical[mode]) { const value = categorical[mode](atom, index); return value == null ? '#909090' : categoryColor(value); }
    if (numericColor()) {
      const value = colorValue(atom); if (!Number.isFinite(value)) return '#909090';
      const low = Number($('molecule-color-min').value), high = Number($('molecule-color-max').value);
      return scaleColor($('molecule-color-scale').value, high > low ? (value - low) / (high - low) : 0.5);
    }
    return elementColors.get(atom.elem) || '#909090';
  }
  function updateColorOptions() {
    const select = $('molecule-color-by'), previous = select.value, options = [['element', 'Element']];
    if (modelAtoms.some(a => a.lammpsType != null) && $('molecule-file-kind').value === 'lammps') options.push(['type', 'Atom type']);
    if (modelAtoms.some(a => a.moleculeId != null)) options.push(['molecule', 'Molecule ID']);
    options.push(['fragment', 'Connected molecule']);
    if (modelAtoms.length && modelAtoms.every(a => Number.isFinite(a.charge))) options.push(['charge', 'Charge']);
    for (const name of Object.keys(modelAtoms[0]?.props || {})) options.push([`prop:${name}`, `Column: ${name}`]);
    select.replaceChildren(...options.map(([value, text]) => new Option(text, value)));
    select.value = options.some(([value]) => value === previous) ? previous : 'element';
    syncColorControls(); updateArrowOptions();
  }
  function syncColorControls() { $('molecule-color-range').hidden = !numericColor(); }
  function fitColorRange() {
    let low = Infinity, high = -Infinity;
    for (const atom of modelAtoms) { const v = colorValue(atom); if (Number.isFinite(v)) { low = Math.min(low, v); high = Math.max(high, v); } }
    if (!(high >= low)) return;
    if (low < 0 && high > 0) { high = Math.max(high, -low); low = -high; $('molecule-color-scale').value = 'coolwarm'; } else $('molecule-color-scale').value = 'viridis';
    $('molecule-color-min').value = Number(low.toPrecision(4)); $('molecule-color-max').value = Number(high.toPrecision(4));
  }

  // The legend is painted on its own canvas on screen and again, larger, into exports.
  const changesShown = () => changesOn() && bondChanges.formed.length + bondChanges.broken.length > 0;
  const legendNeeded = () => hasModel && viewMode() === '3d' && (numericColor() || changesShown());
  const legendInExports = () => legendNeeded() && $('molecule-legend-export').checked;
  function paintLegend(context, width, height, scale) {
    context.save(); context.scale(scale, scale); width /= scale; height /= scale;
    context.font = '13px Arial, Helvetica, sans-serif'; context.textBaseline = 'middle';
    let y = height - 16;
    const text = (value, x, at) => { context.lineWidth = 3; context.strokeStyle = '#ffffffcc'; context.strokeText(value, x, at); context.fillStyle = '#1f1f1f'; context.fillText(value, x, at); };
    if (numericColor()) {
      const w = Math.min(180, width - 32), name = $('molecule-color-by').selectedOptions[0]?.textContent.replace(/^Column: /, '') || '';
      const stops = colorScales[$('molecule-color-scale').value], gradient = context.createLinearGradient(16, 0, 16 + w, 0);
      stops.forEach((color, i) => gradient.addColorStop(i / (stops.length - 1), color));
      context.textAlign = 'left'; text($('molecule-color-min').value, 16, y); context.textAlign = 'right'; text($('molecule-color-max').value, 16 + w, y);
      context.fillStyle = gradient; context.fillRect(16, y - 24, w, 12); context.strokeStyle = '#1f1f1f'; context.lineWidth = 0.75; context.strokeRect(16, y - 24, w, 12);
      context.textAlign = 'left'; text(name, 16, y - 36); y -= 62;
    }
    if (changesShown()) for (const [label, color, dash] of [['Bond broken', brokenColor, [5, 4]], ['Bond formed', formedColor, []]]) {
      context.strokeStyle = color; context.lineWidth = 4; context.setLineDash(dash); context.beginPath(); context.moveTo(16, y); context.lineTo(42, y); context.stroke(); context.setLineDash([]);
      context.textAlign = 'left'; text(label, 50, y); y -= 20;
    }
    context.restore();
  }
  function drawLegend() {
    const canvas = $('molecule-legend'), on = legendNeeded(); canvas.hidden = !on; if (!on) return;
    const ratio = window.devicePixelRatio || 1, {clientWidth, clientHeight} = $('molecule-canvas');
    canvas.width = Math.round(clientWidth * ratio); canvas.height = Math.round(clientHeight * ratio);
    paintLegend(canvas.getContext('2d'), canvas.width, canvas.height, ratio);
  }

  // Orbital and density surfaces from cube files.
  function drawCube() {
    for (const shape of cubeShapes) viewer.removeShape(shape);
    cubeShapes = [];
    if (!cubeData) return;
    const level = Number($('molecule-cube-level').value) * cubeData.largest, opacity = Number($('molecule-cube-opacity').value);
    $('molecule-cube-level-value').textContent = level.toPrecision(2); $('molecule-cube-opacity-value').textContent = `${Math.round(opacity * 100)}%`;
    cubeShapes.push(viewer.addIsosurface(cubeData.volume, {isoval: level, color: $('molecule-cube-positive').value, opacity}));
    if (cubeData.negative) cubeShapes.push(viewer.addIsosurface(cubeData.volume, {isoval: -level, color: $('molecule-cube-negative').value, opacity}));
    viewer.render();
  }

  // Analysis panel: which tools apply, plots, and the list of bond changes.
  function updateGroups() {
    const elements = [...new Set(modelAtoms.map(a => elementSymbol(a.elem)))].sort(), types = [...new Set(modelAtoms.map(a => a.lammpsType).filter(v => v != null))].sort((a, b) => a - b);
    for (const id of ['molecule-group-a', 'molecule-group-b']) {
      const select = $(id), previous = select.value;
      select.replaceChildren(new Option('All atoms', ''), ...elements.map(e => new Option(e, `e:${e}`)), ...($('molecule-file-kind').value === 'lammps' ? types.map(n => new Option(`Type ${n}`, `t:${n}`)) : []));
      if ([...select.options].some(option => option.value === previous)) select.value = previous;
    }
  }
  const groupMask = id => { const value = $(id).value; return modelAtoms.map(a => !value || (value[0] === 'e' ? elementSymbol(a.elem) === value.slice(2) : String(a.lammpsType) === value.slice(2)) ? 1 : 0); };
  function updateAnalysis() {
    const kind = $('molecule-plot-kind').value;
    $('molecule-plot-groups').hidden = kind === 'time'; $('molecule-group-b-row').hidden = kind !== 'rdf'; $('molecule-rdf-row').hidden = kind !== 'rdf';
    $('molecule-bond-tolerance-row').hidden = $('molecule-bonds').value !== 'distance';
    $('molecule-bond-order-row').hidden = $('molecule-bonds').value !== 'bondfile';
    $('molecule-reactions').hidden = frameCount() < 2 || mixedFrames || !!vibration;
    $('molecule-plots').hidden = !(frameCount() > 1 || box?.cell) || mixedFrames || !!vibration;
    updateArrowOptions();
  }
  async function eachFrame(indices, what, visit) {
    const current = loadId; stopTrajectory();
    for (const [done, index] of indices.entries()) {
      const frame = await readFrame(index);
      if (current !== loadId) throw new Error('Cancelled because another structure was opened.');
      visit(frame, frameRows(frame), index);
      if (done % 10 === 0) { message(`${what}: ${Math.round((done + 1) / indices.length * 100)}%…`); await new Promise(resolve => setTimeout(resolve, 0)); }
    }
  }
  const spread = (count, most) => { const stride = Math.max(1, Math.ceil(count / most)); return Array.from({length: Math.ceil(count / stride)}, (_, i) => i * stride); };

  async function makeChart() {
    const kind = $('molecule-plot-kind').value, count = frameCount();
    if (kind === 'time') {
      const size = Number($('molecule-measure').value);
      if (!size || measurements.length !== size) throw new Error('First measure a distance, angle, or dihedral above; the plot follows those atoms.');
      if (count < 2) throw new Error('This plot needs a trajectory.');
      const points = [], picked = [...measurements], sampled = spread(count, 5000);
      await eachFrame(sampled, 'Measuring', (frame, rows) => {
        const at = picked.map(i => frame.atoms[rows[i]].unwrapped || frame.atoms[rows[i]].wrapped);
        points.push([frame.timestep, measure(frame.cell && $('molecule-periodic').checked ? unwrapChain(frame.cell, at) : at)]);
      });
      return {points, clock: {}, name: ['', '', 'distance', 'angle', 'dihedral'][size], xLabel: 'Timestep', yLabel: ['', '', 'Distance', 'Angle', 'Dihedral'][size], unit: size === 2 ? 'Å' : '°', rows: sampled, note: `Atoms ${picked.map(i => modelAtoms[i].serial ?? i + 1).join(', ')}`};
    }
    if (kind === 'rdf') {
      const text = $('molecule-rdf-max').value.trim(), rMax = text ? Number(text) : null;
      if (text && !(rMax > 0)) throw new Error('Enter a largest distance above zero, or leave it empty.');
      const rdf = createRdf(groupMask('molecule-group-a'), groupMask('molecule-group-b'), {rMax});
      if (count) await eachFrame(spread(count, modelAtoms.length > 5000 ? 25 : 100), 'Computing g(r)', (frame, rows) => rdf.add(rows.map(row => frame.atoms[row].wrapped), frame.cell));
      else rdf.add(modelAtoms.map(a => a.wrapped || [a.x, a.y, a.z]), box?.cell);
      const names = ['molecule-group-a', 'molecule-group-b'].map(id => $(id).selectedOptions[0].textContent);
      return {points: rdf.result(), name: 'g(r)', xLabel: 'Distance', xUnit: 'Å', yLabel: 'g(r)', zeroY: true, reference: 1, note: `${names.join(' – ')}, averaged over ${rdf.frames} frame${rdf.frames === 1 ? '' : 's'}`};
    }
    if (count < 3) throw new Error('MSD needs a trajectory with at least three frames.');
    const mask = groupMask('molecule-group-a'), chosen = mask.flatMap((x, i) => x ? [i] : []);
    if (!chosen.length) throw new Error('Choose a group with atoms.');
    const stride = Math.max(1, Math.ceil(count / Math.min(400, Math.sqrt(2e9 / chosen.length)))), kept = [], times = []; let last = null, joined = null, usesFile = true;
    // Every frame is read even when only some are kept, so joining positions across the box edge stays reliable.
    await eachFrame(Array.from({length: count}, (_, i) => i), 'Computing MSD', (frame, rows, index) => {
      const atoms = chosen.map(i => frame.atoms[rows[i]]);
      let now;
      if (atoms.every(atom => atom.unwrapped)) now = atoms.map(atom => atom.unwrapped);
      else {
        usesFile = false; const wrapped = atoms.map(atom => atom.wrapped);
        joined = last ? wrapped.map((p, i) => { const d = minimumImage(frame.cell, p.map((x, k) => x - last[i][k])); return joined[i].map((x, k) => x + d[k]); }) : wrapped;
        last = wrapped; now = joined;
      }
      if (index % stride === 0) { kept.push(now); times.push(frame.timestep); }
    });
    return {points: meanSquaredDisplacement(kept, times), clock: {lag: true}, name: 'MSD', xLabel: 'Lag (timesteps)', yLabel: 'MSD', unit: 'Å²', zeroY: true, note: `${$('molecule-group-a').selectedOptions[0].textContent}, averaged over atoms and time origins${usesFile ? '' : '; positions joined across the box edge between frames'}`};
  }
  // A plot from the Analyze panel, shown like any other dataset.
  function showAnalysis({points, name, xLabel, yLabel, xUnit = '', unit = '', rows = null, zeroY = false, reference = null, note, clock = null}) {
    const id = `analysis-${name}${rows ? `-${measurements.map(i => i + 1).join('-')}` : ''}`;
    // Trajectories hold steps, not times: a timestep typed under Axes turns them into time.
    if (clock) clock = {...clock, pick: null, steps: 'x', runs: [{steps: points.map(p => p[0]), dt: null}]};
    plotter.add([{id, clock, name: rows ? `${yLabel}, atoms ${measurements.map(i => modelAtoms[i].serial ?? i + 1).join(', ')}` : name, source: currentLabel, x: 'x', y: ['y'], zeroY, reference, note: `${note}.`, frames: !!rows, rows,
      columns: [column('x', xLabel, points.map(p => p[0]), {unit: xUnit}), column('y', yLabel, points.map(p => p[1]), {unit})]}], {select: id});
  }

  // Arrows for forces or velocities. The scale is fixed when they are turned on, so frames can be compared.
  function updateArrowOptions() {
    const select = $('molecule-arrows'), names = vectorNames().map(([name]) => name);
    if (select.options.length !== names.length + 1 || names.some((name, i) => select.options[i + 1].value !== name)) { const previous = select.value; select.replaceChildren(new Option('None', ''), ...names.map(name => new Option(name, name))); select.value = names.includes(previous) ? previous : ''; }
    $('molecule-arrows-controls').hidden = !names.length;
  }
  function chooseArrows() {
    const name = $('molecule-arrows').value, parts = vectorNames().find(([other]) => other === name)?.[1];
    const longest = parts ? Math.max(0, ...modelAtoms.map(atom => Math.hypot(...parts.map(part => atom.props[part]))).filter(Number.isFinite)) : 0;
    arrows = longest ? {name, parts, perUnit: 2 / longest} : null;
    if (parts && !longest) { $('molecule-arrows').value = ''; message('These vectors are all zero in this frame. Go to another frame first.', true); }
  }
  function arrowCylinders() {
    if (!arrows || vibration) return [];
    const scale = arrows.perUnit * Number($('molecule-arrow-scale').value), most = rendererMode() === 'standard' ? 300 : 2000, thickness = Math.max(0.05, Number($('molecule-bond-radius').value) * 0.5), color = '#d2691e';
    const list = modelAtoms.flatMap(atom => { if (!visibleAtom(atom) || !atom.props) return []; const v = arrows.parts.map(part => atom.props[part] * scale), length = Math.hypot(...v); return length > 0.08 ? [{at: [atom.x, atom.y, atom.z], v, length}] : []; });
    if (list.length > most) list.sort((a, b) => b.length - a.length).length = most;
    // The head is a stack of shorter and thinner cylinders, so every renderer can draw it.
    return list.flatMap(({at, v, length}) => {
      const head = Math.min(0.4, length * 0.4) / length, point = f => at.map((x, k) => x + v[k] * f);
      return [{start: point(0), end: point(1 - head), radius: thickness, color}, ...[2.4, 1.8, 1.2, 0.6].map((wide, k) => ({start: point(1 - head * (1 - k / 4)), end: point(1 - head * (1 - (k + 1) / 4)), radius: thickness * wide, color}))];
    });
  }

  // Results panel: one card for every output file.
  function addResult(result, {standalone = false, show = true} = {}) {
    if (!result) return;
    result.standalone = standalone; results = [result, ...results.filter(other => other.file !== result.file)];
    plotter.add(result.datasets.map(dataset => ({...dataset, source: result.file, standalone})), {select: show ? result.start || result.datasets[0]?.id : null});
    showResults(); document.querySelector('[data-panel="results"]').click();
  }
  function showResults() {
    const make = (tag, text = '', className = '') => { const node = document.createElement(tag); node.textContent = text; if (className) node.className = className; return node; };
    const event = (text, action, className = '') => { const item = document.createElement('li'), button = make('button', text, className); button.type = 'button'; button.addEventListener('click', () => action(button)); item.append(button); return item; };
    const tab = document.querySelector('[data-panel="results"]'); tab.hidden = !results.length;
    if (tab.hidden && tab.getAttribute('aria-pressed') === 'true') document.querySelector('[data-panel="load"]').click();
    $('molecule-results-intro').hidden = results.length > 0;
    $('molecule-results-list').replaceChildren(...results.map(result => {
      const card = make('div', '', 'molecule-result'), icon = {ok: 'is-ok', failed: 'is-bad', incomplete: 'is-note'};
      card.append(make('h3', result.file));
      if (result.status) card.append(make('p', result.status.text, `molecule-check-line ${icon[result.status.state] || ''}`));
      const warned = result.checks.filter(check => check.neutral && check.text.startsWith('Warning: ')), folded = warned.length > 1 ? warned : [];
      for (const check of result.checks) if (!folded.includes(check)) card.append(make('p', check.text, `molecule-check-line ${check.ok ? 'is-ok' : check.neutral ? 'is-note' : 'is-bad'}`));
      if (result.facts.length) { const list = make('dl', '', 'molecule-facts'); for (const [term, value] of [...(result.version ? [['Program', `${result.program} ${result.version}`]] : []), ...result.facts]) list.append(make('dt', term), make('dd', value)); card.append(list); }
      if (folded.length) { const more = make('details', '', 'molecule-disclosure'), list = make('ul', '', 'molecule-warnings'); list.append(...folded.map(check => make('li', check.text.slice(9)))); more.append(make('summary', `${folded.length} warnings`), list); card.append(more); }
      if (result.criteria) {
        const table = document.createElement('table'), row = (tag, cells) => { const line = document.createElement('tr'); line.append(...cells.map(cell => make(tag, cell))); return line; }, tell = value => !Number.isFinite(value) ? '—' : Math.abs(value).toExponential(1);
        table.append(row('th', ['Last step', 'Value', 'Limit', 'Met']), ...result.criteria.map(c => row('td', [c.name, tell(c.value), tell(c.threshold), c.met ? 'yes' : 'no']))); card.append(table);
      }
      if (result.worst?.length) { const list = make('ol', '', 'molecule-event-list'); list.append(...result.worst.map(({frame, text}) => event(`Frame ${frame + 1}: ${text}`, () => { stopTrajectory(); setFrame(frame); }))); card.append(make('p', 'Largest errors', 'molecule-color-heading'), list); }
      const modes = result.frequencies.filter(mode => mode.vector && Math.abs(mode.value) > 1e-3);
      if (modes.length) {
        const list = make('ol', '', 'molecule-event-list'); card.append(make('p', 'Vibrations (click to play)', 'molecule-color-heading'), list);
        list.append(...modes.map(mode => event(`${mode.value.toFixed(1)} cm⁻¹${mode.value < 0 ? ', imaginary' : Number.isFinite(mode.intensity) ? `, ${mode.intensity.toFixed(1)} km/mol` : ''}`, button => { const on = button.getAttribute('aria-pressed') !== 'true'; for (const other of list.querySelectorAll('button')) other.setAttribute('aria-pressed', 'false'); button.setAttribute('aria-pressed', String(on)); (on ? playVibration(result, mode) : stopVibration()).catch(error => message(error.message, true)); }, mode.value < 0 ? 'broken' : '')));
      }
      for (const note of result.notes) card.append(make('small', note));
      if (result.standalone) { const button = make('button', 'Remove'); button.type = 'button'; button.addEventListener('click', () => { results = results.filter(other => other !== result); plotter.remove(dataset => dataset.standalone && dataset.source === result.file); if (!plotter.active) $('molecule-workspace').classList.remove('is-plot-only'); showResults(); }); card.append(button); }
      return card;
    }));
  }

  // A vibration plays as a short looping trajectory; the frames of the file come back when it stops.
  async function playVibration(result, mode) {
    stopTrajectory();
    vibration ??= {trajectory, index: displayedFrame};
    $('molecule-play-speed').value = '20'; updateAnalysis();
    await loadTrajectory(vibrationFrames(result.frames.at(-1), mode.vector)); drawBox();
    message(`Vibration at ${mode.value.toFixed(1)} cm⁻¹${mode.value < 0 ? ' (imaginary)' : ''}. The size of the motion is for display only.`);
    startTrajectory();
  }
  async function stopVibration() {
    if (!vibration) return;
    const {trajectory: frames, index} = vibration; vibration = null; stopTrajectory();
    for (const button of document.querySelectorAll('.molecule-result [aria-pressed="true"]')) button.setAttribute('aria-pressed', 'false');
    await loadTrajectory(frames); if (index) await setFrame(index); message('Back to the geometry in the file.');
  }

  function showBondEvents() {
    const name = i => `${elementSymbol(modelAtoms[i]?.elem)}${modelAtoms[i]?.serial ?? i + 1}`;
    $('molecule-event-list').replaceChildren(...bondEvents.slice(0, 200).map(event => {
      const item = document.createElement('li'), button = document.createElement('button');
      button.type = 'button'; button.className = event.type; button.textContent = `Frame ${event.frame + 1}: ${name(event.i)}–${name(event.j)} ${event.type}`; button.title = `Step ${event.timestep}`;
      button.addEventListener('click', () => { stopTrajectory(); setFrame(event.frame); });
      item.append(button); return item;
    }));
    $('molecule-events-save').hidden = !bondEvents.length;
  }
  // With a bond file, every step it has within the trajectory is compared; positions are not needed.
  async function trackBondFile(tracker) {
    const current = loadId, source = bondFile, steps = [];
    stopTrajectory();
    message('Looking for bond changes…');
    if (indexedDump?.xyz) for (let i = 0; i < frameCount(); i++) steps.push((await readFrame(i)).timestep);
    else if (indexedDump) for (const offset of indexedDump.offsets) steps.push(Number((await indexedDump.file.slice(offset, offset + 64).text()).split(/\r?\n/)[1]));
    else steps.push(...trajectory.map(frame => frame.timestep));
    const inside = source.frames.filter(frame => frame.step >= steps[0] && frame.step <= steps.at(-1));
    if (!inside.length) throw new Error('The bond file and the trajectory have no steps in common.');
    let at = 0, shown = performance.now();
    for (const [done, frame] of inside.entries()) {
      while (at < steps.length - 1 && steps[at] < frame.step) at++;
      tracker.add(keysOf(bondFilePairs(await readBondFrame(source.file, frame))), {frame: at, timestep: frame.step});
      if (current !== loadId || source !== bondFile) throw new Error('Cancelled because another file was opened.');
      if (performance.now() - shown > 200) { shown = performance.now(); message(`Looking for bond changes: ${Math.round((done + 1) / inside.length * 100)}%…`); }
    }
  }
  async function findBondChanges() {
    if (!reactive()) throw new Error('Bonds are fixed. Set Bonds to “From distances” or load a bond file first.');
    const persist = Math.max(1, Math.round(Number($('molecule-event-persist').value)) || 1), tracker = createBondTracker(persist);
    if ($('molecule-bonds').value === 'bondfile') await trackBondFile(tracker);
    else await eachFrame(Array.from({length: frameCount()}, (_, i) => i), 'Looking for bond changes', (frame, rows, index) =>
      tracker.add(keysOf(pairsFor(rows.map(row => frame.atoms[row].wrapped), frame.cell, frame.timestep)), {frame: index, timestep: frame.timestep}));
    bondEvents = tracker.events; showBondEvents();
    message(bondEvents.length ? `Found ${bondEvents.length.toLocaleString()} bond changes that last at least ${persist} frame${persist === 1 ? '' : 's'}.${bondEvents.length > 200 ? ' The list shows the first 200; the CSV has all.' : ''}` : 'No lasting bond changes found.');
  }

  function showFacts(facts) {
    const rows = facts ? [
      ['Formula', facts.formula || '—'],
      [facts.molecules > 1 ? 'Total mass' : 'Molar mass', facts.mass == null ? 'unknown (an element has no tabulated weight)' : `${facts.mass.toFixed(2)} g/mol`],
      ...(facts.atoms != null ? [['Atoms', facts.atoms.toLocaleString()], ['Heavy atoms', facts.heavyAtoms.toLocaleString()], ['Bonds', facts.bonds.toLocaleString()], ['Molecules', facts.molecules.toLocaleString()]] : []),
    ] : [['Formula', '—']];
    $('molecule-facts').replaceChildren(...rows.flatMap(([term, value]) => {
      const dt = document.createElement('dt'); dt.textContent = term;
      const dd = document.createElement('dd'); dd.textContent = value;
      return [dt, dd];
    }));
  }

  const factsSummary = facts => facts.molecules === 1 && facts.atoms <= 500
    ? ` ${facts.formula}${facts.mass == null ? '' : `, ${facts.mass.toFixed(2)} g/mol`}.` : '';

  // The drawing style on screen: a 2D drawing, the cartoon, or the 3D view (the chosen style before anything loads).
  function viewMode() {
    if (drawing2d) return '2d';
    if (!hasModel) return $('molecule-drawing').value;
    return $('molecule-drawing').value === 'cartoon' ? 'cartoon' : '3d';
  }

  // Controls marked with data-modes are hidden by CSS unless they apply to the style on screen.
  function syncModeControls() {
    const mode = viewMode();
    document.querySelector('.molecule-tool').dataset.mode = mode;
    const active = document.querySelector('[data-panel][aria-pressed="true"]');
    if (active?.dataset.modes && !active.dataset.modes.split(' ').includes(mode)) document.querySelector('[data-panel="load"]').click();
    if (shareSource) setShare(shareSource);
  }

  // The address bar holds a shareable link for examples and SMILES (with view=2d or view=cartoon); local files have none.
  function setShare(source) {
    if (source) { const mode = viewMode(); source = {...source, view: mode === '3d' ? '' : mode}; }
    shareSource = source;
    const url = new URL(location.href);
    url.search = '';
    if (embedded) url.searchParams.set('embed', '1');
    if (source) for (const [key, value] of Object.entries(source)) if (value) url.searchParams.set(key, value);
    history.replaceState(null, '', url);
    $('molecule-share').disabled = !source;
    $('molecule-embed').disabled = !source;
  }

  function leave2D() {
    if (!drawing2d) return;
    URL.revokeObjectURL($('molecule-2d').src);
    $('molecule-2d').hidden = true;
    $('molecule-2d').removeAttribute('src');
    $('molecule-stage').classList.remove('is-2d');
    drawing2d = null;
    requestAnimationFrame(() => { viewer?.resize(); viewer?.render(); sizeStudio(); });
    syncModeControls();
  }

  // options.bonds: 'file' or 'distance'; options.wrap: starting coordinates; options.fromData: a LAMMPS data file that a dump can follow.
  function show(data, format, label, options = {}) {
    if (!viewer) throw new Error('3D viewer could not load. Check your connection and reload.');
    leave2D();
    setShare(null);
    if (format !== 'lammps') $('molecule-file-kind').value = '';
    viewer.spin(false);
    $('molecule-spin').setAttribute('aria-pressed', 'false');
    $('molecule-spin').textContent = 'Rotate';
    viewer.clear();
    overlayShapes = []; cubeShapes = [];
    resetStructureTools();
    hasModel = false;
    structureVersion++;
    cartoonSourceNote = '';
    currentMolblock = format === 'sdf' && typeof data === 'string' ? data : null;
    modelAtoms = [];
    atomOverrides.clear();
    selectedAtom = -1;
    measurements = [];
    stopTrajectory(); trajectory = []; indexedDump = null; frameRequest++;
    $('molecule-measure-result').textContent = measureHint(); $('molecule-measure-clear').hidden = $('molecule-measure-plot').hidden = true;
    $('molecule-filter-type').value = ''; $('molecule-filter-id').value = '';
    $('molecule-element-colors').textContent = 'Load a molecule to choose colors.';
    updatePickedAtom();
    $('molecule-save').disabled = true;
    $('molecule-copy-png').disabled = true;
    $('molecule-save-svg').disabled = true;
    $('molecule-save-pdf').disabled = true;
    $('molecule-save-gif').disabled = true;
    $('molecule-save-video').disabled = true;
    $('molecule-preview').disabled = true;
    $('molecule-labels').disabled = true;
    $('molecule-spin').disabled = true;
    box = format === 'lammps' && data.cell ? {...data.bounds, cell: data.cell} : null;
    $('molecule-box-controls').hidden = !box;
    $('molecule-box').checked = !!box;
    $('molecule-wrap').value = options.wrap || 'unwrapped';
    const model = format === 'lammps' ? viewer.addModel() : viewer.addModel(data, format);
    if (format === 'lammps') model.addAtoms(data.atoms);
    const count = model.selectedAtoms({}).length;
    if (!count) throw new Error('No atoms could be read from this structure.');
    modelAtoms = model.selectedAtoms({});
    const big = modelAtoms.length > standardLimit;
    if (big && rendererMode() !== 'fast') { $('molecule-renderer').value = 'fast'; autoFast = true; }
    else if (!big && autoFast) { $('molecule-renderer').value = 'standard'; autoFast = false; }
    modelAtoms.forEach((atom, index) => {
      atom.pickIndex = index;
      // File contents end up in labels and drawings, so anything that is not an element name becomes X.
      if (!/^[A-Za-z]{1,2}$/.test(atom.elem)) atom.elem = 'X';
      if (!elementColors.has(atom.elem)) elementColors.set(atom.elem, defaultColor(atom.elem));
    });
    if (!big) model.setClickable({}, true, atom => pickAtom(atom.pickIndex));
    basePairs = bondList(modelAtoms); bondPairs = basePairs;
    fromDataFile = !!options.fromData;
    $('molecule-bonds').value = options.bonds || (format === 'lammps' && !basePairs.length && modelAtoms.length > 1 ? 'distance' : 'file');
    placeAtoms({cell: box?.cell || null, wrapped: modelAtoms.map(a => a.wrapped || [a.x, a.y, a.z]), unwrapped: modelAtoms.every(a => a.unwrapped) ? modelAtoms.map(a => a.unwrapped) : null, step: null});
    updateFilters(); updateTypeElements(); updateColorOptions(); updateGroups();
    showElementColors();
    showLabelColors();
    applyStyle(model);
    drawBox();
    fitView();
    updateAtomLabels();
    hasModel = true;
    setRenderer();
    $('molecule-save').disabled = false;
    $('molecule-copy-png').disabled = false;
    $('molecule-save-svg').disabled = false;
    $('molecule-save-pdf').disabled = false;
    $('molecule-save-gif').disabled = false;
    $('molecule-save-video').disabled = !webCodecs && !videoFormat;
    $('molecule-preview').disabled = false;
    $('molecule-labels').disabled = false;
    $('molecule-spin').disabled = false;
    $('molecule-scene-save').disabled = false;
    currentLabel = label;
    const facts = currentFacts();
    showFacts(facts);
    message(`${label}: ${count.toLocaleString()} atoms${format === 'lammps' ? `, ${bondPairs.length.toLocaleString()} bonds${$('molecule-bonds').value === 'distance' ? ' (from distances)' : ''}` : ''}.${factsSummary(facts)}${format === 'lammps' && data.unknownTypes.length ? ` Atom types ${data.unknownTypes.join(', ')} have no element; set them under Open → Atom types.` : ''}${data.note ? ` ${data.note}` : ''}`);
    syncCartoon();
  }

  // Cartoon ball-and-stick: the same atoms and bonds, redrawn as shaded balls and rods on a clean layout.
  const cartoonOn = () => hasModel && !drawing2d && $('molecule-drawing').value === 'cartoon';

  function syncCartoon() {
    const on = cartoonOn();
    const stage = $('molecule-stage');
    const was = stage.classList.contains('is-cartoon');
    stage.classList.toggle('is-cartoon', on);
    $('molecule-cartoon').hidden = !on;
    if (on && $('molecule-spin').getAttribute('aria-pressed') === 'true') $('molecule-spin').click();
    for (const id of ['molecule-spin', 'molecule-preview', 'molecule-save-gif']) $(id).disabled = on || !hasModel;
    $('molecule-save-video').disabled = on || !hasModel || (!webCodecs && !videoFormat);
    if (on) drawCartoon();
    else { cartoonState.request++; if (was) $('molecule-cartoon').replaceChildren(); }
    syncModeControls();
  }

  function cartoonOptions(exporting = false) {
    const labelsOn = $('molecule-labels').getAttribute('aria-pressed') === 'true';
    const transparent = $('molecule-export-transparent').checked;
    const perElement = $('molecule-label-color-mode').value === 'element';
    return {
      visible: atom => visibleAtom(atom), color: atomColor,
      atomSize: Number($('molecule-atom-size').value), bondRadius: Number($('molecule-bond-radius').value),
      bondMode: $('molecule-bond-mode').value, bondColor: $('molecule-bond-color').value,
      bondOrders: $('molecule-cartoon-orders').checked, outline: $('molecule-cartoon-outline').checked,
      gloss: Number($('molecule-cartoon-gloss').value), rotation: Number($('molecule-cartoon-rotation').value),
      mirror: $('molecule-cartoon-mirror').checked, perspective: $('molecule-cartoon-depth').value !== 'flat',
      selected: exporting ? -1 : selectedAtom,
      background: exporting && !transparent ? $('molecule-cartoon-background').value : null,
      labels: labelsOn ? {
        show: atom => ($('molecule-label-scope').value === 'all' || atom.elem !== 'H') && !(perElement && hiddenLabelElements.has(atom.elem)),
        font: labelFonts[$('molecule-label-font').value] || 'sans-serif', weight: $('molecule-label-weight').value,
        scale: Number($('molecule-label-size').value) / 16,
        color: $('molecule-label-color-mode').value === 'solid' ? null : (atom, index) => labelColor({...atom, color: atomColor(atom, index)}),
      } : null,
    };
  }

  async function drawCartoon() {
    const request = ++cartoonState.request;
    const atoms = modelAtoms, bonds = bondList(atoms);
    const mode = $('molecule-cartoon-layout').value, depth = $('molecule-cartoon-depth').value !== 'flat';
    const fromView = mode === 'view' || (mode === 'auto' && preferProjection(atoms, bonds));
    const key = [structureVersion, fromView ? `view ${viewer.getView().slice(4, 8).join()}` : `rdkit ${depth}`].join('|');
    if (cartoonState.key !== key) {
      let layout = null, note = '';
      if (!fromView) {
        try {
          const loading = setTimeout(() => { if (request === cartoonState.request) message('Loading RDKit in your browser for the cartoon layout…'); }, 300);
          const RDKit = await loadRDKit().finally(() => clearTimeout(loading));
          if (request !== cartoonState.request) return;
          layout = rdkitLayout(RDKit, atoms, bonds, {depth});
          // Bridged rings cannot be drawn flat without crossing bonds; Automatic then shows the 3D view instead.
          if (mode === 'auto' && layout.crossings) layout = null;
        } catch (error) { note = ` ${error.message} Showing the current 3D view instead.`; }
      }
      if (request !== cartoonState.request) return;
      layout ??= projectionLayout(atoms, bonds, viewer.getView().slice(4, 8));
      Object.assign(cartoonState, {key, layout, note});
    }
    const result = cartoonSvg(atoms, bonds, cartoonState.layout, cartoonOptions());
    const container = $('molecule-cartoon');
    container.style.setProperty('--cartoon-background', $('molecule-cartoon-background').value);
    container.innerHTML = result.svg;
    const how = cartoonState.layout.method === 'rdkit' ? 'RDKit 2D layout' : 'projection of the 3D view';
    message(`${currentLabel}: cartoon ball-and-stick (${how}), ${result.atoms.toLocaleString()} atoms and ${result.bonds.toLocaleString()} bonds from the structure.${cartoonState.note}${cartoonSourceNote}`, !!cartoonState.note);
  }

  function cartoonExport(outputWidth) {
    return cartoonSvg(modelAtoms, bondList(modelAtoms), cartoonState.layout, {...cartoonOptions(true), width: outputWidth});
  }

  async function renderCartoonPng(outputWidth) {
    const {svg} = cartoonExport(outputWidth);
    const width = Math.round(outputWidth);
    const image = new Image();
    const uri = URL.createObjectURL(new Blob([svg], {type: 'image/svg+xml'}));
    try {
      image.src = uri;
      await image.decode();
      const height = Math.round(width * image.naturalHeight / image.naturalWidth);
      const canvas = document.createElement('canvas');
      canvas.width = width; canvas.height = height;
      canvas.getContext('2d').drawImage(image, 0, 0, width, height);
      return {uri: canvas.toDataURL('image/png'), width, height};
    } finally { URL.revokeObjectURL(uri); }
  }

  // A 2D RDKit drawing covers the view. With keepModel the loaded structure stays underneath, so switching
  // the drawing style back to 3D or cartoon is instant; otherwise (a SMILES drawn only in 2D) nothing else is loaded.
  function show2D(result, label, keepModel = false) {
    viewer?.spin(false);
    $('molecule-spin').setAttribute('aria-pressed', 'false');
    $('molecule-spin').textContent = 'Rotate';
    if (keepModel) {
      if (drawing2d) URL.revokeObjectURL($('molecule-2d').src);
      drawing2d = {svg: result.svg, width: result.width || 800, height: result.height || 600};
      const image = $('molecule-2d');
      image.src = URL.createObjectURL(new Blob([result.svg], {type: 'image/svg+xml'}));
      image.alt = `2D structure drawing of ${label}`;
      image.hidden = false;
      $('molecule-stage').classList.add('is-2d');
      syncCartoon();
      message(`${label}: 2D structure drawing by RDKit.${factsSummary(currentFacts())}`);
      return;
    }
    viewer?.clear();
    currentMolblock = null;
    viewer?.render();
    hasModel = false;
    modelAtoms = []; atomOverrides.clear(); selectedAtom = -1; measurements = [];
    stopTrajectory(); trajectory = []; indexedDump = null; frameRequest++;
    $('molecule-box-controls').hidden = true;
    box = null; resetStructureTools(); drawLegend();
    $('molecule-spin').setAttribute('aria-pressed', 'false');
    $('molecule-spin').textContent = 'Rotate';
    for (const id of ['molecule-save-gif', 'molecule-save-video', 'molecule-preview', 'molecule-labels', 'molecule-spin', 'molecule-scene-save']) $(id).disabled = true;
    for (const id of ['molecule-save', 'molecule-copy-png', 'molecule-save-svg', 'molecule-save-pdf']) $(id).disabled = false;
    $('molecule-element-colors').textContent = 'Element colors apply to 3D structures.';
    updatePickedAtom();
    if (drawing2d) URL.revokeObjectURL($('molecule-2d').src);
    drawing2d = {svg: result.svg, width: result.width || 800, height: result.height || 600};
    const image = $('molecule-2d');
    image.src = URL.createObjectURL(new Blob([result.svg], {type: 'image/svg+xml'}));
    image.alt = `2D structure drawing of ${label}`;
    image.hidden = false;
    $('molecule-stage').classList.add('is-2d');
    syncCartoon();
    currentLabel = label;
    const counts = formulaCounts(result.formula || '');
    const facts = {formula: hillFormula(counts), mass: formulaMass(counts), molecules: 1};
    showFacts(facts);
    message(`RDKit 2D drawing: ${facts.formula}${facts.mass == null ? '' : `, ${facts.mass.toFixed(2)} g/mol`}. Choose “3D” above the drawing to explore it in 3D.`);
  }

  // Draws the loaded structure in 2D in the browser: from its own MOL/SDF text when there is one, else from its atoms and bonds.
  async function draw2DFromModel(request = loadId) {
    try {
      message('Drawing the 2D structure with RDKit…');
      const RDKit = await loadRDKit();
      if (request !== loadId || !hasModel) return;
      const result = rdkitDrawing(RDKit, {molblock: currentMolblock || structureMolblock(modelAtoms, bondList(modelAtoms))});
      if ($('molecule-drawing').value === '2d') show2D(result, currentLabel, true);
    } catch (error) {
      if (request !== loadId) return;
      $('molecule-drawing').value = '3d';
      syncSmilesView(); leave2D(); syncCartoon();
      message(`Could not draw this structure in 2D: ${error.message} Showing it in 3D instead.`, true);
    }
  }

  // Rasterizes the 2D drawing at the export width, on white unless a transparent PNG is chosen.
  async function render2DPng(outputWidth) {
    const image = new Image();
    image.src = $('molecule-2d').src;
    await image.decode();
    const width = Math.round(outputWidth), height = Math.round(outputWidth * drawing2d.height / drawing2d.width);
    const canvas = document.createElement('canvas');
    canvas.width = width; canvas.height = height;
    const context = canvas.getContext('2d');
    if (!$('molecule-export-transparent').checked) { context.fillStyle = '#ffffff'; context.fillRect(0, 0, width, height); }
    context.drawImage(image, 0, 0, width, height);
    return {uri: canvas.toDataURL('image/png'), width, height};
  }

  // Examples live in assets/examples/; each option in the dropdown names its file.
  for (const button of document.querySelectorAll('[data-panel]')) button.addEventListener('click', () => {
    for (const item of document.querySelectorAll('[data-panel]')) item.setAttribute('aria-pressed', String(item === button));
    for (const panel of document.querySelectorAll('[data-tool-panel]')) panel.hidden = panel.dataset.toolPanel !== button.dataset.panel;
  });
  $('molecule-measure').addEventListener('change', () => { measurements = []; updateMeasurement(); });
  for (const button of document.querySelectorAll('[data-measure]')) button.addEventListener('click', () => { const same = $('molecule-measure').value === button.dataset.measure; $('molecule-measure').value = same ? '0' : button.dataset.measure; $('molecule-measure').dispatchEvent(new Event('change')); });
  $('molecule-measure-plot').addEventListener('click', () => { $('molecule-plot-kind').value = 'time'; $('molecule-plot-kind').dispatchEvent(new Event('change')); $('molecule-plot').click(); });
  $('molecule-measure-clear').addEventListener('click', () => { measurements = []; updateMeasurement(); });
  $('molecule-pick-add').addEventListener('click', () => {
    const input = $('molecule-pick-id');
    if (!input.value || !input.validity.valid) return message('Enter a valid atom ID or index.', true);
    const value = Number(input.value);
    const index = modelAtoms.findIndex((atom, i) => (atom.serial ?? i + 1) === value);
    if (index < 0 || !visibleAtom(modelAtoms[index])) return message('That atom is not present in the visible structure.', true);
    pickAtom(index);
  });
  const updateFilter = () => { measurements = []; if (selectedAtom >= 0 && !visibleAtom(modelAtoms[selectedAtom])) selectedAtom = -1; updatePickedAtom(); applyStyle(viewer.getModel()); updateAtomLabels(); updateMeasurement(); };
  for (const id of ['molecule-filter-type', 'molecule-filter-id']) $(id).addEventListener('change', () => { if (hasModel) updateFilter(); });
  $('molecule-filter-reset').addEventListener('click', () => { $('molecule-filter-type').value = ''; $('molecule-filter-id').value = ''; if (hasModel) updateFilter(); });
  $('molecule-dump').addEventListener('change', async event => {
    const files = [...event.target.files]; event.target.value = '';
    if (files.length) await openFiles(files);
  });
  $('molecule-frame').addEventListener('input', event => setFrame(Number(event.target.value)));
  $('molecule-play').addEventListener('click', () => {
    if (trajectoryTimer) { stopTrajectory(); if (reactive()) showFacts(currentFacts()); return; }
    startTrajectory();
  });
  function startTrajectory() {
    if (frameCount() < 2) return;
    if (trajectoryTimer) clearInterval(trajectoryTimer);
    $('molecule-play').textContent = 'Pause'; $('molecule-play').setAttribute('aria-pressed', 'true');
    trajectoryTimer = setInterval(async () => {
      if (frameLoading || document.hidden) return;
      frameLoading = true;
      try { await setFrame((displayedFrame + 1) % frameCount()); } finally { frameLoading = false; }
    }, 1000 / Number($('molecule-play-speed').value));
  }
  $('molecule-play-speed').addEventListener('change', () => { if (trajectoryTimer) startTrajectory(); });
  $('molecule-wrap').addEventListener('change', () => refreshStructure({sameBonds: true}));
  $('molecule-periodic').addEventListener('change', () => updateMeasurement());

  $('molecule-bonds').addEventListener('change', () => { updateAnalysis(); refreshStructure(); });
  $('molecule-bond-tolerance').addEventListener('input', () => { $('molecule-bond-tolerance-value').textContent = `${Number($('molecule-bond-tolerance').value).toFixed(2)} Å`; refreshStructure(); });
  $('molecule-bond-changes').addEventListener('change', () => refreshStructure({sameBonds: true}));
  $('molecule-bond-order').addEventListener('input', () => { $('molecule-bond-order-value').textContent = Number($('molecule-bond-order').value) ? Number($('molecule-bond-order').value).toFixed(2) : 'all in file'; refreshStructure(); });
  $('molecule-bond-file').addEventListener('change', async event => { const files = [...event.target.files]; event.target.value = ''; if (files.length) await openFiles(files); });
  const run = (button, action) => button.addEventListener('click', async () => {
    button.disabled = true;
    try { await action(); } catch (error) { message(error.message, true); } finally { button.disabled = false; }
  });
  run($('molecule-find-changes'), findBondChanges);
  $('molecule-events-save').addEventListener('click', () => {
    const id = i => modelAtoms[i].serial ?? i + 1;
    downloadBlob(new Blob([toCsv(['frame', 'timestep', 'change', 'atom_1', 'element_1', 'atom_2', 'element_2'], bondEvents.map(e => [e.frame + 1, e.timestep, e.type, id(e.i), elementSymbol(modelAtoms[e.i].elem), id(e.j), elementSymbol(modelAtoms[e.j].elem)]))], {type: 'text/csv'}), 'bond-changes.csv');
  });
  $('molecule-plot-kind').addEventListener('change', updateAnalysis);
  run($('molecule-plot'), async () => { const made = await makeChart(); showAnalysis(made); message(`Plot ready. ${made.note}.`); });
  $('molecule-arrows').addEventListener('change', () => { chooseArrows(); if (hasModel) drawBox(); });
  $('molecule-arrow-scale').addEventListener('input', () => { $('molecule-arrow-scale-value').textContent = `${Number($('molecule-arrow-scale').value).toFixed(1)}×`; if (hasModel) drawBox(); });
  $('molecule-results-file').addEventListener('change', event => { const files = [...event.target.files]; event.target.value = ''; if (files.length) openFiles(files); });

  $('molecule-color-by').addEventListener('change', () => { syncColorControls(); if (numericColor()) fitColorRange(); if (hasModel) applyStyle(viewer.getModel()); });
  for (const id of ['molecule-color-min', 'molecule-color-max', 'molecule-color-scale']) $(id).addEventListener('input', () => { if (hasModel) applyStyle(viewer.getModel()); });
  $('molecule-color-fit').addEventListener('click', () => { fitColorRange(); if (hasModel) applyStyle(viewer.getModel()); });
  for (const id of ['molecule-cube-level', 'molecule-cube-opacity', 'molecule-cube-positive', 'molecule-cube-negative']) $(id).addEventListener('input', drawCube);

  // In the fast renderer 3Dmol has no shapes to click, so clicks are matched to atoms here.
  let pressed = null;
  $('molecule-canvas').addEventListener('pointerdown', event => { pressed = [event.clientX, event.clientY]; });
  $('molecule-canvas').addEventListener('pointerup', event => {
    if (rendererMode() !== 'fast' || !hasModel || !pressed || Math.hypot(event.clientX - pressed[0], event.clientY - pressed[1]) > 4) return;
    const rect = $('molecule-canvas').getBoundingClientRect(), radii = window.$3Dmol?.GLModel?.vdwRadii || {}, kind = $('molecule-style').value;
    const factor = kind === 'stick' ? 0 : (kind === 'sphere' ? 0.65 : 0.28) * Number($('molecule-atom-size').value);
    const index = atomAt(modelAtoms, cameraState(), (event.clientX - rect.left) / rect.width * 2 - 1, 1 - (event.clientY - rect.top) / rect.height * 2, atom => Math.max(0.3, (radii[elementSymbol(atom.elem)] ?? 1.5) * factor), visibleAtom);
    if (index >= 0) pickAtom(index);
  });

  // Help text beside a control opens from a small “?” button.
  for (const [number, note] of [...document.querySelectorAll('.molecule-tool small.tip')].entries()) {
    const button = document.createElement('button');
    note.id ||= `molecule-tip-${number}`; note.hidden = true;
    Object.assign(button, {type: 'button', className: 'molecule-tip', textContent: '?', title: 'Help'});
    button.setAttribute('aria-expanded', 'false'); button.setAttribute('aria-controls', note.id);
    button.setAttribute('aria-label', `Help: ${(note.dataset.for ? $(note.dataset.for) : note.previousElementSibling)?.firstChild?.textContent.trim() || 'this control'}`);
    button.addEventListener('click', event => { event.preventDefault(); event.stopPropagation(); const group = button.parentElement.tagName === 'SUMMARY' && button.closest('details'), folded = group && !group.open; if (folded) group.open = true; note.hidden = folded ? false : !note.hidden; button.setAttribute('aria-expanded', String(!note.hidden)); });
    const target = $(note.dataset.for); target.append(' ', button);
  }
  // The plot menus close like the export menu does.
  const plotMenus = [...document.querySelectorAll('.molecule-plot-bar .molecule-menu')];
  document.addEventListener('pointerdown', event => { for (const menu of plotMenus) if (menu.open && !menu.contains(event.target)) menu.open = false; });
  document.addEventListener('keydown', event => { if (event.key === 'Escape') for (const menu of plotMenus) if (menu.open) { menu.open = false; menu.querySelector('summary').focus(); } });
  const exportMenu = $('molecule-export-menu');
  document.addEventListener('pointerdown', event => { if (exportMenu.open && !animationBusy && !exportMenu.contains(event.target)) exportMenu.open = false; });
  document.addEventListener('keydown', event => { if (event.key === 'Escape' && exportMenu.open && !animationBusy) { exportMenu.open = false; exportMenu.querySelector('summary').focus(); } });

  $('molecule-scene-save').addEventListener('click', () => {
    const atoms = modelAtoms.map(a => ({elem:a.elem, serial:a.serial, lammpsType:a.lammpsType, moleculeId:a.moleculeId, charge:a.charge, x:a.x, y:a.y, z:a.z, wrapped:a.wrapped, unwrapped:a.unwrapped, bonds:a.bonds, bondOrder:a.bondOrder, props:a.props && Object.fromEntries(Object.entries(a.props).filter(([name]) => modelAtoms.every(atom => Number.isFinite(atom.props?.[name]))))}));
    const controls = {};
    document.querySelectorAll('.molecule-tool input[id]:not([type=file]), .molecule-tool select[id]').forEach(el => {
      if (el.closest('.molecule-plot-panel, [data-tool-panel="results"]')) return;                 // plots and arrows are not part of a scene
      controls[el.id] = el.type === 'checkbox' ? el.checked : el.value; });
    const scene = {version:1, label:currentLabel, atoms, cell:box?.cell || null, trajectory:(mixedFrames ? [] : trajectory).map(({elements, info, ...f}) => ({...f, props:Object.fromEntries(Object.entries(f.props || {}).filter(([, values]) => values.every(Number.isFinite)).map(([name, values]) => [name, Array.from(values)]))})), frame:Number($('molecule-frame').value), controls, view:viewer.getView(), elementColors:[...elementColors], atomOverrides:[...atomOverrides], labelColors:[...labelColors], hiddenLabelElements:[...hiddenLabelElements], labels:$('molecule-labels').getAttribute('aria-pressed') === 'true', selectedAtom, measurements};
    const blob = new Blob([JSON.stringify(scene)], {type:'application/json'});
    if (blob.size > 25000000) return message('Scene exceeds the 25 MB restore limit. Use a smaller trajectory.', true);
    downloadBlob(blob, 'molecule-scene.json');
    if (indexedDump) message('Scene saved at the current frame. Reopen the dump to restore trajectory playback.');
  });
  async function openScene(file) {
    const current = ++loadId;
    try {
      if (file.size > 25000000) throw new Error('Choose a scene under 25 MB.');
      const scene = JSON.parse(await file.text());
      if (current !== loadId) return;
      if (scene.version !== 1 || !Array.isArray(scene.atoms) || !scene.atoms.length || scene.atoms.length > maxAtoms || !Array.isArray(scene.view) || scene.view.length !== 8 || !scene.view.every(Number.isFinite)) throw new Error('Invalid scene file.');
      const n = scene.atoms.length;
      if (scene.measurements != null && (!Array.isArray(scene.measurements) || scene.measurements.length > 4 || new Set(scene.measurements).size !== scene.measurements.length || scene.measurements.some(i => !Number.isSafeInteger(i) || i < 0 || i >= n))) throw new Error('Invalid measurement in scene file.');
      const validPosition = p => Array.isArray(p) && p.length === 3 && p.every(Number.isFinite);
      if (!scene.atoms.every(a => typeof a.elem === 'string' && /^[A-Za-z]{1,3}$/.test(a.elem) && [a.x,a.y,a.z].every(Number.isFinite) && Array.isArray(a.bonds) && a.bonds.every(i => Number.isSafeInteger(i) && i >= 0 && i < n) && (!a.bondOrder || Array.isArray(a.bondOrder)) && (a.wrapped == null || validPosition(a.wrapped)) && (a.unwrapped == null || validPosition(a.unwrapped)) && (a.props == null || (typeof a.props === 'object' && Object.values(a.props).every(Number.isFinite))))) throw new Error('Invalid atoms in scene file.');
      if (scene.cell) fractional(scene.cell, scene.cell.origin);
      if (!Array.isArray(scene.trajectory) || scene.trajectory.length > 1000 || scene.trajectory.length * n > 1000000) throw new Error('Invalid trajectory in scene file.');
      const trajectoryIds = new Map(scene.atoms.map(atom => [atom.serial, atom.lammpsType]));
      if (scene.trajectory.length && (trajectoryIds.size !== n || [...trajectoryIds].some(([id,type]) => !Number.isSafeInteger(id) || !Number.isSafeInteger(type)))) throw new Error('Invalid trajectory atom IDs in scene file.');
      for (const frame of scene.trajectory) {
        if (!Array.isArray(frame.atoms) || frame.atoms.length !== n || !Number.isFinite(frame.timestep)) throw new Error('Invalid trajectory frame in scene file.');
        if (frame.cell) fractional(frame.cell, frame.cell.origin);
        if (frame.props && !Object.values(frame.props).every(values => Array.isArray(values) && values.length === n && values.every(Number.isFinite))) throw new Error('Invalid trajectory columns in scene file.');
        if (new Set(frame.atoms.map(a => a.id)).size !== n || !frame.atoms.every(a => trajectoryIds.get(a.id) === a.type && validPosition(a.wrapped) && (a.unwrapped === null || validPosition(a.unwrapped)))) throw new Error('Invalid trajectory coordinates or atom IDs in scene file.');
      }
      const pairs = value => Array.isArray(value) ? value : [];
      const validColor = value => typeof value === 'string' && /^#[\da-f]{6}$/i.test(value);
      const colors = pairs(scene.elementColors).filter(([key,value]) => typeof key === 'string' && validColor(value));
      const overrides = pairs(scene.atomOverrides).filter(([key,value]) => Number.isSafeInteger(key) && key >= 0 && key < n && validColor(value));
      const labels = pairs(scene.labelColors).filter(([key,value]) => typeof key === 'string' && validColor(value));
      $('molecule-file-kind').value = scene.controls?.['molecule-file-kind'] === 'lammps' || (scene.controls && !('molecule-file-kind' in scene.controls) && scene.atoms.some(a => a.lammpsType != null)) ? 'lammps' : '';
      show({atoms:scene.atoms, cell:scene.cell, bounds:{}, unknownTypes:[], bondCount:scene.atoms.reduce((sum,a)=>sum+a.bonds.length,0)/2}, 'lammps', typeof scene.label === 'string' ? scene.label : 'Saved scene', {bonds: 'file'});
      for (const [id, value] of Object.entries(scene.controls || {})) {
        const el = $(id); if (!el || !el.closest('.molecule-tool') || el.type === 'file') continue;
        if (el.type === 'checkbox' && typeof value === 'boolean') el.checked = value;
        else if (typeof value === 'string' && (el.tagName !== 'SELECT' || [...el.options].some(option => option.value === value))) el.value = value;
      }
      describeExample(exampleSelect.selectedOptions[0]);
      elementColors.clear(); for (const entry of colors) elementColors.set(...entry);
      for (const atom of modelAtoms) if (!elementColors.has(atom.elem)) elementColors.set(atom.elem, defaultColor(atom.elem));
      atomOverrides.clear(); for (const entry of overrides) atomOverrides.set(...entry);
      labelColors.clear(); for (const entry of labels) labelColors.set(...entry);
      hiddenLabelElements.clear(); for (const item of Array.isArray(scene.hiddenLabelElements) ? scene.hiddenLabelElements : []) if (typeof item === 'string') hiddenLabelElements.add(item);
      $('molecule-labels').setAttribute('aria-pressed', String(!!scene.labels));
      syncHydrogens();
      showElementColors(); showLabelColors(); applyStyle(viewer.getModel()); applyRenderSettings();
      if ($('molecule-bonds').value === 'bondfile') $('molecule-bonds').value = 'distance';
      if (scene.trajectory.length) {
        loadTrajectory(scene.trajectory);
        await setFrame(Math.max(0, Math.min(scene.trajectory.length - 1, Number(scene.frame) || 0)));
      }
      const colorBy = scene.controls?.['molecule-color-by'];
      updateColorOptions();
      if ([...$('molecule-color-by').options].some(option => option.value === colorBy)) $('molecule-color-by').value = colorBy;
      syncColorControls(); updateAnalysis(); applyStyle(viewer.getModel());
      $('molecule-bond-tolerance-value').textContent = `${Number($('molecule-bond-tolerance').value).toFixed(2)} Å`;
      selectedAtom = Number.isSafeInteger(scene.selectedAtom) && scene.selectedAtom >= 0 && scene.selectedAtom < n ? scene.selectedAtom : -1;
      measurements = scene.measurements || [];
      updatePickedAtom(); updateMeasurement();
      viewer.setView(scene.view); drawBox(); updateAtomLabels();
      await setRenderer();
      syncSmilesView();
      message('Scene restored.');
      if ($('molecule-drawing').value === '2d') await draw2DFromModel(current);
    } catch (error) { message(`Could not open scene: ${error.message}`, true); }
  }
  const exampleSelect = $('molecule-example');
  const exampleNote = $('molecule-example-note');
  const defaultExampleNote = exampleNote.textContent;
  function describeExample(option) {
    exampleNote.replaceChildren();
    if (!option?.value) {
      exampleNote.textContent = defaultExampleNote;
      return;
    }
    const {note, cid, method} = option.dataset;
    exampleNote.textContent = [note, method || (cid ? '3D coordinates from RDKit (ETKDG + MMFF94).' : '')].filter(Boolean).join(' ');
  }
  function clearExample() {
    exampleSelect.value = '';
    describeExample(null);
  }
  exampleSelect.addEventListener('change', async () => {
    const option = exampleSelect.selectedOptions[0];
    describeExample(option);
    if (!option?.value) return;
    const current = ++loadId;
    try {
      message('Loading example…');
      const response = await fetch(new URL(`examples/${option.value}`, import.meta.url));
      if (!response.ok) throw new Error('Example file could not be loaded.');
      const text = await response.text();
      if (current !== loadId) return;
      show(text, 'sdf', `Example: ${option.textContent}`);
      setShare({example: option.value.replace(/\.mol$/, '')});
      if ($('molecule-drawing').value === '2d') await draw2DFromModel(current);
    } catch (error) { if (current === loadId) message(error.message, true); }
  });

  $('molecule-file').addEventListener('change', event => { const files = [...event.target.files]; event.target.value = ''; if (files.length) openFiles(files); });

  // Opens one or more files together: the structure first, then its trajectory, then its bond file. Returns true on success.
  async function openFiles(files, share = null) {
    const rank = {scene: 0, bonds: 3, dump: 2, log: 4};
    try {
      const known = [];
      for (const file of files) {
        const head = await file.slice(0, 20000).text(), output = detectResult(file.name, head), format = output ? hasStructure(output) ? 'output' : 'log' : detectFormat(file.name, head) || (looksLikeTable(head) ? 'log' : null);
        if (!format) throw new Error(`Cannot tell what “${file.name}” is. Supported: LAMMPS data, dump, bond, and log files, XYZ, CIF, POSCAR, cube, PDB, MOL, SDF, tables, and the output of ORCA, Gaussian, VASP, Quantum ESPRESSO, CP2K, and MACE.`);
        known.push({file, format, output: output || 'table'});
      }
      known.sort((a, b) => (rank[a.format] ?? 1) - (rank[b.format] ?? 1));
      // Several outputs can be opened to compare them; the first one is drawn.
      const structures = known.filter(({format}) => (rank[format] ?? 1) < 2);
      if (structures.length > 1 && structures.some(({format}) => format !== 'output')) throw new Error('Open one structure at a time. A dump, a bond file, and logs can come with it.');
      const alone = !structures.length && !known.some(({format}) => format === 'dump' || format === 'bonds'), ownStructure = hasModel && !shareSource;
      // Plots of a demo do not belong beside someone's own data.
      if (alone && shareSource?.demo) { results = results.filter(result => result.standalone); plotter.remove(dataset => !dataset.standalone); showResults(); $('molecule-arrows-controls').hidden = true; }
      for (const {file, format, output} of known) {
        if (format === 'output' || format === 'log') await loadOutput(file, output, format === 'output' && file === structures[0].file, file === known.find(item => item.format === 'output' || item.format === 'log').file);
        else if (format === 'scene') await openScene(file);
        else if (format === 'dump') await loadDump(file);
        else if (format === 'bonds') await loadBonds(file);
        else await loadStructure(file, format);
      }
      if (alone && !ownStructure && plotter.active) { stopTrajectory(); $('molecule-workspace').classList.add('is-plot-only'); }
      const outputs = known.filter(({format}) => format === 'output' || format === 'log').length;
      if (outputs > 1) message(`Opened ${outputs} output files. To plot them together, use Axes → Compare all open files.`);
      if (share) setShare(share);
      else countOpened(known.map(({format, output}) => format === 'output' || format === 'log' ? output : format));
      return true;
    } catch (error) {
      if (error.message !== 'Loading cancelled.') { message(error.message, true); if (!share) countUse('open-failed'); }
      return false;
    }
  }

  // Program output: the geometry of every step becomes a trajectory, and the numbers go to the Results and plot panels.
  async function loadOutput(file, kind, draw, first) {
    const current = ++loadId; message(`Reading ${file.name}…`);
    let shown = performance.now();
    const result = await readResult(file, kind, (done, total) => {
      if (current !== loadId) throw new Error('Loading cancelled.');
      if (performance.now() - shown > 200) { shown = performance.now(); message(`Reading ${file.name}: ${Math.floor(done / total * 100)}%`); }
    });
    if (current !== loadId) throw new Error('Loading cancelled.');
    const {frames} = result;
    if (draw && frames.length) {
      clearExample(); $('molecule-file-kind').value = '';
      mixedFrames = false; showXyz(frames[0], frames[0].elements, file.name);
      mixedFrames = frames.some(frame => frame.elements.length !== frames[0].elements.length || frame.elements.some((elem, i) => elem !== frames[0].elements[i]));
      if (frames.length > 1 || Object.keys(frames[0].props).length || result.frequencies.some(mode => mode.vector)) { await loadTrajectory(frames); if (frames.length > 1) await setFrame(frames.length - 1); }
    }
    const drawn = draw && frames.length > 0;
    if (!drawn) for (const dataset of result.datasets) dataset.frames = false;
    if (!drawn) { result.frequencies = []; if (!result.datasets.length && !frames.length) result.notes.push('There is nothing to draw from this file.'); }
    addResult(result, {standalone: !drawn, show: first});
    message(`${file.name}: ${result.status?.text || 'opened'}.${drawn ? ` ${modelAtoms.length.toLocaleString()} atoms${frames.length > 1 ? `, ${frames.length.toLocaleString()} geometries; the last one is shown` : ''}.` : ''}`);
  }

  async function loadStructure(file, format) {
    const current = ++loadId;
    clearExample();
    if (format === 'xyz' && file.size > 100_000_000) return loadLargeXyz(file, current);
    if (file.size > 200_000_000) throw new Error('A single structure must be under 200 MB. Trajectories (dump or XYZ) and bond files can be larger.');
    message(`Reading ${file.name}…`);
    const text = await file.text();
    if (current !== loadId) throw new Error('Loading cancelled.');
    $('molecule-file-kind').value = format === 'lammps' ? 'lammps' : '';
    if (format === 'lammps') show(parseLammps(text), 'lammps', file.name, {fromData: true});
    else if (format === 'xyz') {
      const {elements, frames, mixed} = parseXyz(text), first = frames[0];
      showXyz(first, elements, file.name); mixedFrames = mixed;
      const result = xyzResult(file.name, {frames, comments: frames.map(frame => frame.info)});
      if (frames.length > 1 || Object.keys(first.props).length) { await loadTrajectory(frames); message(`${file.name}: ${modelAtoms.length.toLocaleString()} atoms, ${frames.length.toLocaleString()} frames.`); }
      addResult(result);
    } else if (format === 'cif' && !/^_atom_site\./m.test(text)) show(parseCif(text), 'lammps', file.name, {bonds: 'distance', wrap: 'wrapped'});
    else if (format === 'poscar') show(parsePoscar(text), 'lammps', file.name, {bonds: 'distance', wrap: 'wrapped'});
    else if (format === 'cube') {
      const parsed = parseCube(text);
      show(parsed, 'lammps', file.name, {bonds: 'distance'});
      cubeData = {...parsed.cube, volume: new window.$3Dmol.VolumeData(text, 'cube')};
      delete cubeData.text;
      $('molecule-cube-controls').hidden = false; $('molecule-cube-negative-row').hidden = !cubeData.negative;
      await setRenderer(); drawCube();
    } else show(text, format, file.name);
    if ($('molecule-drawing').value === '2d') await draw2DFromModel(current);
  }

  const showXyz = (frame, elements, label) => { show(structure(frame.atoms.map((atom, i) => ({id: atom.id, type: atom.type, elem: elements[i], position: atom.wrapped, unwrapped: atom.unwrapped})), frame.cell), 'lammps', label, {bonds: 'distance'}); frameElements = elements; };
  // Large XYZ trajectories are read one frame at a time, like dumps.
  async function loadLargeXyz(file, current) {
    const offsets = await indexXyz(file, (done, total) => {
      if (current !== loadId) throw new Error('Loading cancelled.');
      message(`Indexing ${file.name}: ${Math.floor(done / total * 100)}%`);
    });
    const first = await readXyzFrame(file, offsets, 0);
    if (current !== loadId) throw new Error('Loading cancelled.');
    $('molecule-file-kind').value = '';
    showXyz(first, first.elements, file.name);
    indexedDump = {file, offsets, xyz: true}; mixedFrames = offsets.counts.some(count => count !== offsets.counts[0]);
    showPlayback(offsets.length);
    if (!await setFrame(0)) return;
    updateColorOptions();
    message(`${file.name}: ${modelAtoms.length.toLocaleString()} atoms, ${offsets.length.toLocaleString()} frames.`);
    addResult(xyzResult(file.name, {comments: offsets.comments, counts: offsets.counts}));
  }

  // A dump follows the loaded data file when the atoms match; otherwise it opens on its own.
  async function loadDump(file) {
    const current = ++loadId;
    message(`Indexing ${file.name}…`);
    const offsets = await indexDump(file, (done, total) => {
      if (current !== loadId) throw new Error('Loading cancelled.');
      message(`Indexing ${file.name}: ${Math.floor(done / total * 100)}%`);
    });
    const first = await readDumpFrame(file, offsets, 0);
    if (current !== loadId) throw new Error('Loading cancelled.');
    let matches = false;
    if (fromDataFile && hasModel) { try { frameRows(first); matches = true; } catch { /* opened on its own below */ } }
    const unmatched = fromDataFile && !matches;
    if (!matches) {
      clearExample();
      $('molecule-file-kind').value = 'lammps';
      show(structureFromFrame(first), 'lammps', file.name, {bonds: 'distance'});
    }
    stopTrajectory(); frameRequest++; trajectory = []; resetReference(); bondEvents = []; showBondEvents(); plotter.remove(dataset => !dataset.standalone);
    indexedDump = {file, offsets}; displayedFrame = 0;
    showPlayback(offsets.length);
    if (!await setFrame(0)) return;
    fitView(); viewer.render();
    updateColorOptions();
    const unknown = modelAtoms.some(atom => atom.elem === 'X');
    message(`${file.name}: ${modelAtoms.length.toLocaleString()} atoms, ${offsets.length.toLocaleString()} frame${offsets.length === 1 ? '' : 's'}.${unmatched ? ' Its atoms do not match the data file, so it was opened on its own.' : ''}${unknown ? ' Some atom types have no element; set them under Open → Atom types.' : ''}`);
  }

  async function loadBonds(file) {
    if (!hasModel) throw new Error('Open the structure or dump first, then its bond file.');
    const current = loadId;
    const frames = await indexBondFile(file, (done, total) => {
      if (current !== loadId) throw new Error('Loading cancelled.');
      message(`Indexing ${file.name}: ${Math.floor(done / total * 100)}%`);
    });
    const next = {file, frames, loaded: new Map()};
    // Read one step now, so a file that does not fit is refused before anything changes.
    const sample = await readBondFrame(file, frames[0]), known = new Set(modelAtoms.map(atom => atom.serial));
    if (current !== loadId) throw new Error('Loading cancelled.');
    if (sample.some(([a, b]) => !known.has(a) || !known.has(b))) throw new Error(`${file.name} has atom IDs that are not in this structure.`);
    if (frameCount()) { const {timestep} = await readFrame(displayedFrame); if (bondStepFor(frames, timestep) < 0) throw new Error(`${file.name} covers steps ${frames[0].step} to ${frames.at(-1).step}, but this frame is step ${timestep}.`); }
    bondFile = next;
    $('molecule-bonds').querySelector('option[value="bondfile"]').disabled = false;
    $('molecule-bonds').value = 'bondfile';
    updateAnalysis();
    message(`${file.name}: bonds for ${frames.length.toLocaleString()} step${frames.length === 1 ? '' : 's'}.`);
    await refreshStructure();
    showFacts(currentFacts());
  }

  // Files on the web: read straight into the browser, from sites that allow it.
  async function fetchFile(address, limit = 300_000_000) {
    let response;
    try { response = await fetch(address, {credentials: 'omit', referrerPolicy: 'no-referrer'}); }
    catch { throw new Error(`${new URL(address).hostname} could not be read. The site may not allow other pages to read its files; GitHub and RCSB do.`); }
    if (!response.ok) throw new Error(`The file could not be loaded (HTTP ${response.status}).`);
    const total = Number(response.headers.get('content-length')) || 0, chunks = []; let size = 0;
    const reader = response.body.getReader();
    for (;;) {
      const {done, value} = await reader.read(); if (done) break;
      chunks.push(value); size += value.length;
      if (size > limit) { reader.cancel(); throw new Error('Files from the web are limited to 300 MB.'); }
      message(`Downloading: ${(size / 1e6).toFixed(1)}${total >= size ? ` of ${(total / 1e6).toFixed(1)}` : ''} MB…`);
    }
    return new File(chunks, decodeURIComponent(new URL(address).pathname.split('/').pop()) || 'file');
  }
  async function openAddresses(list) {
    const names = ['url', 'traj', 'bonds'], current = ++loadId;
    try {
      const addresses = list.map(text => text?.trim() ? fileAddress(text) : null);
      if (!addresses[0]) throw new Error('Enter the address of a structure or dump file.');
      ['molecule-url', 'molecule-url-traj'].forEach((id, i) => { $(id).value = addresses[i] || ''; });
      const files = []; for (const address of addresses) if (address) files.push(await fetchFile(address));
      if (current !== loadId) return;
      await openFiles(files, Object.fromEntries(addresses.map((address, i) => [names[i], address])));
    } catch (error) { if (current === loadId) message(error.message, true); }
  }
  $('molecule-url-form').addEventListener('submit', event => { event.preventDefault(); openAddresses([$('molecule-url').value, $('molecule-url-traj').value]); });

  const demos = {
    reaction: {file: 'hydrogen-transfer.lammpstrj', label: 'Hydrogen transfer (made-up animation)', note: 'Phenol hands a hydrogen to a methoxy radical. This is a made-up animation, not a simulation.', play: true, molecules: [1, 2], box: false},
    energy: {file: 'copper-cluster.extxyz', label: 'Copper cluster relaxing', note: 'A shaken cluster of 55 copper atoms relaxes in the simple EMT model. Click the curve to see that step.'},
    crystal: {file: 'mos2.poscar', label: 'MoS₂ monolayer', note: 'MoS₂ monolayer built from textbook lattice values.'},
    orbital: {file: 'benzene-pi.cube', label: 'Benzene π orbital', note: 'A π orbital of benzene from the simple Hückel model. Change the surface under Style.'},
  };
  async function openDemo(name) {
    if (name === 'additive') { exampleSelect.value = 'adpa-dioctyl.mol'; exampleSelect.dispatchEvent(new Event('change')); return; }
    const demo = demos[name]; if (!demo) return message(`No demo named “${name}”.`, true);
    const current = ++loadId;
    try {
      message('Loading demo…');
      const response = await fetch(new URL(`demos/${demo.file}`, import.meta.url)); if (!response.ok) throw new Error('The demo could not be loaded.');
      const file = new File([await response.blob()], demo.file); if (current !== loadId) return;
      if ($('molecule-drawing').value !== '3d' && !params.get('view')) { $('molecule-drawing').value = '3d'; syncSmilesView(); }
      fromDataFile = false;
      if (!await openFiles([file], {demo: name})) return;
      currentLabel = demo.label; message(demo.note);
      $('molecule-type-elements').hidden = true;
      if (demo.box === false) { $('molecule-box').checked = false; drawBox(); }
      if (demo.molecules) {
        viewer.zoomTo({index: modelAtoms.flatMap((atom, index) => demo.molecules.includes(atom.moleculeId) ? [index] : [])});
        viewer.zoom(0.85 * portraitZoom()); viewer.render();
      }
      if (demo.play && !matchMedia('(prefers-reduced-motion: reduce)').matches) startTrajectory();
    } catch (error) { if (current === loadId) message(error.message, true); }
  }
  for (const button of document.querySelectorAll('[data-demo]')) button.addEventListener('click', () => openDemo(button.dataset.demo));

  // Drag and drop: structure files and saved scenes can be dropped onto the viewer.
  const dropZone = $('molecule-stage');
  watchUse();
  let dragDepth = 0;
  const hasFiles = event => [...(event.dataTransfer?.types || [])].includes('Files');
  dropZone.addEventListener('dragenter', event => { if (!hasFiles(event)) return; event.preventDefault(); dragDepth++; $('molecule-drop').hidden = false; });
  dropZone.addEventListener('dragover', event => { if (!hasFiles(event)) return; event.preventDefault(); event.dataTransfer.dropEffect = 'copy'; });
  dropZone.addEventListener('dragleave', () => { dragDepth = Math.max(0, dragDepth - 1); if (!dragDepth) $('molecule-drop').hidden = true; });
  dropZone.addEventListener('drop', event => {
    if (!hasFiles(event)) return;
    event.preventDefault();
    dragDepth = 0; $('molecule-drop').hidden = true;
    openFiles([...event.dataTransfer.files]);
  });

  $('molecule-smiles-form').addEventListener('submit', event => {
    event.preventDefault();
    loadSmiles($('molecule-smiles').value.trim());
  });
  // SMILES follows the drawing style: 2D is drawn in the browser; 3D and cartoon need a conformer from the RDKit server.
  async function loadSmiles(smiles) {
    if (!smiles || smiles.length > 500) return message('Enter a SMILES string of 1–500 characters.', true);
    const current = ++loadId;
    clearExample();
    const view = $('molecule-drawing').value;
    if (view === '2d') {
      try {
        message('Drawing the 2D structure with RDKit…');
        const RDKit = await loadRDKit();
        if (current !== loadId) return;
        const result = rdkitDrawing(RDKit, {smiles});
        const keep = hasModel && shareSource?.smiles === smiles;
        show2D(result, keep ? currentLabel : smiles, keep);
        setShare({smiles});
      } catch (error) { if (current === loadId) message(`RDKit could not draw this SMILES: ${error.message}`, true); }
      return;
    }
    const endpoint = $('molecule-smiles-form').dataset.rdkitApi;
    try {
      if (!endpoint) throw new Error('RDKit is not configured.');
      const wait = rdkitReady ? '' : ' The free RDKit service may take about a minute to wake.';
      message(`Generating an RDKit conformer…${wait}`);
      const response = await fetch(endpoint, {
        method: 'POST', headers: {'Content-Type': 'application/json'}, body: JSON.stringify({smiles}), signal: AbortSignal.timeout(90000),
      });
      const result = await response.json().catch(() => null);
      if (!response.ok || !result?.sdf) throw new Error(result?.error || 'RDKit is unavailable.');
      setRdkitStatus(true);
      if (current !== loadId) return;
      show(result.sdf, 'sdf', smiles);
      setShare({smiles});
      if (viewMode() === '3d') message(`${$('molecule-status').textContent} 3D coordinates from RDKit (${result.method}).`);
    } catch (error) {
      if (current !== loadId) return;
      // The cartoon needs only the connectivity, so RDKit in the browser can draw it while the server is away.
      if (view === 'cartoon') {
        try {
          const RDKit = await loadRDKit();
          const mol = RDKit.get_mol(smiles);
          if (!mol) throw new Error('RDKit could not parse this SMILES.');
          let molblock;
          try { mol.add_hs_in_place(); mol.set_new_coords(true); molblock = mol.get_molblock(); } finally { mol.delete(); }
          if (current !== loadId) return;
          show(molblock, 'sdf', smiles);
          setShare({smiles});
          cartoonSourceNote = ' The RDKit server did not answer, so this cartoon was drawn in your browser; its 3D style shows flat 2D coordinates.';
          return;
        } catch (fallbackError) { return message(`RDKit could not draw this SMILES: ${fallbackError.message}`, true); }
      }
      message(`RDKit could not load this SMILES: ${error.message}`, true);
    }
  }
  function syncSmilesView() {
    const view = $('molecule-drawing').value;
    $('molecule-smiles-form').querySelector('button[type="submit"]').textContent = {'2d': 'Draw 2D', cartoon: 'Draw cartoon'}[view] || 'Load 3D';
  }
  // Changing the drawing style redraws whatever is loaded in that style.
  $('molecule-drawing').addEventListener('change', () => {
    syncSmilesView();
    const mode = $('molecule-drawing').value;
    if (shareSource?.smiles && (mode === '2d' ? !drawing2d : !hasModel)) return loadSmiles(shareSource.smiles);
    if (!hasModel) return syncModeControls();
    if (mode === '2d') { if (!drawing2d) draw2DFromModel(); return; }
    leave2D();
    syncCartoon();
    if (mode === '3d') message(`${currentLabel}: 3D view.${factsSummary(currentFacts())}`);
  });

  // The free RDKit service sleeps when idle; ping it as the page opens so it is awake by the time someone loads a SMILES.
  function setRdkitStatus(ready, text) {
    rdkitReady = ready;
    const note = $('molecule-rdkit-status');
    note.textContent = text || (ready ? 'RDKit service is ready.' : 'RDKit service is waking up (free server, up to about a minute). You can submit now; it will wait.');
    note.classList.toggle('ready', ready);
  }
  function wakeRdkit() {
    const health = $('molecule-smiles-form').dataset.rdkitHealth;
    if (!health || rdkitPing || (rdkitReady && Date.now() - rdkitPingedAt < 600000)) return;
    rdkitPingedAt = Date.now();
    const slow = setTimeout(() => { if (!rdkitReady) setRdkitStatus(false); }, 1500);
    rdkitPing = fetch(health, {cache: 'no-store', signal: AbortSignal.timeout(90000)})
      .then(response => { if (!response.ok) throw new Error(); setRdkitStatus(true); })
      .catch(() => setRdkitStatus(false, 'RDKit service did not answer yet. Submitting a SMILES will try again.'))
      .finally(() => { clearTimeout(slow); rdkitPing = null; });
  }
  $('molecule-smiles').addEventListener('focus', wakeRdkit);
  document.addEventListener('visibilitychange', () => { if (document.visibilityState === 'visible') wakeRdkit(); });
  wakeRdkit();

  $('molecule-embed').addEventListener('click', async () => {
    if (!shareSource) return;
    const url = new URL(location.href); url.searchParams.set('embed', '1');
    const code = `<iframe src="${url.href.replaceAll('&', '&amp;').replaceAll('"', '&quot;')}" title="Molecule viewer" width="100%" height="480" style="border:1px solid #ddd" allow="fullscreen" loading="lazy"></iframe>`;
    try { await navigator.clipboard.writeText(code); message('Embed code copied. Paste it into the HTML of your page.'); }
    catch { message(`Copy this code: ${code}`); }
  });
  $('molecule-share').addEventListener('click', async () => {
    if (!shareSource) return;
    try { await navigator.clipboard.writeText(location.href); message('Link copied. Anyone with it opens this structure.'); }
    catch { message(`Copy this link: ${location.href}`); }
  });

  const syncHydrogens = () => $('molecule-hydrogens').setAttribute('aria-pressed', String($('molecule-hide-h').checked));
  $('molecule-hydrogens').addEventListener('click', () => $('molecule-hide-h').click());
  $('molecule-hide-h').addEventListener('change', () => { syncHydrogens(); if (hasModel) { updateFilter(); drawBox(); } });

  $('molecule-style').addEventListener('change', () => {
    if (!hasModel) return;
    applyStyle(viewer.getModel());
  });
  for (const id of ['molecule-cartoon-layout', 'molecule-cartoon-depth', 'molecule-cartoon-rotation', 'molecule-cartoon-gloss', 'molecule-cartoon-orders', 'molecule-cartoon-outline', 'molecule-cartoon-mirror', 'molecule-cartoon-background']) {
    $(id).addEventListener('input', () => {
      $('molecule-cartoon-rotation-value').textContent = `${$('molecule-cartoon-rotation').value}°`;
      $('molecule-cartoon-gloss-value').textContent = $('molecule-cartoon-gloss').value;
      if (cartoonOn()) drawCartoon();
    });
  }
  $('molecule-cartoon').addEventListener('click', event => {
    const atom = event.target.closest?.('[data-atom]');
    if (atom) pickAtom(Number(atom.dataset.atom));
  });
  for (const [id, output, format] of [
    ['molecule-atom-size', 'molecule-atom-size-value', value => `${Number(value).toFixed(1)}×`],
    ['molecule-bond-radius', 'molecule-bond-radius-value', value => `${Number(value).toFixed(2)} Å`],
  ]) {
    $(id).addEventListener('input', () => {
      $(output).textContent = format($(id).value);
      if (hasModel) applyStyle(viewer.getModel());
    });
  }
  $('molecule-bond-mode').addEventListener('change', () => {
    $('molecule-bond-color-row').hidden = $('molecule-bond-mode').value !== 'solid';
    if (hasModel) applyStyle(viewer.getModel());
  });
  $('molecule-bond-color').addEventListener('input', () => { if (hasModel) applyStyle(viewer.getModel()); });
  $('molecule-element-preset').addEventListener('change', event => {
    const preset = colorPresets[event.currentTarget.value];
    if (!preset) return;
    for (const [elem, color] of Object.entries(preset)) elementColors.set(elem, color);
    if (hasModel) {
      showElementColors();
      applyStyle(viewer.getModel());
      updatePickedAtom();
    }
  });
  $('molecule-picked-color').addEventListener('input', () => {
    if (selectedAtom < 0) return;
    atomOverrides.set(selectedAtom, $('molecule-picked-color').value);
    $('molecule-picked-reset').disabled = false;
    applyStyle(viewer.getModel());
  });
  $('molecule-picked-reset').addEventListener('click', () => {
    atomOverrides.delete(selectedAtom);
    updatePickedAtom();
    applyStyle(viewer.getModel());
  });
  $('molecule-reset').addEventListener('click', () => { if (hasModel) { fitView(); viewer.render(); } });
  $('molecule-box').addEventListener('change', drawBox);
  $('molecule-box-radius').addEventListener('input', () => {
    $('molecule-box-radius-value').textContent = `${Number($('molecule-box-radius').value).toFixed(2)} Å`;
    drawBox();
  });
  $('molecule-box-color').addEventListener('input', drawBox);
  $('molecule-spin').addEventListener('click', event => {
    const active = event.currentTarget.getAttribute('aria-pressed') !== 'true';
    viewer.spin(active ? 'vy' : false, -Number($('molecule-spin-speed').value));
    event.currentTarget.setAttribute('aria-pressed', String(active));
    event.currentTarget.textContent = active ? 'Stop rotation' : 'Rotate';
  });
  $('molecule-spin-speed').addEventListener('input', () => {
    $('molecule-spin-speed-value').textContent = `${Number($('molecule-spin-speed').value).toFixed(2)}×`;
    if ($('molecule-spin').getAttribute('aria-pressed') === 'true') viewer.spin('vy', -Number($('molecule-spin-speed').value));
  });
  $('molecule-labels').addEventListener('click', event => {
    const enabled = event.currentTarget.getAttribute('aria-pressed') !== 'true';
    event.currentTarget.setAttribute('aria-pressed', String(enabled));
    updateAtomLabels();
    if (cartoonOn()) drawCartoon();
  });
  $('molecule-label-color-mode').addEventListener('change', () => {
    showLabelColors();
    if (hasModel) updateAtomLabels();
    if (cartoonOn()) drawCartoon();
  });
  for (const id of ['molecule-label-scope', 'molecule-label-size', 'molecule-label-font', 'molecule-label-weight', 'molecule-label-text-color', 'molecule-label-outline', 'molecule-label-outline-color', 'molecule-label-bg-color', 'molecule-label-opacity']) {
    $(id).addEventListener('input', () => {
      $('molecule-label-size-value').textContent = `${$('molecule-label-size').value} px`;
      $('molecule-label-outline-value').textContent = `${$('molecule-label-outline').value} px`;
      $('molecule-label-opacity-value').textContent = `${Math.round(Number($('molecule-label-opacity').value) * 100)}%`;
      if (hasModel) updateAtomLabels();
      if (cartoonOn()) drawCartoon();
    });
  }
  const renderPanel = $('molecule-render-settings');
  const showRenderValues = () => {
    for (const input of renderPanel.querySelectorAll('input[type="range"]')) {
      const output = $(`${input.id}-value`);
      if (output) output.textContent = `${input.value}${input.dataset.unit || ''}`;
    }
  };
  renderPanel.addEventListener('input', event => {
    if (event.target.id === 'molecule-renderer' || event.target.id === 'molecule-material-preset') return;
    if (['molecule-roughness', 'molecule-metalness', 'molecule-clearcoat', 'molecule-reflections'].includes(event.target.id)) $('molecule-material-preset').value = '';
    showRenderValues();
    applyRenderSettings();
  });
  $('molecule-material-preset').addEventListener('change', event => {
    const preset = materialPresets[event.currentTarget.value];
    if (!preset) return;
    for (const [name, value] of Object.entries(preset)) $(`molecule-${name}`).value = value;
    showRenderValues();
    applyRenderSettings();
  });
  $('molecule-renderer').addEventListener('change', () => { autoFast = false; });
  $('molecule-renderer').addEventListener('change', setRenderer);
  $('molecule-transparent').addEventListener('input', applyRenderSettings);
  new ResizeObserver(() => { if (!exporting) { viewer?.resize(); sizeStudio(); drawLegend(); } }).observe($('molecule-canvas'));
  showRenderValues();
  applyRenderSettings();
  const stage = $('molecule-view');
  $('molecule-fullscreen').addEventListener('click', async () => {
    try {
      if (document.fullscreenElement === stage) await document.exitFullscreen();
      else await stage.requestFullscreen();
    } catch (error) { message(`Fullscreen failed: ${error.message}`, true); }
  });
  document.addEventListener('fullscreenchange', () => {
    const active = document.fullscreenElement === stage;
    $('molecule-fullscreen').textContent = active ? 'Exit fullscreen' : 'Fullscreen';
    $('molecule-fullscreen').setAttribute('aria-pressed', String(active));
    requestAnimationFrame(() => { viewer?.resize(); viewer?.render(); sizeStudio(); });
  });
  window.addEventListener('resize', () => { if (!exporting) viewer?.resize(); });
  function renderSelectedPng(width) {
    return drawing2d ? render2DPng(width) : cartoonOn() ? renderCartoonPng(width) : renderPng(width);
  }
  $('molecule-save').addEventListener('click', async () => {
    try {
      const requestedWidth = Number($('molecule-export-width').value);
      const image = await renderSelectedPng(requestedWidth);
      download(image.uri, 'molecule.png');
      message(`Saved ${image.width} × ${image.height} PNG.${image.width < requestedWidth * 0.98 ? ' Browser size limit reached.' : ''}`);
    } catch { message('High-resolution image export failed. Try 2000 px.', true); }
  });
  $('molecule-copy-png').addEventListener('click', async () => {
    const button = $('molecule-copy-png');
    const output = $('molecule-copy-status');
    button.disabled = true;
    output.textContent = 'Preparing PNG for the clipboard…';
    try {
      const requestedWidth = Number($('molecule-export-width').value);
      const result = await copyPngToClipboard(() => renderSelectedPng(requestedWidth), navigator.clipboard);
      output.textContent = `Copied ${result.width} × ${result.height} px PNG to the clipboard.${result.width < requestedWidth * 0.98 ? ' Browser size limit reached.' : ''}`;
    } catch (error) {
      output.textContent = `Could not copy the PNG. ${error.message || 'Try saving the PNG instead.'}`;
    } finally { button.disabled = false; }
  });
  for (const [id, format] of [['molecule-save-svg', 'SVG'], ['molecule-save-pdf', 'PDF']]) $(id).addEventListener('click', async () => {
    const button = $(id);
    button.disabled = true;
    try {
      message(`Creating ${format}…`);
      if (cartoonOn() && format === 'SVG') {
        const {svg} = cartoonExport(Number($('molecule-export-width').value));
        downloadBlob(new Blob([svg], {type: 'image/svg+xml'}), 'molecule-cartoon.svg');
        return message(`Saved the cartoon as a vector SVG${$('molecule-export-transparent').checked ? ' with a transparent background' : ''}.`);
      }
      if (cartoonOn()) {
        const image = await renderCartoonPng(Number($('molecule-export-width').value));
        downloadBlob(await imagePdf(image), 'molecule-cartoon.pdf');
        return message(`Saved ${image.width} × ${image.height} PDF of the cartoon.`);
      }
      if (drawing2d && format === 'SVG') {
        const transparent = $('molecule-export-transparent').checked;
        const svg = transparent ? drawing2d.svg : drawing2d.svg.replace(/(<svg[^>]*>)/, '$1<rect width="100%" height="100%" fill="#ffffff"/>');
        downloadBlob(new Blob([svg], {type: 'image/svg+xml'}), 'molecule-2d.svg');
        return message(`Saved the 2D drawing as a vector SVG${transparent ? ' with a transparent background' : ''}.`);
      }
      if (drawing2d) {
        const image = await render2DPng(Number($('molecule-export-width').value));
        downloadBlob(await imagePdf(image), 'molecule-2d.pdf');
        return message(`Saved ${image.width} × ${image.height} PDF of the 2D drawing.`);
      }
      const image = await renderPng(Number($('molecule-export-width').value));
      const blob = format === 'SVG' ? new Blob([imageSvg(image)], {type: 'image/svg+xml'}) : await imagePdf(image);
      downloadBlob(blob, `molecule.${format.toLowerCase()}`);
      message(`Saved ${image.width} × ${image.height} ${format} with the same 3D image as PNG.`);
    } catch (error) { message(`${format} export failed. Try 2000 px. ${error.message}`, true); }
    finally { button.disabled = false; }
  });
  for (const [id, format] of [['molecule-preview', 'preview'], ['molecule-save-gif', 'GIF'], ['molecule-save-video', 'video']]) $(id).addEventListener('click', async () => {
    if (format === 'preview' && cancelPreview) return cancelPreview();
    if (!hasModel) return;
    if (animationBusy) return;
    stopTrajectory();
    const startFrame = displayedFrame;
    if (format === 'preview') $('molecule-export-menu').open = true;
    const controls = [...document.querySelectorAll('.molecule-tool button, .molecule-tool input, .molecule-tool select')];
    const disabled = controls.map(control => control.disabled);
    const canvas = viewer.getCanvas();
    const pointerEvents = canvas.style.pointerEvents;
    const spinning = $('molecule-spin').getAttribute('aria-pressed') === 'true';
    let view;
    try {
      const settings = animationSettings();
      if (format === 'video' && !webCodecs && !videoFormat) throw new Error('Video recording is unavailable in this browser.');
      if (format === 'GIF' && settings.width > gifMaxWidth) throw new Error(`GIF supports up to ${gifMaxWidth} px. Use Save video for larger sizes.`);
      animationBusy = true;
      viewer.spin(false);
      view = viewer.getView().slice();
      controls.forEach(control => { control.disabled = true; });
      if (format === 'preview') {
        $('molecule-preview').disabled = false;
        $('molecule-preview').textContent = 'Stop preview';
      }
      canvas.style.pointerEvents = 'none';
      message(format === 'preview' ? 'Previewing…' : format === 'GIF' ? 'Creating GIF…' : 'Creating video…');
      if (format === 'preview') {
        const completed = await renderPreview(view, settings);
        message(completed ? 'Preview complete; original view restored.' : 'Preview stopped; original view restored.');
      } else {
        const {blob, extension, width, height} = await withExportSize(settings.width, async (source, size) => {
          const output = animationCanvas(source, size, format === 'GIF');
          const {width, height} = output.canvas;
          if (format === 'GIF') return {blob: await renderGif(view, settings, output), extension: 'gif', width, height};
          const encoding = await videoEncoding(width, height, settings.fps);
          if (encoding) return {blob: await encodeVideo(view, settings, output, encoding), extension: 'mp4', width, height};
          if (!videoFormat) throw new Error('This browser cannot encode video at this size. Try a smaller width.');
          return {blob: await recordVideo(view, settings, output), extension: videoFormat[1], width, height};
        });
        if (blob.size < 100) throw new Error('The recorded file is empty.');
        downloadBlob(blob, `${settings.frames ? 'trajectory' : 'molecule-rotation'}.${extension}`);
        message(`Saved ${settings.frames ? `${settings.frames} trajectory frames` : `${settings.from}° to ${settings.to}° ${settings.motion === 'oscillate' ? 'back-and-forth motion' : 'rotation'}`} over ${settings.duration} s as ${width} × ${height} ${extension.toUpperCase()}${format === 'video' ? ` at ${settings.fps} fps` : ''}.`);
      }
    } catch (error) { message(`${format === 'preview' ? 'Preview' : format + ' export'} failed: ${error.message}`, true); }
    finally {
      cancelPreview = null;
      animationBusy = false;
      $('molecule-preview').textContent = 'Preview';
      if (frameCount() && displayedFrame !== startFrame) await setFrame(startFrame);
      if (view) {
        viewer.setView(view);
        viewer.render();
        if (spinning) viewer.spin('vy', -Number($('molecule-spin-speed').value));
      }
      canvas.style.pointerEvents = pointerEvents;
      controls.forEach((control, index) => { control.disabled = disabled[index]; });
    }
  });

  // Keyboard shortcuts, ignored while typing in a field or with a modifier key held.
  const shortcutHelp = 'Shortcuts: F fit view, Shift+F fullscreen, R rotate, L element labels, H hide hydrogens, 1/2/3 3D ball and stick / stick / space filling, 4 cartoon, 5 2D drawing, Space play or pause, ←/→ step frames, P save PNG.';
  document.addEventListener('keydown', event => {
    if (event.ctrlKey || event.metaKey || event.altKey || (event.repeat && !event.key.startsWith('Arrow'))) return;
    if (event.target.closest?.('input, select, textarea, [contenteditable="true"]')) return;
    // Only controls shown for the current drawing style respond.
    const press = id => { if (!$(id).disabled && $(id).checkVisibility()) $(id).click(); };
    const styles = {'1': 'ball-stick', '2': 'stick', '3': 'sphere'};
    const drawing = value => { if ($('molecule-drawing').value !== value) { $('molecule-drawing').value = value; $('molecule-drawing').dispatchEvent(new Event('change')); } };
    const key = event.key;
    if (key === 'F' && event.shiftKey) press('molecule-fullscreen');
    else if (key === 'f') press('molecule-reset');
    else if (key === 'r') press('molecule-spin');
    else if (key === 'l') press('molecule-labels');
    else if (key === 'h') press('molecule-hide-h');
    else if (key === 'p') { if (!$('molecule-save').disabled) $('molecule-save').click(); }
    else if (key === ' ' && frameCount() > 1 && !event.target.closest?.('button, summary, a')) $('molecule-play').click();
    else if ((key === 'ArrowRight' || key === 'ArrowLeft') && frameCount() > 1) { stopTrajectory(); setFrame((displayedFrame + (key === 'ArrowRight' ? 1 : frameCount() - 1)) % frameCount()); }
    else if (styles[key]) { $('molecule-style').value = styles[key]; $('molecule-style').dispatchEvent(new Event('change')); drawing('3d'); }
    else if (key === '4') drawing('cartoon');
    else if (key === '5') drawing('2d');
    else if (key === '?') message(shortcutHelp);
    else return;
    event.preventDefault();
  });

  // Shareable links: ?example=caffeine or ?smiles=CCO, with optional view=2d or view=cartoon.
  if (['2d', 'cartoon'].includes(params.get('view'))) $('molecule-drawing').value = params.get('view');
  syncSmilesView();
  syncModeControls();
  const exampleParam = params.get('example');
  const smilesParam = params.get('smiles');
  if (exampleParam) {
    const option = [...exampleSelect.options].find(item => item.value === `${exampleParam}.mol`);
    if (option) { exampleSelect.value = option.value; exampleSelect.dispatchEvent(new Event('change')); }
    else message(`No example named “${exampleParam}”.`, true);
  } else if (smilesParam) {
    $('molecule-smiles').value = smilesParam.slice(0, 500); $('molecule-smiles-panel').open = true;
    $('molecule-smiles-form').requestSubmit();
  } else if (params.get('url')) {
    openAddresses([params.get('url'), params.get('traj'), params.get('bonds')]);
  } else {
    // A plain visit opens with a small reaction that plays.
    openDemo(params.get('demo') || 'reaction');
  }
}
