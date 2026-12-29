// Readers for calculation output: ORCA, Gaussian, VASP, Quantum ESPRESSO, CP2K, LAMMPS logs, MACE training logs, plain
// tables, and the energies and forces of extended XYZ. Everything becomes the same kind of result, so the page has one way
// to show it. Files are read line by line. Energies are stored in eV and forces in eV/Å.
import {atomicMass} from './molecule-analysis.mjs?v=7';
import {makeCell, elementNumber, elementOfNumber, cleanElement} from './molecule-formats.mjs?v=3';

export const HARTREE = 27.211386245988, BOHR = 0.529177210903, RYDBERG = HARTREE / 2, KCAL = 23.060547830619;   // kcal/mol per eV
const FORCE_AU = HARTREE / BOHR;
const atomicMassOf = element => atomicMass[element] ?? NaN;
const number = text => Number(String(text).replace(/[dD]([-+]?\d)/, 'e$1'));
const numbers = text => (text.match(/-?\d*\.\d+(?:[eEdD][-+]?\d+)?|-?\d+/g) || []).map(number);
const short = (value, digits = 4) => Number.isFinite(value) ? String(Number(value.toPrecision(digits))) : '—';

// A frame in the shape the viewer uses for trajectories.
function makeFrame(elements, positions, {cell = null, props = {}, step = 0} = {}) {
  return {
    timestep: step, cell, elements, props,
    atoms: positions.map((position, k) => ({id: k + 1, type: elementNumber(elements[k]) || 119, wrapped: position, unwrapped: cell ? null : position})),
  };
}
const vectorProps = (name, rows) => Object.fromEntries(['x', 'y', 'z'].map((axis, c) => [`${name}_${axis}`, Float64Array.from(rows, row => row[c])]));
function forceSize(rows) {
  let most = 0, sum = 0;
  for (const [x, y, z] of rows) { const square = x * x + y * y + z * z; most = Math.max(most, square); sum += square; }
  return {max: Math.sqrt(most), rms: Math.sqrt(sum / (3 * rows.length))};
}

export const column = (key, label, values, extra = {}) => ({key, label, unit: '', kind: 'plain', values, ...extra});
const energyColumn = (key, label, values, extra = {}) => column(key, label, values, {kind: 'energy', absolute: true, ...extra});
const forceColumn = (key, label, values) => column(key, label, values, {kind: 'force'});
const some = values => values.some(Number.isFinite);

// Which reader a file needs, from its first lines. Only clear signatures are used here; plain tables are checked last.
export function detectResult(name, head) {
  const base = name.split('/').pop().toLowerCase();
  if (/^\s*\$orca_hessian_file/m.test(head)) return 'hess';
  if (/\*\s+O\s+R\s+C\s+A\s+\*/.test(head)) return 'orca';
  if (/Entering Gaussian System|This is part of the Gaussian\(R\)/.test(head)) return 'gaussian';
  if (/^\s*vasp\.\d/m.test(head) && /executed on|POTCAR|INCAR/.test(head)) return 'vasp';
  if (/Program PWSCF/.test(head)) return 'espresso';
  if (/^\s*CP2K\||\*\* {1,}PROGRAM STARTED AT|PROGRAM STARTED AT.*\n(?:.*\n){0,6}.*CP2K/m.test(head)) return 'cp2k';
  if (/^LAMMPS \(/m.test(head) || (/^log\./.test(base) && /^\s*(units|pair_style|thermo)\s/m.test(head))) return 'lammps-log';
  if (/^\{.*"(?:loss|mode|epoch)"/.test(head) || /\bEpoch \d+:.*\b(?:loss|RMSE_)/i.test(head)) return 'training';
  return null;
}
const structural = new Set(['hess', 'orca', 'gaussian', 'vasp', 'espresso', 'cp2k']);
export const hasStructure = kind => structural.has(kind);

const split = line => line.includes(',') ? (line.match(/("([^"]|"")*"|[^,]*)(,|$)/g) || []).slice(0, line.endsWith(',') ? undefined : -1).map(cell => cell.replace(/,$/, '').trim().replace(/^"(.*)"$/s, '$1').replaceAll('""', '"')) : line.trim().split(/[\s;]+/);
const numeric = text => text !== '' && (Number.isFinite(Number(text)) || /^-?(nan|inf(inity)?)$/i.test(text));
export function looksLikeTable(head) {
  const lines = head.split(/\r?\n/).slice(0, -1).filter(line => line.trim() && !/^\s*[#@!]/.test(line)).slice(0, 40);
  if (!/\n$/.test(head) && !lines.length) return false;
  const rows = lines.slice(1).map(split);
  return rows.length >= 2 && rows[0].length >= 2 && rows.every(row => row.length === rows[0].length) && rows[0].some((_, c) => rows.every(row => numeric(row[c])));
}

export async function readLines(file, visit, progress = () => {}, chunkSize = 4 * 1024 * 1024) {
  const decoder = new TextDecoder(); let rest = '';
  for (let from = 0; from < file.size; from += chunkSize) {
    const last = from + chunkSize >= file.size;
    const lines = (rest + decoder.decode(await file.slice(from, from + chunkSize).arrayBuffer(), {stream: !last})).split('\n');
    rest = lines.pop();
    if (rest.length > 5e6) throw new Error('This file has a line that is too long to read.');
    for (const line of lines) visit(line.endsWith('\r') ? line.slice(0, -1) : line);
    progress(Math.min(from + chunkSize, file.size), file.size);
  }
  if (rest) visit(rest);
}

// What the readers of electronic-structure programs collect. finish() turns it into a result.
function newRun(program) {
  return {
    program, version: '', facts: new Map(), notes: [], steps: [], scfs: [], now: {}, optimizing: false, converged: null, ended: false, error: '',
    frequencies: [], charges: {}, homo: null, lumo: null, paths: [], molecularDynamics: false,
  };
}
// One finished energy, with whatever was read since the previous one.
function addStep(run, energy, extra = {}) {
  const before = run.steps.at(-1);
  run.steps.push({energy, positions: run.now.positions || before?.positions, elements: run.now.elements || before?.elements, cell: run.now.cell || before?.cell || null, scf: run.scfs.length - 1, ...extra});
}
function scfRow(run, cycle, energy, delta) {
  let scf = run.scfs.at(-1);
  if (!scf || scf.closed || cycle <= scf.last) { scf = {energies: [], deltas: [], last: 0, converged: null, closed: false}; run.scfs.push(scf); }
  scf.last = cycle; scf.energies.push(energy);
  scf.deltas.push(Number.isFinite(delta) ? delta : scf.energies.length > 1 ? energy - scf.energies.at(-2) : NaN);
}
function closeScf(run, converged) { const scf = run.scfs.at(-1); if (scf) { scf.converged = converged; scf.closed = true; } }

function finish(run, kind) {
  const {steps} = run, facts = run.facts, last = steps.at(-1), datasets = [], hasGeometry = steps.some(s => s.positions);
  if (steps.length) {
    facts.set('Final energy', `${last.energy.toFixed(6)} eV${['orca', 'gaussian', 'cp2k'].includes(kind) ? ` (${(last.energy / HARTREE).toFixed(8)} Eh)` : ''}`);
    if (steps.length > 1) facts.set('Energies in file', steps.length.toLocaleString());
  }
  if (run.homo !== null) facts.set('HOMO', `${run.homo.toFixed(3)} eV`);
  if (run.lumo !== null) { facts.set('LUMO', `${run.lumo.toFixed(3)} eV`); if (run.homo !== null) facts.set('HOMO–LUMO gap', `${(run.lumo - run.homo).toFixed(3)} eV`); }

  // Steps: energy, forces, and the program's own convergence criteria.
  const criteria = [...new Set(steps.flatMap(s => (s.criteria || []).map(c => c.name)))];
  if (steps.length > 1 || steps[0]?.forces) {
    const columns = [column('step', run.molecularDynamics ? 'MD step' : run.optimizing ? 'Optimization step' : 'Calculation', steps.map((_, i) => i + 1)), energyColumn('energy', 'Energy', steps.map(s => s.energy))];
    const sizes = steps.map(s => s.forces ? forceSize(s.forces) : s.force || null);
    if (sizes.some(Boolean)) {
      if (sizes.some(s => Number.isFinite(s?.max))) columns.push(forceColumn('fmax', 'Largest force', sizes.map(s => s?.max ?? NaN)));
      if (sizes.some(s => Number.isFinite(s?.rms))) columns.push(forceColumn('frms', 'RMS force', sizes.map(s => s?.rms ?? NaN)));
      if (sizes.some(s => Number.isFinite(s?.total))) columns.push(forceColumn('ftotal', 'Total force', sizes.map(s => s?.total ?? NaN)));
    }
    for (const [key, label, unit] of [['pressure', 'Pressure', 'GPa'], ['temperature', 'Temperature', 'K']]) if (steps.some(s => Number.isFinite(s[key]))) columns.push(column(key, label, steps.map(s => s[key] ?? NaN), {unit}));
    const cycles = steps.map(s => run.scfs[s.scf]?.energies.length ?? NaN); if (some(cycles)) columns.push(column('cycles', 'SCF cycles', cycles));
    datasets.push({id: 'steps', summary: run.molecularDynamics ? 'mean' : 'change', energyUnit: kind === 'vasp' || kind === 'espresso' ? 'eV' : 'kcal/mol', name: run.molecularDynamics ? 'MD steps' : run.optimizing ? 'Optimization' : 'Energies', columns, x: 'step', y: ['energy'], relative: steps.length > 1 ? 'last' : 'none', markers: true, frames: hasGeometry});
  }
  if (criteria.length) {
    const kept = steps.flatMap((s, i) => s.criteria ? [i] : []);
    datasets.push({
      id: 'criteria', summary: 'last', name: 'Convergence criteria', x: 'step', y: criteria.map((_, k) => `c${k}`), logY: true, markers: true, reference: 1, yLabel: 'Value ÷ threshold', frames: hasGeometry, rows: kept,
      columns: [column('step', 'Optimization step', kept.map(i => i + 1)), ...criteria.map((name, k) => column(`c${k}`, name, kept.map(i => { const c = steps[i].criteria.find(item => item.name === name); return c ? Math.abs(c.value) / c.threshold : NaN; })))],
    });
  }
  const scfSet = (id, name, list) => {
    const rows = list.flatMap(({scf, step}) => scf.energies.map((energy, k) => [energy, Math.abs(scf.deltas[k]), k + 1, step]));
    datasets.push({id, name, summary: 'last', x: 'index', y: ['change'], logY: true, columns: [column('index', 'SCF cycle', rows.map((_, i) => i + 1)), column('change', 'Energy change per cycle', rows.map(r => r[1] || NaN), {kind: 'energy'}), energyColumn('energy', 'SCF energy', rows.map(r => r[0]))], frames: false, relative: 'last'});
  };
  const scfs = run.scfs.map((scf, i) => ({scf, step: i + 1})).filter(({scf}) => scf.energies.length > 1);
  if (scfs.length) scfSet('scf', scfs.length > 1 ? 'SCF, last calculation' : 'SCF', scfs.slice(-1));
  if (scfs.length > 1) scfSet('scf-all', 'SCF, whole file', scfs);
  for (const path of run.paths) datasets.push(path);
  const modes = run.frequencies.filter(mode => Math.abs(mode.value) > 1e-3);
  if (modes.length) {
    const imaginary = modes.filter(mode => mode.value < 0);
    facts.set('Imaginary modes', imaginary.length ? `${imaginary.length} (${imaginary.slice(0, 4).map(mode => `${mode.value.toFixed(1)}`).join(', ')} cm⁻¹)` : 'none');
    if (modes.some(mode => mode.intensity > 0)) datasets.push(infraredSpectrum(modes));
  }

  // Convergence is only ever what the program reports, never a judgment from the curve.
  const status = run.error ? {state: 'failed', text: `Failed: ${run.error}`} : run.ended ? {state: 'ok', text: `${run.program} finished normally`} : {state: 'incomplete', text: 'No normal ending in the file: the run stopped early or is still going'};
  const checks = [];
  if (run.optimizing) {
    const list = [...steps].reverse().find(s => s.criteria)?.criteria, met = list?.filter(c => c.met).length;
    if (run.converged) checks.push({ok: true, text: `${run.program} reports that the geometry optimization converged`});
    else checks.push({ok: false, text: `Geometry optimization not converged${list ? `: ${met} of ${list.length} criteria met at the last step` : ''}`});
  }
  const unfinished = run.scfs.filter(scf => scf.converged === false).length, lastScf = run.scfs.at(-1);
  if (unfinished) checks.push({ok: false, text: `${unfinished} SCF calculation${unfinished === 1 ? '' : 's'} did not converge`});
  if (lastScf && lastScf.converged === null && !run.ended && lastScf.energies.length > 1) {
    const tail = lastScf.deltas.slice(-20), flips = tail.filter((d, i) => i && d * tail[i - 1] < 0).length;
    checks.push({ok: false, text: `The last SCF stopped after ${lastScf.energies.length} cycles without converging${tail.length >= 10 && flips > tail.length * 0.4 ? '; its energy goes up and down' : ''}`});
  } else if (!unfinished && run.scfs.length && run.scfs.every(scf => scf.converged)) checks.push({ok: true, text: run.scfs.length === 1 ? 'The SCF converged' : `All ${run.scfs.length} SCF calculations converged`});
  if (modes.length) {
    const count = modes.filter(mode => mode.value < 0).length;
    checks.push({ok: count === 0, neutral: count === 1, text: count === 0 ? 'No imaginary frequencies: a minimum' : count === 1 ? 'One imaginary frequency: expected for a transition state, not for a minimum' : `${count} imaginary frequencies: neither a minimum nor a simple transition state`});
  }

  let frames = steps.filter(s => s.positions).map((s, i) => makeFrame(s.elements, s.positions, {cell: s.cell, step: i + 1, props: s.forces?.length === s.positions.length ? vectorProps('forces', s.forces) : {}}));
  if (!frames.length && run.now.positions) frames = [makeFrame(run.now.elements, run.now.positions, {cell: run.now.cell || null, step: 1})];
  const final = frames.at(-1);
  if (final) for (const [name, values] of Object.entries(run.charges)) if (values.length === final.atoms.length) final.props[name] = Float64Array.from(values);
  if (final) for (const c of datasets.flatMap(d => d.columns)) if (c.absolute) c.atoms = final.atoms.length;
  // Every frame needs the same columns for coloring.
  const names = new Set(frames.flatMap(frame => Object.keys(frame.props)));
  for (const frame of frames) for (const name of names) frame.props[name] ||= new Float64Array(frame.atoms.length).fill(NaN);
  return {
    kind, program: run.program, version: run.version, status, checks, facts: [...facts], notes: run.notes, datasets, frames,
    criteria: [...steps].reverse().find(s => s.criteria)?.criteria || null,
    frequencies: final ? run.frequencies.map(mode => ({...mode, vector: mode.vector?.length === final.atoms.length * 3 ? mode.vector : null})) : run.frequencies,
  };
}

// Lorentzian lines with a 15 cm⁻¹ full width at half maximum, scaled so that a lone line peaks at its intensity.
export function infraredSpectrum(modes, width = 15) {
  const real = modes.filter(mode => mode.value > 0 && Number.isFinite(mode.intensity)), top = Math.max(...real.map(mode => mode.value)) + 200, points = Math.ceil(top / 2), half = width / 2;
  const x = Array.from({length: points}, (_, i) => i * 2), y = new Array(points).fill(0);
  for (const {value, intensity} of real) for (let i = 0; i < points; i++) y[i] += intensity * half * half / ((x[i] - value) ** 2 + half * half);
  return {id: 'infrared', name: 'IR spectrum', x: 'wavenumber', y: ['intensity'], reverseX: true, zeroY: true, frames: false, note: `Harmonic frequencies as printed, not scaled, drawn as Lorentzian lines ${width} cm⁻¹ wide.`,
    columns: [column('wavenumber', 'Wavenumber', x, {unit: 'cm⁻¹'}), column('intensity', 'IR intensity', y, {unit: 'km/mol'})]};
}

function pathDataset(id, name, label, x, energies, unit = '') {
  return {id, name, x: 'x', y: ['energy'], relative: 'first', energyUnit: 'kcal/mol', markers: true, frames: false, profile: true, columns: [column('x', label, x, {unit}), energyColumn('energy', 'Energy', energies)]};
}

function orcaReader() {
  const run = newRun('ORCA'); let mode = '', wait = 0, criteria = null, irColumn = 2, modeColumns = [], spin = 0, warnings = [], path = [], gradient = null;
  const matrix = new Map(), keywords = [];
  const line = text => {
    const trimmed = text.trim();
    // Blocks first: each reads its own rows and ends on its own.
    if (mode === 'xyz') {
      const m = trimmed.match(/^([A-Za-z]{1,2})(?:\(\d+\))?:?\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)$/);
      if (m) { run.now.elements.push(cleanElement(m[1])); run.now.positions.push([+m[2], +m[3], +m[4]]); return; }
      if (run.now.positions.length || (trimmed && !/^-+$/.test(trimmed))) mode = '';
    } else if (mode === 'criteria') {
      const m = trimmed.match(/^(Energy change|RMS gradient|MAX gradient|RMS step|MAX step)\s+(-?\d\S*)\s+(\d\S*)\s+(YES|NO)$/i);
      if (m) { criteria.push({name: m[1], value: +m[2], threshold: +m[3], met: m[4].toUpperCase() === 'YES'}); return; }
      if (criteria.length && /^-{5,}|^\.{5,}/.test(trimmed)) { const step = run.steps.at(-1); if (step) step.criteria = criteria; mode = ''; return; }
    } else if (mode === 'orbitals') {
      const m = trimmed.match(/^\d+\s+(\d\.\d+)\s+-?\d+\.\d+\s+(-?\d+\.\d+)/);
      if (m) {
        wait = 1; const value = +m[2];
        if (+m[1] > 0.01) run.homo = run.homo === null ? value : Math.max(run.homo, value); else run.lumo = run.lumo === null ? value : Math.min(run.lumo, value);
        return;
      }
      if (/SPIN (UP|DOWN) ORBITALS/.test(trimmed)) { spin++; return; }
      if (!trimmed || /^-+$|^NO\s+OCC|^\*/.test(trimmed)) return;
      mode = '';
    } else if (mode.startsWith('charge:')) {
      const m = trimmed.match(/^(\d+)\s+[A-Za-z]{1,2}\s*:?\s+(-?\d+\.\d+)/);
      if (m) { run.charges[mode.slice(7)].push(+m[2]); return; }
      if (run.charges[mode.slice(7)].length) mode = '';
    } else if (mode === 'gradient') {
      const m = trimmed.match(/^\d+\s+[A-Za-z]{1,2}\s*:\s+(-?\d\S*)\s+(-?\d\S*)\s+(-?\d\S*)$/);
      if (m) { gradient.push([1, 2, 3].map(k => -m[k] * FORCE_AU)); return; }
      if (gradient.length) { const step = run.steps.at(-1); if (step?.positions?.length === gradient.length) step.forces = gradient; mode = ''; }
    } else if (mode === 'frequencies') {
      const m = trimmed.match(/^(\d+):\s+(-?\d+\.\d+)\s+cm\*\*-1/);
      if (m) { run.frequencies[+m[1]] = {value: +m[2], intensity: NaN}; return; }
      if (run.frequencies.length && trimmed) mode = '';
    } else if (mode === 'modes') {
      if (/^\d+(\s+\d+)*$/.test(trimmed)) { modeColumns = trimmed.split(/\s+/).map(Number); return; }
      const parts = trimmed.split(/\s+/);
      if (modeColumns.length && parts.length === modeColumns.length + 1 && /^\d+$/.test(parts[0])) {
        modeColumns.forEach((c, k) => { if (!matrix.has(c)) matrix.set(c, []); matrix.get(c)[+parts[0]] = +parts[k + 1]; });
        return;
      }
      if (matrix.size && trimmed) mode = '';
    } else if (mode === 'infrared') {
      if (/^Mode\b/i.test(trimmed)) { irColumn = /\bInt\b/.test(trimmed) ? 2 : 1; return; }     // ORCA 4 lists km/mol right after the frequency
      const m = trimmed.match(/^(\d+):\s+(.+)$/);
      if (m) { const values = numbers(m[2].split('(')[0]); if (run.frequencies[+m[1]]) run.frequencies[+m[1]].intensity = values[irColumn] ?? NaN; wait = 1; return; }
      if (wait && !trimmed) mode = '';
      return;
    } else if (mode === 'scan') {
      const values = trimmed.split(/\s+/).map(Number);
      if (values.length >= 2 && values.every(Number.isFinite)) { path.push(values); return; }
      if (path.length) {
        const single = path[0].length === 2;
        run.paths = [...run.paths.filter(p => p.id !== 'scan'), pathDataset('scan', 'Relaxed scan', single ? 'Scanned coordinate' : 'Scan point', path.map((v, i) => single ? v[0] : i + 1), path.map(v => v.at(-1) * HARTREE))];
        mode = '';
      }
    } else if (mode === 'neb' || mode === 'irc') {
      const values = numbers(trimmed.replace(/<=.*/, '')), ts = /^TS\b/.test(trimmed);
      if (/^(\d+|TS)\s+-?\d/.test(trimmed) && values.length >= (mode === 'neb' ? 3 : 2)) { if (!ts) path.push(values); return; }
      if (path.length && !trimmed) {
        run.paths = run.paths.filter(p => p.id !== mode);
        run.paths.push(mode === 'neb' ? pathDataset('neb', 'NEB path', 'Distance along path', path.map(v => v[1]), path.map(v => v[2] * HARTREE), 'Å') : pathDataset('irc', 'IRC path', 'IRC step', path.map(v => v[0]), path.map(v => v[1] * HARTREE)));
        mode = '';
      }
    }
    if (!trimmed) return;

    const scf = text.match(/^\s*(\d+)\s+(-?\d+\.\d{6,})\s+(-?\d+\.\d+(?:[eE][-+]?\d+)?)\s/);
    if (scf && mode === 'scf') return scfRow(run, +scf[1], +scf[2] * HARTREE, +scf[3] * HARTREE);
    if (/^(Iteration|ITER)\s+Energy|^Iter\.\s+energy/i.test(trimmed)) { mode = 'scf'; return; }
    if (trimmed.includes('SCF CONVERGED AFTER')) { mode = ''; return closeScf(run, true); }
    if (/SCF NOT CONVERGED|SCF did not converge|wavefunction IS NOT CONVERGED/i.test(trimmed)) { mode = ''; return closeScf(run, false); }
    if (trimmed.startsWith('FINAL SINGLE POINT ENERGY')) { const energy = numbers(trimmed.slice(25))[0]; if (Number.isFinite(energy)) addStep(run, energy * HARTREE); mode = ''; return; }
    if (trimmed === 'CARTESIAN COORDINATES (ANGSTROEM)') { mode = 'xyz'; run.now.elements = []; run.now.positions = []; return; }
    if (trimmed.includes('|Geometry convergence|')) { mode = 'criteria'; criteria = []; run.optimizing = true; return; }
    if (trimmed.includes('GEOMETRY OPTIMIZATION CYCLE')) { run.optimizing = true; return; }
    if (trimmed.includes('THE OPTIMIZATION HAS CONVERGED')) { run.converged = true; return; }
    if (/optimization did not converge/i.test(trimmed)) { run.converged = false; return; }
    if (trimmed === 'ORBITAL ENERGIES') { mode = 'orbitals'; run.homo = run.lumo = null; spin = 0; return; }
    if (/^(MULLIKEN|LOEWDIN) ATOMIC CHARGES/.test(trimmed)) { const name = `${trimmed[0]}${trimmed.slice(1).split(' ')[0].toLowerCase()} charge`; run.charges[name] = []; mode = `charge:${name}`; return; }
    if (trimmed.startsWith('CARTESIAN GRADIENT')) { mode = 'gradient'; gradient = []; return; }
    if (trimmed === 'VIBRATIONAL FREQUENCIES') { mode = 'frequencies'; run.frequencies = []; return; }
    if (trimmed === 'NORMAL MODES') { mode = 'modes'; matrix.clear(); modeColumns = []; return; }
    if (trimmed === 'IR SPECTRUM') { mode = 'infrared'; wait = 0; return; }
    if (/Calculated Surface using the '?Actual Energy/i.test(trimmed)) { mode = 'scan'; path = []; return; }
    if (/^PATH SUMMARY/.test(trimmed)) { mode = 'neb'; path = []; return; }
    if (/^IRC PATH SUMMARY/.test(trimmed)) { mode = 'irc'; path = []; return; }
    const input = trimmed.match(/^\|\s*\d+>\s*(!.*)$/); if (input) { keywords.push(input[1].slice(1).trim()); run.facts.set('Input', [...new Set(keywords)].join(' / ')); return; }
    let m;
    if (!run.version && (m = trimmed.match(/^Program Version\s+(\S+)/))) run.version = m[1];
    else if ((m = trimmed.match(/^Total Charge\s+Charge\s+\.+\s+(-?\d+)/))) run.facts.set('Charge', m[1]);
    else if ((m = trimmed.match(/^Multiplicity\s+Mult\s+\.+\s+(\d+)/))) run.facts.set('Multiplicity', m[1]);
    else if ((m = trimmed.match(/^Expectation value of <S\*\*2>\s*:\s*(\S+)/))) run.facts.set('⟨S²⟩', m[1]);
    else if ((m = trimmed.match(/^Magnitude \(Debye\)\s*:\s*(\S+)/))) run.facts.set('Dipole moment', `${short(+m[1])} D`);
    else if ((m = trimmed.match(/^Temperature\s+\.\.\.\s+(\S+) K/))) run.facts.set('Temperature', `${m[1]} K`);
    else if ((m = trimmed.match(/^Zero point energy\s+\.\.\.\s+(\S+) Eh/))) run.facts.set('Zero-point energy', `${(+m[1] * HARTREE).toFixed(4)} eV (${m[1]} Eh)`);
    else if ((m = trimmed.match(/^Total Enthalpy\s+\.\.\.\s+(\S+) Eh/i))) run.facts.set('Enthalpy', `${m[1]} Eh`);
    else if ((m = trimmed.match(/^Final Gibbs free energy\s+\.\.\.\s+(\S+) Eh/))) run.facts.set('Gibbs free energy', `${m[1]} Eh`);
    else if (trimmed.startsWith('WARNING:')) warnings.push(trimmed.slice(8).trim());
    else if (/ORCA TERMINATED NORMALLY/.test(trimmed)) { run.ended = true; run.error = ''; }
    else if (/ORCA finished by error termination|aborting the run|^ERROR\s*!!!/i.test(trimmed)) {
      run.ended = false;
      const reason = trimmed.replace(/^\[file[^\]]*\]:\s*/, '');
      if (!run.error || /^Error \(ORCA_MAIN\)/.test(run.error)) run.error = /aborting the run/.test(trimmed) && warnings.length ? warnings.at(-1) : reason;
    }
  };
  return {line, done() {
    for (const [index, vector] of matrix) if (run.frequencies[index]) run.frequencies[index].vector = Float64Array.from(vector);
    run.frequencies = run.frequencies.filter(Boolean);
    return finish(run, 'orca');
  }};
}

function gaussianReader() {
  const run = newRun('Gaussian'); let mode = '', route = '', rows = [], passed = 0, criteria = [], cycle = 0, block = [], occupied = [], virtual = [], routes = [], scan = new Map(), previous = '', forces = null;
  const line = text => {
    const trimmed = text.trim();
    if (mode === 'route') {
      if (/^-{5,}/.test(trimmed)) { mode = ''; routes.push(route); run.facts.set('Input', routes.map(r => r.trim()).filter(r => !/Geom=AllCheck/i.test(r) || routes.length === 1).join(' / ')); if (/\bopt\b/i.test(route)) run.optimizing = true; return; }
      route += text.replace(/^ /, ''); return;
    }
    if (mode === 'xyz') {
      if (/^-{5,}/.test(trimmed)) { if (++passed === 3) { mode = ''; run.now.elements = rows.map(r => elementOfNumber(r[1])); run.now.positions = rows.map(r => r.slice(-3)); } return; }
      if (passed === 2) { const values = numbers(trimmed); if (values.length >= 6) rows.push(values); }
      return;
    }
    if (mode === 'forces') {
      if (/^-{5,}/.test(trimmed)) { if (++passed === 2) { mode = ''; const step = run.steps.at(-1); if (step?.positions?.length === forces.length) step.forces = forces; } return; }
      if (passed === 1) { const m = trimmed.match(/^\d+\s+\d+\s+(-?\d+\.\d+)\s*(-?\d+\.\d+)\s*(-?\d+\.\d+)$/); if (m) forces.push([1, 2, 3].map(k => +m[k] * FORCE_AU)); }
      return;
    }
    if (mode === 'charges') {
      const m = trimmed.match(/^\d+\s+[A-Za-z]{1,2}\s+(-?\d+\.\d+)/);
      if (m) { run.charges['Mulliken charge'].push(+m[1]); return; }
      if (run.charges['Mulliken charge'].length) mode = '';
    }
    if (mode === 'modes') {
      const parts = trimmed.split(/\s+/);
      if (/^Atom\s+AN/.test(trimmed)) return;
      if (parts.length === 2 + 3 * block.length && /^\d+$/.test(parts[0]) && parts.slice(2).every(v => /\./.test(v))) { block.forEach((item, k) => item.vector.push(...parts.slice(2 + 3 * k, 5 + 3 * k).map(Number))); return; }
      mode = '';
    }
    if (!trimmed) return;
    if (/^#/.test(trimmed) && /^-{5,}/.test(previous)) { mode = 'route'; route = trimmed; previous = trimmed; return; }
    previous = trimmed;
    let m;
    if ((m = trimmed.match(/^SCF Done:\s+E\((.+?)\)\s*=\s*(\S+).*after\s+(\d+) cycles/))) {
      addStep(run, number(m[2]) * HARTREE); run.facts.set('Method', m[1]); closeScf(run, true); cycle = 0;
      run.homo = run.lumo = null; return;
    }
    if (/^(Convergence failure|>+.*Convergence criterion not met)/i.test(trimmed)) { closeScf(run, false); return; }
    if ((m = trimmed.match(/^E=\s*(-?\d+\.\d+)(?:\s+Delta-E=\s*(\S+))?/))) return scfRow(run, ++cycle, number(m[1]) * HARTREE, m[2] ? number(m[2]) * HARTREE : NaN);
    if ((m = trimmed.match(/(?:EUMP2|E\(CORR\)|CCSD\(T\))\s*=\s*(-?\d\S*)/)) && run.steps.length) { run.steps.at(-1).energy = number(m[1]) * HARTREE; run.facts.set('Correlated energy', trimmed.match(/EUMP2|E\(CORR\)|CCSD\(T\)/)[0]); return; }
    if (/^(Input|Standard|Z-Matrix) orientation:/.test(trimmed)) { mode = 'xyz'; passed = 0; rows = []; return; }
    if (/^Center\s+Atomic\s+Forces/.test(trimmed)) { mode = 'forces'; passed = 0; forces = []; return; }
    if ((m = trimmed.match(/^(Maximum Force|RMS\s+Force|Maximum Displacement|RMS\s+Displacement)\s+(\S+)\s+(\S+)\s+(YES|NO)/))) {
      if (m[1] === 'Maximum Force') criteria = [];
      criteria.push({name: m[1].replace(/\s+/g, ' ').replace(/ [FD]/, c => c.toLowerCase()), value: /^\*/.test(m[2]) ? Infinity : +m[2], threshold: +m[3], met: m[4] === 'YES'});
      if (criteria.length === 4 && run.optimizing && run.steps.length) run.steps.at(-1).criteria = criteria;
      return;
    }
    if (/^-- Stationary point found/.test(trimmed)) { run.converged = true; keepScan(); return; }
    if (/^-- Optimized point #/.test(trimmed)) { run.converged = true; keepScan(); return; }
    if (/^-- Number of steps exceeded|^Optimization stopped/.test(trimmed)) { run.converged = false; return; }
    if ((m = trimmed.match(/^Step number\s+\d+ out of a maximum of\s+\d+ on scan point\s+(\d+) out of/))) { run.scanPoint = +m[1]; return; }
    if ((m = trimmed.match(/^Alpha\s+occ\. eigenvalues --(.*)$/) || trimmed.match(/^Beta\s+occ\. eigenvalues --(.*)$/))) { occupied = numbers(m[1]); if (occupied.length) run.homo = Math.max(run.homo ?? -Infinity, occupied.at(-1) * HARTREE); return; }
    if ((m = trimmed.match(/^(?:Alpha|Beta)\s+virt\. eigenvalues --(.*)$/))) { virtual = numbers(m[1]); if (virtual.length) run.lumo = Math.min(run.lumo ?? Infinity, virtual[0] * HARTREE); return; }
    if (/^Mulliken( atomic)? charges( and spin densities)?:/.test(trimmed)) { run.charges['Mulliken charge'] = []; mode = 'charges'; return; }
    if ((m = trimmed.match(/^Frequencies --\s+(.*)$/))) { block = numbers(m[1]).map(value => ({value, intensity: NaN, vector: []})); run.frequencies.push(...block); return; }
    if ((m = trimmed.match(/^IR Inten\s+--\s+(.*)$/))) { numbers(m[1]).forEach((value, k) => { if (block[k]) block[k].intensity = value; }); return; }
    if (/^Atom\s+AN\s+X/.test(trimmed)) { mode = 'modes'; return; }
    if ((m = trimmed.match(/^Gaussian (\d+),? Revision (\S+?),?$/) || trimmed.match(/^Gaussian (\d+):\s+(\S+)/))) run.version = `${m[1]} ${m[2]}`;
    else if ((m = trimmed.match(/^Charge =\s*(-?\d+) Multiplicity =\s*(\d+)/))) { run.facts.set('Charge', m[1]); run.facts.set('Multiplicity', m[2]); }
    else if ((m = trimmed.match(/Tot=\s*(-?\d+\.\d+)$/)) && /^X=/.test(trimmed)) run.facts.set('Dipole moment', `${short(+m[1])} D`);
    else if ((m = trimmed.match(/^S\*\*2 before annihilation\s+(\S+),/))) run.facts.set('⟨S²⟩', m[1]);
    else if ((m = trimmed.match(/^Zero-point correction=\s+(\S+)/))) run.facts.set('Zero-point energy', `${(+m[1] * HARTREE).toFixed(4)} eV (${m[1]} Eh)`);
    else if ((m = trimmed.match(/^Temperature\s+(\S+) Kelvin/))) run.facts.set('Temperature', `${+m[1]} K`);
    else if ((m = trimmed.match(/thermal Enthalpies=\s+(\S+)/))) run.facts.set('Enthalpy', `${m[1]} Eh`);
    else if ((m = trimmed.match(/thermal Free Energies=\s+(\S+)/))) run.facts.set('Gibbs free energy', `${m[1]} Eh`);
    else if (/^Normal termination/.test(trimmed)) { run.ended = true; run.error = ''; }
    else if (/^Error termination/.test(trimmed)) { run.ended = false; run.error = trimmed.replace(/ at \w{3} \w{3}.*$/, ''); }
    else if (/^Entering Link 1/.test(trimmed)) run.ended = false;
  };
  function keepScan() { if (run.scanPoint && run.steps.length) scan.set(run.scanPoint, run.steps.at(-1).energy); }
  return {line, done() {
    if (scan.size > 1) run.paths.push(pathDataset('scan', 'Relaxed scan', 'Scan point', [...scan.keys()], [...scan.values()]));
    return finish(run, 'gaussian');
  }};
}

function vaspReader() {
  const run = newRun('VASP'); let mode = '', types = [], named = [], counts = [], vectors = [], rows = [], electronic = 0, ionic = false, pressure = NaN, relaxing = false;
  const line = text => {
    if (mode === 'lattice') { const v = numbers(text); if (v.length >= 3) vectors.push(v.slice(0, 3)); if (vectors.length === 3 || v.length < 3) { mode = ''; if (vectors.length === 3) run.now.cell = makeCell(vectors); } return; }
    if (mode === 'positions') {
      if (/^\s*-{5,}/.test(text)) { if (rows.length) mode = ''; return; }
      const v = numbers(text); if (v.length >= 6) { rows.push(v); return; }
      mode = ''; return;
    }
    const trimmed = text.trim(); if (!trimmed) return;
    let m;
    if (/direct lattice vectors/.test(text)) { mode = 'lattice'; vectors = []; }
    else if (/^POSITION\s+TOTAL-FORCE/.test(trimmed)) { mode = 'positions'; rows = []; }
    else if ((m = trimmed.match(/^free energy\s+TOTEN\s+=\s+(\S+)/)) && !/^free {2}energy/.test(trimmed)) scfRow(run, ++electronic, +m[1], NaN);
    else if (/^free {2}energy\s+TOTEN/.test(trimmed)) { ionic = true; }
    else if (ionic && (m = trimmed.match(/energy\(sigma->0\)\s*=\s*(\S+)/))) {
      ionic = false; electronic = 0;
      if (rows.length) { run.now.positions = rows.map(r => r.slice(0, 3)); run.now.elements = counts.flatMap((n, t) => new Array(n).fill(types[t] || named[t] || 'X')); if (run.now.elements.length !== rows.length) run.now.elements = rows.map(() => 'X'); }
      addStep(run, +m[1], {forces: rows.length ? rows.map(r => r.slice(3, 6)) : undefined, pressure}); rows = []; pressure = NaN;
      const scf = run.scfs.at(-1); if (scf) scf.closed = true;
    }
    else if ((m = trimmed.match(/^VRHFIN\s*=\s*([A-Za-z]{1,2})/))) types.push(cleanElement(m[1]));
    else if ((m = trimmed.match(/^POTCAR:\s+\S+\s+([A-Z][a-z]?)/))) named.push(cleanElement(m[1]));
    else if ((m = trimmed.match(/^ions per type =\s+(.*)$/))) counts = numbers(m[1]);
    else if (/aborting loop because EDIFF is reached/.test(trimmed)) closeScf(run, true);
    else if (/EDIFF was not reached/.test(trimmed)) closeScf(run, false);
    else if (/reached required accuracy - stopping structural/.test(trimmed)) run.converged = true;
    else if ((m = trimmed.match(/^external pressure =\s*(\S+) kB/))) pressure = +m[1] / 10;
    else if ((m = trimmed.match(/\(temperature\s+(\S+) K\)/)) && run.steps.length) run.steps.at(-1).temperature = +m[1];
    else if ((m = trimmed.match(/^IBRION =\s+(-?\d+)/))) { relaxing = ['1', '2', '3'].includes(m[1]); run.molecularDynamics = m[1] === '0'; }
    else if ((m = trimmed.match(/^NSW\s+=\s+(\d+)/))) { run.steps_allowed = +m[1]; }
    else if (!run.version && (m = trimmed.match(/^vasp\.(\S+)/))) run.version = m[1];
    else if ((m = trimmed.match(/^ENCUT\s+=\s+(\S+) eV/))) run.facts.set('Plane-wave cutoff', `${+m[1]} eV`);
    else if ((m = trimmed.match(/^ISPIN\s+=\s+(\d)/))) run.facts.set('Spin polarized', m[1] === '2' ? 'yes' : 'no');
    else if (/^General timing and accounting/.test(trimmed)) run.ended = true;
  };
  return {line, done() {
    run.optimizing = relaxing && run.steps_allowed > 0;
    if (run.steps.length) run.notes.push('Energies are extrapolated to zero smearing: energy(sigma->0).');
    return finish(run, 'vasp');
  }};
}

function espressoReader() {
  const run = newRun('Quantum ESPRESSO'); let mode = '', alat = 1, rows = [], names = [], vectors = [], unit = '', forces = [], electronic = 0;
  const flush = () => {
    if (mode === 'cell' && vectors.length === 3) run.now.cell = makeCell(vectors);
    if ((mode === 'sites' || mode === 'positions') && rows.length) { run.now.elements = names; run.now.positions = rows; }
    if (mode === 'forces' && forces.length && run.steps.at(-1)?.positions?.length === forces.length) run.steps.at(-1).forces = forces;
    mode = '';
  };
  const scale = kind => /angstrom/.test(kind) ? 1 : /bohr/.test(kind) ? BOHR : alat;
  const line = text => {
    const trimmed = text.trim(); let m;
    if (mode === 'cell') { const v = numbers(trimmed.replace(/^a\(\d\)/, '')); if (v.length === 3) { vectors.push(v.map(x => x * unit)); if (vectors.length === 3) flush(); return; } flush(); }
    if (mode === 'sites') { if ((m = trimmed.match(/^\d+\s+([A-Za-z]{1,2})\S*\s+tau\(\s*\d+\)\s*=\s*\((.*)\)/))) { names.push(cleanElement(m[1])); rows.push(numbers(m[2]).map(x => x * alat)); return; } if (trimmed || rows.length) flush(); }
    if (mode === 'positions') {
      if ((m = trimmed.match(/^([A-Za-z]{1,2})\S*\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)/))) {
        const p = [+m[2], +m[3], +m[4]]; names.push(cleanElement(m[1]));
        rows.push(unit === 'crystal' && run.now.cell ? [0, 1, 2].map(k => p.reduce((s, x, i) => s + x * run.now.cell.vectors[i][k], 0)) : p.map(x => x * unit)); return;
      }
      flush();
    }
    if (mode === 'forces') { if ((m = trimmed.match(/^atom\s+\d+\s+type\s+\d+\s+force\s*=\s*(.*)$/))) { forces.push(numbers(m[1]).map(x => x * RYDBERG / BOHR)); return; } if (trimmed) flush(); else return; }
    if (!trimmed) return;
    if ((m = trimmed.match(/^!\s+total energy\s+=\s+(\S+) Ry/))) { closeScf(run, true); addStep(run, +m[1] * RYDBERG); electronic = 0; }
    else if ((m = trimmed.match(/^total energy\s+=\s+(\S+) Ry/))) scfRow(run, ++electronic, +m[1] * RYDBERG, NaN);
    else if (/^Forces acting on atoms/.test(trimmed)) { mode = 'forces'; forces = []; }
    else if ((m = trimmed.match(/^Total force\s+=\s+(\S+)/)) && run.steps.length) run.steps.at(-1).force = {total: +m[1] * RYDBERG / BOHR};
    else if ((m = trimmed.match(/\(kbar\)\s+P=\s*(\S+)/)) && run.steps.length) run.steps.at(-1).pressure = +m[1] / 10;
    else if ((m = trimmed.match(/^lattice parameter \((?:alat|a_0)\)\s+=\s+(\S+)/))) alat = +m[1] * BOHR;
    else if (/^crystal axes:/.test(trimmed)) { mode = 'cell'; vectors = []; unit = alat; }
    else if (/^site n\.\s+atom\s+positions \((?:alat|a_0) units\)/.test(trimmed)) { mode = 'sites'; rows = []; names = []; }
    else if ((m = trimmed.match(/^CELL_PARAMETERS\s*[({]?\s*(\w*)(?:\s*=\s*([\d.]+))?/))) { mode = 'cell'; vectors = []; unit = m[2] ? +m[2] * BOHR : scale(m[1]); }
    else if ((m = trimmed.match(/^ATOMIC_POSITIONS\s*[({]?\s*(\w*)/))) { mode = 'positions'; rows = []; names = []; unit = m[1] === 'crystal' ? 'crystal' : scale(m[1]); }
    else if (/^BFGS Geometry Optimization/.test(trimmed)) run.optimizing = true;
    else if (/^Molecular Dynamics Calculation/.test(trimmed)) run.molecularDynamics = true;
    else if (/^bfgs converged in/.test(trimmed)) run.converged = true;
    else if (/^convergence NOT achieved/.test(trimmed)) closeScf(run, false);
    else if (/^JOB DONE\./.test(trimmed)) run.ended = true;
    else if (/^Error in routine/.test(trimmed)) run.error = trimmed;
    else if (!run.version && (m = trimmed.match(/^Program PWSCF v\.?\s*(\S+)/))) run.version = m[1];
    else if ((m = trimmed.match(/^kinetic-energy cutoff\s+=\s+(\S+)\s+Ry/))) run.facts.set('Plane-wave cutoff', `${+m[1]} Ry`);
  };
  return {line, done() { flush(); return finish(run, 'espresso'); }};
}

function cp2kReader() {
  const run = newRun('CP2K'); let mode = '', criteria = {}, limits = {}, seen = false;
  const keepCriteria = () => { const list = Object.entries(criteria).filter(([name]) => limits[name]).map(([name, value]) => ({name, value, threshold: limits[name], met: value <= limits[name]})); if (list.length && run.steps.length) run.steps.at(-1).criteria = list; criteria = {}; };
  const names = {'max. step size': 'Max step', 'rms step size': 'RMS step', 'max. gradient': 'Max gradient', 'rms gradient': 'RMS gradient', 'maximum step size': 'Max step', 'maximum gradient': 'Max gradient'};
  const line = text => {
    const trimmed = text.trim(); let m;
    if (mode === 'xyz') {
      if ((m = trimmed.match(/^\d+\s+\d+\s+([A-Za-z]{1,2})\s+\d+\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)/))) { run.now.elements.push(cleanElement(m[1])); run.now.positions.push([+m[2], +m[3], +m[4]]); return; }
      if (run.now.positions.length) mode = '';
    }
    if (!trimmed) return;
    if ((m = text.match(/^\s+(\d+)\s+\S+.*\s(-?\d+\.\d{6,})\s+(-?\d\.\d+E[+-]\d+)\s*$/))) return scfRow(run, +m[1], +m[2] * HARTREE, +m[3] * HARTREE);
    if (/SCF run converged in/.test(trimmed)) closeScf(run, true);
    else if (/SCF run NOT converged/.test(trimmed)) closeScf(run, false);
    else if ((m = trimmed.match(/^ENERGY\| Total FORCE_EVAL.*?(-?\d+\.\d+)$/))) addStep(run, +m[1] * HARTREE);
    else if (/ATOMIC COORDINATES IN ANGSTROM/i.test(trimmed) && !seen) { seen = true; mode = 'xyz'; run.now.elements = []; run.now.positions = []; }
    else if ((m = trimmed.match(/^(?:OPT\|\s*)?(Max\. step size|RMS step size|Max\. gradient|RMS gradient|Maximum step size|Maximum gradient)\s*=?\s+(\d\S*)$/i))) { run.optimizing = true; criteria[names[m[1].toLowerCase()]] = +m[2]; }
    else if ((m = trimmed.match(/^(?:OPT\|\s*)?Convergence limit for (?:the )?(max(?:imum)?\.?|rms) (step size|step|gradient|grad(?:ients?)?)\S*\s*=?\s+(\d\S*)$/i))) limits[`${/^rms/i.test(m[1]) ? 'RMS' : 'Max'} ${/^step/i.test(m[2]) ? 'step' : 'gradient'}`] = +m[3];
    else if (/^(OPT\|\s*)?Conv(ergence)?\.? in RMS gradients|Converged? RMS gradient/i.test(trimmed)) keepCriteria();
    else if (/GEOMETRY OPTIMIZATION COMPLETED/.test(trimmed)) run.converged = true;
    else if (/^\*+.*PROGRAM ENDED AT|PROGRAM ENDED AT/.test(trimmed)) run.ended = true;
    else if (/^\*?\s*\[ABORT\]/.test(trimmed)) run.error = 'CP2K stopped with [ABORT]';
    else if (!run.version && (m = trimmed.match(/^CP2K\| version string:\s+(?:CP2K version )?(.+)$/))) run.version = m[1];
  };
  return {line, done() {
    keepCriteria();
    // CP2K prints the starting geometry only; the later ones are in its -pos-1.xyz file.
    const start = run.now.positions ? {...run.now} : null, many = run.steps.length > 1;
    if (many) for (const step of run.steps) step.positions = undefined;
    const result = finish(run, 'cp2k');
    if (many && start) { result.frames = [makeFrame(start.elements, start.positions, {step: 1})]; result.notes.push('CP2K output has only the first geometry. Open its -pos-1.xyz file to see the others.'); }
    return result;
  }};
}

// ORCA .hess: geometry, frequencies, modes, and IR intensities.
function hessReader() {
  const run = newRun('ORCA'); let mode = '', modeColumns = []; const vectors = [], symbols = [], positions = []; let row = 0;
  const line = text => {
    const trimmed = text.trim();
    if (trimmed.startsWith('$')) { mode = trimmed.slice(1).split(/\s/)[0]; row = 0; modeColumns = []; return; }
    if (!trimmed) return;
    const parts = trimmed.split(/\s+/);
    if (mode === 'atoms' && parts.length === 5) { symbols.push(cleanElement(parts[0])); positions.push(parts.slice(2).map(v => +v * BOHR)); }
    else if (mode === 'vibrational_frequencies' && parts.length === 2) run.frequencies[+parts[0]] = {value: +parts[1], intensity: NaN};
    else if (mode === 'ir_spectrum' && parts.length >= 3) { if (run.frequencies[row]) run.frequencies[row].intensity = +parts[2]; row++; }
    else if (mode === 'normal_modes') {
      if (parts.every(v => /^\d+$/.test(v))) { if (parts.length !== 2 || modeColumns.length || row++) modeColumns = parts.map(Number); }
      else modeColumns.forEach((c, k) => { (vectors[c] ||= [])[+parts[0]] = +parts[k + 1]; });
    }
  };
  return {line, done() {
    vectors.forEach((vector, c) => { if (run.frequencies[c]) run.frequencies[c].vector = Float64Array.from(vector); });
    run.frequencies = run.frequencies.filter(Boolean); run.ended = true;
    if (symbols.length) { run.now.elements = symbols; run.now.positions = positions; }
    const result = finish(run, 'hess'); result.status = {state: 'ok', text: 'ORCA Hessian file'}; return result;
  }};
}

// Femtoseconds in one time unit of each LAMMPS unit style, and the timestep LAMMPS uses when the input sets none.
const lammpsTimes = {real: [1, 1], metal: [1000, 0.001], electron: [1, 0.001], si: [1e15, 1e-8], cgs: [1e15, 1e-8], micro: [1e9, 2], nano: [1e6, 0.00045], lj: [null, 0.005]};

// Time at every row of every run. runs: [{steps, dt, minimize, reset}]; dt overrides the timestep of all runs.
// Time carries on from run to run, also after reset_timestep. Minimization steps are not time, so they get NaN.
export function runTimes(runs, dt = null) {
  let clock = null, last = null;
  return runs.map(({steps, dt: own, minimize, reset}) => {
    if (minimize) { clock ??= 0; last = steps.at(-1); return steps.map(() => NaN); }
    const size = dt || own; if (!size) { clock = NaN; last = steps.at(-1); return steps.map(() => NaN); }
    const first = steps[0], start = clock === null ? first * size : clock + (reset || first < last ? 0 : (first - last) * size);
    clock = start + (steps.at(-1) - first) * size; last = steps.at(-1);
    return steps.map(step => start + (step - first) * size);
  });
}

const lammpsUnits = {
  real: {energy: 1 / KCAL, energyName: 'kcal/mol', press: 'atm', length: 'Å', density: 'g/cm³', time: 'fs'},
  metal: {energy: 1, energyName: 'eV', press: 'bar', length: 'Å', density: 'g/cm³', time: 'ps'},
};
const lammpsEnergies = /^(PotEng|KinEng|TotEng|E_\w+|Enthalpy|pe|ke|etotal|Econserve|Ecouple)$/i;
const lammpsNames = {PotEng: 'Potential energy', KinEng: 'Kinetic energy', TotEng: 'Total energy', Temp: 'Temperature', Press: 'Pressure', Volume: 'Volume', Density: 'Density', Step: 'Timestep', Enthalpy: 'Enthalpy', Time: 'Time', Elapsed: 'Elapsed steps'};
export function lammpsColumn(name, values, style) {
  const units = lammpsUnits[style], label = lammpsNames[name] || name;
  if (lammpsEnergies.test(name) && units) return column(name, label, values.map(v => v * units.energy), {kind: 'energy', absolute: true, source: units.energyName});
  const unit = !units ? '' : name === 'Temp' ? 'K' : /^(Press|P[xyz]{2})$/.test(name) ? units.press : name === 'Volume' ? `${units.length}³` : /^L[xyz]$/.test(name) ? units.length : name === 'Density' ? units.density : name === 'Time' ? units.time : '';
  return column(name, label, values, {unit});
}
function lammpsLogReader() {
  let header = null, rows = [], style = 'lj', styleSeen = false, dt = null, minimize = false, reset = false, adaptive = false, error = '', finished = false, expect = false, multi = false, version = '', atoms = '';
  const runs = [], warnings = new Set();
  const close = () => { if (header && rows.length) { runs.push({header, rows, dt, minimize, reset}); reset = false; } header = null; rows = []; };
  const line = text => {
    const trimmed = text.trim(), parts = trimmed.split(/\s+/);
    if (header) {
      if (parts.length === header.length && parts.every(numeric)) { rows.push(parts.map(Number)); return; }
      if (/^Loop time of/.test(trimmed)) { atoms = trimmed.match(/with (\d+) atoms/)?.[1] || atoms; close(); return; }
      if (/^ERROR/.test(trimmed)) close();
    }
    let m;
    if (/^Per MPI rank memory|^Memory usage per processor/.test(trimmed)) { close(); expect = true; }
    else if (expect || (/^Step\b/.test(trimmed) && parts.length > 1)) { expect = false; if (/^-+ Step/.test(trimmed)) multi = true; else if (parts.length > 1 && !numeric(parts[0])) { close(); header = parts; } }
    else if ((m = trimmed.match(/^(?:units\s+|Unit style\s*:\s*)(\w+)/))) { style = m[1]; styleSeen = true; }
    else if ((m = trimmed.match(/^(?:timestep\s+|Time step\s*:\s*)(\S+)/))) { if (Number(m[1]) > 0) dt = Number(m[1]); }
    else if (/^Setting up Verlet run|^Setting up r-RESPA run|^run\s/.test(trimmed)) minimize = false;
    else if (/^minimize(\/kk)?\s|^Setting up \S+ style minimization/.test(trimmed)) minimize = true;
    else if (/^Minimization stats/.test(trimmed)) { if (runs.length) runs.at(-1).minimize = true; minimize = false; }
    else if (/^reset_timestep\s/.test(trimmed)) reset = true;
    else if (/^fix\s.*\sdt\/reset\s/.test(trimmed)) adaptive = true;
    else if ((m = trimmed.match(/^LAMMPS \((.+?)\)/))) version = m[1];
    else if (/^ERROR/.test(trimmed)) error = trimmed.replace(/ \(src\/.*$/, '');
    else if (/^WARNING/.test(trimmed)) warnings.add(trimmed.replace(/^WARNING:\s*/, '').replace(/ \(src\/.*$|\s*\(\.\.\/.*$/, ''));
    else if (/^Total wall time/.test(trimmed)) finished = true;
  };
  return {line, done() {
    close();
    if (!runs.length) throw new Error(error ? `LAMMPS stopped before writing any thermo output: ${error}` : multi ? 'This log uses multi-line thermo output. Only one-line thermo output is supported.' : 'No thermo output found in this LAMMPS log.');
    const [femto, usual] = lammpsTimes[style] || [null, null], clocked = runs.every(r => r.header.includes('Step')) && !runs.some(r => r.header.includes('Time'));
    // A log that shows the units command but no timestep command used the default.
    const assumed = clocked && !adaptive && styleSeen && dt === null && usual ? usual : null, inside = femto || 1;
    const clocks = runs.map(r => ({steps: clocked ? r.rows.map(row => row[r.header.indexOf('Step')]) : [], dt: adaptive ? null : (r.dt ?? dt ?? assumed) * inside || null, minimize: r.minimize, reset: r.reset}));
    const make = ({header: names, rows: data}, id, name, pick = null) => {
      const columns = names.map((key, c) => {
        const made = lammpsColumn(key, data.map(row => row[c]), style);
        return key === 'Time' && lammpsTimes[style] ? {...made, kind: 'time', unit: femto ? '' : 'τ', reduced: !femto, values: made.values.map(v => v * inside)} : made;
      });
      const y = ['PotEng', 'TotEng', 'Temp'].find(key => names.includes(key)) || names.find(key => key !== 'Step') || names[0];
      const moves = clocked && clocks.some((c, i) => (pick === null || pick === i) && !c.minimize), clock = moves ? {runs: clocks, pick, reduced: !femto && style === 'lj'} : null;
      return {id, name, columns, clock, energyUnit: lammpsUnits[style]?.energyName, x: clock && clocks.every(c => c.dt || c.minimize) ? 'clock' : names.includes('Time') && lammpsTimes[style] ? 'Time' : names.includes('Step') ? 'Step' : names[0], y: [y], relative: 'none', frames: false};
    };
    const count = r => { const at = r.header.indexOf('Step'); return at < 0 ? 0 : r.rows.at(-1)[at] - r.rows[0][at]; }, plural = (n, word) => `${n.toLocaleString()} ${word}${n === 1 ? '' : 's'}`;
    const shared = runs[0].header.filter(key => runs.every(r => r.header.includes(key))), together = runs.length > 1 && shared.length > 1, datasets = [];
    if (together) datasets.push({...make({header: shared, rows: runs.flatMap(r => { const at = shared.map(key => r.header.indexOf(key)); return r.rows.map(row => at.map(c => row[c])); })}, 'all', 'All runs together'), parts: runs.flatMap((r, i) => r.rows.map(() => `Run ${i + 1}`))});
    runs.forEach((r, i) => datasets.push(make(r, `run${i + 1}`, runs.length > 1 ? `Run ${i + 1}: ${r.minimize ? 'minimization, ' : ''}${plural(count(r), 'step')}` : 'Thermo output', i)));
    if (atoms) for (const c of datasets.flatMap(d => d.columns)) if (c.absolute) c.atoms = Number(atoms);
    // The longest run is the most useful first view, unless time puts all runs on one axis.
    const longest = runs.reduce((best, r, i) => r.rows.length > runs[best].rows.length ? i : best, 0), sizes = [...new Set(clocks.filter(c => !c.minimize && c.dt).map(c => c.dt / inside))];
    const unitName = {real: 'fs', metal: 'ps', electron: 'fs', si: 's', cgs: 's', micro: 'µs', nano: 'ns', lj: 'τ'}[style], small = runs.filter(r => r.minimize).length;
    const notes = lammpsUnits[style] ? [] : [`This log uses “${style}” units, so values are shown as written.`];
    if (adaptive && clocked) notes.push('fix dt/reset changes the timestep during the run and this log has no Time column, so time cannot be worked out. Add “time” to thermo_style to get it.');
    else if (clocked && !sizes.length && runs.some(r => !r.minimize)) notes.push('This file does not say what the timestep is. To plot against time, enter it under Axes.');
    return {
      kind: 'lammps-log', program: 'LAMMPS', version, frames: [], frequencies: [], criteria: null, notes,
      status: error ? {state: 'failed', text: error} : finished ? {state: 'ok', text: 'LAMMPS finished normally'} : {state: 'incomplete', text: 'No “Total wall time” line: the run stopped early or is still going'},
      checks: [...warnings].slice(0, 20).map(text => ({ok: false, neutral: true, text: `Warning: ${text}`})),
      facts: [['Units', style], ...(atoms ? [['Atoms', Number(atoms).toLocaleString()]] : []), ['Runs', small ? `${runs.length - small} and ${plural(small, 'minimization')}` : String(runs.length)], ...(sizes.length ? [['Timestep', `${sizes.join(', ')} ${unitName}${assumed ? ' (LAMMPS default)' : ''}`]] : [])],
      datasets, start: datasets[together ? datasets[0].x === 'clock' || datasets[0].x === 'Time' ? 0 : longest + 1 : longest].id,
    };
  }};
}

// MACE writes one JSON object per line to results/*_train.txt; its text log has "Epoch N: ..." lines.
const trainingLabel = {loss: 'Validation loss', mae_e: 'Energy MAE', mae_e_per_atom: 'Energy MAE per atom', rmse_e: 'Energy RMSE', rmse_e_per_atom: 'Energy RMSE per atom', mae_f: 'Force MAE', rmse_f: 'Force RMSE', rel_mae_f: 'Relative force MAE', rel_rmse_f: 'Relative force RMSE', q95_e: 'Energy error, 95th percentile', q95_f: 'Force error, 95th percentile', mae_stress: 'Stress MAE', rmse_stress: 'Stress RMSE'};
function trainingReader() {
  const evals = new Map(), losses = new Map(); let untimed = 0;
  const put = (epoch, head, values) => { const key = `${head}|${epoch}`; evals.set(key, {epoch, head, values}); };
  const line = text => {
    const trimmed = text.trim(); let m;
    if (trimmed.startsWith('{')) {
      let row; try { row = JSON.parse(trimmed.replace(/\bNaN\b|-?\bInfinity\b/g, 'null')); } catch { return; }
      if (row.mode === 'opt') { if (row.epoch != null) { const sum = losses.get(row.epoch) || [0, 0]; sum[0] += row.loss; sum[1]++; losses.set(row.epoch, sum); } return; }
      if (row.epoch == null) { untimed++; return; }
      put(row.epoch, row.head || 'Default', Object.fromEntries(Object.entries(row).filter(([key, value]) => typeof value === 'number' && key !== 'epoch' && key !== 'time')));
    } else if ((m = trimmed.match(/\bEpoch (\d+):(.*)$/))) {
      const values = {}, head = m[2].match(/head:\s*([^,]+)/)?.[1].trim() || 'Default';
      for (const [, key, value, unit] of m[2].matchAll(/(\w+)\s*=\s*(-?\d\S*?),?\s*(meV)?(?=\s|,|$)/g)) values[key.toLowerCase()] = parseFloat(value) / (unit ? 1000 : 1);
      if (Object.keys(values).length) put(+m[1], head, values);
    }
  };
  return {line, done() {
    if (!evals.size) throw new Error('No validation results by epoch were found in this training log.');
    const heads = [...new Set([...evals.values()].map(row => row.head))], datasets = [], facts = [];
    for (const head of heads) {
      const rows = [...evals.values()].filter(row => row.head === head).sort((a, b) => a.epoch - b.epoch), keys = [...new Set(rows.flatMap(row => Object.keys(row.values)))];
      const columns = [column('epoch', 'Epoch', rows.map(row => row.epoch)), ...keys.map(key => column(key, trainingLabel[key] || key, rows.map(row => row.values[key] ?? NaN), {kind: /^rel_/.test(key) ? 'plain' : /_f$/.test(key) ? 'force' : /_e(_per_atom)?$/.test(key) ? 'energy' : 'plain'}))];
      const training = rows.map(row => { const sum = losses.get(row.epoch); return sum ? sum[0] / sum[1] : NaN; });
      if (some(training)) columns.push(column('train_loss', 'Training loss', training));
      const suffix = heads.length > 1 ? ` (${head})` : '', id = `epochs-${head}`, force = ['rmse_f', 'mae_f'].find(key => keys.includes(key)), energy = ['rmse_e_per_atom', 'mae_e_per_atom', 'rmse_e'].find(key => keys.includes(key));
      const base = {summary: 'last', columns, x: 'epoch', logY: true, frames: false, relative: 'none'};
      if (force) datasets.push({...base, id: `${id}-f`, name: `Force error${suffix}`, y: [force], energyUnit: 'meV'});
      if (energy) datasets.push({...base, id: `${id}-e`, name: `Energy error${suffix}`, y: [energy], energyUnit: 'meV'});
      if (keys.includes('loss')) datasets.push({...base, id: `${id}-l`, name: `Loss${suffix}`, y: some(training) ? ['loss', 'train_loss'] : ['loss']});
      const watch = force || energy || 'loss', best = rows.reduce((a, b) => (b.values[watch] ?? Infinity) < (a.values[watch] ?? Infinity) ? b : a), last = rows.at(-1);
      const say = (key, row) => key === 'loss' ? short(row.values[key]) : `${short(row.values[key] * 1000, 3)} ${key.endsWith('_f') ? 'meV/Å' : key.includes('atom') ? 'meV/atom' : 'meV'}`;
      facts.push([`Epochs${suffix}`, `${rows[0].epoch}–${last.epoch}`], [`Best ${trainingLabel[watch] || watch}`, `${say(watch, best)} at epoch ${best.epoch}`], [`Last ${trainingLabel[watch] || watch}`, say(watch, last)]);
    }
    return {kind: 'training', program: 'MLIP training', version: '', status: {state: 'info', text: 'Training log'}, checks: [], facts, frames: [], frequencies: [], criteria: null, datasets,
      notes: ['Errors are validation errors, read as eV and eV/Å.', ...(untimed ? ['Evaluations without an epoch number (before or after training) are left out of the curves.'] : [])]};
  }};
}

function tableReader(name) {
  let header = null, comment = null, width = 0, skipped = 0, text = []; const rows = [];
  const line = raw => {
    const trimmed = raw.trim(); if (!trimmed) return;
    if (/^[#@!]/.test(trimmed)) { if (!rows.length) comment = trimmed; return; }
    const parts = split(raw);
    if (!width) { if (!parts.some(numeric) && parts.length > 1) { header = parts; width = parts.length; return; } width = parts.length; }
    if (parts.length !== width) { skipped++; return; }
    if (!rows.length) text = parts.map(value => !numeric(value));
    rows.push(parts.map(value => numeric(value) ? Number(value) : NaN));
  };
  return {line, done() {
    if (rows.length < 2 || width < 2) throw new Error('No table of numbers was found in this file.');
    if (!header && comment) { const words = split(comment.replace(/^[#@!]+\s*(FIELDS\s+)?/, '')); if (words.length === width) header = words; }
    const used = new Set(), columns = [];
    for (let c = 0; c < width; c++) {
      const values = rows.map(row => row[c]); if (!some(values)) continue;
      let label = header?.[c] || `Column ${c + 1}`; while (used.has(label)) label += '′'; used.add(label);
      columns.push(column(`t${c}`, label, values));
    }
    if (columns.length < 2) columns.unshift(column('row', 'Row', rows.map((_, i) => i + 1)));
    return {kind: 'table', program: name, version: '', status: {state: 'info', text: 'Table of numbers'}, checks: [], frames: [], frequencies: [], criteria: null, notes: [...(skipped ? [`${skipped.toLocaleString()} lines with a different number of columns were skipped.`] : [])],
      facts: [['Rows', rows.length.toLocaleString()], ['Columns', String(columns.length)]], datasets: [{id: 'table', name: 'Table', columns, x: columns[0].key, y: [columns[1].key], frames: false, relative: 'none'}]};
  }};
}

const readers = {orca: orcaReader, gaussian: gaussianReader, vasp: vaspReader, espresso: espressoReader, cp2k: cp2kReader, hess: hessReader, 'lammps-log': lammpsLogReader, training: trainingReader, table: tableReader};
export async function readResult(file, kind, progress) {
  const reader = readers[kind](file.name);
  await readLines(file, reader.line, progress);
  const result = reader.done(); result.file = file.name;
  if (hasStructure(kind) && !result.frames.length && !result.datasets.length) result.notes.push('No geometry or energy was found in this file.');
  return result;
}

// Extended XYZ: numbers in the comment lines, plus what follows from forces, momenta, and the cell.
const modelName = /^(mlip|mace|pred(icted)?|ml|nn|nequip|allegro|uma|chgnet|m3gnet|mattersim|orb|deepmd|dp|nep|sevennet|model|fairchem|esen)(?=[_-])/i, referenceName = /^(ref(erence)?|dft|true|target|label|qm)(?=[_-])/i;
export function comparePair(names) {
  const reference = names.find(name => referenceName.test(name)), model = names.find(name => modelName.test(name)), plain = names.find(name => /^(energy|forces?)$/i.test(name));
  const pair = reference ? [reference, model ?? plain] : [plain, model];
  return pair[0] && pair[1] && pair[0] !== pair[1] ? pair : null;
}
const vectorsIn = props => Object.keys(props || {}).filter(name => name.endsWith('_x') && `${name.slice(0, -2)}_y` in props && `${name.slice(0, -2)}_z` in props).map(name => name.slice(0, -2));

export function xyzResult(name, {frames = null, comments, counts, readable = true}) {
  const count = comments.length, index = Array.from({length: count}, (_, i) => i + 1), columns = [column('frame', 'Frame', index)], facts = [], notes = [], datasets = [];
  const keys = new Map();
  for (const info of comments) for (const [key, value] of Object.entries(info)) if (typeof value === 'number') keys.set(key, (keys.get(key) || 0) + 1);
  const energies = [...keys.keys()].filter(key => /energy|^e(tot|pot)?$/i.test(key));
  for (const key of keys.keys()) {
    const values = comments.map(info => typeof info[key] === 'number' ? info[key] : NaN), known = values.filter(Number.isFinite);
    if (!energies.includes(key) && known.every(v => v === known[0])) continue;                 // constants say nothing on a plot
    if (columns.length > 80) break;
    columns.push(energies.includes(key) ? energyColumn(key, energies.length === 1 ? 'Energy' : key, values) : column(key, key, values, {unit: /temperature|^temp$/i.test(key) ? 'K' : ''}));
  }
  const stress = comments.map(info => Array.isArray(info.stress) ? (info.stress.length === 9 ? info.stress[0] + info.stress[4] + info.stress[8] : info.stress.length === 6 ? info.stress[0] + info.stress[1] + info.stress[2] : NaN) / -3 * 160.21766208 : NaN);
  if (some(stress)) columns.push(column('pressure_from_stress', 'Pressure from stress', stress, {unit: 'GPa'}));
  const vectors = frames ? vectorsIn(frames[0]?.props) : [], rowsOf = (props, key) => [props[`${key}_x`], props[`${key}_y`], props[`${key}_z`]];
  if (frames) {
    for (const key of vectors.filter(v => /force/i.test(v))) {
      const sizes = frames.map(frame => { const [x, y, z] = rowsOf(frame.props, key); if (!x) return {max: NaN, rms: NaN}; const free = frame.props.move_mask; let most = 0, sum = 0, n = 0; for (let i = 0; i < x.length; i++) { if (free && !free[i]) continue; const s = x[i] ** 2 + y[i] ** 2 + z[i] ** 2; most = Math.max(most, s); sum += s; n++; } return n ? {max: Math.sqrt(most), rms: Math.sqrt(sum / (3 * n))} : {max: NaN, rms: NaN}; });
      const of = /^forces?$/i.test(key) ? '' : ` (${key})`;
      columns.push(forceColumn(`fmax:${key}`, `Largest force${of}`, sizes.map(s => s.max)), forceColumn(`frms:${key}`, `RMS force${of}`, sizes.map(s => s.rms)));
    }
    if (frames.some(frame => frame.props.move_mask?.includes(0)) && columns.some(c => c.key.startsWith('fmax:'))) notes.push('Fixed atoms (move_mask) are left out of the largest and RMS force.');
    const momenta = vectors.find(v => /^momenta$/i.test(v)), masses = frames[0].elements.map(atomicMassOf);
    if (momenta && masses.every(Number.isFinite)) {
      const kinetic = frames.map(frame => { const [x, y, z] = rowsOf(frame.props, momenta); if (!x) return NaN; let sum = 0; for (let i = 0; i < x.length; i++) sum += (x[i] ** 2 + y[i] ** 2 + z[i] ** 2) / (2 * atomicMassOf(frame.elements[i])); return sum; });
      columns.push(energyColumn('kinetic', 'Kinetic energy', kinetic), column('temperature_from_momenta', 'Temperature', kinetic.map((e, i) => 2 * e / (3 * frames[i].atoms.length * 8.617333262e-5)), {unit: 'K'}));
      const potential = columns.find(c => /^(energy|potential_energy)$/i.test(c.key));
      if (potential) columns.push(energyColumn('total_energy', 'Potential + kinetic energy', kinetic.map((e, i) => e + potential.values[i])));
      notes.push('Temperature uses 3N degrees of freedom.');
    }
    if (frames.some(frame => frame.cell)) {
      const volumes = frames.map(({cell}) => { if (!cell) return NaN; const [a, b, c] = cell.vectors; return Math.abs(a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])); });
      if (some(volumes) && Math.max(...volumes) - Math.min(...volumes) > 1e-6) {
        columns.push(column('volume', 'Volume', volumes, {unit: 'Å³'}), column('density', 'Density', volumes.map((v, i) => frames[i].elements.reduce((s, e) => s + atomicMassOf(e), 0) / v * 1.66053906660), {unit: 'g/cm³'}));
      }
    }
  }
  const sizes = counts || frames?.map(frame => frame.atoms.length);
  if (sizes) for (const c of columns) if (c.absolute) c.atoms = sizes;
  const mixed = sizes?.some(n => n !== sizes[0]);
  facts.push(['Frames', count.toLocaleString()]);
  if (mixed) facts.push(['Atoms per frame', `${Math.min(...sizes)}–${Math.max(...sizes)}`]);

  // Model against reference, when the file has both.
  const worst = [];
  const energyPair = comparePair(energies), forcePair = comparePair(vectors.filter(v => /force/i.test(v)));
  let energyError = null, forceErrors = null;
  if (energyPair && sizes) {
    const [reference, model] = energyPair.map(key => comments.map((info, i) => typeof info[key] === 'number' ? info[key] / sizes[i] : NaN)), errors = model.map((v, i) => v - reference[i]), good = errors.filter(Number.isFinite);
    if (good.length) {
      energyError = errors;
      const mean = good.reduce((s, v) => s + v, 0) / good.length;
      facts.push(['Energy MAE', `${short(good.reduce((s, v) => s + Math.abs(v), 0) / good.length * 1000, 3)} meV/atom`], ['Energy RMSE', `${short(Math.sqrt(good.reduce((s, v) => s + v * v, 0) / good.length) * 1000, 3)} meV/atom`], ['Mean energy error', `${short(mean * 1000, 3)} meV/atom`]);
      datasets.push({id: 'parity-energy', name: 'Energy: model against reference', note: `Model: ${energyPair[1]}. Reference: ${energyPair[0]}. One point per frame.`, parity: true, scatter: true, frames: readable, x: 'reference', y: ['model'], relative: 'none', columns: [column('reference', 'Reference energy', reference, {kind: 'energy', perAtom: true}), column('model', 'Model energy', model, {kind: 'energy', perAtom: true})]});
    }
  }
  if (forcePair && frames) {
    const reference = [], model = [], owner = []; let sum = 0, square = 0, total = 0;
    forceErrors = frames.map((frame, f) => {
      const a = rowsOf(frame.props, forcePair[0]), b = rowsOf(frame.props, forcePair[1]); if (!a[0] || !b[0]) return {mae: NaN, rmse: NaN, max: NaN};
      let s = 0, q = 0, most = 0, n = 0;
      for (let c = 0; c < 3; c++) for (let i = 0; i < a[c].length; i++) { const d = b[c][i] - a[c][i]; if (!Number.isFinite(d)) continue; s += Math.abs(d); q += d * d; most = Math.max(most, Math.abs(d)); n++; reference.push(a[c][i]); model.push(b[c][i]); owner.push(f); }
      sum += s; square += q; total += n;
      return {mae: s / n, rmse: Math.sqrt(q / n), max: most};
    });
    if (total) {
      facts.push(['Force MAE', `${short(sum / total * 1000, 3)} meV/Å`], ['Force RMSE', `${short(Math.sqrt(square / total) * 1000, 3)} meV/Å`]);
      datasets.push({id: 'parity-force', name: 'Forces: model against reference', note: `Model: ${forcePair[1]}. Reference: ${forcePair[0]}. One point per force component; overlapping points are drawn once.`, parity: true, scatter: true, frames: readable, rows: owner, x: 'reference', y: ['model'], relative: 'none', columns: [column('reference', 'Reference force', reference, {kind: 'force'}), column('model', 'Model force', model, {kind: 'force'})]});
    } else forceErrors = null;
  }
  if (energyError || forceErrors) {
    const list = [column('frame', 'Frame', index)];
    if (forceErrors) list.push(forceColumn('rmse_f', 'Force RMSE', forceErrors.map(e => e.rmse)), forceColumn('mae_f', 'Force MAE', forceErrors.map(e => e.mae)), forceColumn('max_f', 'Largest force error', forceErrors.map(e => e.max)));
    if (energyError) list.push(column('error_e', 'Energy error (model − reference)', energyError, {kind: 'energy', perAtom: true}));
    datasets.push({id: 'errors', name: 'Error by frame', x: 'frame', y: [list[1].key], energyUnit: 'meV', scatter: true, frames: readable, relative: 'none', columns: list});
    const score = forceErrors ? forceErrors.map(e => e.rmse) : energyError.map(Math.abs);
    for (const i of score.map((_, k) => k).filter(k => Number.isFinite(score[k])).sort((a, b) => score[b] - score[a]).slice(0, 10)) worst.push({frame: i, text: `${short(score[i] * 1000, 3)} ${forceErrors ? 'meV/Å force RMSE' : 'meV/atom energy error'}`});
  }
  const main = columns.find(c => c.key === (energyPair?.[0] || energies[0])) || columns[1];
  if (main && count > 1) datasets.unshift({id: 'frames', name: 'Frame by frame', columns, x: 'frame', y: [main.key], relative: main.absolute && !mixed ? 'first' : 'none', perAtom: !!mixed, markers: count <= 60, frames: readable});
  if (energies.length && !comments.some(info => info.hartree)) notes.unshift('Energies are read as eV and forces as eV/Å, the extended XYZ convention.');
  if (!frames && comments.length) notes.push('In files above 100 MB only the numbers in the comment lines are plotted, not the per-atom forces.');
  if (!datasets.length && !(columns.length > 1)) return null;
  return {kind: 'xyz', file: name, program: 'Extended XYZ', version: '', status: null, checks: [], facts, notes, datasets, frames: [], frequencies: [], criteria: null, worst, start: datasets.find(d => d.id === 'parity-force')?.id || datasets.find(d => d.id === 'parity-energy')?.id || datasets[0]?.id};
}

// Frames that swing the atoms along one vibration, for playback. The largest displacement is the amplitude in Å.
export function vibrationFrames(frame, vector, amplitude = 0.4, count = 24) {
  let most = 0; for (let i = 0; i < vector.length; i += 3) most = Math.max(most, Math.hypot(vector[i], vector[i + 1], vector[i + 2]));
  const scale = most ? amplitude / most : 0;
  return Array.from({length: count}, (_, t) => {
    const s = Math.sin(2 * Math.PI * t / count) * scale;
    const atoms = frame.atoms.map((atom, i) => { const p = atom.wrapped.map((x, k) => x + s * vector[3 * i + k]); return {...atom, wrapped: p, unwrapped: atom.unwrapped ? p : null}; });
    return {...frame, timestep: t, atoms, props: {}};
  });
}
