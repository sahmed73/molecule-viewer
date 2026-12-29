// Checks for calculation output, charts, and the energy demo. Run: node scripts/test_results.mjs
// Every sample below is made up: the layout follows each program, the numbers mean nothing.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {HARTREE, BOHR, RYDBERG, KCAL, detectResult, looksLikeTable, readLines, readResult, comparePair, xyzResult, vibrationFrames, infraredSpectrum, column} from '../assets/molecule-results.mjs?v=2';
import {parseXyz, parseComment, elementOfNumber} from '../assets/molecule-formats.mjs?v=3';
import {renderChart, chartStyles, axisTicks, labelWithPower, thinLine, runningAverage, seriesStatistics, setPngDpi, chartTable, chartPython} from '../assets/molecule-chart.mjs?v=1';
import {scaleColumn, sameScale, clockColumn, bestTimeUnit} from '../assets/molecule-plotter.mjs?v=3';

const near = (a, b, e = 1e-9) => assert.ok(Math.abs(a - b) < e || (Number.isNaN(a) && Number.isNaN(b)), `${a} is not close to ${b}`);
const allNear = (a, b, e = 1e-9) => { assert.equal(a.length, b.length); [...a].forEach((v, i) => near(v, b[i], e)); };
const open = (text, kind, name = 'sample.out') => { const file = new Blob([text]); file.name = name; return readResult(file, kind); };
const dataset = (result, id) => { const found = result.datasets.find(d => d.id === id); assert.ok(found, `no ${id} in ${result.datasets.map(d => d.id)}`); return found; };
const values = (result, id, key) => dataset(result, id).columns.find(c => c.key === key).values;

// Lines are the same whatever the size of the pieces the file is read in.
for (const size of [1, 3, 7, 1000]) { const seen = []; await readLines(new Blob(['one\r\ntwo é\n\nlast']), line => seen.push(line.replace(/\r$/, '')), () => {}, size); assert.deepEqual(seen, ['one', 'two é', '', 'last']); }

// ORCA.
const orcaHead = `                                 *****************
                                 * O   R   C   A *
                                 *****************
                         Program Version 6.0.0  -  RELEASE  -
|  1> ! B3LYP def2-SVP Opt
 Total Charge           Charge          ....    0
 Multiplicity           Mult            ....    1
`;
const orcaStep = (energy, z, met) => `---------------------------------
CARTESIAN COORDINATES (ANGSTROEM)
---------------------------------
  O      0.000000    0.000000    0.000000
  H      0.000000    0.000000    ${z.toFixed(6)}

Iteration    Energy (Eh)           Delta-E    RMSDP     MaxDP     DIISErr   Damp  Time(sec)
               ***  Starting incremental Fock matrix formation  ***
    1    ${(energy + 0.01).toFixed(10)}     0.000000000000    1.00e-02  1.00e-01  1.00e-01  0.700   1.0
    2    ${energy.toFixed(10)}    -1.000000000000e-02    1.00e-05  1.00e-04  1.00e-04  0.000   1.0
               *          SCF CONVERGED AFTER   2 CYCLES          *
----------------
ORBITAL ENERGIES
----------------
  NO   OCC          E(Eh)            E(eV)
   0   2.0000      -0.500000       -13.6057
   1   0.0000       0.100000         2.7211
-----------------------
MULLIKEN ATOMIC CHARGES
-----------------------
   0 O :   -0.300000
   1 H :    0.300000
Sum of atomic charges:    0.0000000

FINAL SINGLE POINT ENERGY      ${energy.toFixed(12)}
------------------
CARTESIAN GRADIENT
------------------

   1   O   :    0.000000000    0.000000000    0.010000000
   2   H   :    0.000000000    0.000000000   -0.010000000

                                .--------------------.
          ----------------------|Geometry convergence|-------------------------
          Item                value                   Tolerance       Converged
          ---------------------------------------------------------------------
          Energy change      -0.0000100000            0.0000050000      ${met ? 'YES' : 'NO'}
          MAX gradient        0.0100000000            0.0003000000      NO
          ........................................................
`;
const optimized = orcaHead + orcaStep(-75.1, 1.1, false) + orcaStep(-75.2, 0.98, true) + '                    ***        THE OPTIMIZATION HAS CONVERGED     ***\n                             ****ORCA TERMINATED NORMALLY****\n';
assert.equal(detectResult('water.out', orcaHead), 'orca');
const orca = await open(optimized, 'orca');
assert.deepEqual([orca.version, orca.status.state, orca.frames.length, orca.frames[1].elements.join('')], ['6.0.0', 'ok', 2, 'OH']);
allNear(values(orca, 'steps', 'energy'), [-75.1 * HARTREE, -75.2 * HARTREE], 1e-6);
allNear(values(orca, 'steps', 'fmax'), [0.01, 0.01].map(v => v * HARTREE / BOHR));
near(orca.frames[1].props.forces_z[0], -0.01 * HARTREE / BOHR);                               // a force is minus the gradient
allNear(orca.frames[1].props['Mulliken charge'], [-0.3, 0.3]);
allNear(values(orca, 'criteria', 'c1'), [0.01 / 0.0003, 0.01 / 0.0003], 1e-6);
assert.ok(orca.checks.some(c => c.ok && /optimization converged/.test(c.text)) && orca.checks.some(c => c.ok && /All 2 SCF/.test(c.text)));
assert.deepEqual(Object.fromEntries(orca.facts)['HOMO–LUMO gap'], '16.327 eV');
// A run that stopped is never called converged, whatever its curve looks like.
const stopped = await open(orcaHead + orcaStep(-75.1, 1.1, false) + orcaStep(-75.1, 1.1, false).split('               *          SCF')[0], 'orca');
assert.equal(stopped.status.state, 'incomplete'); assert.ok(stopped.checks.every(c => !c.ok)); assert.ok(stopped.checks.some(c => /not converged: 0 of 2/.test(c.text)));
const refused = await open(orcaHead + 'WARNING: The basis set is missing\n[file orca_main/a.cpp, line 1]: ... aborting the run\n', 'orca');
assert.deepEqual([refused.status.state, refused.status.text], ['failed', 'Failed: The basis set is missing']);
// Frequencies: ORCA 6 has epsilon before the intensity, ORCA 4 does not.
const vibrations = infrared => `${orcaHead}CARTESIAN COORDINATES (ANGSTROEM)\n---------------------------------\n  H      0.000000    0.000000    0.000000\n  H      0.000000    0.000000    0.740000\n\nFINAL SINGLE POINT ENERGY   -1.100000000000\n-----------------------\nVIBRATIONAL FREQUENCIES\n-----------------------\n\nScaling factor for frequencies =  1.000000000\n\n${[0, 0, 0, 0, 0, 4400.5].map((v, i) => `   ${i}:  ${v.toFixed(2).padStart(10)} cm**-1`).join('\n')}\n\n------------\nNORMAL MODES\n------------\n\nThese modes are the Cartesian displacements\n\n                  0          1          2          3          4          5\n${[0, 1, 2, 3, 4, 5].map(r => `      ${r}       ${[0, 0, 0, 0, 0, r === 2 ? -0.7 : r === 5 ? 0.7 : 0].map(v => v.toFixed(6)).join('   ')}`).join('\n')}\n\n-----------\nIR SPECTRUM\n-----------\n\n${infrared}\n\n****ORCA TERMINATED NORMALLY****\n`;
for (const infrared of [' Mode   freq       eps      Int      T**2         TX        TY        TZ\n       cm**-1   L/(mol*cm) km/mol    a.u.\n----------------------------------------------------------------------------\n  5:   4400.50   0.000100   12.50  0.000100  ( 0.000000  0.000000  0.000000)', ' Mode    freq (cm**-1)   T**2         TX         TY         TZ\n-------------------------------------------------------------------\n   5:      4400.50   12.500000  (  0.000000   0.000000   0.000000)']) {
  const run = await open(vibrations(infrared), 'orca'), mode = run.frequencies[5];
  assert.deepEqual([mode.value, mode.intensity, [...mode.vector]], [4400.5, 12.5, [0, 0, -0.7, 0, 0, 0.7]]);
  assert.ok(run.checks.some(c => /No imaginary/.test(c.text))); near(Math.max(...values(run, 'infrared', 'intensity')), 12.5, 0.1);
  const swing = vibrationFrames(run.frames[0], mode.vector, 0.4, 24); near(swing[6].atoms[0].wrapped[2], -0.4); near(swing[0].atoms[1].wrapped[2], 0.74); near(swing[18].atoms[1].wrapped[2], 0.34);
}
// Scans and reaction paths.
const paths = await open(`${orcaHead}The Calculated Surface using the 'Actual Energy'\n   1.00000000 -75.10000000\n   1.10000000 -75.20000000\n   1.20000000 -75.15000000\n\n---------------------------------------------------------------\n                         PATH SUMMARY\n---------------------------------------------------------------\nAll forces in Eh/Bohr.\n\nImage Dist.(Ang.)    E(Eh)   dE(kcal/mol)  max(|Fp|)  RMS(Fp)\n  0     0.000    -75.20000      0.00       0.00010   0.00010\n  1     0.500    -75.18000     12.55       0.00010   0.00010 <= CI\n  2     1.000    -75.19000      6.28       0.00010   0.00010\n\n`, 'orca');
allNear(values(paths, 'scan', 'x'), [1, 1.1, 1.2]); allNear(values(paths, 'scan', 'energy'), [-75.1, -75.2, -75.15].map(v => v * HARTREE), 1e-6);
allNear(values(paths, 'neb', 'x'), [0, 0.5, 1]); near(scaleColumn(dataset(paths, 'neb').columns[1], {energyUnit: 'kcal/mol', relative: 'first'}).values[1], 12.55, 0.01);

// Quantum ESPRESSO.
const espresso = await open(`     Program PWSCF v.7.2 starts on  1Jan2026 at  1: 0: 0
     lattice parameter (alat)  =      10.0000  a.u.
     kinetic-energy cutoff     =      40.0000  Ry
     crystal axes: (cart. coord. in units of alat)
               a(1) = (   1.000000   0.000000   0.000000 )
               a(2) = (   0.000000   1.000000   0.000000 )
               a(3) = (   0.000000   0.000000   2.000000 )
     site n.     atom                  positions (alat units)
         1           Fe1 tau(   1) = (   0.0000000   0.0000000   0.5000000  )
         2           O   tau(   2) = (   0.0000000   0.5000000   0.0000000  )
     BFGS Geometry Optimization
     total energy              =     -99.90000000 Ry
!    total energy              =    -100.00000000 Ry
     Forces acting on atoms (cartesian axes, Ry/au):

     atom    1 type  1   force =     0.00000000    0.00000000    0.02000000
     atom    2 type  2   force =     0.00000000    0.00000000   -0.02000000

     Total force =     0.028284     Total SCF correction =     0.000001
          total   stress  (Ry/bohr**3)                   (kbar)     P=       25.00
ATOMIC_POSITIONS (crystal)
Fe1           0.0000000000        0.0000000000        0.2500000000
O             0.0000000000        0.5000000000        0.1000000000

!    total energy              =    -100.10000000 Ry
     bfgs converged in   2 scf cycles and   1 bfgs steps
     JOB DONE.
`, 'espresso');
assert.equal(detectResult('a.out', '     Program PWSCF v.7.2 starts'), 'espresso');
allNear(values(espresso, 'steps', 'energy'), [-100 * RYDBERG, -100.1 * RYDBERG]); near(values(espresso, 'steps', 'pressure')[0], 2.5);
near(espresso.frames[0].props.forces_z[0], 0.02 * RYDBERG / BOHR); near(espresso.frames[0].atoms[0].wrapped[2], 5 * BOHR, 1e-6); near(espresso.frames[1].atoms[1].wrapped[2], 2 * BOHR, 1e-6);
assert.deepEqual([espresso.status.state, espresso.frames[0].elements], ['ok', ['Fe', 'O']]); assert.ok(espresso.checks.some(c => c.ok && /converged/.test(c.text)));

// CP2K.
const cp2k = await open(` CP2K| version string:                                       CP2K version 2024.1
 MODULE QUICKSTEP: ATOMIC COORDINATES IN ANGSTROM
   Atom Kind Element         X             Y             Z       Z(eff)     Mass
      1    1 O    8      0.000000      0.000000      0.100000   6.0000  15.9994
      2    2 H    1      0.000000      0.000000      1.060000   1.0000   1.0079

  Step     Update method      Time    Convergence         Total energy    Change
     1 OT DIIS     0.80E-01    0.5     0.01000000       -17.1000000000 -1.71E+01
     2 OT DIIS     0.80E-01    0.5     0.00000100       -17.2000000000 -1.00E-01
  *** SCF run converged in     2 steps ***
 ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]:              -17.200000000000000
 **** **** ******  **  PROGRAM ENDED AT               2026-01-01 00:00:00.000
`, 'cp2k');
near(values(cp2k, 'scf', 'energy')[1], -17.2 * HARTREE, 1e-6); assert.deepEqual([cp2k.status.state, cp2k.frames[0].elements.join(''), cp2k.version], ['ok', 'OH', '2024.1']);

// LAMMPS logs: two runs, units, and an error.
const thermo = 'Per MPI rank memory allocation (min/avg/max) = 5 | 5 | 5 Mbytes\n   Step          Temp          PotEng\n';
const log = await open(`LAMMPS (2 Aug 2023)\nunits real\n${thermo}         0   300           -100\n       100   310           -110\nLoop time of 1 on 1 procs for 100 steps with 10 atoms\n${thermo}       100   310           -110\n       200   320           -120\n       300   330           -130\nLoop time of 1 on 1 procs for 200 steps with 10 atoms\nTotal wall time: 0:00:01\n`, 'lammps-log', 'log.lammps');
assert.deepEqual([log.status.state, log.datasets.map(d => d.id), log.start], ['ok', ['all', 'run1', 'run2'], 'all']);
const potential = dataset(log, 'run2').columns.find(c => c.key === 'PotEng'); near(scaleColumn(potential, {energyUnit: 'kcal/mol'}).values[2], -130, 1e-6); near(scaleColumn(potential, {energyUnit: 'eV', perAtom: true}).values[2], -13 / KCAL);
assert.equal((await open(`LAMMPS (2 Aug 2023)\nunits metal\n${thermo}  0 300 -1\n  1 300 -1\nERROR: Lost atoms: original 10 current 9 (src/thermo.cpp:1)\n`, 'lammps-log')).status.text, 'ERROR: Lost atoms: original 10 current 9');
await assert.rejects(open('LAMMPS (2 Aug 2023)\nERROR: Unknown pair style\n', 'lammps-log'), /Unknown pair style/);

// Time across runs: minimization is not time, reset_timestep does not go back, and each run keeps its own timestep.
{
  const block = rows => `${thermo}${rows.map(([step, pe]) => `${step} 300 ${pe}`).join('\n')}\nLoop time of 1 on 1 procs for 100 steps with 10 atoms\n`;
  const text = (units, ...parts) => open(`LAMMPS (2 Aug 2023)\nunits\t\t${units}\n${parts.join('')}Total wall time: 0:00:01\n`, 'lammps-log', 'log.lammps');
  const all = (result, options) => clockColumn(dataset(result, 'all').clock, options)?.values;
  const many = await text('real', 'minimize 1e-8 1e-8 100 100\n', block([[0, 999], [34, -90]]), '\nMinimization stats:\n', 'timestep\t${dt}\ntimestep\t\t0.25\nrun 400\n', block([[34, -90], [434, -91]]), 'reset_timestep 0\ntimestep 0.5\nrun 200\n', block([[0, -91], [200, -92]]), 'run 200\n', block([[200, -92], [400, -93]]));
  allNear(all(many), [NaN, NaN, 0, 100, 100, 200, 200, 300]); assert.equal(dataset(many, 'all').x, 'clock'); assert.equal(many.start, 'all');
  allNear(clockColumn(dataset(many, 'run3').clock).values, [100, 200]); allNear(clockColumn(dataset(many, 'run3').clock, {fromZero: true}).values, [0, 100]);
  allNear(all(many, {timestep: 1}), [NaN, NaN, 0, 400, 400, 600, 600, 800]); assert.equal(dataset(many, 'run1').clock, null);
  assert.deepEqual(many.facts.slice(2), [['Runs', '3 and 1 minimization'], ['Timestep', '0.25, 0.5 fs']]); assert.equal(dataset(many, 'all').parts[2], 'Run 2');
  const metal = await text('metal', 'timestep 0.002\n', block([[1000, 1], [2000, 2]]), block([[2000, 2], [3000, 3]])); allNear(all(metal), [2000, 4000, 4000, 6000]);
  const usual = await text('metal', block([[0, 1], [1000, 2]])); allNear(clockColumn(usual.datasets[0].clock).values, [0, 1000]); assert.match(usual.facts.at(-1)[1], /0.001 ps \(LAMMPS default\)/);
  const screen = await open(`LAMMPS (2 Aug 2023)\nSetting up Verlet run ...\n  Unit style    : real\n  Current step  : 0\n  Time step     : 0.25\n${block([[0, 1], [100, 2]])}`, 'lammps-log', 'out'); allNear(clockColumn(screen.datasets[0].clock).values, [0, 25]);
  const unknown = await open(`LAMMPS (2 Aug 2023)\n${block([[0, 1], [100, 2]])}`, 'lammps-log', 'out'); assert.equal(clockColumn(unknown.datasets[0].clock), null); assert.equal(unknown.datasets[0].x, 'Step'); allNear(clockColumn(unknown.datasets[0].clock, {timestep: 2}).values, [0, 200]);
  const adaptive = await text('real', 'fix 3 all dt/reset 10 0.1 1 0.1\n', block([[0, 1], [100, 2]])); assert.equal(adaptive.datasets[0].x, 'Step'); assert.match(adaptive.notes[0], /dt\/reset/);
  const own = await text('metal', 'Per MPI rank memory allocation (min/avg/max) = 5 | 5 | 5 Mbytes\nStep Time Temp\n0 0 300\n10 0.5 310\nLoop time of 1\n'); assert.equal(own.datasets[0].x, 'Time'); allNear(scaleColumn(own.datasets[0].columns[1], {timeUnit: 'ps'}).values, [0, 0.5]);
  const mixed = await text('real', block([[0, 1], [100, 2]]), 'Per MPI rank memory allocation (min/avg/max) = 5 | 5 | 5 Mbytes\nStep PotEng Press\n100 2 1\n200 3 1\nLoop time of 1\n'); assert.deepEqual(dataset(mixed, 'all').columns.map(c => c.key), ['Step', 'PotEng']); allNear(dataset(mixed, 'all').columns[0].values, [0, 100, 100, 200]);
  assert.deepEqual([900, 2000, 1e6, 3e9].map(bestTimeUnit), ['fs', 'ps', 'ns', 'µs']);
}

// MLIP training logs.
const training = await open('{"loss": 9, "epoch": 0, "mode": "opt"}\n{"loss": 7, "epoch": 0, "mode": "opt"}\n{"loss": 2, "rmse_e_per_atom": 0.004, "rmse_f": 0.05, "mode": "eval", "epoch": 0}\n{"loss": 1, "rmse_e_per_atom": 0.002, "rmse_f": 0.03, "mode": "eval", "epoch": 1}\n{"loss": 1, "rmse_f": 0.04, "mode": "eval", "epoch": 2}\n{"loss": 1, "rmse_f": 0.04, "mode": "eval", "epoch": null}\n', 'training');
allNear(values(training, 'epochs-Default-f', 'rmse_f'), [0.05, 0.03, 0.04]); near(values(training, 'epochs-Default-l', 'train_loss')[0], 8);
assert.deepEqual(training.facts[1], ['Best Force RMSE', '30 meV/Å at epoch 1']);
const textLog = '2026-01-01 00:00:00.000 INFO: Epoch 0: head: Default, loss=1.5000, RMSE_E_per_atom=    4.00 meV, RMSE_F=   50.00 meV / A\n';
assert.equal(detectResult('run.log', textLog), 'training'); near(values(await open(textLog + textLog.replace('Epoch 0', 'Epoch 1'), 'training'), 'epochs-Default-f', 'rmse_f')[1], 0.05);

// Tables.
assert.ok(looksLikeTable('a,b\n1,2\n3,4\n')); assert.ok(!looksLikeTable('The first line\nof some text that\nis not a table\n'));
const table = await open('#! FIELDS time cv bias\n 0 1.5 0\n 1 1.6 nan\n 2 1.7 0.2\n', 'table', 'COLVAR'); assert.deepEqual(table.datasets[0].columns.map(c => c.label), ['time', 'cv', 'bias']);
const quoted = await open('"step, fs",energy\n0,-1e3\n1,-1.1e3\n', 'table', 'a.csv'); assert.deepEqual([quoted.datasets[0].columns[0].label, quoted.datasets[0].columns[1].values], ['step, fs', [-1000, -1100]]);

// Extended XYZ: energies, errors against a reference, fixed atoms, and pressure from stress.
assert.equal(elementOfNumber(79), 'Au'); assert.equal(elementOfNumber(30), 'Zn');
near(parseComment('energy=-1.5 config_type="slab" converged=T').energy, -1.5);
near(parseComment('Coordinates from ORCA-job opt E -75.200000000000').energy ?? Object.values(parseComment('Coordinates from ORCA-job opt E -75.200000000000')).find(v => typeof v === 'number'), -75.2 * HARTREE, 1e-6);
assert.deepEqual(comparePair(['REF_energy', 'MACE_energy']), ['REF_energy', 'MACE_energy']); assert.deepEqual(comparePair(['energy', 'dft_energy']), ['dft_energy', 'energy']); assert.equal(comparePair(['energy', 'free_energy']), null);
const pairText = [[-2, -1.98, 0.1], [-4, -4.02, -0.3]].map(([e, m, d]) => `2\nProperties=species:S:1:pos:R:3:REF_forces:R:3:MACE_forces:R:3 REF_energy=${e} MACE_energy=${m} pbc="F F F"\nO 0 0 0 0 0 1 0 0 ${1 + d}\nH 0 0 1 0 0 -1 0 0 -1\n`).join('');
const parsed = parseXyz(pairText), pair = xyzResult('pair.xyz', {frames: parsed.frames, comments: parsed.frames.map(frame => frame.info)});
assert.deepEqual(pair.facts.filter(([name]) => /MAE|RMSE/.test(name)), [['Energy MAE', '10 meV/atom'], ['Energy RMSE', '10 meV/atom'], ['Force MAE', '33.3 meV/Å'], ['Force RMSE', '91.3 meV/Å']]);
assert.deepEqual([pair.worst[0].frame, pair.start], [1, 'parity-force']); allNear(values(pair, 'errors', 'error_e'), [0.01, -0.01]);
const masked = parseXyz('2\nLattice="9 0 0 0 9 0 0 0 9" Properties=species:S:1:pos:R:3:forces:R:3:move_mask:L:1 energy=-1 stress="-0.01 0 0 0 -0.01 0 0 0 -0.01"\nO 0 0 0 3 0 4 F\nH 0 0 1 0 0 2 T\n'.repeat(2)), slab = xyzResult('slab.xyz', {frames: masked.frames, comments: masked.frames.map(frame => frame.info)});
allNear(values(slab, 'frames', 'fmax:forces'), [2, 2]); near(values(slab, 'frames', 'pressure_from_stress')[0], 1.6021766208); assert.ok(slab.notes.some(note => /Fixed atoms/.test(note)));

// Units and zero points.
const energy = column('e', 'Energy', [-1, -3, -2], {kind: 'energy', absolute: true, atoms: 2});
allNear(scaleColumn(energy, {energyUnit: 'meV', relative: 'lowest'}).values, [2000, 0, 1000]); assert.equal(scaleColumn(energy, {relative: 'first', perAtom: true}).text, 'Relative energy (eV/atom)');
near(scaleColumn(energy, {energyUnit: 'kcal/mol', relative: 'last'}).values[0], KCAL); near(scaleColumn(energy, {energyUnit: 'kJ/mol', relative: 'last'}).values[0], KCAL * 4.184);
assert.ok(!sameScale(energy, column('t', 'Temperature', [1], {unit: 'K'})));
assert.equal(infraredSpectrum([{value: -50, intensity: 900}, {value: 1000, intensity: 10}]).columns[1].values.reduce((a, b) => Math.max(a, b)), 10);

// Charts: sizes, ticks, long series, exports.
const chart = {series: [{name: '<b>', x: [0, 1, 2], y: [1, NaN, 100], markers: true}, {name: 'b', x: [0, 1, 2], y: [2, 3, 4]}], xLabel: 'Step & time', yLabel: 'Energy (eV)'};
for (const options of [{}, ...Object.values(chartStyles), {palette: 'safe', legend: 'none', minor: false, grid: true}]) for (const extra of [{}, {logY: true}, {reverseX: true, reference: 5}, {limits: {y0: 0, y1: 50}, intervals: {x: 1}}]) {
  const {svg} = renderChart({...chart, ...extra}, options); assert.doesNotMatch(svg, /NaN|undefined|Infinity|<b>/); assert.match(svg, /^<svg[^>]*viewBox/);
}
assert.doesNotMatch(renderChart({series: [{name: 'a', x: [1], y: [2]}], xLabel: '', yLabel: ''}).svg, /NaN/);
assert.equal(axisTicks(0, 1e6).power, 6); assert.equal(axisTicks(-131433.62, -131433.60).power, 0); assert.equal(labelWithPower('Time (fs)', 6), 'Time (10⁶ fs)'); assert.equal(axisTicks(-1, 1).format(-0.5), '−0.5');
const long = Array.from({length: 50000}, (_, i) => [i, i === 31234 ? 99 : Math.sin(i)]), thin = thinLine(long, x => x / 100); assert.ok(thin.length < 5000 && thin.some(p => p[1] === 99) && thin.every((p, i) => !i || p[0] > thin[i - 1][0]));
allNear(runningAverage([1, 2, 3, NaN, 5], 3), [1.5, 2, 2.5, 4, 5]);
const statistics = seriesStatistics([0, 1, 2, 3], [1, 3, 5, 7]); allNear([statistics.mean, statistics.deviation, statistics.slope, statistics.last], [4, Math.sqrt(20 / 3), 2, 7]);
const png = new Uint8Array(60); png.set([137, 80, 78, 71, 13, 10, 26, 10, 0, 0, 0, 13, 73, 72, 68, 82]); const marked = setPngDpi(png, 600); assert.equal(marked.length, 81); assert.equal(new DataView(marked.buffer).getUint32(41), 23622); assert.equal(String.fromCharCode(...marked.slice(37, 41)), 'pHYs');
assert.deepEqual(chartTable(chart), {header: ['Step & time', '<b>: Energy (eV)', 'b: Energy (eV)'], shared: true, rows: [[0, 1, 2], [1, '', 3], [2, 100, 4]]});
assert.match(chartPython(chart, {}, 'a.csv'), /figsize=\(7, 4\.8\)[\s\S]*dpi=600/);

// The energy demo relaxes downhill and ends with small forces.
const demo = parseXyz(readFileSync(new URL('../assets/demos/copper-cluster.extxyz', import.meta.url), 'utf8')), relaxed = xyzResult('copper', {frames: demo.frames, comments: demo.frames.map(frame => frame.info)});
const energies = values(relaxed, 'frames', 'energy'), largest = values(relaxed, 'frames', 'fmax:forces'); assert.equal(demo.frames[0].atoms.length, 55); assert.ok(energies.at(-1) < energies[0] - 15 && largest.at(-1) < 0.1 && largest.at(-1) < largest[0]);
console.log('Calculation output, charts, and demo checks pass.');
