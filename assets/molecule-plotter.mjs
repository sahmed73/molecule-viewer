// The plot panel: choosing what to plot, units, styling, zoom, the link to trajectory frames, and exports.
// Datasets come from molecule-results.mjs or from the Analyze panel; drawing is in molecule-chart.mjs.
import {renderChart, chartStyles, palettes, chartPng, chartTable, chartPython, runningAverage, seriesStatistics} from './molecule-chart.mjs?v=1';
import {toCsv} from './molecule-plots.mjs?v=3';
import {runTimes} from './molecule-results.mjs?v=2';

const energyUnits = {eV: 1, meV: 1000, 'kcal/mol': 23.060547830619, 'kJ/mol': 96.48533212331, Eh: 1 / 27.211386245988};
const forceUnits = {eV: ['eV/Å', 1], meV: ['meV/Å', 1000], 'kcal/mol': ['kcal/mol/Å', energyUnits['kcal/mol']], 'kJ/mol': ['kJ/mol/Å', energyUnits['kJ/mol']], Eh: ['Eh/bohr', 0.529177210903 / 27.211386245988]};
// Femtoseconds in one unit. Automatic picks the unit that keeps the numbers short.
const timeUnits = {fs: 1, ps: 1e3, ns: 1e6, 'µs': 1e9};
export const bestTimeUnit = femtoseconds => femtoseconds >= 1e9 ? 'µs' : femtoseconds >= 1e6 ? 'ns' : femtoseconds >= 1e3 ? 'ps' : 'fs';

// Time for the rows of a dataset, in fs (or in reduced units), or null while the timestep is not known.
export function clockColumn(clock, {timestep = null, fromZero = false} = {}) {
  const chosen = clock.runs.filter((run, i) => (clock.pick === null || clock.pick === i) && !run.minimize);
  if (!timestep && !clock.runs.every(run => run.minimize || run.dt)) return null;
  const times = runTimes(clock.runs, timestep); let values = clock.pick === null ? times.flat() : times[clock.pick];
  if (clock.lag) values = clock.runs[0].steps.map(step => step * (timestep || clock.runs[0].dt));
  if (fromZero) { const start = values.find(Number.isFinite) ?? 0; values = values.map(v => v - start); }
  return chosen.length ? {key: 'clock', label: clock.lag ? 'Lag time' : 'Time', kind: 'time', unit: clock.reduced ? 'τ' : '', reduced: !!clock.reduced, values} : null;
}

const stored = 'molecule-chart-style', styleKeys = ['width', 'height', 'labelSize', 'tickSize', 'legendSize', 'axisWidth', 'lineWidth', 'markerSize'];
const say = value => !Number.isFinite(value) ? '—' : value !== 0 && (Math.abs(value) >= 1e6 || Math.abs(value) < 1e-3) ? value.toExponential(3) : String(Number(value.toPrecision(Math.abs(value) >= 1e4 ? 9 : 5)));
export const sameScale = (a, b) => a.kind === b.kind && (a.kind !== 'plain' || a.unit === b.unit);

// Values of one column in the chosen units, and the axis label that goes with them.
export function scaleColumn(column, {energyUnit = 'eV', relative = 'none', perAtom = false, timeUnit = 'fs'} = {}) {
  let values = column.values, {unit} = column, label = column.label, factor = 1;
  if (column.kind === 'energy') { factor = energyUnits[energyUnit]; unit = energyUnit; } else if (column.kind === 'force') [unit, factor] = forceUnits[energyUnit];
  if (column.kind === 'time' && !column.reduced) { unit = timeUnit; factor = 1 / timeUnits[timeUnit]; }
  if (column.perAtom) unit += '/atom';
  const atoms = perAtom && column.absolute ? column.atoms : null;
  if (atoms) { values = values.map((v, i) => v / (Array.isArray(atoms) ? atoms[i] : atoms)); unit += '/atom'; }
  if (relative !== 'none' && column.absolute) {
    const known = values.filter(Number.isFinite), zero = relative === 'lowest' ? known.reduce((a, b) => Math.min(a, b), Infinity) : relative === 'last' ? known.at(-1) : known[0];
    if (known.length) { values = values.map(v => v - zero); label = `Relative ${/^[A-Z][a-z]/.test(label) ? label[0].toLowerCase() + label.slice(1) : label}`; }
  }
  if (factor !== 1) values = values.map(v => v * factor);
  return {values, label, unit, text: unit ? `${label} (${unit})` : label};
}

export function createPlotter({$, download, message, showFrame, currentFrame, layoutChanged}) {
  const panel = $('molecule-plot-panel'), holder = $('molecule-plot-canvas'), tip = $('molecule-plot-tip');
  let datasets = [], active = null, view = {}, drawn = null, chart = null, drag = null, dpi = 600, typedStep = null;
  let style = {preset: 'publication', ...chartStyles.publication, font: 'Arial', palette: 'house', legend: 'above', minor: true, grid: false, transparent: false};
  try {
    const saved = JSON.parse(localStorage.getItem(stored) || 'null');
    if (saved) { for (const key of styleKeys) if (Number.isFinite(saved[key]) && saved[key] > 0 && saved[key] <= 100) style[key] = saved[key]; for (const key of ['minor', 'grid', 'transparent']) if (typeof saved[key] === 'boolean') style[key] = saved[key]; if (palettes[saved.palette]) style.palette = saved.palette; if (['Arial', 'Helvetica', 'Times New Roman'].includes(saved.font)) style.font = saved.font; if (['above', 'inside', 'none'].includes(saved.legend)) style.legend = saved.legend; if (chartStyles[saved.preset]) { style.preset = saved.preset; style.tickLength = chartStyles[saved.preset].tickLength; } }
  } catch { /* storage is off or damaged: the defaults stay */ }
  const saveStyle = () => { try { localStorage.setItem(stored, JSON.stringify(style)); } catch { /* storage is off */ } };

  const isTime = source => !!source.clock && view.x === 'clock';
  // The horizontal column. Time falls back to steps until the timestep is known.
  const horizontal = source => isTime(source) ? clockColumn(source.clock, {timestep: view.timestep, fromZero: view.fromZero}) || source.columns.find(c => c.key === (source.clock.steps || 'Step')) : source.columns.find(c => c.key === view.x);
  const columnOf = key => key === 'clock' ? horizontal(active) : active.columns.find(c => c.key === key);
  const partners = () => active.source ? datasets.filter(d => d.id === active.id && d.source !== active.source && active.y.length) : [];

  function choose(dataset, keep = false) {
    active = dataset;
    if (!dataset) return refresh();
    if (!keep) view = {x: dataset.x, y: [...dataset.y], energyUnit: dataset.energyUnit || 'eV', relative: dataset.relative || 'none', perAtom: !!dataset.perAtom, logY: !!dataset.logY, reverseX: !!dataset.reverseX, limits: {}, intervals: {}, colors: {}, average: 1, compare: false, markers: 'auto', xLabel: '', yLabel: '', timeUnit: 'auto', timestep: dataset.clock?.runs.some(run => !run.minimize && !run.dt) ? typedStep : null, fromZero: false};
    refresh();
  }

  function timeUnit(sources) {
    if (view.timeUnit !== 'auto') return view.timeUnit;
    let longest = 0; for (const source of sources) { const c = horizontal(source); if (c?.kind === 'time') for (const v of c.values) if (Math.abs(v) > longest) longest = Math.abs(v); }
    return bestTimeUnit(longest);
  }

  function build() {
    const settings = {energyUnit: view.energyUnit, relative: view.relative, perAtom: view.perAtom}, sources = [active, ...(view.compare ? partners() : [])];
    settings.timeUnit = timeUnit(sources);
    const series = [], labels = []; let xLabel = '';
    for (const source of sources) {
      const find = key => source.columns.find(c => c.key === key), xColumn = horizontal(source); if (!xColumn || (isTime(active) && xColumn.kind !== horizontal(active).kind)) continue;
      const x = scaleColumn(xColumn, settings); xLabel ||= x.text;
      for (const key of view.y) {
        const column = find(key); if (!column) continue;
        const y = scaleColumn(column, settings), scatter = !!source.scatter, id = `${sources.length > 1 ? source.source : ''}|${key}`, name = sources.length > 1 ? view.y.length > 1 ? `${source.source}: ${column.label}` : source.source : column.label;
        const color = view.colors[id] || palettes[style.palette][(series.filter(s => !s.faint).length) % palettes[style.palette].length], markers = view.markers === 'auto' ? !!source.markers : view.markers === 'on';
        labels.push(y);
        if (view.average > 1 && !scatter) { series.push({id, name, x: x.values, y: y.values, color, faint: true}, {id, name, x: x.values, y: runningAverage(y.values, view.average), color}); }
        else series.push({id, name, x: x.values, y: y.values, color, scatter, markers});
      }
    }
    const same = labels.every(l => l.text === labels[0].text), unit = labels[0]?.unit, columns = view.y.map(columnOf);
    const shared = columns.every(c => c?.kind === 'energy') ? `${labels.every(l => l.label.startsWith('Relative ')) ? 'Relative energy' : 'Energy'}` : columns.every(c => c?.kind === 'force') ? 'Force' : 'Value';
    const yLabel = active.yLabel || (same ? labels[0]?.text : unit ? `${shared} (${unit})` : shared) || '';
    return {series, xLabel: view.xLabel || xLabel, yLabel: view.yLabel || yLabel, logY: view.logY, reverseX: view.reverseX, zeroY: active.zeroY, parity: active.parity && view.x === active.x, reference: active.reference ?? null, limits: view.limits, intervals: view.intervals, automatic: {xLabel, yLabel}};
  }

  function refresh() {
    const wasHidden = panel.hidden;
    panel.hidden = !active || !!view.closed; $('molecule-workspace').classList.toggle('has-plot', !panel.hidden);
    if (panel.hidden !== wasHidden) layoutChanged();
    $('molecule-plot-open').hidden = !active || !panel.hidden;
    if (!active) { holder.replaceChildren(); return; }
    const select = $('molecule-plot-data'), files = [...new Set(datasets.map(d => d.source))];
    const optionsOf = file => datasets.flatMap((d, i) => d.source === file ? [new Option(d.name, i)] : []);
    select.replaceChildren(...(files.length > 1 ? files.map(file => { const group = document.createElement('optgroup'); group.label = file || 'Plot'; group.append(...optionsOf(file)); return group; }) : optionsOf(files[0])));
    select.hidden = datasets.length < 2; select.value = datasets.indexOf(active);
    const x = $('molecule-plot-x'); x.replaceChildren(...(active.clock ? [new Option(active.clock.lag ? 'Lag time' : 'Time', 'clock')] : []), ...active.columns.map(c => new Option(c.label, c.key))); x.value = view.x;
    const vertical = active.columns.filter(c => c.key !== view.x && !(isTime(active) && c.key === (active.clock.steps || 'Step'))), show = $('molecule-plot-show');
    show.replaceChildren(...(view.y.length > 1 ? [new Option(`${view.y.length} columns`, '')] : []), ...vertical.map(c => new Option(c.label, c.key))); show.value = view.y.length > 1 ? '' : view.y[0];
    $('molecule-plot-show-row').hidden = vertical.length < 2 || !!active.parity;
    $('molecule-plot-y').replaceChildren(...vertical.map(c => {
      const label = document.createElement('label'), input = document.createElement('input'); label.className = 'molecule-check'; input.type = 'checkbox'; input.checked = view.y.includes(c.key);
      input.addEventListener('change', () => {
        // One axis holds one kind of quantity, so an incompatible column replaces the others.
        view.y = input.checked ? [...view.y.filter(key => sameScale(columnOf(key), c)), c.key] : view.y.filter(key => key !== c.key);
        if (!view.y.length) view.y = [c.key];
        view.limits = {...view.limits, yMin: undefined, yMax: undefined}; view.yLabel = ''; refresh();
      });
      label.append(input, c.label); return label;
    }));
    const chosen = [view.x, ...view.y].map(columnOf).filter(Boolean), scaled = chosen.some(c => c.kind === 'energy' || c.kind === 'force'), absolute = view.y.map(columnOf).some(c => c?.absolute);
    const shown = columnOf(view.x), waiting = isTime(active) && shown?.kind !== 'time', steps = isTime(active) ? active.clock.runs.filter(run => !run.minimize).map(run => run.dt) : [], same = steps.length && steps.every(dt => dt === steps[0]) ? steps[0] : null;
    $('molecule-plot-time-row').hidden = shown?.kind !== 'time' || shown.reduced; $('molecule-plot-time-unit').value = view.timeUnit;
    $('molecule-plot-step-row').hidden = !isTime(active); $('molecule-plot-step-unit').textContent = active.clock?.reduced ? 'τ' : 'fs';
    const typed = $('molecule-plot-timestep'); if (typed !== document.activeElement) typed.value = view.timestep ?? ''; typed.placeholder = same ? `${Number(same.toPrecision(6))}` : waiting ? 'type it here' : 'from the log';
    $('molecule-plot-step-help').hidden = !isTime(active); $('molecule-plot-step-help').textContent = waiting ? 'This file does not give the timestep. Enter the value from your input script.' : view.timestep ? 'Using your value. Clear it to go back.' : 'Read from the file. Type another value to change it.';
    $('molecule-plot-zero-row').hidden = shown?.kind !== 'time' || !!active.clock?.lag || !isTime(active); $('molecule-plot-from-zero').checked = view.fromZero;
    $('molecule-plot-unit-row').hidden = !scaled; $('molecule-plot-unit').value = view.energyUnit;
    $('molecule-plot-relative-row').hidden = !absolute; $('molecule-plot-relative').value = view.relative;
    $('molecule-plot-atom-row').hidden = !absolute || !view.y.some(key => columnOf(key)?.atoms); $('molecule-plot-atom').checked = view.perAtom;
    $('molecule-plot-energy-heading').hidden = !scaled && !absolute;
    $('molecule-plot-compare-row').hidden = !partners().length; $('molecule-plot-compare').checked = view.compare;
    draw(); syncStyleControls();
  }

  // Model against reference reads best in a square.
  const figure = () => chart.parity ? {...style, width: Number((style.height * 1.08).toFixed(3))} : style;
  function draw() {
    if (!active || panel.hidden) return;
    chart = build(); drawn = renderChart(chart, figure());
    holder.innerHTML = drawn.svg;
    const svg = holder.querySelector('svg'); svg.removeAttribute('width'); svg.removeAttribute('height'); svg.setAttribute('role', 'img'); svg.setAttribute('aria-label', `${chart.yLabel} against ${chart.xLabel}`);
    const add = (name, attributes) => { const node = document.createElementNS('http://www.w3.org/2000/svg', name); for (const [key, value] of Object.entries(attributes)) node.setAttribute(key, value); svg.append(node); return node; };
    drawn.marker = add('path', {stroke: '#d2691e', 'stroke-width': Math.max(1, style.axisWidth * 0.75), fill: 'none', 'pointer-events': 'none'});
    drawn.zone = add('rect', {fill: '#1d4f9122', y: drawn.plot.top, height: drawn.plot.height, width: 0, x: 0, 'pointer-events': 'none'});
    drawn.dot = add('circle', {r: style.markerSize * 0.75, fill: 'none', stroke: '#d2691e', 'stroke-width': 2, visibility: 'hidden', 'pointer-events': 'none'});
    holder.classList.toggle('is-linked', !!active.frames);
    moveMarker(); statistics();
  }

  function statistics() {
    const main = chart.series.find(s => !s.faint) || chart.series[0]; if (!main) return;
    const unit = chart.yLabel.match(/\(([^()]*)\)$/)?.[1] || '', inside = (_, i) => main.x[i] >= drawn.domain.x0 && main.x[i] <= drawn.domain.x1, x = main.x.filter(inside), y = main.y.filter(inside), s = seriesStatistics(x, y), parts = [];
    if (active.profile) parts.push(`Highest − first ${say(s.high - s.first)}`, `last − first ${say(s.last - s.first)} ${unit}`);
    else if (active.summary === 'change' && s.n > 1) parts.push(`Last − first ${say(s.last - s.first)} ${unit}`, `last step ${say(y.at(-1) - y.at(-2))} ${unit}`);
    else if (active.summary === 'last' && s.n > 1) parts.push(`Last ${say(s.last)}`, `lowest ${say(s.low)} ${unit}`);
    else if (!active.parity && s.n > 1 && !active.reverseX) parts.push(`Mean ${say(s.mean)} ± ${say(s.deviation)} (s.d.)`, `min ${say(s.low)}`, `max ${say(s.high)}`, `last − first ${say(s.last - s.first)}`, ...(active.scatter || view.logY ? [] : [`slope ${say(s.slope)} per ${chart.automatic.xLabel.match(/\(([^()]*)\)$/)?.[1] || chart.automatic.xLabel.toLowerCase()}`.replace(/timesteps$/, 'timestep')]));
    if (parts.length && chart.series.filter(s => !s.faint).length > 1) parts.unshift(main.name);
    $('molecule-plot-note').textContent = [parts.join(' · '), active.note || ''].filter(Boolean).join('  ');
  }

  // The frame on screen, as a line in the plot.
  function moveMarker() {
    if (!drawn?.marker || !active) return;
    const frame = active.frames && active.id !== 'parity-force' ? currentFrame() : -1, row = frame < 0 ? -1 : active.rows ? active.rows.indexOf(frame) : frame, x = row >= 0 ? chart.series[0]?.x[row] : NaN, {plot, domain} = drawn;
    if (Number.isFinite(x) && x >= domain.x0 && x <= domain.x1) drawn.marker.setAttribute('d', `M${drawn.toX(x)} ${plot.top}v${plot.height}`); else drawn.marker.removeAttribute('d');
  }

  const place = event => { const rect = holder.querySelector('svg').getBoundingClientRect(); return [(event.clientX - rect.left) / rect.width * drawn.width, (event.clientY - rect.top) / rect.height * drawn.height]; };
  function nearest([px, py]) {
    let best = null, gap = 30 ** 2;
    for (const s of chart.series) { if (s.faint) continue; for (let i = 0; i < s.x.length; i++) {
      if (!Number.isFinite(s.y[i]) || (chart.logY && s.y[i] <= 0)) continue;
      const dx = drawn.toX(s.x[i]) - px, dy = drawn.toY(s.y[i]) - py, d = s.scatter ? dx * dx + dy * dy : dx * dx + dy * dy * 0.02; if (d < gap) { gap = d; best = {s, i}; }
    } }
    return best;
  }
  const frameOf = row => active.frames && !view.compare ? active.rows ? active.rows[row] : row : -1;
  holder.addEventListener('pointerdown', event => { if (!drawn || event.button) return; const [x] = place(event); drag = {x, moved: false}; holder.setPointerCapture(event.pointerId); });
  holder.addEventListener('pointermove', event => {
    if (!drawn) return;
    const at = place(event), {plot} = drawn;
    if (drag && Math.abs(at[0] - drag.x) > 6) drag.moved = true;
    if (drag?.moved) { const a = Math.max(plot.left, Math.min(drag.x, at[0])), b = Math.min(plot.left + plot.width, Math.max(drag.x, at[0])); drawn.zone.setAttribute('x', a); drawn.zone.setAttribute('width', Math.max(0, b - a)); tip.hidden = true; return; }
    const hit = nearest(at); tip.hidden = !hit; drawn.dot.setAttribute('visibility', hit ? 'visible' : 'hidden'); if (!hit) return;
    const x = hit.s.x[hit.i], y = hit.s.y[hit.i], frame = frameOf(hit.i), rect = holder.getBoundingClientRect(), svg = holder.querySelector('svg').getBoundingClientRect();
    drawn.dot.setAttribute('cx', drawn.toX(x)); drawn.dot.setAttribute('cy', drawn.toY(y));
    tip.textContent = `${active.parts && !view.compare ? `${active.parts[hit.i]}\n` : ''}${chart.xLabel}: ${say(x)}\n${chart.series.filter(s => !s.faint).length > 1 ? hit.s.name : chart.yLabel}: ${say(y)}${frame >= 0 ? `\nClick to show frame ${frame + 1}` : ''}`;
    const left = svg.left - rect.left + drawn.toX(x) / drawn.width * svg.width; tip.style.left = `${Math.min(left + 10, rect.width - tip.offsetWidth - 4)}px`; tip.style.top = `${Math.max(0, svg.top - rect.top + drawn.toY(y) / drawn.height * svg.height - tip.offsetHeight - 10)}px`;
  });
  holder.addEventListener('pointerleave', () => { tip.hidden = true; drawn?.dot.setAttribute('visibility', 'hidden'); });
  holder.addEventListener('pointercancel', () => { drag = null; drawn?.zone.setAttribute('width', 0); });
  holder.addEventListener('pointerup', event => {
    if (!drag) return; const at = place(event), {moved, x} = drag; drag = null;
    if (moved) { const [a, b] = [drawn.fromX(x), drawn.fromX(at[0])].sort((p, q) => p - q), {x0, x1} = drawn.domain; view.limits = {...view.limits, xMin: Math.max(a, x0), xMax: Math.min(b, x1)}; refresh(); return; }
    const hit = nearest(at), frame = hit ? frameOf(hit.i) : -1; if (frame >= 0) showFrame(frame, active);
  });
  holder.addEventListener('dblclick', () => { view.limits = {}; refresh(); });

  // Choices above the plot.
  $('molecule-plot-data').addEventListener('change', event => {
    const next = datasets[Number(event.target.value)], before = view, from = active;
    choose(next);
    // Another run of the same log keeps the quantity and the units on screen.
    if (!(next.clock && from.clock && next.source === from.source && before.y.every(key => next.columns.some(c => c.key === key)))) return;
    view = {...view, y: [...before.y], x: before.x === 'clock' || next.columns.some(c => c.key === before.x) ? before.x : view.x, energyUnit: before.energyUnit, relative: before.relative, perAtom: before.perAtom, timeUnit: before.timeUnit, timestep: before.timestep, fromZero: before.fromZero}; refresh();
  });
  $('molecule-plot-show').addEventListener('change', event => { if (!event.target.value) return; view.y = [event.target.value]; view.limits = {...view.limits, yMin: undefined, yMax: undefined}; view.intervals = {...view.intervals, y: undefined}; view.yLabel = ''; refresh(); });
  $('molecule-plot-x').addEventListener('change', event => { view.x = event.target.value; view.y = view.y.filter(key => key !== view.x); if (!view.y.length) view.y = [active.columns.find(c => c.key !== view.x).key]; view.limits = {}; view.intervals = {...view.intervals, x: undefined}; view.xLabel = ''; refresh(); if (isTime(active) && columnOf('clock')?.kind !== 'time') $('molecule-plot-timestep').focus(); });
  const newTime = change => event => { change(event.target); view.limits = {...view.limits, xMin: undefined, xMax: undefined}; view.intervals = {...view.intervals, x: undefined}; refresh(); };
  $('molecule-plot-time-unit').addEventListener('change', newTime(input => { view.timeUnit = input.value; }));
  $('molecule-plot-from-zero').addEventListener('change', newTime(input => { view.fromZero = input.checked; }));
  $('molecule-plot-timestep').addEventListener('input', newTime(input => { const value = Number(input.value); view.timestep = value > 0 && Number.isFinite(value) ? value : null; typedStep = view.timestep; }));
  $('molecule-plot-unit').addEventListener('change', event => { view.energyUnit = event.target.value; view.limits = {}; view.intervals = {}; refresh(); });
  $('molecule-plot-relative').addEventListener('change', event => { view.relative = event.target.value; view.limits = {}; refresh(); });
  $('molecule-plot-atom').addEventListener('change', event => { view.perAtom = event.target.checked; view.limits = {}; refresh(); });
  $('molecule-plot-compare').addEventListener('change', event => { view.compare = event.target.checked; view.limits = {}; refresh(); });
  $('molecule-plot-close').addEventListener('click', () => { view.closed = true; refresh(); });
  $('molecule-plot-open').addEventListener('click', () => { view.closed = false; refresh(); });

  // Customize.
  const numberInputs = {width: 'width', height: 'height', labelSize: 'label-size', tickSize: 'tick-size', legendSize: 'legend-size', axisWidth: 'axis-width', lineWidth: 'line-width', markerSize: 'marker-size'}, limitInputs = {xMin: 'x-min', xMax: 'x-max', yMin: 'y-min', yMax: 'y-max'};
  const field = name => $(`molecule-chart-${name}`);
  function syncStyleControls() {
    const typing = document.activeElement, set = (node, value) => { if (node !== typing) node.value = value; };
    set(field('preset'), style.preset); for (const [key, id] of Object.entries(numberInputs)) set(field(id), style[key]);
    for (const [key, id] of Object.entries(limitInputs)) set(field(id), Number.isFinite(view.limits[key]) ? Number(view.limits[key].toPrecision(6)) : '');
    set(field('x-interval'), view.intervals.x || ''); set(field('y-interval'), view.intervals.y || ''); set(field('average'), view.average);
    for (const key of ['palette', 'font', 'legend']) set(field(key), style[key]);
    for (const key of ['minor', 'grid', 'transparent']) field(key).checked = style[key];
    field('log').checked = view.logY; field('reverse').checked = view.reverseX; set(field('markers'), view.markers);
    set(field('x-label'), view.xLabel); set(field('y-label'), view.yLabel); field('x-label').placeholder = chart?.automatic.xLabel || ''; field('y-label').placeholder = chart?.automatic.yLabel || '';
    if (!field('colors').contains(typing)) field('colors').replaceChildren(...(chart?.series.filter(s => !s.faint).slice(0, 12) || []).map(s => { const label = document.createElement('label'), input = document.createElement('input'); label.className = 'molecule-inline-color'; input.type = 'color'; input.value = s.color; input.addEventListener('input', () => { view.colors[s.id] = input.value; draw(); }); label.append(s.name, input); return label; }));
  }
  field('preset').addEventListener('change', event => { style = {...style, ...chartStyles[event.target.value], preset: event.target.value}; saveStyle(); refresh(); });
  for (const [key, id] of Object.entries(numberInputs)) field(id).addEventListener('input', event => { const value = Number(event.target.value); if (!(value >= Number(event.target.min) && value <= Number(event.target.max))) return; style[key] = value; saveStyle(); draw(); });
  for (const [key, id] of Object.entries(limitInputs)) field(id).addEventListener('change', event => { const text = event.target.value.trim(); view.limits = {...view.limits, [key]: text === '' ? undefined : Number(text)}; draw(); });
  for (const axis of ['x', 'y']) {
    field(`${axis}-interval`).addEventListener('change', event => { view.intervals = {...view.intervals, [axis]: Number(event.target.value) || undefined}; draw(); });
    field(`${axis}-label`).addEventListener('input', event => { view[`${axis}Label`] = event.target.value; draw(); });
  }
  field('average').addEventListener('change', event => { view.average = Math.max(1, Math.round(Number(event.target.value)) || 1); refresh(); });
  for (const key of ['palette', 'font', 'legend']) field(key).addEventListener('change', event => { style[key] = event.target.value; if (key === 'palette') view.colors = {}; saveStyle(); refresh(); });
  for (const key of ['minor', 'grid', 'transparent']) field(key).addEventListener('change', event => { style[key] = event.target.checked; saveStyle(); draw(); });
  field('log').addEventListener('change', event => { view.logY = event.target.checked; view.limits = {...view.limits, yMin: undefined, yMax: undefined}; refresh(); });
  field('reverse').addEventListener('change', event => { view.reverseX = event.target.checked; draw(); });
  field('markers').addEventListener('change', event => { view.markers = event.target.value; draw(); });
  field('reset').addEventListener('click', () => { style = {preset: 'publication', ...chartStyles.publication, font: 'Arial', palette: 'house', legend: 'above', minor: true, grid: false, transparent: false}; saveStyle(); choose(active); });

  // Exports use the full data and leave out the frame marker.
  const stem = () => `${(active.source || 'plot').replace(/\.[^.]*$/, '')}-${active.id}`.replace(/[^\w.-]+/g, '-');
  const save = (id, action) => $(id).addEventListener('click', async () => { try { await action(); } catch (error) { message(error.message, true); } });
  $('molecule-chart-dpi').addEventListener('change', event => { dpi = Number(event.target.value); });
  save('molecule-chart-png', async () => { download(await chartPng(drawn.svg, drawn.width, drawn.height, dpi), `${stem()}.png`); message(`Saved the plot as PNG: ${figure().width} × ${style.height} in at ${dpi} dpi.`); });
  save('molecule-chart-svg', () => download(new Blob([drawn.svg], {type: 'image/svg+xml'}), `${stem()}.svg`));
  const saveCsv = () => { const table = chartTable(chart); download(new Blob([toCsv(table.header, table.rows)], {type: 'text/csv'}), `${stem()}.csv`); };
  save('molecule-chart-csv', saveCsv);
  save('molecule-chart-python', () => { saveCsv(); download(new Blob([chartPython(chart, figure(), `${stem()}.csv`)], {type: 'text/x-python'}), `${stem()}.py`); message('Saved a CSV file and a matplotlib script that redraws this plot. Keep them in the same folder.'); });

  return {
    // Adds datasets; those with the same source and id are replaced.
    add(list, {select = null} = {}) {
      const fresh = list.map(d => ({...d})), key = d => `${d.source}|${d.id}`, names = new Set(fresh.map(key));
      datasets = [...datasets.filter(d => !names.has(key(d))), ...fresh]; view.closed = false;
      const wanted = select ? fresh.find(d => d.id === select) : null; if (wanted || !active || !datasets.includes(active)) choose(wanted || fresh[0]); else refresh();
    },
    remove(test) { const kept = datasets.filter(d => !test(d)); if (kept.length === datasets.length) return; datasets = kept; if (!datasets.includes(active)) choose(datasets[0] || null); else refresh(); },
    get datasets() { return datasets; }, get active() { return active; }, moveMarker, choose(id, source) { const found = datasets.find(d => d.id === id && (!source || d.source === source)); if (found) choose(found); },
  };
}
