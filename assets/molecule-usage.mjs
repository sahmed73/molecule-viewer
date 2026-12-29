// Anonymous feature counts, sent to the same visit counter as the rest of the website.
// Only the fixed names in this file are ever sent. File names, file contents, SMILES, web addresses, and results are not.

const formats = new Set(['orca', 'gaussian', 'vasp', 'espresso', 'cp2k', 'hess', 'lammps-log', 'training', 'table', 'lammps', 'dump', 'bonds', 'xyz', 'cif', 'poscar', 'cube', 'pdb', 'sdf', 'scene']);

const buttons = {
  'molecule-save': 'save-png', 'molecule-copy-png': 'copy-png', 'molecule-save-svg': 'save-svg', 'molecule-save-pdf': 'save-pdf',
  'molecule-save-gif': 'save-gif', 'molecule-save-video': 'save-video', 'molecule-scene-save': 'save-scene',
  'molecule-share': 'copy-link', 'molecule-embed': 'copy-embed',
  'molecule-chart-png': 'plot-png', 'molecule-chart-svg': 'plot-svg', 'molecule-chart-csv': 'plot-csv', 'molecule-chart-python': 'plot-python',
  'molecule-plot': 'make-plot', 'molecule-find-changes': 'find-bond-changes',
};
const forms = {'molecule-smiles-form': 'open-smiles', 'molecule-url-form': 'open-web-address'};
const demos = new Set(['reaction', 'energy', 'crystal', 'orbital', 'additive']);

const counted = new Set();

// The counter is absent in embedded viewers, with an ad blocker, and in browsers that opted out; then nothing is sent.
export function countUse(name) {
  const counter = window.goatcounter;
  if (counted.has(name) || !counter?.url || !counter.filter || counter.filter()) return;
  counted.add(name);
  try {
    const url = new URL(counter.url({path: `viewer-${name}`, title: `Molecule viewer: ${name.replaceAll('-', ' ')}`, event: true}));
    // The counter adds the page query and referrer by default. The query can hold a SMILES string or a file address.
    url.searchParams.delete('q'); url.searchParams.delete('r');
    navigator.sendBeacon?.(url.href);
  } catch { /* counting must never disturb the viewer */ }
}

export const countOpened = kinds => { for (const kind of kinds) if (formats.has(kind)) countUse(`open-${kind}`); };

// Counts only real clicks, so demos and links that open by themselves are left out.
export function watchUse(root = document) {
  root.addEventListener('click', event => {
    const button = event.isTrusted && event.target.closest?.('button'); if (!button) return;
    if (Object.hasOwn(buttons, button.id)) countUse(buttons[button.id]);
    else if (demos.has(button.dataset.demo)) countUse(`demo-${button.dataset.demo}`);
  }, true);
  // The viewer submits the SMILES form itself for shared links; that has no submitter.
  root.addEventListener('submit', event => { if (event.submitter && Object.hasOwn(forms, event.target.id)) countUse(forms[event.target.id]); }, true);
}
