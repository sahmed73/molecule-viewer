# Molecule viewer

A browser-based viewer for molecules and LAMMPS simulation structures, with custom
colors and labels, a Studio renderer (materials, lights, shadows, ambient
occlusion), and high-resolution image, GIF, and MP4 exports.

Live at **https://shihabahmed.com/molecule-viewer/**.

## How it is published

GitHub Pages serves this repository from the root of the `main` branch. Because the
account's user site is `sahmed73.github.io`, a repository named `molecule-viewer` is
published at `shihabahmed.com/molecule-viewer/`, inside the website. Every push to
`main` goes live within a minute or two; nothing has to change in the website
repository. `.nojekyll` makes Pages serve the files as they are.

The page shares the website's look without copying it:

- `index.html` loads the website's stylesheet from `/assets/main.css`.
- `assets/site-chrome.mjs` replaces the page's simple header and footer with the
  website's current ones, read from `/assets/site-chrome.json`. The website builds
  that file from its own templates, so navigation changes there appear here too.
- `assets/molecule-viewer.css` holds the viewer's own styles, plus fallback base styles
  used only when the website's stylesheet is not available.

## Run locally

Serve the repository root over HTTP (ES modules do not load from `file://`):

```sh
python3 -m http.server 8000
```

Open `http://localhost:8000/`. Locally the page uses the fallback header and styles,
and the SMILES box can only use PubChem, because the RDKit service accepts requests
from the website only.

## Tests

```sh
node scripts/test_molecule_viewer.mjs
```

The checks cover the LAMMPS parser, styles, export sizes, video bitrates, Studio
geometry, GIF encoding, that every example in the dropdown has a valid MOL file, and
that the cartoon drawing of every example has exactly the file's atoms and bonds.

## How it works

- Structure files (LAMMPS `.data`, MOL/SDF, PDB, XYZ) are read in the browser and never
  uploaded.
- The Analyze panel measures distances, angles, and dihedrals using displayed
  coordinates; distance units are the file's units and no periodic minimum-image
  correction is applied. LAMMPS atom ID, type, molecule ID, and charge are available
  where present, and atoms can be filtered by type or molecule ID.
- LAMMPS data files support orthogonal, restricted and general triclinic boxes.
  Data files do not record boundary conditions, so
  wrapping assumes all three directions are periodic. Unwrapped coordinates use
  image flags if present; otherwise bonded atoms are reconstructed by assuming each
  fractional bond displacement is less than half a cell. This may be inaccurate for
  longer bonds or strongly skewed cells; use image flags when available. Wrapped bonds
  may cross the entire display box.
- For trajectory playback, load a matching LAMMPS data file, then a text dump with
  `id`, `type`, and `x y z`, `xu yu zu`, `xs ys zs`, or `xsu ysu zsu`. Atom IDs and
  types must stay constant. Image flags (`ix iy iz`) or unwrapped coordinates are
  required for the unwrapped view; reactive bond changes are not inferred from dump
  coordinates. Orthogonal, restricted and general triclinic dump boxes are supported.
  Dumps are indexed locally and read one frame at a time, including multi-gigabyte files;
  each frame is limited to 20,000 atoms and 100 MB. Indexing large files takes time.
- Save scene downloads a JSON file containing the current structure, camera,
  measurement, and visual controls. A locally indexed dump is not embedded: reopen it
  after restoring the scene to resume playback. Older embedded trajectories still restore.
  Scene files larger than 25 MB cannot be restored.
- The Examples dropdown lists the MOL files in `assets/examples/`; each `<option>` in
  `index.html` names its file. Lubricant examples: PAO, ZDDP (dibutyl, with an
  illustrative Zn–S arrangement), ZDDP (sec-hexyl and diisopropyl), ADPA
  (dioctyl and a selected di-C9 stereoisomer), n-hexadecane, and n-octylamine. Well-known molecules
  (water, caffeine, aspirin, glucose, ATP, cholesterol, C60, and more) use PubChem
  SMILES with RDKit 3D coordinates. `scripts/make_examples.py` rebuilds every example
  except PAO, ZDDP (dibutyl), and ADPA (dioctyl), and checks everyday molecules against
  its PubChem InChIKey (needs `pip install rdkit`).
- The Drawing style menu (3D, 2D drawing, or cartoon) applies to examples, SMILES, and
  files, and changing it redraws what is loaded. Controls marked with `data-modes` in
  `index.html` are hidden by CSS unless they apply to the style on screen.
- SMILES in 3D or cartoon style goes to an RDKit service on Render for a 3D structure
  (ETKDGv3, then MMFF94 or UFF, chosen automatically). That service's code and
  `render.yaml` live in the website repository (`rdkit-api/`), and its URL is set in
  `data-rdkit-api` in `index.html`. 2D drawings are made in the browser with RDKit.js,
  from the SMILES, the MOL/SDF text, or the loaded atoms and bonds.
- The cartoon ball-and-stick style (`assets/molecule-cartoon.mjs`) redraws the loaded
  structure as shaded balls and rods in SVG. The atoms and bonds are the structure's
  own; only the positions change. Heavy atoms get a clean 2D layout from
  [RDKit.js](https://www.npmjs.com/package/@rdkit/rdkit) 2026.9.3 (WebAssembly, from
  jsDelivr, loaded on first use), which tries CoordGen and RDKit's own depictor and
  keeps the less crowded result. Hydrogens are then placed in the open space around
  their atom, CH2 pairs splayed in front of and behind the page, and overlaps are
  relaxed with ring atoms held still. Cages, bridged ring systems whose flat layout
  would cross bonds, and structures with more than 999 non-hydrogen atoms use a
  depth-sorted projection of the current 3D view instead. A cartoon SMILES is drawn
  in the browser if the RDKit service does not answer.
- [3Dmol.js](https://3dmol.csb.pitt.edu/) 2.0.4 (from cdnjs) draws the standard view
  and handles loading, picking, and rotation.
- The optional Studio renderer (`assets/molecule-studio.mjs`) redraws the same view
  with [three.js](https://threejs.org/) r170 from jsDelivr (see the import map in
  `index.html`). `assets/molecule-scene.mjs` builds its geometry the same way 3Dmol
  draws each style, and `assets/molecule-labels.mjs` draws the labels for both
  renderers.
- Exports render the 3D canvas itself at the chosen size, and labels scale with it.
  Copy PNG uses the same selected width and background as Save PNG, and reports
  the actual dimensions; image clipboard support depends on the browser.
  Rotation videos are encoded frame by frame with WebCodecs and packaged as MP4 by
  the bundled `mp4-muxer` 5.2.2; browsers without WebCodecs fall back to real-time
  recording. GIFs use the bundled `gifenc`.

## License

MIT (see `LICENSE`): anyone may use, change, and share the code, including in other
projects, as long as they keep the copyright notice. The bundled third-party files
below keep their own licenses.

## Third-party code

- `assets/mp4-muxer.mjs`: mp4-muxer 5.2.2, MIT license (`assets/mp4-muxer.LICENSE.md`).
- `assets/gifenc.mjs`: gifenc, MIT license (`assets/gifenc.LICENSE.md`).
- 3Dmol.js, three.js, and RDKit.js (BSD 3-clause) load from public CDNs at pinned versions.

## History

The viewer started inside the website repository
([sahmed73/sahmed73.github.io](https://github.com/sahmed73/sahmed73.github.io)). Its
commits were carried over here when it moved to its own repository.
