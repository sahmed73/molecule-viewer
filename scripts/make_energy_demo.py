#!/usr/bin/env python3
"""Write assets/demos/copper-cluster.extxyz (needs ASE).

    python3 scripts/make_energy_demo.py

A 55-atom copper icosahedron is shaken at random and relaxed with ASE's EMT calculator, a simple
model potential meant for demonstrations. The energies and forces are real EMT values, but they are
not research data and say little about real copper clusters.
"""
from pathlib import Path

from ase.calculators.emt import EMT
from ase.cluster import Icosahedron
from ase.io import write
from ase.optimize import FIRE

atoms = Icosahedron("Cu", 3)
atoms.pbc = False
atoms.cell = None
atoms.rattle(stdev=0.22, seed=7)
atoms.calc = EMT()
frames = []


def keep():
    copy = atoms.copy()
    copy.calc = None
    copy.info["energy"] = round(atoms.get_potential_energy(), 6)
    copy.arrays["forces"] = atoms.get_forces().round(5)
    copy.positions = copy.positions.round(5)
    frames.append(copy)


FIRE_run = FIRE(atoms, logfile=None)
FIRE_run.attach(keep, interval=1)
FIRE_run.run(fmax=0.02, steps=200)
out = Path(__file__).resolve().parents[1] / "assets" / "demos" / "copper-cluster.extxyz"
write(out, frames, format="extxyz", plain=False)
print(len(frames), "frames", frames[0].info["energy"], "to", frames[-1].info["energy"], "eV;", out.stat().st_size, "bytes")
