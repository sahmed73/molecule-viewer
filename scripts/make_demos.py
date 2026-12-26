#!/usr/bin/env python3
"""Write the demo files in assets/demos/ (standard library only).

    python3 scripts/make_demos.py

None of these come from a simulation or an experiment of mine:
- hydrogen-transfer.lammpstrj: a hand-made animation. Phenol gives its O-H hydrogen to a
  methoxy radical while small molecules drift around them. The motion follows simple
  formulas, not forces, so it carries no kinetics or energies.
- mos2.poscar: a 5 x 5 MoS2 monolayer from textbook lattice values.
- benzene-pi.cube: one of benzene's two highest filled pi orbitals in the Hueckel model,
  built from Slater 2p functions.
"""
import math
import random
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "assets" / "demos"
BOHR = 0.529177210903


def rotate(p, axis, angle):
    n = math.sqrt(sum(a * a for a in axis)); u = [a / n for a in axis]
    c, s = math.cos(angle), math.sin(angle); d = sum(a * b for a, b in zip(u, p))
    cr = [u[1] * p[2] - u[2] * p[1], u[2] * p[0] - u[0] * p[2], u[0] * p[1] - u[1] * p[0]]
    return [p[i] * c + cr[i] * s + u[i] * d * (1 - c) for i in range(3)]


def methyl(axis, bond=1.09):
    """Three hydrogens around a carbon at the origin whose fourth bond points along axis."""
    n = math.sqrt(sum(a * a for a in axis)); u = [a / n for a in axis]
    side = [1, 0, 0] if abs(u[0]) < 0.8 else [0, 1, 0]
    perp = [u[1] * side[2] - u[2] * side[1], u[2] * side[0] - u[0] * side[2], u[0] * side[1] - u[1] * side[0]]
    first = rotate(u, perp, math.radians(109.47))
    return [[bond * x for x in rotate(first, u, 2 * math.pi * k / 3)] for k in range(3)]


def add(a, b): return [x + y for x, y in zip(a, b)]


def hydrogen_transfer(frames=120, box=24.0):
    rng = random.Random(4)
    middle = frames / 2

    def reactants(t):
        s = (t - middle) / middle
        gap = 2.5 + 2.6 * abs(s) ** 1.4                       # O...O distance
        done = 1 / (1 + math.exp(-(t - middle) / 1.3))         # 0 before, 1 after the jump
        o1, o2 = [-gap / 2, 0, 0], [gap / 2, 0, 0]
        h = [o1[0] + 0.97 + (gap - 1.94) * done, 0.05 * math.sin(t / 2), 0]
        to_ring = [math.cos(math.radians(109)), math.sin(math.radians(109)), 0]
        c1 = add(o1, [1.36 * x for x in to_ring])
        center = add(c1, [1.39 * x for x in to_ring])
        ring = [add(center, rotate([-1.39 * x for x in to_ring], [0, 0, 1], k * math.pi / 3)) for k in range(6)]
        ring_h = [add(center, rotate([-2.48 * x for x in to_ring], [0, 0, 1], k * math.pi / 3)) for k in range(1, 6)]
        to_methyl = [-math.cos(math.radians(109)), -math.sin(math.radians(109)), 0]
        c2 = add(o2, [1.41 * x for x in to_methyl])
        me = [add(c2, x) for x in methyl([-x for x in to_methyl])]
        atoms = [("O", o1), ("H", h)] + [("C", p) for p in ring] + [("H", p) for p in ring_h] + [("O", o2), ("C", c2)] + [("H", p) for p in me]
        return [(e, rotate(p, [0.2, 1, 0.1], 0.5 * math.sin(math.pi * t / frames))) for e, p in atoms]

    methane = [("C", [0, 0, 0]), ("H", [0, 0, 1.09])] + [("H", p) for p in methyl([0, 0, 1])]
    ethane = ([("C", [0, 0, 0.77]), ("C", [0, 0, -0.77])] + [("H", add([0, 0, 0.77], p)) for p in methyl([0, 0, -1])]
              + [("H", add([0, 0, -0.77], p)) for p in methyl([0, 0, 1])])
    spots = [[x, y, z] for x in (-8, 0, 8) for y in (-8, 0, 8) for z in (-8, 0, 8)]
    spots = [p for p in spots if not (p[2] == 0 and abs(p[0]) <= 8 and abs(p[1]) <= 8) or abs(p[0]) + abs(p[1]) == 16]
    spots = [p for p in spots if abs(p[0]) + abs(p[1]) == 16 or (p[2] < 0 and p[:2] != [0, 0])]  # nothing in front of the reaction
    rng.shuffle(spots)
    bath = [(methane if k % 2 else ethane, p, [rng.uniform(-1, 1) for _ in range(3)], rng.uniform(1, 3) * rng.choice((-1, 1)),
             [(rng.uniform(0.6, 1.3), rng.randint(1, 2), rng.uniform(0, 6.28)) for _ in range(3)]) for k, p in enumerate(spots[:16])]
    count = 20 + sum(len(m) for m, *_ in bath)
    shake = [[(rng.uniform(0.015, 0.035), rng.randint(9, 17), rng.uniform(0, 6.28)) for _ in range(3)] for _ in range(count)]

    def snapshot(t):
        atoms = [(e, p, 1 if k < 13 else 2) for k, (e, p) in enumerate(reactants(t))]
        phase = 2 * math.pi * t / frames
        for m, (shape, place, axis, turns, drift) in enumerate(bath):
            shift = [a * math.sin(n * phase + f) for a, n, f in drift]
            atoms += [(e, add(add(rotate(p, axis, turns * phase), place), shift), m + 3) for e, p in shape]
        return [(e, [x + a * math.sin(n * phase + f) for x, (a, n, f) in zip(p, shake[k])], mol) for k, (e, p, mol) in enumerate(atoms)]

    types = {"C": 1, "H": 2, "O": 3}
    shots = [snapshot(t) for t in range(-1, frames + 1)]
    lines = []
    for t in range(frames):
        now = shots[t + 1]
        lines += ["ITEM: TIMESTEP", str(t), "ITEM: NUMBER OF ATOMS", str(len(now)), "ITEM: BOX BOUNDS pp pp pp"] + [f"{-box/2} {box/2}"] * 3
        lines.append("ITEM: ATOMS id mol type element xu yu zu speed")
        for k, (e, p, mol) in enumerate(now):
            speed = math.dist(shots[t + 2][k][1], shots[t][k][1]) / 2
            lines.append(f"{k+1} {mol} {types[e]} {e} {p[0]:.3f} {p[1]:.3f} {p[2]:.3f} {speed:.3f}")
    (OUT / "hydrogen-transfer.lammpstrj").write_text("\n".join(lines) + "\n")


def mos2(n=5, a=3.16, half=1.56, height=18.0):
    rows = lambda shift, z: [f"{(i + shift[0]) / n:.8f} {(j + shift[1]) / n:.8f} {z:.8f}" for i in range(n) for j in range(n)]
    lines = ["MoS2 monolayer (textbook lattice constant)", "1.0", f"{n*a:.6f} 0 0", f"{-n*a/2:.6f} {n*a*math.sqrt(3)/2:.6f} 0", f"0 0 {height}", "Mo S", f"{n*n} {2*n*n}", "Direct"]
    lines += rows((1 / 3, 2 / 3), 0.5) + rows((2 / 3, 1 / 3), 0.5 + half / height) + rows((2 / 3, 1 / 3), 0.5 - half / height)
    (OUT / "mos2.poscar").write_text("\n".join(lines) + "\n")


def benzene_pi(step=0.45):
    zeta = 1.625
    ring = [(1.39 / BOHR * math.cos(k * math.pi / 3), 1.39 / BOHR * math.sin(k * math.pi / 3)) for k in range(6)]
    hydrogens = [(x * 2.48 / 1.39, y * 2.48 / 1.39) for x, y in ring]
    weights = [math.cos(k * math.pi / 3) / math.sqrt(3) for k in range(6)]
    norm = math.sqrt(zeta ** 5 / math.pi)
    nx, nz = 41, 25
    x0, z0 = -step * (nx - 1) / 2, -step * (nz - 1) / 2
    lines = ["Benzene pi orbital, Hueckel model with Slater 2p functions", "Made by scripts/make_demos.py", f"12 {x0:.6f} {x0:.6f} {z0:.6f}",
             f"{nx} {step} 0 0", f"{nx} 0 {step} 0", f"{nz} 0 0 {step}"]
    lines += [f"6 6.0 {x:.6f} {y:.6f} 0.0" for x, y in ring] + [f"1 1.0 {x:.6f} {y:.6f} 0.0" for x, y in hydrogens]
    for i in range(nx):
        for j in range(nx):
            row = []
            for k in range(nz):
                x, y, z = x0 + i * step, x0 + j * step, z0 + k * step
                row.append(sum(w * norm * z * math.exp(-zeta * math.sqrt((x - a) ** 2 + (y - b) ** 2 + z * z)) for w, (a, b) in zip(weights, ring)))
            lines += [" ".join(f"{v:.3e}" for v in row[s:s + 6]) for s in range(0, nz, 6)]
    (OUT / "benzene-pi.cube").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    hydrogen_transfer(); mos2(); benzene_pi()
    for path in sorted(OUT.iterdir()):
        print(path.name, path.stat().st_size)
