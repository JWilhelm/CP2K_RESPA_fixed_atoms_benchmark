#!/usr/bin/env python3
"""Table of all test cases.  usage: make_table.py <output folder> [<output folder> ...]

For every run:
 - largest displacement of the fixed components of the fixed atoms from the start position (all printed steps),
 - root mean square deviation of the positions of all atoms from ordinary MD after 50 fs,
 - change of the conserved quantity between the first and the last step,
 - number of degrees of freedom behind the printed temperature, 2 E_kin / (k_B T).
A run counts as wrong when it aborts, when its positions or its conserved quantity are not a number, when a fixed component moves by more than
1.0E-6 Angstrom, or when the deviation from ordinary MD after 50 fs is above 0.05 Angstrom.
In addition the velocities and forces printed for fixed components must be zero in the last step.
"""
import lzma
import sys
from math import isfinite, sqrt
from pathlib import Path

from make_inputs import CONTROLS, INNER_STEPS, SYSTEMS

FIXED_ATOM_MOVES_ABOVE = 1.0E-6  # Angstrom
WRONG_DEVIATION_ABOVE = 0.05  # Angstrom
COMPARISON_FRAME = 20  # 50 fs
LAST_FRAME = 40  # 100 fs
KELVIN_PER_HARTREE = 315775.02480407


def read_lines(path):
    """Lines of an output file, which may be compressed (.xz)"""
    zipped = path.with_name(path.name + ".xz")
    if not zipped.exists() and not path.exists():
        return []
    return (lzma.decompress(zipped.read_bytes()).decode() if zipped.exists() else path.read_text()).splitlines()


def frames(path):
    """List of frames, each a list of x, y, z of all atoms"""
    lines = read_lines(path)
    if not lines:
        return []
    size = int(lines[0]) + 2
    return [[[float(x) for x in line.split()[1:4]] for line in lines[i + 2:i + size]] for i in range(0, len(lines), size)]


def largest_displacement(positions, atoms, components):
    return max((abs(frame[a - 1]["xyz".index(c)] - positions[0][a - 1]["xyz".index(c)])
                for frame in positions for a in atoms for c in components), default=0.0)


def deviation(frame, reference):
    return sqrt(sum((x - y)**2 for a, b in zip(frame, reference) for x, y in zip(a, b))/len(frame))


def fixed_values_are_zero(folder, atoms, components):
    return all(abs(frames(folder / name)[-1][a - 1]["xyz".index(c)]) == 0.0
               for name in ("run-vel-1.xyz", "run-frc-1.xyz") for a in atoms for c in components)


def analyse(folder, atoms, components, reference_folder):
    """Dictionary with the numbers of one run; None when it did not finish or has positions that are not finite"""
    positions = frames(folder / "run-pos-1.xyz")
    energies = [[float(x) for x in line.split()] for line in read_lines(folder / "run-1.ener") if not line.startswith("#")]
    if len(positions) != LAST_FRAME + 1 or not all(isfinite(x) for frame in positions for atom in frame for x in atom):
        return None
    _, _, kinetic, temperature, _, conserved = energies[-1][:6]
    reference = frames(reference_folder / "run-pos-1.xyz")
    return {"moved": largest_displacement(positions, atoms, components),
            "deviation": deviation(positions[COMPARISON_FRAME], reference[COMPARISON_FRAME]),
            "drift": conserved - energies[0][5], "conserved": conserved,
            "degrees_of_freedom": 2.0*kinetic*KELVIN_PER_HARTREE/temperature if temperature else 0.0,
            "finite": isfinite(kinetic) and isfinite(conserved),
            "zero": fixed_values_are_zero(folder, atoms, components)}


def main():
    for out in (Path(argument) for argument in sys.argv[1:]):
        print(f"## {out.name}\n\n| system | run | largest displacement of a fixed component (Å) | deviation from ordinary MD "
              "after 50 fs (Å) | change of the conserved quantity (mHa) | degrees of freedom | printed velocities and "
              "forces of fixed components are zero | wrong |\n|---|---|---|---|---|---|---|---|")
        for title, systems in (("", SYSTEMS), ("Controls: ", CONTROLS)):
            wrong, total = [], 0
            for name, (_, _, _, atoms, components) in systems.items():
                reference = out / f"{name}__ordinary_md"
                for run in ["ordinary_md"] + [f"respa_{n:02d}" for n in INNER_STEPS]:
                    values = analyse(out / f"{name}__{run}", atoms, components, reference)
                    bad = (values is None or values["moved"] > FIXED_ATOM_MOVES_ABOVE
                           or values["deviation"] > WRONG_DEVIATION_ABOVE or not values["finite"] or not values["zero"])
                    if run != "ordinary_md":
                        total += 1
                        if bad:
                            wrong.append(f"{name} {run}")
                    label = "yes" if bad else "no"
                    if values is None:
                        print(f"| {name} | {run.replace('_', ' ')} | abort or positions not a number | | | | | {label} |")
                        continue
                    moved = f"{values['moved']:.6f}" if atoms else "nothing fixed"
                    zero = ("yes" if values["zero"] else "no") if atoms else ""
                    energy = (f"{1000*values['drift']:.3f} | {values['degrees_of_freedom']:.1f}" if values["finite"]
                              else "not a number | not a number")
                    print(f"| {name} | {run.replace('_', ' ')} | {moved} | {values['deviation']:.4f} | {energy} | {zero} | "
                          f"{label} |")
            print(f"\n{title}wrong in {len(wrong)} of {total} RESPA runs.\n")
        print("| additional run: CONSTRAINT_INIT T, full and fast force are the same | deviation from ordinary MD after 50 fs (Å) | "
              "conserved quantity at the end minus ordinary MD (mHa) |\n|---|---|---|")
        reference = out / "extra_constraint_init__ordinary_md"
        for run in [f"respa_{n:02d}" for n in INNER_STEPS]:
            values, reference_values = (analyse(folder, [], "", reference) for folder in (out / f"extra_constraint_init__{run}", reference))
            if values is None:
                print(f"| {run.replace('_', ' ')} | abort | |")
                continue
            print(f"| {run.replace('_', ' ')} | {values['deviation']:.6f} | "
                  f"{1000*(values['conserved'] - reference_values['conserved']):.4f} |")
        print("\n| additional run: ANNEALING 0.99, 200 MD steps of 0.5 fs | temperature at the start (K) | at the end (K) |\n|---|---|---|")
        for folder in sorted(out.glob("extra_annealing__*")):
            rows = [line.split() for line in read_lines(folder / "run-1.ener") if not line.startswith("#")]
            print(f"| {folder.name.split('__')[1].replace('_', ' ')} | {float(rows[0][3]):.2f} | {float(rows[-1][3]):.5f} |")
        print()


if __name__ == "__main__":
    main()
