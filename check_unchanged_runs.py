#!/usr/bin/env python3
"""Are the runs that must not change identical in every printed digit with both versions?
usage: check_unchanged_runs.py <output folder 1> <output folder 2>

Compared are all ordinary MD runs, the controls and the ANNEALING runs: energies (without the column of the used time),
positions, velocities and forces.
"""
import sys
from pathlib import Path

from make_table import read_lines


def numbers(folder, name):
    lines = read_lines(folder / name)
    return [line.split()[:6] for line in lines] if name.endswith("ener") else lines


first, second = (Path(argument) for argument in sys.argv[1:3])
runs = [folder.name for folder in sorted(first.iterdir())
        if folder.name.startswith(("control", "extra_annealing")) or folder.name.endswith("ordinary_md")]
different = [run for run in runs for name in ("run-1.ener", "run-pos-1.xyz", "run-vel-1.xyz", "run-frc-1.xyz")
             if not numbers(first / run, name) or numbers(first / run, name) != numbers(second / run, name)]
print(f"{first.name} and {second.name}: {len(runs) - len(set(different))} of {len(runs)} runs identical", *sorted(set(different)))
