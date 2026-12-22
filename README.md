# Fixed atoms and virtual sites in MD with multiple time stepping (RESPA) in CP2K

## What is wrong

RESPA uses two force evaluations: the full force and a cheap fast part. The fast force acts in each of N inner steps, the
difference of the two forces before the first and after the last inner step.

1. **Atoms in `&FIXED_ATOMS` move for N > 1.** Only the full force evaluation reads `&MOTION &CONSTRAINT`. The full force on a fixed
   atom is set to zero, the fast force is not. In the inner steps the fast force moves the atom. For N = 1 the two contributions
   cancel exactly. The same happens for single fixed components (x, y, z, xy, xz, yz), for `MM_SUBSYS` and `QM_SUBSYS` in QM/MM, and
   for a fixed atom that is also part of another constraint. The velocities printed for the fixed atoms are not zero either, so
   the temperature contains their motion, although the number of degrees of freedom leaves them out.
2. **With `&VIRTUAL_SITE` the kinetic energy, the temperature and the conserved quantity are not a number** for every N: the force
   on the site is divided by its mass (zero). The positions of all atoms are finite, because the constraint places the site.

3. **`CONSTRAINT_INIT T` stops with a segmentation fault** when RESPA is used: the constraints are also applied to the fast force
   evaluation, which has none.

Not affected: restraints (`&RESTRAINT` in `&FIXED_ATOMS` and `&COLLECTIVE`) belong to the full force only and therefore act as a slow
force, which is correct.

## Test set

24 systems, each as ordinary MD and with RESPA for N = 1, 2, 5 and 10, all over 100 fs with the same inner time
step of 0.25 fs, and 4 control systems without fixed atoms and without virtual sites. The systems cover every way to fix
atoms that `&FIXED_ATOMS` offers except `MOLNAME`, the combination with the other constraints, and four kinds of full force
(force field, GFN1-xTB, QM/MM with AM1, TIP4P water with virtual sites). The set was fixed before the runs, with two later changes: before the first run with the fix the inputs of the
QM/MM and GFN1-xTB systems were corrected (no molecule name, so no bonds were found; the QM/MM atoms were shifted to the centre of
the QM cell in every step), and the system `tip4p_virtual_site_same_force_twice` was added during the review. In this system the
virtual sites also carry a fast force; RESPA must give ordinary MD for every N.

A run counts as wrong when it aborts, when its positions or its conserved quantity are not a number, when a fixed component moves by
more than 10⁻⁶ Å, when the positions after 50 fs deviate from ordinary MD by more than 0.05 Å (root mean square), or when the
velocities or forces printed for fixed components are not zero in the last step.

## Result

| | wrong RESPA runs | wrong control runs |
|---|---|---|
| the current CP2K master, 1 and 2 MPI ranks | 76 of 96 | 0 of 16 |
| pull request, 1 and 2 MPI ranks | 4 of 96 | 0 of 16 |

The 20 runs that are right with the current CP2K master are the runs with N = 1 and a fixed atom. The 4 runs that stay wrong are
`tip4p_virtual_site_and_fixed_oxygen`: there the fixed oxygen atom also moves in ordinary MD (1.9 Å in 100 fs). CP2K first sets the
force on fixed atoms to zero and then adds the force that the virtual site passes on to its atoms. This is a separate error; with
the two steps in the opposite order (tested, not part of the pull request) the atom stays fixed in ordinary MD and in all 4 RESPA runs.

All 48 runs that must not change (ordinary MD, controls, `extra_annealing`) are identical in every printed digit with both versions.
The table of all test cases is in `table_all_cases.md`.

Additional runs `extra_constraint_init__*` (not counted): two rigid TIP4P molecules with `CONSTRAINT_INIT T`, full and fast force are the
same. All RESPA runs stop with the current CP2K master and finish with the pull request. They still deviate slightly from ordinary
MD, because the constraints of rigid groups use the long time step in the inner steps. This is a separate error (issue
cp2k/cp2k#1701); with the fix of both errors the four runs give ordinary MD in all printed digits of the table.

Additional runs `extra_annealing__*` (not counted): `ANNEALING 0.99`, 200 MD steps of 0.5 fs. The velocities are scaled in every inner
step, not once in every MD step: the temperature falls from 300 K to 62 K in ordinary MD and with N = 1, but to 1.8 K with N = 5. Not
changed by the pull request.

## Rerun

    python3 make_inputs.py
    ./run_all.sh <cp2k.psmp> <output folder> <MPI ranks> <runs at the same time> [pattern]
    python3 make_table.py <output folder> ... > table_all_cases.md
    python3 check_unchanged_runs.py <output folder 1> <output folder 2>

In all outputs the account name and the scratch path are replaced by `user` and `/scratch/...` (`neutral_paths.py`).
Versions: `versions.txt`.
