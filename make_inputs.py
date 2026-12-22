#!/usr/bin/env python3
"""Write all CP2K inputs of the test set: multiple time stepping (RESPA) with fixed atoms and the other parts of
&MOTION &CONSTRAINT.

Every system is run over the same physical time (100 fs) and with the same inner time step (0.25 fs)
 - as ordinary MD (reference),
 - with RESPA, 1, 2, 5 and 10 inner steps for one evaluation of the slow force.
Force evaluation 1 is the full force, force evaluation 2 the fast part, a force field without electrostatics (ion pair:
with 49 % of the Coulomb force). The slow force is the difference of the two. Only force evaluation 1 has a SUBSYS section.
"""
from pathlib import Path

HERE = Path(__file__).parent
INNER_STEPS = (1, 2, 5, 10)
INNER_TIME_STEP = 0.25  # fs
N_INNER = 400
PRINT_INTERVAL = 10  # inner steps

WATER = (HERE / "start_structures/water32.coord").read_text()
AMMONIA = (HERE / "start_structures/ammonia64.coord").read_text()


def charges(values):
    return "".join(f"      &CHARGE\n        ATOM {a}\n        CHARGE {q}\n      &END CHARGE\n" for a, q in values)


def lennard_jones(pairs, rcut):
    text = "      &NONBONDED\n"
    for a, b, eps, sigma in pairs:
        text += (f"        &LENNARD-JONES\n          ATOMS {a} {b}\n          EPSILON [kcalmol] {eps}\n"
                 f"          SIGMA [angstrom] {sigma}\n          RCUT [angstrom] {rcut}\n        &END LENNARD-JONES\n")
    return text + "      &END NONBONDED\n"


def bond(a, b, k, r0):
    return (f"      &BOND\n        ATOMS {a} {b}\n        K [kcalmol*angstrom^-2] {k}\n"
            f"        R0 [angstrom] {r0}\n      &END BOND\n")


def bend(a, b, c, k, theta0):
    return (f"      &BEND\n        ATOMS {a} {b} {c}\n        K [kcalmol*rad^-2] {k}\n"
            f"        THETA0 [deg] {theta0}\n      &END BEND\n")


def mm(force_field, ewald):
    return (f"  &MM\n    &FORCEFIELD\n{force_field}    &END FORCEFIELD\n"
            f"    &POISSON\n      &EWALD\n{ewald}      &END EWALD\n    &END POISSON\n  &END MM\n")


def force_eval(force_field, ewald, subsys=""):
    return f"&FORCE_EVAL\n  METHOD FIST\n{mm(force_field, ewald)}{subsys}&END FORCE_EVAL\n"


def subsys(cell, coordinates, colvars="", extra=""):
    coord = f"    &COORD\n{coordinates}    &END COORD\n" if coordinates else ""
    return (f"  &SUBSYS\n    &CELL\n      ABC {cell} {cell} {cell}\n    &END CELL\n{colvars}{coord}{extra}"
            f"  &END SUBSYS\n")


NO_EWALD = "        EWALD_TYPE NONE\n"


def spme(gmax, alpha=0.5):
    return f"        ALPHA {alpha}\n        EWALD_TYPE SPME\n        GMAX {gmax}\n        O_SPLINE 6\n"


# --- force fields: bonded and Lennard-Jones terms are the same in both force evaluations ---
WATER_FF = (bend("H", "O", "H", 37.95, 113.24) + bond("O", "H", 529.581, 1.012)
            + lennard_jones([("O", "O", 0.1554253, 3.165492), ("O", "H", 0.0, 3.0), ("H", "H", 0.0, 3.0)], 6.0))
AMMONIA_FF = (bend("HC", "NH3", "HC", 44.0, 109.5) + bond("NH3", "HC", 403.0, 1.04)
              + lennard_jones([("NH3", "NH3", 0.2, 3.296), ("NH3", "HC", 0.0959, 1.848), ("HC", "HC", 0.046, 0.400)], 6.9))
ION_FF = (lennard_jones([("Na", "Na", 0.0, 1.0), ("Na", "Cl", 1.0, 2.6), ("Cl", "Cl", 0.0, 1.0)], 20.0)
          + "      &SPLINE\n        RCUT_NB [angstrom] 20.0\n      &END SPLINE\n")
WATER_CHARGES = [("O", -0.82), ("H", 0.41)]
NO_WATER_CHARGES = [("O", 0.0), ("H", 0.0)]


def water(colvars=""):
    return (force_eval(charges(WATER_CHARGES) + WATER_FF, spme(25), subsys(9.865, WATER, colvars)),
            force_eval(charges(NO_WATER_CHARGES) + WATER_FF, NO_EWALD))


def ammonia():
    kinds = "    &KIND NH3\n      ELEMENT N\n    &END KIND\n    &KIND HC\n      ELEMENT H\n    &END KIND\n"
    return (force_eval(charges([("NH3", -1.14), ("HC", 0.38)]) + AMMONIA_FF, spme(27),
                       subsys(13.858, AMMONIA, extra=kinds)),
            force_eval(charges([("NH3", 0.0), ("HC", 0.0)]) + AMMONIA_FF, NO_EWALD))


def ion_pair():
    """Na-Cl at 2.8 Angstrom, both ions at rest"""
    topology = "    &TOPOLOGY\n      CONN_FILE_FORMAT OFF\n    &END TOPOLOGY\n"
    return (force_eval(charges([("Na", 1.0), ("Cl", -1.0)]) + ION_FF, NO_EWALD,
                       subsys(40.0, "      Na 0.0 0.0 0.0\n      Cl 2.8 0.0 0.0\n", extra=topology)),
            force_eval(charges([("Na", 0.7), ("Cl", -0.7)]) + ION_FF, NO_EWALD))


def tip4p_water(bend_constant, fast_charge_factor=0.0):
    """Two TIP4P water molecules; the negative charge is on the virtual site MW with mass 0. The charges of the fast force
    evaluation are the full charges times fast_charge_factor."""
    bends = "".join(bend(a, b, c, bend_constant if (a, b, c) == ("HW", "OW", "HW") else 0.0, 104.52)
                    for a, b, c in (("HW", "OW", "HW"), ("HW", "OW", "MW"), ("MW", "HW", "OW"), ("MW", "HW", "HW"),
                                    ("OW", "HW", "HW"), ("OW", "MW", "HW"), ("HW", "MW", "HW")))
    bonds = "".join(bond(a, b, 600.0 if (a, b) == ("OW", "HW") else 0.0, 0.9572)
                    for a, b in (("OW", "HW"), ("OW", "MW"), ("HW", "HW"), ("HW", "MW")))
    pairs = [("OW", "OW", 0.155, 3.15365)]
    pairs += [(a, b, 0.0, 1.0) for a, b in (("OW", "MW"), ("OW", "HW"), ("HW", "HW"), ("HW", "MW"), ("MW", "MW"))]
    spline = "      &SPLINE\n        EMAX_SPLINE 1000000.0\n        RCUT_NB [angstrom] 12.0\n      &END SPLINE\n"
    force_field = bends + bonds + lennard_jones(pairs, 12.0) + spline
    kinds = "".join(f"    &KIND {k}\n      ELEMENT {e}\n      MASS {m}\n    &END KIND\n"
                    for k, e, m in (("OW", "O", 15.9994), ("HW", "H", 1.008), ("MW", "H", 0.0)))
    topology = ("    &TOPOLOGY\n      CONN_FILE_FORMAT PSF\n      CONN_FILE_NAME ../../start_structures/water_tip4p.psf\n"
                "      COORDINATE PDB\n      COORD_FILE_NAME ../../start_structures/water_tip4p.pdb\n    &END TOPOLOGY\n")
    return (force_eval(charges([("OW", 0.0), ("HW", 0.52), ("MW", -1.04)]) + force_field, NO_EWALD,
                       subsys(40.0, "", extra=kinds + topology)),
            force_eval(charges([("OW", 0.0), ("HW", 0.52*fast_charge_factor), ("MW", -1.04*fast_charge_factor)])
                       + force_field, NO_EWALD))


WATER_DIMER = """      O  3.000  3.000  3.000   H2O
      H  3.957  3.000  3.000   H2O
      H  2.760  3.927  3.000   H2O
      O  5.850  3.100  3.000   H2O
      H  6.150  2.650  3.790   H2O
      H  6.150  2.650  2.210   H2O
"""


def xtb_water_dimer():
    """Full force: GFN1-xTB (electronic structure); fast force: water force field without electrostatics"""
    text = ("&FORCE_EVAL\n  METHOD QUICKSTEP\n  &DFT\n    &QS\n      EPS_DEFAULT 1.0E-12\n      METHOD XTB\n      &XTB\n"
            "        DO_EWALD T\n      &END XTB\n    &END QS\n    &SCF\n      EPS_SCF 1.0E-8\n      MAX_SCF 100\n"
            "      SCF_GUESS MOPAC\n    &END SCF\n  &END DFT\n" + subsys(12.0, WATER_DIMER) + "&END FORCE_EVAL\n")
    return text, force_eval(charges(NO_WATER_CHARGES) + WATER_FF, NO_EWALD)


def qmmm_water_dimer():
    """Full force: first molecule AM1 (QM), second molecule force field (MM); fast force: force field for both"""
    dft = "  &DFT\n    &QS\n      METHOD AM1\n      &SE\n      &END SE\n    &END QS\n    &SCF\n      EPS_SCF 1.0E-8\n"
    dft += "      MAX_SCF 100\n      SCF_GUESS ATOMIC\n    &END SCF\n  &END DFT\n"
    qmmm = "  &QMMM\n    CENTER NEVER\n    ECOUPL NONE\n    &CELL\n      ABC 6.0 6.0 6.0\n    &END CELL\n    &QM_KIND H\n      MM_INDEX 2 3\n"
    qmmm += "    &END QM_KIND\n    &QM_KIND O\n      MM_INDEX 1\n    &END QM_KIND\n  &END QMMM\n"
    text = ("&FORCE_EVAL\n  METHOD QMMM\n" + dft + mm(charges(WATER_CHARGES) + WATER_FF, spme(40, 0.44)) + qmmm
            + subsys(20.0, WATER_DIMER) + "&END FORCE_EVAL\n")
    return text, force_eval(charges(NO_WATER_CHARGES) + WATER_FF, NO_EWALD)


# --- constraints and restraints ---
def distance(a, b):
    return f"    &COLVAR\n      &DISTANCE\n        ATOMS {a} {b}\n      &END DISTANCE\n    &END COLVAR\n"


def collective(extra=""):
    return f"    &COLLECTIVE\n      COLVAR 1\n      INTERMOLECULAR\n{extra}    &END COLLECTIVE\n"


def fixed(which, components="XYZ", extra=""):
    return f"    &FIXED_ATOMS\n      COMPONENTS_TO_FIX {components}\n      {which}\n{extra}    &END FIXED_ATOMS\n"


def restraint(k):
    return f"      &RESTRAINT\n        K {k}\n      &END RESTRAINT\n"


HBONDS = "    &HBONDS\n    &END HBONDS\n"
G3X3 = "    &G3X3\n      ATOMS 1 2 3\n      DISTANCES [angstrom] 1.0 1.0 1.633\n      MOLECULE 1\n    &END G3X3\n"
G4X6 = ("    &G4X6\n      ATOMS 1 2 3 4\n      DISTANCES 1.9275 1.9275 1.9275 3.1483 3.1483 3.1483\n"
        "      MOLECULE 1\n    &END G4X6\n")
RIGID_TIP4P = "    &G3X3\n      ATOMS 1 2 3\n      DISTANCES 1.89035 1.89035 3.0869\n      MOLECULE 1\n    &END G3X3\n"
VIRTUAL_SITE = "    &VIRTUAL_SITE\n      ATOMS 4 2 1 3\n      MOLECULE 1\n      PARAMETERS 0.128012065 0.128012065\n    &END VIRTUAL_SITE\n"
OXYGENS = "LIST " + " ".join(str(i) for i in range(1, 97, 3))

# name: (force evaluations, constraints, temperature in K, fixed atoms, fixed components)
SYSTEMS = {
    "ion_pair_fixed_na": (ion_pair(), fixed("LIST 1"), 0, [1], "xyz"),
    "water_fixed_oxygen": (water(), fixed("LIST 1"), 300, [1], "xyz"),
    "water_fixed_hydrogen": (water(), fixed("LIST 2"), 300, [2], "xyz"),
    "water_fixed_molecule": (water(), fixed("LIST 1..3"), 300, range(1, 4), "xyz"),
    "water_16_fixed_molecules": (water(), fixed("LIST 1..48"), 300, range(1, 49), "xyz"),
    "water_all_oxygens_fixed": (water(), fixed(OXYGENS), 300, range(1, 97, 3), "xyz"),
    **{f"water_fixed_molecule_{c}": (water(), fixed("LIST 1..3", c.upper()), 300, range(1, 4), c)
       for c in ("x", "y", "z", "xy", "xz", "yz")},
    "water_fixed_oxygen_and_distance": (water(distance(1, 16)), collective() + fixed("LIST 1"), 300, [1], "xyz"),
    "water_fixed_oxygen_and_o_h_bonds": (water(), HBONDS + fixed("LIST 1"), 300, [1], "xyz"),
    "water_fixed_oxygen_and_rigid_3x3": (water(), G3X3 + fixed("LIST 1"), 300, [1], "xyz"),
    "ammonia_fixed_nitrogen_and_rigid_4x6": (ammonia(), G4X6 + fixed("LIST 1"), 300, [1], "xyz"),
    "water_fixed_oxygen_and_distance_restraint": (water(distance(1, 16)), collective(restraint(0.01)) + fixed("LIST 1"),
                                                  300, [1], "xyz"),
    "xtb_dimer_fixed_oxygen": (xtb_water_dimer(), fixed("LIST 1"), 300, [1], "xyz"),
    "qmmm_dimer_fixed_mm_atoms": (qmmm_water_dimer(), fixed("MM_SUBSYS ATOMIC"), 300, range(4, 7), "xyz"),
    "qmmm_dimer_fixed_qm_atoms": (qmmm_water_dimer(), fixed("QM_SUBSYS ATOMIC"), 300, range(1, 4), "xyz"),
    "tip4p_rigid_virtual_site": (tip4p_water(0.0), RIGID_TIP4P + VIRTUAL_SITE, 100, [], ""),
    "tip4p_flexible_virtual_site": (tip4p_water(75.0), VIRTUAL_SITE, 100, [], ""),
    # full and fast force are the same: RESPA must give ordinary MD for every N
    "tip4p_virtual_site_same_force_twice": (tip4p_water(75.0, 1.0), VIRTUAL_SITE, 100, [], ""),
    "tip4p_virtual_site_and_fixed_oxygen": (tip4p_water(75.0), VIRTUAL_SITE + fixed("LIST 1"), 100, [1], "xyz"),
}
# nothing is fixed and no virtual site: restraints act on the full force only, the others are controls without change
CONTROLS = {
    "control_water_no_constraint": (water(), "", 300, [], ""),
    "control_water_distance": (water(distance(1, 16)), collective(), 300, [], ""),
    "control_water_position_restraint": (water(), fixed("LIST 1", extra=restraint(0.01)), 300, [], ""),
    "control_water_distance_restraint": (water(distance(1, 16)), collective(restraint(0.01)), 300, [], ""),
}


def motion(constraints, step, n_steps, temperature, respa, print_each, annealing="", constraint_init=""):
    text = "&MOTION\n"
    if constraints:
        text += f"  &CONSTRAINT\n    SHAKE_TOLERANCE 1.0E-10\n{constraint_init}{constraints}  &END CONSTRAINT\n"
    text += f"  &MD\n{annealing}    ENSEMBLE NVE\n    STEPS {n_steps}\n    TEMPERATURE {temperature}\n    TIMESTEP {step}\n"
    if respa:
        text += f"    &RESPA\n      FREQUENCY {respa}\n    &END RESPA\n"
    each = f"      &EACH\n        MD {print_each}\n      &END EACH\n"
    text += "  &END MD\n  &PRINT\n    &RESTART OFF\n    &END RESTART\n    &RESTART_HISTORY OFF\n    &END RESTART_HISTORY\n"
    for name in ("TRAJECTORY", "VELOCITIES", "FORCES"):
        text += f"    &{name} ON\n      FORMAT XYZ\n{each}    &END {name}\n"
    return text + "  &END PRINT\n&END MOTION\n"


def write(name, evaluations, motion_section, respa):
    full, fast = evaluations
    text = "&GLOBAL\n  PRINT_LEVEL LOW\n  PROJECT run\n  RUN_TYPE MD\n&END GLOBAL\n\n" + motion_section + "\n"
    if respa:
        text += "&MULTIPLE_FORCE_EVALS\n  FORCE_EVAL_ORDER 1 2\n&END MULTIPLE_FORCE_EVALS\n\n" + full + "\n" + fast
    else:
        text += full
    folder = HERE / "inputs" / name
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "run.inp").write_text(text)


def main():
    for name, (evaluations, constraints, temperature, _, _) in {**SYSTEMS, **CONTROLS}.items():
        for respa in (None, *INNER_STEPS):
            n = respa or 1
            section = motion(constraints, INNER_TIME_STEP*n, N_INNER//n, temperature, respa, PRINT_INTERVAL//n)
            write(f"{name}__respa_{n:02d}" if respa else f"{name}__ordinary_md", evaluations, section, respa)
    # additional runs, not counted: CONSTRAINT_INIT moves the atoms to the constrained geometry before the first step
    evaluations, temperature = tip4p_water(0.0, 1.0), 100
    for respa in (None, *INNER_STEPS):
        n = respa or 1
        section = motion(RIGID_TIP4P + VIRTUAL_SITE, INNER_TIME_STEP*n, N_INNER//n, temperature, respa, PRINT_INTERVAL//n,
                         constraint_init="    CONSTRAINT_INIT T\n")
        write(f"extra_constraint_init__respa_{n:02d}" if respa else "extra_constraint_init__ordinary_md", evaluations, section, respa)
    # additional runs, not counted: ANNEALING, 200 MD steps of 0.5 fs, velocities times 0.99 in every MD step
    for respa in (None, 1, 5):
        section = motion("", 0.5, 200, 300, respa, 200, annealing="    ANNEALING 0.99\n")
        write(f"extra_annealing__respa_{respa:02d}" if respa else "extra_annealing__ordinary_md", water(), section, respa)


if __name__ == "__main__":
    main()
