"""Add CO2 (co2_epm2.itp) to an fftool/CL&P GROMACS topology: python3 make_top.py topol.top topol_co2.top [n]
(n CO2 molecules, default 1; step 4.4 uses 10 in the box, and 11 for the Widom insertion of one more)

- atom types CO2C, CO2O (EPM2 Lennard-Jones, as virtual sites) and CO2M (mass sites, no interactions) go into
  [ atomtypes ];
- [ nonbond_params ] with Lorentz-Berthelot cross terms between the CO2 sites and every ion atom type, because EPM2
  was fitted with that rule while CL&P mixes geometrically (direct space only: the LJ-PME mesh uses the geometric
  rule for all pairs, as in step 4.1);
- the CO2 molecule type before [ system ], and "CO2 n" at the end of [ molecules ].
Plain Python 3, no other packages.
"""
import re
import sys

KB = 0.008314462618  # kJ/mol/K
CO2_TYPES = {  # name: (at.num, sigma nm, epsilon kJ/mol, ptype)
    "CO2C": (6, 0.2757, 28.129 * KB, "V"),
    "CO2O": (8, 0.3033, 80.507 * KB, "V"),
    "CO2M": (0, 0.0, 0.0, "A"),
}


def main(src, dst, n_co2=1):
    lines = open(src).read().splitlines(keepends=True)
    out, section, ion_types, done_types = [], None, {}, False
    for line in lines:
        m = re.match(r"\s*\[\s*(\w+)\s*\]", line)
        if m:
            new = m.group(1)
            if section == "atomtypes" and not done_types:  # leaving [ atomtypes ]: add CO2 types and cross terms
                out += [f"{n:<6s}{z:3d}  0.0000  0.000000  {p}  {s:.5e}  {e:.5e}   ; CO2 EPM2\n"
                        for n, (z, s, e, p) in CO2_TYPES.items()]
                out.append("\n[ nonbond_params ]\n; i  j  func  sigma  epsilon   (Lorentz-Berthelot, CO2 EPM2 with the ions)\n")
                for n in ("CO2C", "CO2O"):
                    _, s1, e1, _ = CO2_TYPES[n]
                    for t, (s2, e2) in ion_types.items():
                        out.append(f"{n:<6s}{t:<6s}1  {(s1 + s2) / 2:.5e}  {(e1 * e2) ** 0.5:.5e}\n")
                out.append("\n")
                done_types = True
            if new == "system":
                out.append(f'#include "co2_epm2.itp"\n\n')
            section = new
        elif section == "atomtypes" and line.strip() and not line.lstrip().startswith(";"):
            f = line.split()
            ion_types[f[0]] = (float(f[5]), float(f[6]))
        out.append(line)
    assert done_types and ion_types, "no [ atomtypes ] section found"
    if not out[-1].endswith("\n"):
        out[-1] += "\n"
    out.append(f"CO2                {int(n_co2)}\n")
    open(dst, "w").writelines(out)
    print(f"{dst}: {int(n_co2)} CO2 added, {len(ion_types)} ion atom types, {2 * len(ion_types)} Lorentz-Berthelot cross terms")


if __name__ == "__main__":
    main(*sys.argv[1:4])
