"""Print a verified fixed-ion SCF input or a regrouped band input. Never runs QE."""
import argparse
import hashlib
import json

import controls

PREFIX = {
    "R05-010": "fix175_d24_r05_s10",
    "R10-005": "fix175_d24_r10_s05",
    "Y": "fix175_d24_te36y_s05_fresh",
    "Z": "fix175_d24_te36z_s05",
    "H": "fix175_d24_te36_s05",
}
POINTS_PER_BATCH = 16


def scf(name, record):
    positions, _ = controls.structures()
    coords = "".join(atom + " " + " ".join(map(str, xyz)) + "\n"
                     for atom, xyz in zip(["W", "W"] + ["Te"] * 4, positions[name]))
    text = f"""&CONTROL
 calculation='scf',prefix='{PREFIX[name]}',restart_mode='from_scratch'
 pseudo_dir='../inputs/pseudo',outdir='./scratch',disk_io='medium'
 max_seconds=10800,tprnfor=.true.,tstress=.true.,verbosity='high'
/
&SYSTEM
 ibrav=0,nat=6,ntyp=2,nbnd=148,ecutwfc=90,ecutrho=360
 noncolin=.true.,lspinorb=.true.,occupations='smearing',smearing='mv',degauss={record['mv_Ry']}
/
&ELECTRONS
 conv_thr=1.0d-11,mixing_beta=0.4
/
ATOMIC_SPECIES
W 183.84 W_nc_stringent.upf
Te 127.60 Te_nc_stringent.upf
CELL_PARAMETERS (bohr)
6.69915734235 0.0 0.0
0.0 11.890948714 0.0
0.0 0.0 37.794522493
ATOMIC_POSITIONS (bohr)
{coords}K_POINTS automatic
24 12 1 0 0 0
"""
    if hashlib.sha256(text.encode("ascii")).hexdigest() != record["input_sha256"]:
        raise ValueError(f"SCF input digest differs for {name}")
    return text


def bands(name, record, points, batch):
    """Regroup the momenta saved in the case table, without repeats."""
    n = POINTS_PER_BATCH
    count = (len(points) + n - 1) // n
    if not 1 <= batch <= count:
        raise ValueError(f"Choose a batch from 1 through {count}")
    group = points[(batch - 1)*n:batch*n]
    body = scf(name, record).split("&SYSTEM\n")[1].split("K_POINTS automatic")[0]
    body = body.replace("conv_thr=1.0d-11,mixing_beta=0.4",
                        "conv_thr=1.0d-9,diago_thr_init=1.0d-9,diago_full_acc=.true.")
    header = f"""&CONTROL
 calculation='bands',prefix='{PREFIX[name]}_b{batch:03d}',restart_mode='from_scratch'
 pseudo_dir='../../inputs/pseudo',outdir='./scratch',disk_io='nowf'
 max_seconds=600,tprnfor=.false.,tstress=.false.,verbosity='high'
/
&SYSTEM
{body}K_POINTS crystal
{len(group)}
"""
    ticks = controls.relaxed.TICKS
    return header + "".join(f"{x/ticks:.15f} {y/ticks:.15f} 0 1\n" for x, y in group)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=PREFIX)
    parser.add_argument("--bands", type=int, metavar="BATCH", help="One-based batch number")
    args = parser.parse_args()
    controls.relaxed._check_files(controls.HERE)
    cases = json.loads((controls.HERE / "controls.json").read_text(encoding="ascii"))
    controls.check_sites(cases)
    record = cases[args.case]
    if args.bands is None:
        print(scf(args.case, record), end="")
        return
    with (controls.HERE / record["bands_table"]).open(encoding="ascii") as stream:
        points = sorted(controls.relaxed._read_edges(stream))
    try:
        print(bands(args.case, record, points, args.bands), end="")
    except ValueError as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
