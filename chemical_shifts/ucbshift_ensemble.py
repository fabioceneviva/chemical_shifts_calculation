#!/usr/bin/env python
"""
ucbshift_ensemble.py
Predict backbone chemical shifts for every structure of a CS-Rosetta ensemble
with UCBShift 2.0, then collect CA, CB, C (CO), N and H (NH) into a spreadsheet.

Run inside the ucbshift2 environment (section 2 of your setup notes) on NMRbox.

Typical use
    python ucbshift_ensemble.py rosetta_models/ --pH 7.2 -o FF1_ensemble

Input can be a directory of PDB files, one or more PDB files, or a multi-MODEL
PDB; multi-model files are split into one conformer per file.

Output directory (-o) contains
    prepared/        cleaned + hydrogenated conformers actually used
    logs/            Reduce logs and the UCBShift batch log
    csv/             one UCBShift CSV per conformer
    <name>_shifts.xlsx   spreadsheet (CSV files instead if openpyxl is missing)

Spreadsheet sheets
    CA, CB, CO, N, NH   residues x conformers, plus Mean, SD and N columns
    All_long            one row per conformer and residue, all five atoms
    Run_info            settings used
Missing predictions are left blank (never zero), e.g. CB of glycine,
H of proline and of the N-terminal residue.
"""

from __future__ import print_function

import argparse
import glob
import os
import re
import shutil
import subprocess
import sys

import pandas as pd

# UCBShift atom name -> label you asked for
ATOMS = [("CA", "CA"), ("CB", "CB"), ("C", "CO"), ("N", "N"), ("H", "NH")]


def natural_key(s):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", s)]


def collect_inputs(paths):
    files = []
    for p in paths:
        if os.path.isdir(p):
            for ext in ("*.pdb", "*.PDB"):
                files.extend(glob.glob(os.path.join(p, ext)))
        elif os.path.isfile(p):
            files.append(p)
        else:
            sys.exit("Input not found: %s" % p)
    files = sorted(set(os.path.abspath(f) for f in files), key=natural_key)
    if not files:
        sys.exit("No PDB files found in the input.")
    return files


def split_models(pdb_path):
    """Return list of (label, atom_lines). Keeps ATOM records only, which
    drops Rosetta score tables, REMARKs and ligands."""
    stem = os.path.splitext(os.path.basename(pdb_path))[0]
    stem = re.sub(r"[^A-Za-z0-9_.-]", "_", stem)
    models, current, n_model = [], [], 0
    saw_model = False
    with open(pdb_path) as fh:
        for line in fh:
            rec = line[:6]
            if rec.startswith("MODEL"):
                saw_model = True
                current = []
            elif rec.startswith("ENDMDL"):
                n_model += 1
                models.append(current)
                current = []
            elif rec == "ATOM  ":
                current.append(line.rstrip("\n"))
    if not saw_model:
        models = [current]
    elif current:
        models.append(current)
    models = [m for m in models if m]
    if len(models) == 1:
        return [(stem, models[0])]
    return [("%s_m%03d" % (stem, i + 1), m) for i, m in enumerate(models)]


def count_h(lines):
    n = 0
    for l in lines:
        elem = l[76:78].strip() if len(l) >= 78 else ""
        name = l[12:16].strip()
        if elem == "H" or (not elem and name.lstrip("0123456789").startswith("H")):
            n += 1
    return n


def write_pdb(path, lines):
    with open(path, "w") as fh:
        for l in lines:
            fh.write(l + "\n")
        fh.write("TER\nEND\n")


def run_reduce(reduce_exe, src, dst, log):
    """Strip existing hydrogens and rebuild them, so every conformer gets the
    same hydrogen naming. Reduce often exits non-zero after a successful run,
    so success is judged from the output file."""
    trimmed = dst + ".trim.tmp"
    with open(log, "w") as lg:
        with open(trimmed, "w") as out:
            subprocess.call([reduce_exe, "-Trim", src], stdout=out, stderr=lg)
        lg.write("\n---- BUILD ----\n")
        with open(dst, "w") as out:
            subprocess.call([reduce_exe, "-BUILD", trimmed], stdout=out, stderr=lg)
    os.remove(trimmed)
    with open(dst) as fh:
        lines = [l.rstrip("\n") for l in fh if l.startswith("ATOM  ")]
    if not lines:
        raise RuntimeError("Reduce produced no atoms for %s; see %s" % (src, log))
    write_pdb(dst, lines)  # drop Reduce's USER records
    return lines


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="+", help="PDB directory, PDB files or multi-model PDB")
    ap.add_argument("-o", "--outdir", default="ucbshift_ensemble", help="output directory")
    ap.add_argument("--pH", type=float, default=7.0, help="pH passed to UCBShift (default 7.0)")
    ap.add_argument("--mode", choices=["x", "full"], default="x",
                    help="x = structure-based UCBShift-X (default); "
                         "full = combined UCBShift (adds reference transfer)")
    ap.add_argument("--hydrogens", choices=["reduce", "keep"], default="reduce",
                    help="reduce = strip and rebuild H with Reduce (default); "
                         "keep = use hydrogens already in the Rosetta files")
    ap.add_argument("--ucb", default=os.environ.get(
        "UCB", os.path.expanduser("~/softwares/UCBShift2")),
        help="UCBShift directory (default $UCB or ~/softwares/UCBShift2)")
    ap.add_argument("--reduce", default="reduce", help="Reduce executable")
    ap.add_argument("--limit", type=int, default=0,
                    help="process only the first N conformers (pilot test)")
    ap.add_argument("--collect-only", action="store_true",
                    help="skip prediction; rebuild the spreadsheet from existing CSVs")
    args = ap.parse_args()

    args.ucb = os.path.abspath(os.path.expanduser(args.ucb))
    cspred = os.path.join(args.ucb, "CSpred.py")
    if not os.path.isfile(cspred):
        sys.exit("CSpred.py not found at %s (set --ucb or $UCB)" % cspred)
    if sys.version_info[:2] != (3, 7):
        print("WARNING: running Python %s; the ucbshift2 env uses 3.7. "
              "Did you run the session block?" % sys.version.split()[0])

    out = os.path.abspath(args.outdir)
    prep_dir, log_dir, csv_dir = [os.path.join(out, d) for d in ("prepared", "logs", "csv")]
    for d in (out, prep_dir, log_dir, csv_dir):
        if not os.path.isdir(d):
            os.makedirs(d)

    # ---- 1. split and prepare conformers ---------------------------------
    conformers = []  # (label, prepared_path)
    seen = set()
    for f in collect_inputs(args.inputs):
        for label, lines in split_models(f):
            if label in seen:
                sys.exit("Duplicate conformer name %s; rename input files." % label)
            seen.add(label)
            conformers.append((label, f, lines))
    if args.limit:
        conformers = conformers[:args.limit]
    print("Conformers: %d" % len(conformers))

    prepared = []
    if not args.collect_only:
        if args.hydrogens == "reduce" and shutil.which(args.reduce) is None:
            sys.exit("Reduce not found on PATH (use --reduce or --hydrogens keep)")
        for label, src, lines in conformers:
            dst = os.path.join(prep_dir, label + ".pdb")
            if os.path.isfile(os.path.join(csv_dir, label + ".csv")):
                prepared.append((label, dst))
                continue  # already predicted: resume
            raw = os.path.join(prep_dir, label + ".raw.tmp")
            write_pdb(raw, lines)
            if args.hydrogens == "reduce":
                new = run_reduce(args.reduce, raw, dst,
                                 os.path.join(log_dir, label + "_reduce.log"))
            else:
                shutil.move(raw, dst)
                new = lines
            if os.path.exists(raw):
                os.remove(raw)
            nh = count_h(new)
            if nh == 0:
                print("WARNING: %s has no hydrogens; UCBShift will likely skip "
                      "residues (Hbond KeyError)." % label)
            prepared.append((label, dst))

        # ---- 2. run UCBShift in batch on what is not yet done -------------
        todo = [(l, p) for l, p in prepared
                if not os.path.isfile(os.path.join(csv_dir, l + ".csv"))]
        print("To predict: %d (already done: %d)" % (len(todo), len(prepared) - len(todo)))
        if todo:
            list_file = os.path.join(out, "pdb_list.txt")
            with open(list_file, "w") as fh:
                for _, p in todo:
                    fh.write("%s %.2f\n" % (p, args.pH))
            cmd = [sys.executable, cspred, list_file, "--batch", "--pH", str(args.pH),
                   "-o", csv_dir]
            if args.mode == "x":
                cmd.append("--shiftx_only")
            log = os.path.join(log_dir, "ucbshift_batch.log")
            print("Running: %s\n(log: %s)" % (" ".join(cmd), log))
            with open(log, "a") as lg:
                status = subprocess.call(cmd, stdout=lg, stderr=subprocess.STDOUT,
                                         cwd=args.ucb)
            print("UCBShift exit status %d" % status)
    else:
        prepared = [(l, os.path.join(prep_dir, l + ".pdb")) for l, _, _ in conformers]

    # ---- 3. collect -------------------------------------------------------
    suffix = "_X" if args.mode == "x" else "_UCBShift"
    long_rows, missing = [], []
    for label, _ in prepared:
        csv = os.path.join(csv_dir, label + ".csv")
        if not os.path.isfile(csv) or os.path.getsize(csv) == 0:
            missing.append(label)
            continue
        d = pd.read_csv(csv)
        if d.empty or "RESNUM" not in d:
            missing.append(label)
            continue
        part = pd.DataFrame({"Structure": label,
                             "RESNUM": pd.to_numeric(d["RESNUM"], errors="coerce"),
                             "RESNAME": d["RESNAME"]})
        for ucb_atom, out_name in ATOMS:
            col = ucb_atom + suffix
            part[out_name] = pd.to_numeric(d[col], errors="coerce") if col in d else float("nan")
        long_rows.append(part)

    if missing:
        print("WARNING: no usable CSV for %d conformer(s): %s"
              % (len(missing), ", ".join(missing[:10]) + (" ..." if len(missing) > 10 else "")))
        print("Check %s" % os.path.join(log_dir, "ucbshift_batch.log"))
    if not long_rows:
        sys.exit("No predictions to collect.")

    long_df = pd.concat(long_rows, ignore_index=True)
    long_df = long_df.dropna(subset=["RESNUM"])
    long_df["RESNUM"] = long_df["RESNUM"].astype(int)
    order = sorted(long_df["Structure"].unique(), key=natural_key)
    names = long_df.groupby("RESNUM")["RESNAME"].first()

    sheets = {}
    for _, out_name in ATOMS:
        w = long_df.pivot_table(index="RESNUM", columns="Structure", values=out_name,
                                aggfunc="first", dropna=False)
        w = w.reindex(columns=order)
        vals = w.copy()
        w.insert(0, "RESNAME", names.reindex(w.index))
        w["Mean"] = vals.mean(axis=1)
        w["SD"] = vals.std(axis=1, ddof=1)
        w["N"] = vals.count(axis=1)
        sheets[out_name] = w.reset_index()

    info = pd.DataFrame({"Setting": ["UCBShift dir", "Mode", "Column suffix", "pH",
                                     "Hydrogens", "Conformers collected", "Missing"],
                         "Value": [args.ucb, args.mode, suffix, args.pH, args.hydrogens,
                                   len(order), ", ".join(missing) or "none"]})
    try:
        commit = subprocess.check_output(["git", "-C", args.ucb, "rev-parse", "HEAD"],
                                         stderr=subprocess.DEVNULL).decode().strip()
        info.loc[len(info)] = ["UCBShift commit", commit]
    except Exception:
        pass

    base = os.path.join(out, os.path.basename(out.rstrip("/")) + "_shifts")
    try:
        import openpyxl  # noqa: F401
        with pd.ExcelWriter(base + ".xlsx", engine="openpyxl") as xw:
            for name, df in sheets.items():
                df.to_excel(xw, sheet_name=name, index=False, float_format="%.3f")
            long_df.to_excel(xw, sheet_name="All_long", index=False, float_format="%.3f")
            info.to_excel(xw, sheet_name="Run_info", index=False)
        print("Spreadsheet: %s.xlsx" % base)
    except ImportError:
        for name, df in sheets.items():
            df.to_csv("%s_%s.csv" % (base, name), index=False, float_format="%.3f")
        long_df.to_csv(base + "_All_long.csv", index=False, float_format="%.3f")
        info.to_csv(base + "_Run_info.csv", index=False)
        print("openpyxl not installed, wrote CSV files %s_*.csv" % base)
        print("For a single .xlsx: python -m pip install 'openpyxl==3.1.2' "
              "then rerun with --collect-only")


if __name__ == "__main__":
    main()
