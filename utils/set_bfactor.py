#!/usr/bin/env python
"""
set_bfactor.py
Write a per-residue value (e.g. the SD of predicted CA shifts across the
ensemble) into the B-factor column of a structure, for colouring in PyMOL or
ChimeraX.

Typical use (inside the ucbshift2 environment)
    # straight from the UCBShift spreadsheet, CA sheet, SD column
    python set_bfactor.py fold_rrm1_zf1_withzn_model_0.cif \
        rrm1zf_X/rrm1zf_X_shifts.xlsx --sheet CA --column SD -o rrm1zf_CA_SD.pdb

    # or from a two-column text file (RESNUM  SD), tab, space or comma separated
    python set_bfactor.py S_638.pdb ca_sd.txt -o S_638_CA_SD.pdb

Input structure: PDB or mmCIF (.cif, e.g. the AlphaFold3 model_0.cif).
Output: PDB.

By default only CA atoms get the value; every other atom gets --fill (0).
Use --all-atoms to give every atom of the residue the value instead
(useful for colouring surfaces or sticks).
Residues absent from the table get --missing (default -1) so they stand out.
Only the chain given by --chain (default A) is changed; other chains, such as
the Zn ion in chain B of the AlphaFold3 model, get --fill.
"""

from __future__ import print_function

import argparse
import os
import sys

import pandas as pd


def read_table(path, sheet, column):
    ext = os.path.splitext(path)[1].lower()
    if ext in (".xlsx", ".xls"):
        df = pd.read_excel(path, sheet_name=sheet)
    else:
        df = pd.read_csv(path, sep=None, engine="python")
    df.columns = [str(c).strip() for c in df.columns]
    if "RESNUM" not in df.columns:
        # headerless two-column file
        df = pd.read_csv(path, sep=None, engine="python", header=None,
                         names=["RESNUM", column])
    if column not in df.columns:
        sys.exit("Column '%s' not found. Columns: %s" % (column, list(df.columns)))
    df = df[["RESNUM", column]].copy()
    df["RESNUM"] = pd.to_numeric(df["RESNUM"], errors="coerce")
    df[column] = pd.to_numeric(df[column], errors="coerce")
    df = df.dropna()
    return {int(r): float(v) for r, v in zip(df["RESNUM"], df[column])}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("structure", help="PDB or mmCIF file")
    ap.add_argument("table", help="xlsx, csv, tsv or whitespace table with RESNUM and a value column")
    ap.add_argument("-o", "--output", required=True, help="output PDB")
    ap.add_argument("--column", default="SD", help="value column (default SD)")
    ap.add_argument("--sheet", default="CA", help="sheet name for xlsx input (default CA)")
    ap.add_argument("--atom", default="CA", help="atom that receives the value (default CA)")
    ap.add_argument("--all-atoms", action="store_true",
                    help="give every atom of the residue the value")
    ap.add_argument("--chain", default="A", help="chain to label (default A)")
    ap.add_argument("--fill", type=float, default=0.0, help="value for other atoms (default 0)")
    ap.add_argument("--missing", type=float, default=-1.0,
                    help="value for residues not in the table (default -1)")
    args = ap.parse_args()

    from Bio.PDB import PDBParser, MMCIFParser, PDBIO

    values = read_table(args.table, args.sheet, args.column)
    print("Values read: %d residues (%d-%d), range %.3f-%.3f"
          % (len(values), min(values), max(values), min(values.values()), max(values.values())))

    if args.structure.lower().endswith((".cif", ".mmcif")):
        s = MMCIFParser(QUIET=True).get_structure("s", args.structure)
    else:
        s = PDBParser(QUIET=True).get_structure("s", args.structure)
    model = next(iter(s))  # first model only

    labelled, missing, no_atom = 0, [], []
    for chain in model:
        for res in chain:
            target = chain.id == args.chain and res.id[0] == " "
            resnum = res.id[1]
            val = values.get(resnum) if target else None
            if target and val is None:
                missing.append(resnum)
            if target and not args.all_atoms and args.atom not in res:
                no_atom.append(resnum)
            for atom in res:
                if not target:
                    atom.set_bfactor(args.fill)
                elif args.all_atoms or atom.get_id() == args.atom:
                    atom.set_bfactor(args.missing if val is None else val)
                    if val is not None and atom.get_id() == args.atom:
                        labelled += 1
                else:
                    atom.set_bfactor(args.fill)

    io = PDBIO()
    io.set_structure(model)
    io.save(args.output)

    print("Labelled %s atoms: %d" % (args.atom, labelled))
    if missing:
        print("Residues in chain %s without a value (set to %g): %s"
              % (args.chain, args.missing, missing))
    if no_atom:
        print("Residues without atom %s: %s" % (args.atom, no_atom))
    unused = sorted(set(values) - {r.id[1] for c in model if c.id == args.chain for r in c})
    if unused:
        print("Table residues not found in chain %s: %s" % (args.chain, unused))
    print("Wrote %s" % args.output)


if __name__ == "__main__":
    main()
