# chemical_shifts_calculation

Predict backbone chemical shifts (CA, CB, CO, N, NH) for every structure in a
protein ensemble with [UCBShift 2.0](https://github.com/THGLab/CSpred), collect
them in one spreadsheet, and map the results onto a structure.

## Contents

| Path | What it does |
|---|---|
| `chemical_shifts/ucbshift_ensemble.py` | Prepares each conformer, runs UCBShift, and writes the spreadsheet |
| `chemical_shifts/ucb_activation.sh` | Activates the `ucbshift2` environment and sets `$UCB` |
| `chemical_shifts/run_ucb.sh` | Example run (FF1, pH 6.0) |
| `utils/set_bfactor.py` | Writes per-residue values, such as the CA shift SD, into the B-factor column for coloring in PyMOL or ChimeraX |
| `docs/UCB_shift_tutorial.md` | Installing, testing and troubleshooting UCBShift on NMRbox |

## Requirements

- UCBShift 2.0 and its trained models, by default in `~/softwares/UCBShift2`
- The `ucbshift2` environment (Python 3.7)
- [Reduce](https://github.com/rlabduke/reduce) on the `PATH`
- `openpyxl` for `.xlsx` output (without it, CSV files are written)

See `docs/UCB_shift_tutorial.md` for installation.

## Usage

Run these from the top folder of this repository.

**1. Activate the environment** in each new terminal. Use `source`, not `bash`:

```bash
source chemical_shifts/ucb_activation.sh
```

**2. Test on two conformers**, then run the full ensemble:

```bash
python chemical_shifts/ucbshift_ensemble.py /path/to/models/ --pH 6.0 -o FF1_pilot --limit 2
python chemical_shifts/ucbshift_ensemble.py /path/to/models/ --pH 6.0 -o FF1_ucb
```

The input can be a folder of PDB files, individual PDB files, or a multi-model
PDB. Set `--pH` to match your experiment.

**3. Color a structure** by the spread of the CA shifts:

```bash
python utils/set_bfactor.py model.pdb FF1_ucb/FF1_ucb_shifts.xlsx --sheet CA --column SD -o model_CA_SD.pdb
```

Add `--help` to either Python script to see all options.

## Output

| Path | Contents |
|---|---|
| `<name>/<name>_shifts.xlsx` | One sheet per atom (residues x conformers, with mean, SD and N), plus `All_long` and `Run_info` |
| `<name>/csv/` | UCBShift output for each conformer |
| `<name>/prepared/` | Structures used for the prediction |
| `<name>/logs/` | Reduce and UCBShift logs |

## Notes

- **Use a new `-o` name when you change the pH, mode, hydrogens or input
  structures.** Conformers that already have a CSV are skipped, so reusing a
  folder keeps the old predictions.
- Only `ATOM` records are used, so ligands and ions such as Zn are ignored.
- Means and SDs are unweighted across conformers.
- Missing predictions are left blank, for example CB of glycine and H of proline.
