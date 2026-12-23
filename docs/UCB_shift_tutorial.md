UCBShift 2.0 on NMRbox
Predicting protein chemical shifts from PDB structures
=====================================================

Host used for setup    lead.nmrbox.org, Ubuntu 20.04, Bash, x86-64
Software directory     ~/softwares/UCBShift2
Python environment     ~/softwares/micromamba/envs/ucbshift2

Where to begin
--------------
Existing installation on lead    Start at 2, then go directly to 4.
Fresh installation               Follow 1 through 4 in order.
Routine FF1 predictions          Use 2, 5 and 6 after validating 4.

Your installation has Python 3.7.12 and all 141 model files. The first
1UBQ run skipped every residue. A successful prediction with hydrogens
still needs to be confirmed. Section 4 tests this without changing the
original structure.

Open a terminal in NMRbox. Copy only the lines between BEGIN and END,
excluding the markers. Paste each block as a unit. Stop if a step fails.
Never copy the terminal prompt. If you see >>>, type exit() and press
Enter to return to Bash. Commands use your own home directory and need
no administrator privileges.


1. Install Micromamba and create the environment once
-----------------------------------------------------
Skip this section if the environment already exists. The default python
on lead was Python 2.7. Use the isolated interpreter for this application.
Allow space for the 3.6 GB archive, 9.2 GB of unpacked models, the code,
the database and working files. The observed project size was 14 GB
before any further database expansion. Check your home allocation separately
from the scratch quota.

BEGIN
df -h "$HOME"
quota -s
command -v git curl wget unzip reduce
mkdir -p "$HOME/softwares/micromamba"
cd "$HOME/softwares/micromamba"
curl -fLsS https://micro.mamba.pm/api/micromamba/linux-64/latest -o micromamba.tar.bz2
tar -xjf micromamba.tar.bz2 bin/micromamba
./bin/micromamba --version
export MAMBA_ROOT_PREFIX="$HOME/softwares/micromamba"
"$MAMBA_ROOT_PREFIX/bin/micromamba" create -n ucbshift2 -c conda-forge python=3.7 pip -y
END


2. Start a session in any new Bash terminal
-------------------------------------------
Run this block each time you open a terminal. It also defines UCB, the
path used below. If the environment is already active, you may repeat it.

BEGIN
export UCB="$HOME/softwares/UCBShift2"
export MAMBA_ROOT_PREFIX="$HOME/softwares/micromamba"
export PATH="$MAMBA_ROOT_PREFIX/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
micromamba activate ucbshift2
export PYTHONNOUSERSITE=1
unset PYTHONPATH
command -v python
python --version
command -v reduce
END

Check that the Python path ends in /envs/ucbshift2/bin/python and that
Python reports 3.7.x. On lead, Reduce was /usr/software/bin/reduce.
These settings apply only to this terminal. If you already have the
repository and 141 models, continue with section 4.


3. Install UCBShift and the models once
---------------------------------------
Run the clone command only if the destination does not already exist.

BEGIN
git clone https://github.com/THGLab/CSpred.git "$UCB"
cd "$UCB"
git rev-parse HEAD
python -m pip install "setuptools==67.8.0"
python -m pip install "scipy==1.5.4" -r requirements.txt
python -m pip check
END

Expect "No broken requirements found." Keep the pinned versions, especially
scikit-learn 0.22 and Biopython 1.74. The repository on lead included
BLAST+, mTM-align and mkdssp. Leave those files in place.

Download the authors' model archive and verify it before extracting.
Use the same wget command to resume an interrupted download.

BEGIN
cd "$UCB"
wget -c "https://zenodo.org/records/15375968/files/models.zip" -O models.zip
echo "4277a147ca38140818478370f229e34d  models.zip" | md5sum -c -
END

Proceed only if the checksum reports OK. This checksum is specific to
Zenodo record 15375968. Load model files only from a trusted source.

BEGIN
mkdir -p models
unzip -jn models.zip '*.sav' -d models
find models -maxdepth 1 -name '*.sav' | wc -l
END

Expect 141 files directly inside models. The -n option preserves existing
files. If extraction was interrupted, check for partial files before reuse.


4. Validate the installation with ubiquitin (1UBQ)
--------------------------------------------------
First check startup. The first import may unpack the reference database.

BEGIN
cd "$UCB"
python -m pip check
python CSpred.py --help
mkdir -p "$UCB/test"
cd "$UCB/test"
test -s 1UBQ.pdb || curl -fLsS https://files.rcsb.org/download/1UBQ.pdb -o 1UBQ.pdb
grep -c '^ATOM' 1UBQ.pdb
END

4a. Prepare a separate PDB containing explicit hydrogens

The original 1UBQ test reported missing hydrogens and Hbond KeyError for
all 76 residues. The model received zero rows. Adding hydrogens is the
first corrective test. The pH option does not add atoms to the PDB.
Reduce -BUILD may also reorient some side chains. Preserve the input
and examine the log, especially for structures prepared for NMR.

BEGIN
reduce -BUILD 1UBQ.pdb > 1UBQ_H.pdb 2> reduce.log
tail -20 reduce.log
awk '/^ATOM  / {a++; if (substr($0,77,2) ~ /H/) h++} END {print "Protein atoms",a+0,"Hydrogens",h+0}' 1UBQ_H.pdb
grep '^ATOM' 1UBQ_H.pdb | head -25
END

Confirm that the output contains protein atoms and many hydrogens.
If the count is zero, inspect the atom names and element columns and
read reduce.log before continuing. Some PDB writers omit element fields.

4b. Run the structure-based predictor (UCBShift-X)

BEGIN
cd "$UCB/test"
time python "$UCB/CSpred.py" 1UBQ_H.pdb --shiftx_only --pH 7.0 -o 1UBQ_H_X.csv > run_X.log 2>&1
echo "Prediction exit status $?"
tail -20 run_X.log
grep -c 'Hbond KeyError' run_X.log
END

The exit status should be 0. A grep count of 0 means no matching errors.
If the run failed, go to section 7. Do not interpret an old CSV left
over from a previous run. Use a fresh output name for each comparison.

4c. Check residue coverage and numerical predictions

Paste through the final PY line, keeping the indentation as shown.

BEGIN
python - <<'PY'
import pandas as pd
d = pd.read_csv("1UBQ_H_X.csv")
print("Rows and columns", d.shape)
print("Headers", list(d.columns))
print(d.iloc[:5, :10].to_string(index=False))
if "RESNUM" in d:
    seen = set(pd.to_numeric(d.RESNUM, errors="coerce").dropna().astype(int))
    print("Missing ubiquitin positions", sorted(set(range(1,77)) - seen))
cols = [c for c in d if c.endswith("_X")]
if cols:
    print("Numeric predictions per atom")
    print(d[cols].apply(pd.to_numeric, errors="coerce").count())
PY
END

Check coverage against residues 1 through 76 and look for populated
backbone columns. Investigate widespread missing values. A particular
atom can be absent for chemical reasons, such as C-beta in glycine.
A successful run checks software operation. Assess prediction accuracy
separately using experimental shifts.

4d. Test the combined predictor

BEGIN
time python "$UCB/CSpred.py" 1UBQ_H.pdb --pH 7.0 -o 1UBQ_H_full.csv > run_full.log 2>&1
echo "Prediction exit status $?"
tail -20 run_full.log
head -1 1UBQ_H_full.csv | tr ',' '\n' | head -40
END

The combined run also exercises the reference search. Check the log for
alignment failures and the CSV for populated transfer columns. To isolate
the transfer module, run the following optional test.

BEGIN
python "$UCB/CSpred.py" 1UBQ_H.pdb --shifty_only --pH 7.0 -o 1UBQ_H_Y.csv
END


5. Predict shifts for your own protein
--------------------------------------
Run section 2 first. In the terminal, change to the directory containing
your PDB. The example assumes FF1.pdb and an experimental pH of 7.2.
Replace both as appropriate. Use simple filenames without spaces.

Use one conformer per PDB. For NMR or Rosetta files, inspect the existing
hydrogens, atom names and protonation states before rebuilding anything.
If the input already has suitable explicit hydrogens, use it directly
in the prediction command. Otherwise prepare a separate file as in 4a.

BEGIN
reduce -BUILD FF1.pdb > FF1_H.pdb 2> FF1_reduce.log
tail -20 FF1_reduce.log
END

After checking the hydrogenated structure, run the prediction.

BEGIN
python "$UCB/CSpred.py" FF1_H.pdb --shiftx_only --pH 7.2 -o FF1_X.csv
head -1 FF1_X.csv | tr ',' '\n'
END

Choose a mode according to the question.

  --shiftx_only    Structure-based machine learning. Useful when comparing
                   FF1 conformers without transferring reference shifts.
  --shifty_only    Transfer from aligned reference proteins.
  Neither flag     Combined UCBShift prediction.

In the CSV, inspect RESNUM and RESNAME before matching assignments.
Typical suffixes are _X for structure predictions, _Y for transfer and
_UCBShift for combined predictions. Shifts are in ppm. Use the actual
headers to identify available side-chain and methyl sites. Check atom
naming, residue numbering and experimental referencing before comparing
predicted and experimental values. Keep missing values separate from zero.


6. Run an ensemble in batch mode
--------------------------------
Start in a project directory containing a subdirectory called prepared.
Put one hydrogen-checked conformer per file there, with unique names
ending in lowercase .pdb. Use consistent hydrogen preparation across
the ensemble. Test two conformers before launching the full set.

BEGIN
find prepared -maxdepth 1 -type f -name '*.pdb' | sort > pdb_list.txt
wc -l pdb_list.txt
head -2 pdb_list.txt > pilot.txt
cat pilot.txt
END

Check that the list contains the intended files. Avoid blank lines and
spaces in paths. Each line can optionally end with a space and a pH
value, for example prepared/S_0001.pdb 7.2. Otherwise --pH applies.

BEGIN
mkdir -p pilot_results
python "$UCB/CSpred.py" pilot.txt --batch --shiftx_only --pH 7.2 -o pilot_results
ls -lh pilot_results
END

After verifying both CSV files, run the full list in a fresh directory.

BEGIN
mkdir -p results_X
time python "$UCB/CSpred.py" pdb_list.txt --batch --shiftx_only --pH 7.2 -o results_X > batch.log 2>&1
echo "Batch exit status $?"
tail -15 batch.log
wc -l pdb_list.txt
find results_X -maxdepth 1 -name '*.csv' | wc -l
END

Expect one CSV per input. The reviewed CSpred.py batch loop processes
files sequentially, even though help lists --worker. Estimate run time
from your pilot. Keep individual predictions before averaging. Use
population weights only when justified by your ensemble model.


7. Troubleshooting and reproducibility
--------------------------------------
Python reports 2.7 or cannot import sklearn
  Repeat section 2. Check command -v python and python -m pip check.

Hbond KeyError or "0 sample(s)" after hydrogen addition
  Inspect the first affected residue, atom names, backbone completeness
  and chain identifiers. The final scikit-learn message means that no
  feature rows survived. It does not establish the cause. Collect these
  diagnostics from the test directory before changing packages.

BEGIN
cd "$UCB/test"
head -30 run_X.log
tail -25 run_X.log
grep -n -B 12 -A 5 'Hbond KeyError' "$UCB/spartap_features.py"
grep '^ATOM' 1UBQ_H.pdb | head -35
END

X works but the combined prediction fails
  Check the bundled programs and database. A permission error, missing
  library or failed extraction should be investigated separately.

BEGIN
cd "$UCB"
./bins/ncbi-blast-2.9.0+/bin/blastp -version
./bins/mkdssp --version
ls -lh bins/mTM-align/mTM-align
ls -lh refDB
for exe in bins/mkdssp bins/mTM-align/mTM-align bins/ncbi-blast-2.9.0+/bin/blastp
do
    echo "$exe"
    ldd "$exe" 2>&1 | grep -E 'not found|not a dynamic executable'
done
END

Record the setup alongside your results. Run this in the results directory.

BEGIN
git -C "$UCB" rev-parse HEAD > UCBShift_commit.txt
python -m pip freeze > UCBShift_packages.txt
reduce -version > Reduce_version.txt 2>&1
END

Keep the input coordinates, preparation logs, pH, prediction mode and
model archive checksum with each analysis. To leave the environment,
run micromamba deactivate or close the terminal.


Sources
-------
UCBShift source and README
https://github.com/THGLab/CSpred

Prediction options and batch implementation
https://github.com/THGLab/CSpred/blob/master/CSpred.py

UCBShift 2.0 trained models
https://zenodo.org/records/15375968

Reduce
https://github.com/rlabduke/reduce

Ubiquitin test structure
https://www.rcsb.org/structure/1UBQ

Ptaszek et al. (2024). UCBShift 2.0. JACS 146, 31733-31745.
https://doi.org/10.1021/jacs.4c10474

