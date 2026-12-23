export UCB="$HOME/softwares/UCBShift2"
export MAMBA_ROOT_PREFIX="$HOME/softwares/micromamba"
export PATH="$MAMBA_ROOT_PREFIX/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
micromamba activate ucbshift2
export PYTHONNOUSERSITE=1
unset PYTHONPATH
command -v python
python --version
