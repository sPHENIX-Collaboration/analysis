#!/bin/bash
# One-time: python environment for the plots in $LFV0_OUT/venv (numpy, uproot, awkward, matplotlib).
source "$(dirname "$0")/env.sh"; lfv0_root
python3 -m venv $LFV0_OUT/venv && $LFV0_OUT/venv/bin/pip -q install numpy uproot awkward matplotlib && $LFV0_OUT/venv/bin/python -c "import numpy, uproot, matplotlib; print('PYPLOT ok', numpy.__version__, uproot.__version__, matplotlib.__version__)"
