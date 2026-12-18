#!/bin/sh

# This script installs MACE into the python3 environment.
# The pretrained MACE-MP foundation model is downloaded on first use.

set -ue

echo "python3 points to the following:"
which python3

echo

# torch 2.16 removed torch.jit.script, which e3nn (a mace-torch dependency) still calls
# at import time; keep torch below 2.16 until upstream catches up.
python3 -m pip install "torch<2.16" mace-torch
