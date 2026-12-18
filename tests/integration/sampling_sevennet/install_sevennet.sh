#!/bin/sh

# This script installs SevenNet into the python3 environment.
# The pretrained 7net-0 potential ships with the sevenn package.

set -ue

echo "python3 points to the following:"
which python3

echo

# torch 2.16 removed torch.jit.script, which sevenn still calls
# at import time; keep torch below 2.16 until upstream catches up.
python3 -m pip install "torch<2.16" sevenn
