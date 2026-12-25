#!/bin/sh
set -eu
export PYTHONDONTWRITEBYTECODE=1
python3 -B verify.py
