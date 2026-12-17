#!/usr/bin/env bash

set -euox pipefail

cd wes-wgs-union
python create-ground-truth.py

cd ../individual
python create-ground-truth.py

cd ../from-seqc
python create-ground-truth.py
