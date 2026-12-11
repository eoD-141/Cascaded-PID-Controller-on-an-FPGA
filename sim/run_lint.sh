#!/usr/bin/env bash
# Verilator lint of every RTL module (warnings are errors).
set -eu
cd "$(dirname "$0")/.."
for top in $(cd rtl && ls *.v | sed 's/\.v$//'); do
    verilator --lint-only -Wall -Wno-DECLFILENAME -Wno-PINCONNECTEMPTY \
        -Irtl -Irtl/include --top-module "$top" rtl/*.v
done
echo "LINT CLEAN"
