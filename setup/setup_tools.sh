#!/bin/bash
# setup_tools.sh: the pinned scoring tools (QUAST, minimap2, python, numpy) in env/. All that eval.sh needs besides g++, cmake, make, zlib and git.
E=$(cd "$(dirname "$0")/.." && pwd); cd "$E" || exit 1
for t in g++ cmake make git; do command -v $t >/dev/null || { echo "MISSING tool: $t"; exit 1; }; done
env/bin/quast.py --version >/dev/null 2>&1 && { echo "tools ok"; exit 0; }
C=$(command -v mamba || command -v micromamba || command -v conda) || { echo "MISSING: mamba, micromamba or conda"; exit 1; }
[ -e env ] && mv env env.moved_$(date +%s)   # conda environments do not survive a move; the old one is kept
mkdir -p logs; "$C" create -y -q -p "$E/env" --file setup/env_quast.explicit.txt > logs/setup_tools.log 2>&1
env/bin/quast.py --version >/dev/null 2>&1 && echo "tools ok" || { echo "FAILED: see logs/setup_tools.log"; exit 1; }
