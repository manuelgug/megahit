#!/bin/bash
# setup_new_pc.sh [--prototypes]: rebuild everything that does not survive a move to another computer or folder.
# Needs: g++, cmake, make, zlib headers, python3 (numpy pandas matplotlib), minimap2, samtools, wgsim, mamba or conda. igzip or pigz: see HANDOFF.md.
E=$(cd "$(dirname "$0")/.." && pwd); cd "$E" || exit 1; J=$(nproc); bad=0
for t in /usr/bin/time g++ cmake make python3 minimap2 samtools wgsim; do command -v $t >/dev/null || { echo "MISSING tool: $t"; bad=1; }; done
python3 -c 'import numpy, pandas, matplotlib' || { echo "MISSING python modules: numpy pandas matplotlib"; bad=1; }
command -v igzip >/dev/null || command -v pigz >/dev/null || echo "NOTE: no igzip or pigz: .gz input will be read with gzip, and perf/fix/fix2 lose that part of their speed"
[ $bad = 0 ] || exit 1
build(){ # source dir, name of the binary, arms...
  local s=$1 b=$2; shift 2; local o=$s/build_$(echo "$(hostname)$E" | md5sum | cut -c1-8); mkdir -p $o
  ( cd $o && cmake .. -DCMAKE_BUILD_TYPE=Release >cmake.log 2>&1 && make -j$J megahit_core >make.log 2>&1 ) || { echo "BUILD FAILED: $s (see $o)"; return 1; }
  for a in "$@"; do mkdir -p bin/$a; cp $s/src/megahit bin/$a/; cp $o/megahit_core bin/$a/$b; [ $b = core.bin ] || for v in popcnt no_hw_accel; do ln -sf megahit_core bin/$a/megahit_core_$v; done; echo "built $a"; done; }
for a in master perf mulfix fix mulmin fix2; do build src/$a megahit_core $a || bad=1; done
if [ "$1" = --prototypes ]; then build dev/src core.bin x_mean x_min x_count x_mincount || bad=1; build dev/src2 core.bin y_drop1 y_drop2 y_drop3 || bad=1; fi
C=$(command -v mamba || command -v conda)
env_ok(){ "$@" >/dev/null 2>&1; }
mk(){ [ -e $1 ] && mv $1 $1.moved_$(date +%s); "$C" create -y -q -p "$E/$1" --file setup/$2.explicit.txt > setup/$2.log 2>&1; }  # the old one is kept
env_ok env/bin/quast.py --version || mk env env_quast &
env_ok bin/v1.1.3/megahit --version || mk env113 env_v113 &
wait
env_ok env/bin/quast.py --version && echo "quast ok" || { echo "quast FAILED"; bad=1; }
env_ok bin/v1.1.3/megahit --version && echo "v1.1.3 ok" || { echo "v1.1.3 FAILED"; bad=1; }
[ $bad = 0 ] && echo "SETUP OK" || { echo "SETUP INCOMPLETE"; exit 1; }
