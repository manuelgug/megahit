#!/bin/bash
# eval.sh <git revision> [options]: build a MEGAHIT revision, assemble the test communities, score them, compare with a baseline.
#   --quick          3 communities (default: all 30). A first look, not evidence
#   --against <arm>  baseline, an arm of bin/ARMS.tsv (default: perf)
#   --name <name>    arm name (default: r_<commit>). A name always means one commit
#   --expect-same    fail unless the contigs are the same as those of the baseline: for speedups and refactors
#   --bench          afterwards also measure speed (needs an idle computer, about an hour)
#   --jobs <n>       assemblies at a time, 4 threads each (default: from the CPUs and free memory)
# The repository is ../megahit, or $MEGAHIT_REPO. Only what is missing or stale is run, so an interrupted run can be repeated.
E=$(cd "$(dirname "$0")/.." && pwd); cd "$E" || exit 1; REPO=${MEGAHIT_REPO:-$E/../megahit}
die(){ echo "eval.sh: $*" >&2; exit 1; }
REV= NAME= BASE=perf TIER=full SAME= BENCH=0 J=
while [ $# -gt 0 ]; do case $1 in --quick) TIER=quick;; --against) BASE=$2; shift;; --name) NAME=$2; shift;; --expect-same) SAME=--expect-same;; --bench) BENCH=1;; --jobs) J=$2; shift;; -h|--help) sed -n '2,10p' "$0"; exit 0;; -*) die "unknown option $1";; *) [ -z "$REV" ] || die "one revision at a time"; REV=$1;; esac; shift; done
[ -n "$REV" ] || { sed -n '2,10p' "$0"; exit 1; }
[ -x env/bin/quast.py ] && [ -x env/bin/minimap2 ] && env/bin/quast.py --version >/dev/null 2>&1 || die "scoring tools missing: run setup/setup_tools.sh"
export PATH=$E/env/bin:$PATH; PY=$E/env/bin/python3

# --- what to compare
[ -d "$REPO" ] || git clone -q https://github.com/manuelgug/megahit "$REPO" || die "no repository in $REPO"
sha=$(git -C "$REPO" rev-parse -q --verify "$REV^{commit}") || { git -C "$REPO" fetch -q --all; sha=$(git -C "$REPO" rev-parse -q --verify "$REV^{commit}") || die "revision $REV not found in $REPO"; }
arm_commit(){ awk -F'\t' -v a="$1" '$1==a{print $2}' bin/ARMS.tsv; }
if [ -z "$NAME" ]; then NAME=$(awk -F'\t' -v s=$sha 'NR>1 && $2 ~ /^[0-9a-f]+$/ && length($2)>=7 && index(s,$2)==1{print $1; exit}' bin/ARMS.tsv); NAME=${NAME:-r_${sha:0:10}}; fi
[[ $NAME =~ ^[A-Za-z0-9_.-]+$ ]] || die "bad name $NAME"
c=$(arm_commit $NAME); [ -z "$c" ] || [[ $sha == $c* ]] || die "$NAME is already commit $c; use another --name"
[ -n "$c" ] || printf '%s\t%s\t%s\n' $NAME ${sha:0:10} "$(git -C "$REPO" log -1 --format=%s $sha | tr '\t' ' ')" >> bin/ARMS.tsv
[ -n "$(arm_commit $BASE)" ] || die "baseline $BASE is not in bin/ARMS.tsv"

build(){ # arm commit
  [ -x bin/$1/megahit_core ] && return
  local s=src/$1 o=src/$1/build_eval; [ -e $s/CMakeLists.txt ] || { mkdir -p $s && git -C "$REPO" archive $2 | tar x -C $s; } || return 1
  mkdir -p $o bin/$1; ( cd $o && cmake .. -DCMAKE_BUILD_TYPE=Release >cmake.log 2>&1 && make -j$(nproc) megahit_core >make.log 2>&1 ) || { tail -20 $o/make.log $o/cmake.log; return 1; }
  cp $s/src/megahit $o/megahit_core bin/$1/; for v in popcnt no_hw_accel; do ln -sf megahit_core bin/$1/megahit_core_$v; done; echo "built $1 ($2)"; }

# --- what is missing
sets=$(awk -F'\t' -v t=$TIER 'NR>1 && (t=="full" || $3==t){print $1}' setup/sets.tsv); todo=
for a in $BASE $NAME; do st=$($PY scripts/score.py --stale $a $sets) || exit 1; for s in $st; do todo+="$s $a"$'\n'; done; done
if [ -n "$todo" ]; then
  $PY scripts/check_data.py $(printf '%s' "$todo" | cut -d' ' -f1 | sort -u) || die "the data differ or are missing: run scripts/get_data.sh"
  for a in $(printf '%s' "$todo" | cut -d' ' -f2 | sort -u); do
    need=$(printf '%s' "$todo" | awk -v a=$a '$2==a{print $1}' | while read s; do [ -e asm/$s/$a/done ] || echo $s; done)
    [ -z "$need" ] || { c=$(arm_commit $a); [ $a = $NAME ] && c=$sha; build $a $c || die "build of $a failed"; }; done
  if [ -z "$J" ]; then m=$(awk '/MemAvailable/{print int($2/1048576/9)}' /proc/meminfo); J=$(( $(nproc) / 4 )); [ $m -lt $J ] && J=$m; [ $J -lt 1 ] && J=1; fi
  echo "$(printf '%s' "$todo" | wc -l) assemblies to make or score, $J at a time"
  mkdir -p logs repro; L=logs/eval_$NAME.log; one(){ scripts/run_asm.sh $1 $2 && nice -n 10 env/bin/python3 scripts/score.py $1 $2 && echo "scored $1 $2" || { echo "FAILED $1 $2"; exit 1; }; }; export -f one
  # one community after the other, largest first
  printf '%s' "$todo" | awk 'NR==FNR{o[$1]=NR; next}{print o[$1]"\t"$0}' setup/sets.tsv - | sort -n | cut -f2 | xargs -P $J -L 1 bash -c 'one "$@"' _ 2>&1 | tee $L | grep --line-buffered -E '^(scored|FAIL)'
  grep -q ^FAIL $L && die "some runs failed: see $L"
fi
mkdir -p logs repro; $PY scripts/compare.py $BASE $NAME --sets "$(echo $sets | tr ' ' ,)" $SAME | tee logs/compare_$NAME.txt; rc=${PIPESTATUS[0]}
d=$(sed -n 's/^EXPECT-SAME: FAILED, different contigs in //p' logs/compare_$NAME.txt)
if [ -n "$d" ]; then   # with several threads some communities have more than one possible result, in every version. One thread has only one
  echo "checking $d with 1 thread, where MEGAHIT always gives the same result (slow)"
  build $BASE $(arm_commit $BASE) && build $NAME $sha || die "build failed"
  $PY scripts/check_data.py $d || die "the data differ or are missing: run scripts/get_data.sh"
  for s in $d; do for a in $BASE $NAME; do echo $s $a 1 confirm; done; done | xargs -P $(( $(nproc) / 2 )) -L 1 scripts/repro.sh; rc=0
  for s in $d; do for a in $BASE $NAME; do [ -e repro/$s.$a.t1.confirm/done ] || die "1-thread run of $s $a failed"; done; cmp -s repro/$s.$BASE.t1.confirm/final.contigs.fa repro/$s.$NAME.t1.confirm/final.contigs.fa && echo "$s: same with 1 thread, the difference was thread timing" || { echo "$s: DIFFERENT with 1 thread too"; rc=1; }; done
  [ $rc = 0 ] && echo "EXPECT-SAME: ok after checking with 1 thread" || echo "EXPECT-SAME: FAILED"
fi
if [ $BENCH = 1 ]; then build $BASE $(arm_commit $BASE) && build $NAME $sha && scripts/bench.sh $BASE $NAME || exit 1; fi
exit $rc
