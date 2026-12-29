# MEGAHIT evaluation

Tests any revision of MEGAHIT for assembly quality and speed on 30 communities with known genomes, and compares it with a baseline.
The findings so far (speedups, multiplicity fix) are in FINDINGS.md, newest first.

## Evaluate a revision
Once per computer:

    git clone -b eval https://github.com/manuelgug/megahit megahit_eval && cd megahit_eval
    setup/setup_tools.sh      # pinned QUAST, minimap2, python in env/ (needs mamba or conda)
    scripts/get_data.sh       # makes all reads and references from public sources and checks them (1.3 GB download)

Then for each revision (branch, tag or commit of `../megahit`, or of `$MEGAHIT_REPO`; cloned if missing):

    scripts/eval.sh <revision> --quick                   # 3 communities: a first look
    scripts/eval.sh <revision>                           # all 30: the evidence
    scripts/eval.sh <revision> --against fix2            # another baseline than perf
    scripts/eval.sh <revision> --expect-same             # speedups and refactors: fails if any contig changes
    BASE=master3 scripts/bench.sh master3 <arm>          # speed of whole runs, on an idle computer (or eval.sh --bench)
    scripts/bench_resume.sh <run id> <set> <threads> <repeats> master3 <arm>   # the same for long runs: can be started again after a crash
    scripts/stage_bench.py <base> <tip>                  # speed of every commit in between, stage by stage

`master3` is upstream at e234225 (after #405 and #406), `master2` at 1eda859 (after #403 and #404). Both give the same contigs as `perf`, the default baseline.
Measure a fix without the speedups, or its cost stays hidden.

The report goes to `results/reports/<new>_vs_<base>.md`, the scores to `results/arms/<arm>/<community>.json`. Commit both, and `bin/ARMS.tsv`.

**Reading the report:** longer contigs count only if they are not chimeric, so look at the chimeric contigs first. One changed number in one community is not evidence: the `ctl_*` conditions of a replicate share genomes.

## Why the results can be repeated
- A version name always stands for one commit (`bin/ARMS.tsv`). A changed revision gets a new name, `r_<commit>`.
- Reads and references are checked against `setup/data.tsv` before use. Simulations have fixed seeds; the real reads are the first pairs of two public runs.
- Scoring tools are pinned (`setup/env_quast.explicit.txt`). Every score stores a key of the scoring code, the assembly command, the tools and the data; scores with another key are made again, and different keys are never compared.
- Baseline scores are in git, so a new revision can be compared without assembling the baseline again.
- Assemblies use 4 threads and fixed options (`scripts/run_asm.sh`). With 1 thread MEGAHIT gave the same file every time.
  With more, the order, strand and start of circular contigs vary, and in `nat_ecolimix` also a few short contigs: it has two possible results, 5 of 3,393 contigs
  apart, and `master` and `perf` give both. So `--expect-same` checks any difference again with 1 thread before it fails.
  Where a circle is cut can add or remove a "misassembly" or "chimera", so `score.py`
  puts contigs in a standard form first: equal contigs always give equal scores.
- The scorer was checked against the tables of the first evaluation before that last step was added: 2,120 values, one different
  (`scripts/check_legacy.py` explains it). With the standard form, some counts differ by one from those tables and some
  percentages in the last decimals, because of circular contigs. No conclusion changes.

Not covered: the compiler is the one of the computer (contigs were the same on two computers), and speed only compares versions run on the same computer.

## Communities (`setup/sets.tsv`)
- `ctl_*` (24): 1 Mb windows of six real genomes. Conditions `aniX_rY`: three species also get a second strain at X% identity
  (random SNPs) that makes up Y% of the species. Four replicates `_s1`-`_s4`, each with its own windows and depths.
- `nat_*` (3): complete genomes, real strain pairs of *E. coli*, *S. aureus*, *B. fragilis*, *B. longum*.
- `zymo_even`: first 2.5 M read pairs of ERR2984773 (MiSeq). `zymo_log`: first 4 M pairs of ERR2935805 (HiSeq). ZymoBIOMICS mocks.
- `real3`: the 860,061 pairs of `zymo_even` listed in `setup/real3_spots.txt.gz`, from three bacteria.
- Simulated reads: wgsim, 2x150, 0.4% error, insert 350 +- 50.

## Real metagenomes
Two samples with Illumina and HiFi reads (human gut, surface ocean) and one without HiFi reads (gut, HMP). REAL_DATA.md has the plan, which was fixed before assembling, and the metrics. `scripts/get_real.sh` downloads them, `scripts/eval_real.sh` assembles and scores. Results: `results/real/`.

## Folders
| Folder | Content |
|---|---|
| `bin/ARMS.tsv` | the versions compared and their commits; `src/<arm>` has their source (not in git) |
| `results/arms/`, `results/reports/` | scores and comparisons made by `eval.sh` |
| `results/*.tsv`, `summary_*.md`, `figures/` | tables and figures of the first evaluation |
| `results/speed*.tsv` | speed; show with `scripts/speed_table.py <file>` |
| `refs/`, `reads/`, `asm/<community>/<arm>/` | data and assemblies (not in git) |

To add a community: put its reads and reference in place, add it to `setup/sets.tsv` (and to `get_data.sh`), run `scripts/check_data.py --write`, and commit `setup/data.tsv`.

## Older scripts
`evaluate.sh`, `quast_all.sh`, `chimera_all.sh`, `summarize.py`, `figures.py`, `quick.sh` made the tables of the first evaluation. `mech_one.sh` and `edge_fate.py` follow the edges added by `iterate`, `breaks*.py` study new breaks.
