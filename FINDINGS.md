# Findings: fourth round, new upstream and real metagenomes (2026-12-29)

Upstream merged #405 (graph cleaning) and #406 (`iterate`) on 2026-12-23. Everything was moved to that version (e234225, `master3` here), one branch per pull request:

| branch | version here | contigs |
|---|---|---|
| `pr/sorting` | `p1` | same as upstream |
| `pr/assembly` | `p2` | same as upstream |
| `pr/local-assembly` | `p3` | same as upstream |
| `pr/multiplicity` | `p4` | same as `fix3`, so the quality results below apply |
| 1-3 together (tag `eval/speedups-2`) | `speed2` | same as upstream in all 30 communities |
| 1-4 together (tag `eval/all-2`) | `all2` | same as `fix3` in all 30 communities |

`p1`-`p4` were compared in the 3 quick communities. In the two real gut samples the speedups give the same contigs as upstream. In the ocean, 2-6 of 814,000 contigs differ, and two runs of upstream itself differ in 5-6 (`results/real/same_contigs_repeats.txt`).

## Speed against upstream e234225 (`scripts/pr_tables.py`)
| | speedups (1-3) | with the fix (1-4) | sorting | assembly | local assembly |
|---|---|---|---|---|---|
| `real3` | -22% | -10% | 7.4% | 0.6% | 14.0% |
| `ctl_ani99_r30_s1` | -26% | +1% | 7.3% | 0.6% | 18.3% |
| `zymo_even` | -21% | -3% | 6.1% | 1.4% | 13.5% |
| `gut` | -16% | -4% | 3.7% | 0.3% | 12.2% |
| `gut_hmp` (2 rounds) | -13% | -11% | 4.0% | -0.7% | 9.9% |
| `ocean` (2 rounds) | -34% | -24% | 2.2% | -0.4% | 31.7% |

The last three columns are the share of a whole run that each topic saves. The CPU overheated and throttled for 7-9% of the ocean runs, about equally in all versions.

**`pr/assembly` gains little now** (-0.7 to +1.4% of a whole run), because #405 made most of the difference. It is kept as a pull request, with these numbers in its description. Timed one by one with 1 thread, none of its commits is more than about 1% faster than upstream, and the second one is 7-9% slower until the third makes up for it (`results/pr2_commits_1thread.txt`).

## Real metagenomes (method and plan: REAL_DATA.md)
Upstream -> all four, judged with HiFi reads of the same sample:

| | gut | ocean |
|---|---|---|
| False joins per 10 Mb | 171 -> **96** | 132 -> **112** |
| Large indels per 10 Mb | 38.7 -> **19.5** | 65.1 -> **57.9** |
| Wrong bases per 100 kb | 21.2 -> **16.6** | 149 -> **134** |
| HiFi bases aligned at 99% | 38.2% -> **40.5%** | 14.0% -> **15.4%** |
| N50, contigs of 1 kb or more | **8,031** -> 6,224 | **2,631** -> 2,434 |
| Largest contig (kb) | 445 -> **485** | **330** -> 235 |
| Bins, high / medium quality | 1/10 -> 2/10 | **4/20** -> 0/19 |

**Ocean bins.** Bins with at least 70% completeness and at most 5% contamination go from 14 to 7. At least 99% of the sequence of the lost ones is still in the assembly, but up to 48% of a bin is now in contigs under 2.5 kb, which MetaBAT2 ignores (`results/real/ocean_lost_bins.txt`). The lost bins did not have more false joins than the kept ones: 20 and 16 per 10 Mb, p = 0.78 (`results/real/ocean_bin_joins.txt`).

## Why the fix shortens contigs, measured without skipped sequence
QUAST splits alignments only at gaps of 1 kb or more. When they are also split at indels of 10 bp or more (`scripts/strict.py`), auNGA is better with the fix in 7 of the 8 communities without close strains, and in 4 of the 22 with them. There, contigs end where the rarer strain branches off.
`--disconnect-ratio` above 0.1 gives longer contigs and brings errors back: chimeric contigs in 10 communities are 71 before the fix, 6 with it, and 13, 22 and 68 with 0.15, 0.2 and 0.3.

---

# Findings: third round, on the current upstream (2026-12-23)

Upstream merged #403 and #404 on 2026-12-23. Everything was redone on that version (1eda859, `master2` here), one topic per branch:

| branch | version here | contigs |
|---|---|---|
| `perf/speedups` (7 commits) | `perf2` | same as before in all 30 communities |
| `fix/iterate-multiplicity` (1 commit) | `fix3` | same as `fix2` in all 30, so the quality results below apply |
| both (tag `eval/speedups-and-fix`) | `both` | same as `fix2` in the 3 quick communities |
| `perf/gzip-reader`, `fix/kmin-1pass-mercy` | `gzip`, `kmin1` | same as `master2` in the 3 quick communities (default mode) |

`nat_ecolimix` is the one exception for `perf2` and `master2` against `perf`: it differs with 4 threads, where every version has two possible results, and is identical with 1 thread.

## Speed on an idle computer (i7-10700K), against the current upstream
Median wall time (CPU time in brackets), one run at a time, order rotated. `results/speed_idle.tsv`.

| | speedups | fix alone | both |
|---|---|---|---|
| `real3`, 8 threads | **-15 to -16%** (-10%) | +25% (+23%) | +1% (+9%) |
| `ctl_ani99_r30_s1` (many strains), 8 threads | **-14%** (-10%) | +42 to +46% (+40 to +45%) | +22% (+32%) |
| `zymo_even`, 16 threads | **-14%** (-9%) | +33% (+32%) | not measured |

Five repeats for the first two rows (three for "both"), three for the last. Peak memory of the whole run is the same for all; `assemble` needs 4-6 MB more with the speedups.

**The fix is slow, and the second round hid it.** Its table compared fix *with* speedups against the original, so the fix looked almost free. Causes:
- Real work: it keeps variants that the current version drops. In the strain set, the step from k=119 to 141 has 65k new edges instead of 1k, and 82k reads go into local assembly instead of 7k.
- Uneven threads in `seq2sdbg`: sequences were divided by number, and the fix adds many short edges next to long contigs. The speedup that divides them by bases takes `seq2sdbg` on `real3` from 14.5 to 7.7 s (from 9.2 to 5.7 s without the fix). So the fix should go on top of the speedups.

Gain of each speedup commit: `results/reports/stages_1eda85914_89aabcb33.md` (tag `eval/speedups-1`). Two commits were dropped after it: the compact `OffsetFiller` (`count` -9%, but `seq2sdbg` +7%) and the prefetch in `iterate` (0%).

## Checks
The project test suite passes on every branch. With AddressSanitizer and UBSan (Ubuntu 24.04, g++ 13) it passes without reports on `perf/speedups`, `fix/iterate-multiplicity` and `fix/kmin-1pass-mercy`.

---

# Findings: the improved multiplicity fix (2026-12-22, second round)

Branch `fix/iterate-multiplicity-and-1pass-mercy`, commit d7d2618 (`fix2` here). The first fix is `fix`, the current behaviour is `perf`.

## Why the first fix shortened contigs, even without strains
`iterate` gave each new edge the **mean** multiplicity of the k-mers inside it. An edge with one bad stretch between two 20x contigs then looks well supported, although a k-mer cannot be more frequent than its rarest part. So sequencing errors and chimeric reads looked real, competed with the true path, and broke contigs there. v1.1.3 also used the mean.

Evidence:
- Changing only mean -> rarest part takes N50 from 51 to 89 kb on real reads (`real3`); adding read support takes it to 131 kb (current: 106 kb).
- Median multiplicity of an error edge at k=29 (`ctl_none_s1`): 6 with the mean, 2 with the new rule. For true edges it stays at 15 or more.
- In the even mock, 10 of the 15 species-to-species joins of the first fix rest on fewer than two read pairs.
- Correction to the first round: the old join had an indel at only 6 of 205 new breaks in `real3`. The lost length there was mostly real.

## Results (current -> first fix -> improved)
| | N50 (kb) | bases in chimeric contigs | mismatches / 100 kb | minor strain |
|---|---|---|---|---|
| real mock, even | 65 -> 31 -> **70** | 9.3% -> 3.5% -> **2.0%** | 28 -> 15 -> **12** | |
| real mock, 3 bacteria | 106 -> 51 -> **131** | 2.2% -> 0.8% -> **0.0%** | 5.5 -> 2.2 -> **1.7** | |
| real mock, log | 81 -> 51 -> **61** | 13.4% -> 1.3% -> **1.5%** | 10.3 -> 9.8 -> **9.1** | |
| full genomes with strains | 74 -> 36 -> **38** | 5.4% -> 0.4% -> **0.2%** | 55 -> 32 -> **30** | 50% -> 61% -> **58%** |
| 99% identity (mean of 4) | 199 -> 30 -> **38** | 5.5% -> 0% -> **0.1%** | 25 -> 27 -> **25** | 5% -> 34% -> **23%** |

- Chimeric contigs in all 30 communities: 162 -> 61 -> 43. Of the 43, 28 are in the even mock, many between pieces of one draft reference ("replicon"), which may not be errors.
- N50 is still below the current version in 24 of 30 communities, most of which contain strains.
- Costs against the first fix: less minor strain recovered in all 22 strain communities, and a few false skips of about 1.1 kb between nearby repeats (`ctl_none_s4`, `ctl_ani99_r30_s3`).

## Chimera test (`scripts/chimera.py`, `results/chimera.tsv`)
Judges contigs against the true genomes without QUAST; `--reads` counts read pairs across each junction. It found 197 of 200 planted chimeras (181 of 200 where strains share sequence). Pieces under 300 bp and joins inside repeats are not seen.

## Errors that survive
Share of error edges kept: `results/edge_fate_improved.tsv`. The new rule cuts them mostly from k=39 on. At k=29 more errors still survive than in the current version; more true edges survive too.

## Speed (3 side-by-side runs, 3 threads, CPU time against the original MEGAHIT)
| | perf | first fix | improved |
|---|---|---|---|
| real reads (`real3`) | -18% | 0% | -2% |
| strain-rich (`ctl_ani99_r30_s1`) | -19% | +22% | +10% |

Peak memory is the same. The extra time is mostly in `local` and `assemble`, which get more contigs to work on.
**Misleading:** both fixes include the speedups here. The cost of the fix itself is in the third round.

## Tried and rejected
- Read count alone: N50 76 kb on `real3`, worse than the combination.
- Dropping edges seen in one read: faster, but the low-abundance *Bacillus* in the log mock falls from 15.2% to 14.7% recovered.

## Checks
Project test suite, sanitizers (3 inputs), empty, 40 bp and mixed-length reads all pass. `iterate` writes identical edges with 1, 2 and 8 threads.

Figure: fig6. Limits are as in the first round, below: two mocks, no environmental sample, no binning.

---

# First round: does the multiplicity fix improve MEGAHIT?

**Short answer:** it makes assemblies more accurate and recovers more minor strains, but contigs are shorter. It brings back the behaviour of v1.1.3, before a refactor dropped the value by accident. It is not a free win.

## The bug
v1.1.3 stored the multiplicity of each contig when `iterate` built edges for the next k (`ann.mul = f_mul[i]`).
Commit 6f0a0d7 (2018-11-25) removed that line while moving code, so every edge added by `iterate` has had multiplicity 0 since, and graph cleaning takes it for the weakest edge around.

## What changes (current -> fixed; v1.1.3 where run)
Means of 4 communities for the simulated sets, one community for the others.

| | no strains | 99% identity, minor 30% | full genomes with strains | real mock, even |
|---|---|---|---|---|
| N50 (kb) | 200 -> 181 (174) | 199 -> 30 (36) | 74 -> 36 (45) | 65 -> 31 (23) |
| QUAST misassemblies | 0.5 -> 0 (0.5) | 0.5 -> 0 (0.25) | 31 -> 8 (19) | 250 -> 250 (341) |
| indels >= 10 bp | 13 -> 2.8 (4) | 13.8 -> 1.5 (2.3) | 119 -> 37 (99) | 139 -> 52 (48) |
| mismatches / 100 kb | 1.5 -> 0.9 (1.6) | 25 -> 27 (96) | 55 -> 32 (85) | 28 -> 15 (28) |
| minor strain recovered | - | 5% -> 34% (38%) | 50% -> 61% (63%) | - |

- Large indels fell in 29 of 29 communities. N50 fell in 26 of 29 and rose in 1.
- Real log-abundance mock: the current version has 6.0% duplicated sequence, the fixed one 0.2%, v1.1.3 0.3%. Genome recovery is the same, so the 0.57 Mb that "disappears" is redundant.

## Why contigs get shorter
1. **Strains: confirmed.** In the same assemblies, species without a second strain keep their contiguity and species with one lose it (fig2). The minor strain is now kept, and its differences split the contigs (fig4).
2. **Some old length was wrong.** Example (`case/`): at a tandem repeat, the current version joins the two sides and silently drops 182 bp. The fixed one stops there. How much of the total this explains was not measured.
3. **More errors survive too: a real cost.** At k=29, from identical input, true edges lost fall from 8-13% to 3-8%, but error edges kept rise from 1-4% to 7-19% (fig1).

**Not fully explained:** the even mock should have no strains, yet NGA50 drops 28-66% in each bacterium. Of 227 new breaks in three species, 16% have variant reads (random positions: 7%), few are at repeats, and low depth is not the main cause.
35 have a competing branch that matches no genome; 148 are dead ends of unknown cause. A likely factor is that `iterate` gives an edge the multiplicity of its *contig*, not its own read count, so an error can look well supported. That design is from v1.1.3 and was not tested separately.

## The other fix (`--kmin-1pass`)
Small and safe. Contigs that differ from the default mode (default-only, before -> after the fix): 53 -> 3, 36 -> 0, 4 -> 2, 1 -> 0, 3 -> 3. No quality metric gets worse to a meaningful degree. It does not affect the default mode.

## Checks
- With 1 thread, `master` and `perf` are byte-identical on `nat_strains`. With 4 threads `master` differs from itself by 1-3 of 2,619 contigs between runs; `perf` and `fix` vary as little.
- Keeping the maximum or the minimum of conflicting multiplicities gives the same contigs without strains and about 1% different ones with them.

## Limits
- Simulated reads have uniform errors and depth, and simulated strains have only SNPs. The conditions of a replicate share genomes, so 24 simulated communities are not 24 independent tests.
- Real data: two mocks, subsampled. No real environmental or gut sample, no binning, no gene-level test.
- v1.1.3 differs from the current code in other ways too, so it shows the direction, not an exact target.
- The speed of the fixed version was not measured in this round; see the third round.

## Figures
fig1 mechanism, fig2 who fragments, fig3 accuracy, fig4 strain recovery, fig5 real mocks.
