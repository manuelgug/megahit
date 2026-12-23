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
- The speed of the fixed version was not measured: the machine was busy.

## Figures
fig1 mechanism, fig2 who fragments, fig3 accuracy, fig4 strain recovery, fig5 real mocks.
