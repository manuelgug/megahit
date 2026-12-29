# Real samples: plan (written 2026-12-23, before any of these assemblies was made)

The 30 communities with known genomes are simulated, or mocks. This part asks whether the same holds in real environments.

## Samples
| Name | Sample | Short reads (assembled) | Long reads (only used to judge) |
|---|---|---|---|
| `gut` | human stool, SAMN20775168 (PRJNA754443) | SRR15489022, NovaSeq, 23.6 M pairs | SRR15489009, PacBio HiFi, 6.4 Gb |
| `ocean` | surface ocean, Hawaii, SAMN45945052 (PRJNA1201851) | SRR31951250, NextSeq 2x154, 23.9 M pairs | SRR31805822, PacBio HiFi, 14.5 Gb |
| `gut_hmp` | human stool, HMP | SRR041654, GA II 2x100, 20.2 M pairs | none |

`gut` and `ocean`: chosen before assembling anything, among the 147 samples in ENA with HiFi-type and paired Illumina metagenomes from the same biosample, for two different environments, reads of about 150 bp and a size that fits this computer (4-20 Gb).

## Versions
`master2` (upstream 1eda859), `local1` (pull requests 1-3), `all1` (pull requests 1-4).

## Speed
`scripts/bench.sh`: 16 threads, 3 repeats after a warm-up, idle computer, rotated order.

Changed on 2026-12-23 at 20:15, while the first assemblies were running and before any speed run: 2 repeats for `ocean` and no warm-up run for the three samples, because one `ocean` run takes far longer than expected (`setup/bench_repeats.tsv`).

Changed on 2026-12-28, before measuring: upstream merged #405 and #406 while the ocean was being measured, so speed is measured again on the new upstream e234225: `master3` (upstream), `speed2` (pull requests 1-3), `all2` (1-4). The contigs of these runs are kept, to compare them with those of the quality part and to see how much repeated runs of one version differ.

## Contigs of the speedups
`local1` must have the same contigs as `master2` (`contigs_digest`). If they differ, repeat with 1 thread.

## Quality of `all1` against `master2`: metrics, fixed in advance
Contigs of 1 kb or more. HiFi reads are mapped to the contigs with minimap2 (`map-hifi`).

1. **Contiguity:** N50, auN, largest contig, number of contigs, total length.
2. **False joins:** a place at least 200 bp from the contig ends where 3 or more HiFi reads (mapping quality 5+) stop aligning although 500 bp or more of the read are left, and at most one read spans it (200 bp on both sides) for every 10 that stop. Reported per 10 Mb of testable contig (HiFi depth 3+).
3. **Large indels:** places where 3 or more spanning reads, and at least 80% of them, have an indel of 10 bp or more. Same unit.
4. **Wrong bases:** positions with HiFi depth 5+ where no read agrees with the contig. Per 100 kb.
5. **Corrected auN:** auN after cutting contigs at false joins. The counterpart of auNGA.
6. **Recovery:** share of HiFi bases that align to the contigs at 99% identity or more, and at 99.9% or more (the same strain).
7. **Binning:** MetaBAT2 with the short reads, CheckM2. Bins of high (90% complete, at most 5% contaminated) and medium quality (50%, 10%).

HiFi reads are a sample of the community, not the full truth. Rare species are not covered, so only testable contigs count.

**Control of the method:** contigs with artificial joins are scored first. The detection rate is reported with the results.

## What would count against us
- `local1` with other contigs than `master2`, or slower.
- `all1` with more false joins, more wrong bases or lower recovery than `master2`.
- Fewer bins of high or medium quality with `all1`. This would not be a bug, but it must be stated in the pull request.

All results are reported, whatever they show.

**2026-12-29, change of plan.** The computer froze in the third round of `gut_hmp`, so its speed is the median of two rounds. The CPU reaches 100 °C with 4 busy threads, so the speed of `ocean` is measured with `scripts/bench_resume.sh`, which skips finished runs after a crash and records temperature and throttled time. `scripts/ocean_lost_bins.py` follows the sequence of the ocean bins from one version to the other (`results/real/ocean_lost_bins.txt`).
