# prlocal (5e6ca2199f) against master2 (1eda85914e)

3 communities; same contigs in 3.

## Read this first

- Chimeric contigs: 7 -> 7. Misassemblies: 29 -> 29. Indels of 10 bp or more: 46 -> 46.
- No community got longer contigs together with more chimeric sequence.

## Communities better / equal / worse

| metric | better | equal | worse |
|---|---|---|---|
| N50 | 0 | 3 | 0 |
| NGA50 | 0 | 3 | 0 |
| auNGA | 0 | 3 | 0 |
| largest alignment | 0 | 3 | 0 |
| contigs | 0 | 3 | 0 |
| genome % | 0 | 3 | 0 |
| duplication ratio | 0 | 3 | 0 |
| misassemblies | 0 | 3 | 0 |
| local misassemblies | 0 | 3 | 0 |
| chimeric contigs | 0 | 3 | 0 |
| % bp in chimeric | 0 | 3 | 0 |
| indels>=10bp | 0 | 3 | 0 |
| deleted bp | 0 | 3 | 0 |
| mismatches/100k | 0 | 3 | 0 |
| indels/100k | 0 | 3 | 0 |
| kmer recall | 0 | 3 | 0 |
| false kmers | 0 | 3 | 0 |
| strain switches | 0 | 3 | 0 |
| single recall | 0 | 3 | 0 |
| major recall | 0 | 1 | 0 |
| minor recall | 0 | 1 | 0 |

Fewer contigs, false k-mers and strain switches count as better. The ctl_* replicates share genomes between conditions, so they are not independent.

## Mean per group

| metric | real3 (n=1) | ctl_ani99_r30 (n=1) | ctl_none (n=1) |
|---|---|---|---|
| N50 | 106,240 -> 106,240 | 312,735 -> 312,735 | 231,272 -> 231,272 |
| NGA50 | 106,235 -> 106,235 | 88,821 -> 88,821 | 231,272 -> 231,272 |
| auNGA | 138,694 -> 138,694 | 243,681 -> 243,681 | 275,746 -> 275,746 |
| largest alignment | 513,519 -> 513,519 | 977,179 -> 977,179 | 567,704 -> 567,704 |
| contigs | 246 -> 246 | 71 -> 71 | 66 -> 66 |
| genome % | 98.66 -> 98.66 | 66.21 -> 66.21 | 99.18 -> 99.18 |
| duplication ratio | 1.004 -> 1.004 | 1 -> 1 | 1 -> 1 |
| misassemblies | 29 -> 29 | 0 -> 0 | 0 -> 0 |
| local misassemblies | 10 -> 10 | 2 -> 2 | 0 -> 0 |
| chimeric contigs | 5 -> 5 | 1 -> 1 | 1 -> 1 |
| % bp in chimeric | 2.2 -> 2.2 | 9.6 -> 9.6 | 9.6 -> 9.6 |
| indels>=10bp | 36 -> 36 | 7 -> 7 | 3 -> 3 |
| deleted bp | 6,129 -> 6,129 | 1,458 -> 1,458 | 847 -> 847 |
| mismatches/100k | 5.49 -> 5.49 | 8.71 -> 8.71 | 1.51 -> 1.51 |
| indels/100k | 1.18 -> 1.18 | 0.15 -> 0.15 | 0.08 -> 0.08 |
| kmer recall | 0.9986 -> 0.9986 | 0.8813 -> 0.8813 | 0.9994 -> 0.9994 |
| false kmers | 104,669 -> 104,669 | 2,532 -> 2,532 | 1,454 -> 1,454 |
| strain switches | 0 -> 0 | 488 -> 488 | 0 -> 0 |
| single recall | 0.9986 -> 0.9986 | 0.9993 -> 0.9993 | 0.9994 -> 0.9994 |
| major recall | - -> - | 0.9878 -> 0.9878 | - -> - |
| minor recall | - -> - | 0.01959 -> 0.01959 | - -> - |
