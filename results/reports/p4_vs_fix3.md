# p4 (9be707bdf8) against fix3 (712295e113)

3 communities; same contigs in 3.

## Read this first

- Chimeric contigs: 0 -> 0. Misassemblies: 9 -> 9. Indels of 10 bp or more: 14 -> 14.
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
| N50 | 130,674 -> 130,674 | 26,124 -> 26,124 | 249,555 -> 249,555 |
| NGA50 | 130,674 -> 130,674 | 9,951 -> 9,951 | 249,555 -> 249,555 |
| auNGA | 179,401 -> 179,401 | 114,285 -> 114,285 | 286,612 -> 286,612 |
| largest alignment | 583,443 -> 583,443 | 567,412 -> 567,412 | 567,440 -> 567,440 |
| contigs | 235 -> 235 | 998 -> 998 | 72 -> 72 |
| genome % | 98.8 -> 98.8 | 69.77 -> 69.77 | 99.23 -> 99.23 |
| duplication ratio | 1.002 -> 1.002 | 1.01 -> 1.01 | 1.001 -> 1.001 |
| misassemblies | 9 -> 9 | 0 -> 0 | 0 -> 0 |
| local misassemblies | 4 -> 4 | 1 -> 1 | 0 -> 0 |
| chimeric contigs | 0 -> 0 | 0 -> 0 | 0 -> 0 |
| % bp in chimeric | 0 -> 0 | 0 -> 0 | 0 -> 0 |
| indels>=10bp | 10 -> 10 | 2 -> 2 | 2 -> 2 |
| deleted bp | 937 -> 937 | 373 -> 373 | 289 -> 289 |
| mismatches/100k | 1.73 -> 1.73 | 8.4 -> 8.4 | 0.69 -> 0.69 |
| indels/100k | 0.62 -> 0.62 | 0.02 -> 0.02 | 0.03 -> 0.03 |
| kmer recall | 0.9993 -> 0.9993 | 0.9122 -> 0.9122 | 0.9995 -> 0.9995 |
| false kmers | 99,789 -> 99,789 | 10,798 -> 10,798 | 1,240 -> 1,240 |
| strain switches | 0 -> 0 | 398 -> 398 | 0 -> 0 |
| single recall | 0.9993 -> 0.9993 | 0.9993 -> 0.9993 | 0.9995 -> 0.9995 |
| major recall | - -> - | 0.9921 -> 0.9921 | - -> - |
| minor recall | - -> - | 0.2735 -> 0.2735 | - -> - |
