# Gain of each commit, 1eda85914..89aabcb

8 threads, 5 repeats, 2026-12-23, Intel(R) Core(TM) i7-10700K CPU @ 3.80GHz. Every stage is summed over all k.
Change against the previous version that touched the stage: median of the repeats [lowest, highest]. Negative is faster. If the range includes 0, no gain is shown.

| commit | stage | set | time before (s) | wall | CPU | peak memory (MB) |
|---|---|---|---|---|---|---|
| c271682b9 perf(sorting): prefetch sequences when extracting substrings | count | real3 | 4.9 | -14.7% [-17.0, -11.8] | -15.3% [-15.8, -14.0] | 241 -> 241 |
| c271682b9 perf(sorting): prefetch sequences when extracting substrings | count | ctl_ani99_r30_s1 | 3.3 | -18.5% [-19.3, -17.0] | -18.0% [-19.0, -17.3] | 175 -> 175 |
| c271682b9 perf(sorting): prefetch sequences when extracting substrings | seq2sdbg | real3 | 9.3 | -2.0% [-3.0, -1.6] | -2.9% [-3.8, -1.8] | 363 -> 363 |
| c271682b9 perf(sorting): prefetch sequences when extracting substrings | seq2sdbg | ctl_ani99_r30_s1 | 5.8 | -0.9% [-3.3, -0.2] | -1.2% [-3.6, -0.3] | 314 -> 314 |
| c271682b9 perf(sorting): prefetch sequences when extracting substrings | assemble | real3 | 18.4 | +0.2% [-0.5, +1.5] | +1.0% [+0.0, +1.5] | 76 -> 76 |
| c271682b9 perf(sorting): prefetch sequences when extracting substrings | assemble | ctl_ani99_r30_s1 | 9.9 | +1.0% [-1.5, +2.1] | -0.0% [-1.3, +1.9] | 48 -> 48 |
| c271682b9 perf(sorting): prefetch sequences when extracting substrings | local | real3 | 17.9 | +0.5% [-1.3, +2.3] | +0.3% [-1.2, +2.8] | 145 -> 145 |
| c271682b9 perf(sorting): prefetch sequences when extracting substrings | local | ctl_ani99_r30_s1 | 15.5 | -0.4% [-0.8, -0.0] | -0.3% [-0.6, +0.2] | 89 -> 89 |
| c271682b9 perf(sorting): prefetch sequences when extracting substrings | iterate | real3 | 6.4 | -0.4% [-2.0, +0.7] | -0.3% [-1.1, +0.7] | 122 -> 123 |
| c271682b9 perf(sorting): prefetch sequences when extracting substrings | iterate | ctl_ani99_r30_s1 | 4.8 | -0.1% [-2.8, +3.4] | +0.6% [-2.2, +2.1] | 84 -> 84 |
| dea0aa378 perf(sorting): partition sequences among threads by bases | count | real3 | 4.2 | +0.1% [-1.8, +10.6] | +0.1% [-1.2, +12.1] | 241 -> 241 |
| dea0aa378 perf(sorting): partition sequences among threads by bases | count | ctl_ani99_r30_s1 | 2.7 | +1.1% [-2.1, +2.1] | +0.0% [-1.4, +2.9] | 175 -> 175 |
| dea0aa378 perf(sorting): partition sequences among threads by bases | seq2sdbg | real3 | 9.1 | -36.2% [-36.8, -34.8] | +0.1% [-0.3, +1.7] | 363 -> 363 |
| dea0aa378 perf(sorting): partition sequences among threads by bases | seq2sdbg | ctl_ani99_r30_s1 | 5.8 | -36.0% [-36.2, -34.0] | -4.3% [-5.4, -0.8] | 314 -> 314 |
| a2cd5f725 perf(sorting): keep the per-bucket state of OffsetFiller in one struct | count | real3 | 4.3 | -9.0% [-9.9, -7.0] | -9.5% [-10.4, -8.5] | 241 -> 233 |
| a2cd5f725 perf(sorting): keep the per-bucket state of OffsetFiller in one struct | count | ctl_ani99_r30_s1 | 2.7 | -9.2% [-10.3, -6.7] | -8.8% [-9.9, -7.9] | 175 -> 167 |
| a2cd5f725 perf(sorting): keep the per-bucket state of OffsetFiller in one struct | seq2sdbg | real3 | 5.8 | +7.3% [+4.4, +8.1] | +6.4% [+4.5, +7.4] | 363 -> 363 |
| a2cd5f725 perf(sorting): keep the per-bucket state of OffsetFiller in one struct | seq2sdbg | ctl_ani99_r30_s1 | 3.7 | +7.7% [+3.7, +9.0] | +7.6% [+4.0, +8.9] | 314 -> 313 |
| 47b77aa62 perf(idba): avoid rebuilding k-mers in loop checks of HashGraph::Assemble | local | real3 | 17.9 | -6.8% [-9.9, -4.3] | -6.6% [-10.5, -4.4] | 145 -> 145 |
| 47b77aa62 perf(idba): avoid rebuilding k-mers in loop checks of HashGraph::Assemble | local | ctl_ani99_r30_s1 | 15.5 | -3.8% [-4.7, -3.0] | -4.3% [-4.5, -3.1] | 89 -> 89 |
| bb3eaca39 perf(assembly): skip redundant out-degree checks in VertexToDNAString | assemble | real3 | 18.4 | -6.5% [-7.0, -6.0] | -5.6% [-6.4, -4.3] | 76 -> 76 |
| bb3eaca39 perf(assembly): skip redundant out-degree checks in VertexToDNAString | assemble | ctl_ani99_r30_s1 | 10.0 | -9.9% [-10.4, -7.7] | -7.9% [-8.7, -7.6] | 48 -> 48 |
| 64a96ac00 perf(assembly): evaluate simple-path nodes once when building unitigs | seq2sdbg | real3 | 6.2 | +2.9% [-1.5, +3.0] | +2.7% [-0.9, +3.1] | 363 -> 363 |
| 64a96ac00 perf(assembly): evaluate simple-path nodes once when building unitigs | seq2sdbg | ctl_ani99_r30_s1 | 4.0 | -0.8% [-1.7, +0.6] | -0.4% [-2.2, +0.5] | 313 -> 314 |
| 64a96ac00 perf(assembly): evaluate simple-path nodes once when building unitigs | assemble | real3 | 17.3 | -6.6% [-8.6, -6.2] | -6.9% [-9.2, -6.3] | 76 -> 82 |
| 64a96ac00 perf(assembly): evaluate simple-path nodes once when building unitigs | assemble | ctl_ani99_r30_s1 | 9.0 | -8.7% [-9.1, -6.1] | -9.6% [-10.7, -9.4] | 48 -> 52 |
| f07e8e897 perf(assembly): find candidate tips by node and skip ignored edges by word | seq2sdbg | real3 | 6.4 | -1.4% [-3.6, -0.4] | -1.5% [-3.3, -0.8] | 363 -> 363 |
| f07e8e897 perf(assembly): find candidate tips by node and skip ignored edges by word | seq2sdbg | ctl_ani99_r30_s1 | 4.0 | +0.1% [-0.3, +1.0] | +0.3% [-0.1, +0.6] | 314 -> 313 |
| f07e8e897 perf(assembly): find candidate tips by node and skip ignored edges by word | assemble | real3 | 15.9 | -5.4% [-7.6, -5.3] | -6.8% [-9.7, -6.2] | 82 -> 82 |
| f07e8e897 perf(assembly): find candidate tips by node and skip ignored edges by word | assemble | ctl_ani99_r30_s1 | 8.3 | -7.0% [-8.4, -5.6] | -9.7% [-10.2, -8.6] | 52 -> 52 |
| 41311c81e perf(assembly): balance threads when writing contigs | assemble | real3 | 15.0 | -2.7% [-3.0, -1.9] | -0.7% [-1.0, -0.1] | 82 -> 81 |
| 41311c81e perf(assembly): balance threads when writing contigs | assemble | ctl_ani99_r30_s1 | 7.7 | -2.8% [-4.0, -1.2] | -0.7% [-2.2, +1.1] | 52 -> 52 |
| 056435a4a perf(iterate): prefetch hash slots when collecting k-mers | iterate | real3 | 6.3 | +0.2% [-0.8, +1.5] | -0.3% [-0.7, +0.3] | 123 -> 122 |
| 056435a4a perf(iterate): prefetch hash slots when collecting k-mers | iterate | ctl_ani99_r30_s1 | 4.8 | +0.2% [-2.9, +1.3] | +0.1% [-1.3, +1.2] | 84 -> 83 |

## All commits together

| commit | stage | set | time before (s) | wall | CPU | peak memory (MB) |
|---|---|---|---|---|---|---|
| all | count | real3 | 4.9 | -21.3% [-25.2, -14.5] | -22.9% [-24.4, -14.4] | 241 -> 233 |
| all | count | ctl_ani99_r30_s1 | 3.3 | -25.3% [-25.9, -23.9] | -25.6% [-25.8, -24.0] | 175 -> 167 |
| all | seq2sdbg | real3 | 9.3 | -33.4% [-34.1, -32.1] | +3.4% [+1.7, +4.6] | 363 -> 363 |
| all | seq2sdbg | ctl_ani99_r30_s1 | 5.8 | -31.8% [-32.6, -31.3] | +1.5% [-0.1, +2.8] | 314 -> 313 |
| all | assemble | real3 | 18.4 | -20.6% [-21.3, -17.3] | -19.4% [-19.7, -16.6] | 76 -> 81 |
| all | assemble | ctl_ani99_r30_s1 | 9.9 | -24.1% [-26.5, -22.8] | -25.3% [-27.1, -24.6] | 48 -> 52 |
| all | local | real3 | 17.9 | -6.3% [-7.8, -5.5] | -6.2% [-8.2, -5.6] | 145 -> 145 |
| all | local | ctl_ani99_r30_s1 | 15.5 | -4.2% [-4.8, -3.8] | -4.3% [-4.6, -3.7] | 89 -> 89 |
| all | iterate | real3 | 6.4 | -0.0% [-1.1, +0.5] | -0.8% [-0.8, +0.2] | 122 -> 122 |
| all | iterate | ctl_ani99_r30_s1 | 4.8 | +0.4% [-1.5, +0.6] | +0.6% [-1.1, +0.8] | 84 -> 83 |
