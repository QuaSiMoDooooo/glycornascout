# WGA public example result

These files come from a real two-library WGA glycoRNA profiling run using
GSE224128 runs SRR27034834 (pMN Input) and SRR27034830 (pMN WGA). Each FASTQ
was reduced to its first 250,000 records before analysis.

| File | Content | SHA-256 |
| --- | --- | --- |
| [Candidates](../assets/examples/wga-pmn-real-subset/candidates.tsv) | 39 public candidate rows | `45a92c071590badf8dd035bacf8b4f4f9d31eba7392b4c43f4086315e5087405` |
| [Evidence](../assets/examples/wga-pmn-real-subset/evidence.tsv) | 39 matched capture/Input evidence rows | `5f946c58fc27d0d091e7a6e81defe6e20064d67bf2262f6edc38efbd670f37c6` |
| [Annotations](../assets/examples/wga-pmn-real-subset/candidate-annotations.json) | 39 candidate annotation records | `a856391160d73df66b8e8a5b9bb4d76cdb049a8fce805395445b780fd07d8acd` |

The analysis used a source-only GRCm39 custom reference, `count > 30 * N` with
`N=2`, independent BH FDR `< 0.05`, and RPM fold `>= 4`. The WGA and Input
mapped-read denominators were 94,714 and 62,442 reads, respectively.

The first candidate is `Candidate-000001`, reference RNA
`URS00027E1AA4_10090`, exact sequence `AAATCGGTCGTCCGACC`. Its evidence row
records 141 WGA reads and 5 Input reads.

See [the full FASTQ tutorial](../tutorials/wga-glycorna-profiling.md) for input
preparation, Auto Build, analysis, and export commands.
