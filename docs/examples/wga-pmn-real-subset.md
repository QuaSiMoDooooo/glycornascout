# WGA public example result

Explore the candidate, evidence, and annotation files from a two-library
WGA glycoRNA profiling run. The analysis used the first 250,000 FASTQ records
from each library in GSE224128: SRR27034834 (pMN Input) and SRR27034830 (pMN WGA).

| File | Content |
| --- | --- |
| [Candidates](../assets/examples/wga-pmn-real-subset/candidates.tsv) | 39 public candidate rows |
| [Evidence](../assets/examples/wga-pmn-real-subset/evidence.tsv) | 39 matched capture/Input evidence rows |
| [Annotations](../assets/examples/wga-pmn-real-subset/candidate-annotations.json) | 39 candidate annotation records |

The analysis used a GRCm39 custom reference without prebuilt indexes, `count > 30 * N` with
`N=2`, independent BH FDR `< 0.05`, and RPM fold `>= 4`. The WGA and Input
mapped-read denominators were 94,714 and 62,442 reads, respectively.

The first candidate is `Candidate-000001`, reference RNA
`URS00027E1AA4_10090`, exact sequence `AAATCGGTCGTCCGACC`. Its evidence row
records 141 WGA reads and 5 Input reads.

See [the full FASTQ tutorial](../tutorials/wga-glycorna-profiling.md) for input
preparation, Auto Build, analysis, and export commands.
