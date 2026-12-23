# Human empty-cache Auto-build receipt

**Receipt ID:** `independent-autobuild-human-empty-coldstart-0e1757c-20261224`
**Generated:** `2026-12-24T05:34:31+08:00`
**Server:** `biotree_tang_12` (`t120455`)
**Test root:** `/home/data/t120455/tmp/glycornascout-test`
**Package worktree HEAD at run:** `c6ca3507858922098c16c24c8af1ad8fe53ec0f9`
**Installed wheel source commit:** `0e1757c`
**Wheel SHA-256:** `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498`

## Outcome

| Stage | Result |
| --- | --- |
| Isolated empty-cache `--download` | exit 0; 13 sources; 2,492,069,288 B; hash mismatches 0 |
| Same-run `--build --offline` | exit 0; wall 15:35.75; max RSS 1,853,244 KiB |
| Empty method-cache download probe | exit 0; Dfam `downloaded`; 13 workflow sources reused from primary cache |
| Probe offline build | exit 0; Dfam `reused`; 16 role hashes match |

No FASTQ, identify, General Pipeline or advanced-tool execution was run.

## Isolation and Dfam provenance

- Primary baseline: `home_files_before=0`, `xdg_cache_files_before=0`, `reference_out_entries_before=0`, `existing_source_cache_seen=false`.
- Installed wheel contains a Dfam entry: `false`.
- Primary download started `2026-12-24T03:49:11+08:00`; primary Dfam birth was `2026-12-24 03:49:15.085683415 +0800` and final write was `2026-12-24 03:51:26.909471949 +0800` (30,902,108 B).
- `_download_sources` calls `_download_method_sources` before iterating the 13 official sources. The later build phase rewrote `source-download.json`; its Dfam status `reused` refers to reuse of the file created earlier in the same isolated run.
- The probe started with a fresh empty method cache and saved `source-download-download-phase.json` before build. Dfam was `downloaded` from `https://dfam.org/releases/Dfam_4.0/families/Dfam-curated_only-1.embl.gz`; attempt 1 received 4,390,608 B then lost the connection, and attempt 2 resumed with HTTP 206 to 30,902,108 B. The lock SHA-256 matched: `d368710320429ffcb8196ac0880fd428763221e278984e4fd1832ae129589a54`.
- The subsequent probe build records Dfam `reused`.

## Official sources

| Source ID | Bytes | Attempts | Checkpoint | SHA-256 |
| --- | ---: | ---: | --- | --- |
| `ensembl-human-genome` | 936,478,864 | 1 | `verified @ 936,478,864` | `a9b98f01b34057693db124a8e276f7d62822c3380e538c386c98512e0f6211d1` |
| `ensembl-human-gtf` | 145,778,890 | 1 | `verified @ 145,778,890` | `ef38b04cde03949d3b6a965575f1cad7861098ef029e7e8ed35c84debcaf13b8` |
| `rnacentral-human-sequences` | 703,029,348 | 6 | `verified @ 703,029,348` | `d355b6968efc9e9415d92bc1ff3dd85eb39a64df6d0f768c2f691327c083351d` |
| `rnacentral-human-bed` | 59,164,937 | 2 | `verified @ 59,164,937` | `b03d4fc545d42dfb5ee4a98d8c5c607c9bf343610d917808d2810500d8b2fa93` |
| `ncbi-human-assembly-report` | 80,454 | 1 | `verified @ 80,454` | `64318ddff470b69b261a667d813210044f60d4ce654253a547db80ff73638d38` |
| `rnacentral-mapping-mirbase` | 5,372,560 | 1 | `verified @ 5,372,560` | `d03ac6f9a325fb0f2bf4dd7e9100d101cec3e9a9bdbdf5afce70cd7ca918966e` |
| `rnacentral-mapping-gtrnadb` | 44,085,504 | 1 | `verified @ 44,085,504` | `0928c98338eb94a6b8c8dfb3aeb142835fc7afad7d30e6e59c6544a4655792ae` |
| `rnacentral-mapping-refseq` | 6,759,313 | 1 | `verified @ 6,759,313` | `8022c065045f5264c1db510b3e7c0bfbce467a69f4b1a7be5aa8c38c11459426` |
| `rnacentral-mapping-rfam` | 324,064,825 | 2 | `verified @ 324,064,825` | `c8f7802a0e8c59a4f8121b67ddd20877115c1f9b6f787a5be18e010a6355834a` |
| `rnacentral-mapping-ensembl` | 252,931,314 | 1 | `verified @ 252,931,314` | `a164a3d22797d32f012c6fc59a88bc5fd3498360734a8e47ea659984a8e7858a` |
| `mirbase-mature-fa` | 6,127,225 | 1 | `verified @ 6,127,225` | `52d69eeb3c23c5ed0f66c8c9f24e1ad2cd94cc34e72e4fc376c0dd438d2779ff` |
| `mirbase-hairpin-fa` | 7,650,549 | 1 | `verified @ 7,650,549` | `0b315c6071e84ee3bd8357c9696845f99b55842ec1cf8a83116fa01749467a5b` |
| `mirbase-human-gff` | 545,505 | 1 | `verified @ 545,505` | `45b2aa4f8306dc6b86831f652acb166567efe9e59c599d1b6f009f15d3424d07` |

Total unique bytes: **2,492,069,288**; hash mismatches: **0**.

### Source URLs

- `Homo_sapiens.GRCh38.dna.toplevel.fa.gz`: https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.toplevel.fa.gz
- `Homo_sapiens.GRCh38.116.chr_patch_hapl_scaff.gtf.gz`: https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.chr_patch_hapl_scaff.gtf.gz
- `homo_sapiens.fasta.gz`: https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/sequences/by-species/vertebrates/homo_sapiens.fasta.gz
- `homo_sapiens.GRCh38.bed.gz`: https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/genome_coordinates/bed/homo_sapiens.GRCh38.bed.gz
- `GCA_000001405.29_GRCh38.p14_assembly_report.txt`: https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.29_GRCh38.p14/GCA_000001405.29_GRCh38.p14_assembly_report.txt
- `mirbase.tsv`: https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/id_mapping/database_mappings/mirbase.tsv
- `gtrnadb.tsv`: https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/id_mapping/database_mappings/gtrnadb.tsv
- `refseq.tsv`: https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/id_mapping/database_mappings/refseq.tsv
- `rfam.tsv`: https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/id_mapping/database_mappings/rfam.tsv
- `ensembl.tsv`: https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/id_mapping/database_mappings/ensembl.tsv
- `mature.fa`: https://www.mirbase.org/download_version_files/23.1/mature.fa
- `hairpin.fa`: https://www.mirbase.org/download_version_files/23.1/hairpin.fa
- `hsa.gff3`: https://www.mirbase.org/download/hsa.gff3

### Retry detail

- `rnacentral-human-sequences`: attempt 1 transport_error status=200 requested_offset=0 received=245775689; attempt 2 transport_error status=206 requested_offset=245775689 received=38159625; attempt 3 transport_error status=206 requested_offset=485261906 received=25303625; attempt 4 transport_error status=206 requested_offset=510565531 received=991625; attempt 5 transport_error status=206 requested_offset=511557156 received=16095625; attempt 6 success status=206 requested_offset=527652781 received=41158839
- `rnacentral-human-bed`: attempt 1 transport_error status=200 requested_offset=0 received=13103691; attempt 2 success status=206 requested_offset=13103691 received=46061246
- `rnacentral-mapping-rfam`: attempt 1 transport_error status=None requested_offset=0 received=None; attempt 2 success status=200 requested_offset=0 received=324064825

## Reference integrity

- Primary ZIP: 3,362,238,661 B, SHA-256 `400e3c7b9805e2c27edce5da1bdd6be4dee51943574459572f1492ca9352c8c1`; 16 manifest roles; assembly `GRCh38.p14`; schema `cell21-paperlike-repeat-trna-v1`.
- Probe ZIP: 3,362,238,661 B, SHA-256 `e25c511f86644c386105c551e828f85d1b0cac0c34bbed6f83258a719edc446c`; 16 manifest roles.
- 16 role hashes equal previous verified audit: primary `true`, probe `true`. Whole-library metrics are therefore inherited by exact role-file SHA-256 identity: catalog 8451 rows, metadata 8826 rows, loci 587 rows.
- Repeat panel: 19 ordered members, 1 FASTA record, member sum 16,036 nt, container 16,429 nt, spacer sum 393 nt (histogram {'20': 6, '21': 13}).
- tRNA: 354 table rows, 354 FASTA records, 354 unique source reference IDs, 354 unique post-CCA sequence hashes; CCA added for 285 rows.

## Resource usage

- Primary start `2026-12-24T03:49:11+08:00`: test root 66,763,022,336 B; quota available 576,413,679,616 B (53.68%); task processes 2; guard breach ``.
- Primary finish `2026-12-24T05:08:59+08:00`: test root 95,436,300,288 B; quota available 547,740,401,664 B (51.01%); task processes 0; guard breach ``.
- Probe finish `2026-12-24T05:30:31+08:00`: test root 121,617,416,192 B; quota available 521,559,285,760 B (48.57%); task processes 0; guard breach ``.
