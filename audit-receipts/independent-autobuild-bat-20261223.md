# Independent Auto-build: bat missing-source boundary and manual synthetic recovery

- Recorded: `2026-12-23T18:50:46+08:00` on `biotree_tang_12`
- Status: **passed boundary and manual synthetic smoke**
- Test root: `/home/data/t120455/tmp/glycornascout-test`
- Wheel: `/home/data/t120455/tmp/glycornascout-test/install/dist-wheel-311dd8e/glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl` (SHA-256 `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d`)

## Real missing-source boundary

- `MERR HRP-seq` exited 1 with: `Auto-build still needs explicit URLs for: genome, gtf.`
- `General Pipeline` exited 1 with: `Auto-build still needs explicit URLs for: transcripts, transcript_family, rna_metadata, rna_coordinates, rna_catalog.`
- Both runs generated editable `auto-build.yml` templates. No official bat source was downloaded or invented.

## Manual synthetic fixture (non-official)

- Fixture: `/home/data/t120455/tmp/glycornascout-test/fixtures/independent-autobuild-bat-manual-20261223` — explicit synthetic/manual test data, not an Eptesicus fuscus reference.
- Offline build exited 0; ZIP: `/home/data/t120455/tmp/glycornascout-test/runs/independent-autobuild-bat-build-20261223/General Pipeline-custom-reference.zip` (3,812 B, SHA-256 `a30cca9814ad91b8ca2804b86f9413bf6aa888b92114e3b562368d2cb690d079`).
- Identify exited 0; run state `committed`; workflow `General Pipeline`; species `custom` / requested `eptesicus_fuscus`.
- Result: 2 candidates, counts 10.0 and 2.0 from 12 single-end reads; reference audit passed with 2/2 direct genomic annotations.
- Annotations: `chrBatSynthetic1:1200-1280(+)` and `chrBatSynthetic1:1500-1580(+)`, 0-based half-open, both available.
- Distribution: 2 lncRNA candidates; selected total 12 estimated molecules; 12 EM read groups (no UMI).
- Export from the task root matched saved candidates and annotations byte-for-byte (`{'candidates': True, 'annotations': True}`). The earlier export attempt passed `analysis/public` instead of the committed task root and was correctly rejected; that invocation error is retained as a test-fixture mistake, not a package defect.
