# Human Auto-build HTTP recovery summary

This record covers the installed-wheel built-in HTTP download path for
`GlycoRNA RT-stop mapping` (`human`, GRCh38.p14). The full machine-readable
summary is `http-recovery-summary.json`. It was produced from the dedicated
temporary scratch by `script/summarize-http-recovery.py`.

## Source download history

- The first installed-wheel HTTP cold start used an empty source cache. It
  downloaded 8 of the 13 release-pinned sources and retained Rfam at
  `5,559,683 / 324,064,825` bytes with its strong ETag. It stopped with exit
  status 1 after `1:08:46` when Rfam reconnects timed out during TLS handshake.
- A second process used the same output directory and download cache. It
  completed all 13 sources with exit status 0 in `20:10.19`. The Rfam transfer
  resumed with a 206 response from the retained offset. Seven of the 8 already
  verified sources reused their strong-validator checkpoints without network
  transfer; the 80,454-byte NCBI assembly report had no ETag and was obtained
  again in that process.
- The 13 source files total `2,492,069,288` bytes and their observed SHA-256
  values match the pinned checksums.
- The second-process receipt was produced by the previous candidate wheel,
  which saved verified cache state before writing terminal attempt fields.
  Its historical receipt records `last_outcome=pending` and is preserved
  unchanged. The final downloader writes `outcome=success` and
  `completed_offset` before `save_state("verified")`.

## Final installed-wheel checks

- Candidate wheel:
  `glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`,
  SHA-256
  `26dfe1a9f461e7f0f1acfa85b2a500e3af741248ba3dd48b3b4e6230398d259f`.
- Source distribution SHA-256:
  `60bac01597e48c35b7bf08b235cb5ce163fd33724a9569a0fd32222d1315db91`.
- The wheel was installed into an isolated Python 3.11 environment. With
  `PYTHONPATH` unset and outside the source tree, `glycornascout` imported from
  `venv-runtime-final/lib/python3.11/site-packages/glycornascout/__init__.py`.
- A complete pinned file can be reused offline without an ETag; incomplete
  checkpoints still require a strong ETag. After removing the task
  `source/` tree, the final wheel ran the same source plan with
  `--download --offline`. All 13 sources reported `reused-partial`, all 13
  final attempts were `success`, all cache entries were `verified`, and the
  command exited 0 in `0:33.87` with maximum RSS `73,520 KiB`.
- `http_download.py` records 19 retry events across the two online attempts.
  It uses single-connection finite ranges up to 64 MiB, 16 MiB checkpoints,
  `If-Range`, bounded retry and elapsed-time policy, final byte-count and
  SHA-256 checks, and atomic publication from the persistent source cache.

## Offline reference build and comparison

The final wheel compiled the Human reference from the same persistent source
cache with `reference --build --offline` into a new output directory:

- exit status 0; elapsed `19:02.03`; maximum RSS `1,844,140 KiB`;
- `public-reference.zip` size `3,362,238,661` bytes and SHA-256
  `e4e79c2ec8f821670f7a41fce6adaacb339752eb99183288566144bbe59aca26`;
- `reference-build.json`, `source-download.json`, source lock, and public
  bundle hashes agree;
- whole-library Human coordinate metrics and all 16 reference role hashes
  equal the existing accepted Human reference baseline;
- the Repeat container retains 19 ordered representatives and 393 nt total
  spacer; the 354 tRNA records have unique post-CCA sequences, with CCA added
  to 285 records and not added to 69;
- the audit contains 8,451 catalog IDs, 587 loci and 8,826 metadata rows; all
  536 catalog records without a valid genomic occurrence carry a reason.

The attempted plan-as-build reuse in the download directory failed in 2.00 s
before compilation because `action=download` differed from `action=build`.
The build then used the independent output directory above.

## Validation

- `tests/test_autobuild.py` plus
  `tests/test_autobuild_download_recovery.py`: `57 passed`.
- Download recovery tests: `14 passed` (included in the 57), covering
  independent-process resume, Retry-After and backoff, missing strong
  validators, object changes, invalid or overrun ranges, checksum rejection,
  local I/O translation, two-source rollback reuse, finite ranges, complete
  pinned-cache reuse without ETag, and terminal attempt fields.
- `mypy --strict src`: no issues in 36 source files.
- `ruff check src tests scripts`: passed; `ruff format --check src tests scripts`:
  118 files already formatted.
- Documentation contract tests: `374 passed`; `mkdocs build --strict` passed;
  final bilingual verification after the process record covered 36 pages and
  5,533 internal links.
- `twine check` passed for the final wheel and sdist.

No FASTQ analysis was rerun. The FASTQ evidence for the four user scenarios
remains in the earlier stage receipts. The dedicated scratch, including its
downloads, caches, environments, native tools, compiler output, wheel and
large logs, was removed after this concise record and the JSON summary were
written.
