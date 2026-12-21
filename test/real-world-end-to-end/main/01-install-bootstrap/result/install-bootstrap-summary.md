# Stage 01: clean installation and native-tool bootstrap

- Wheel: `glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`
- Wheel SHA-256:
  `3a78a69578196263c30ce49f219f875bcb9a5bb905124895d7d29ef5d4669bfc`
- New environment: system Python 3.12.3 venv, no `PYTHONPATH`, no editable
  install, executed from `/tmp`.
- Import source:
  `scratch/venv/lib/python3.12/site-packages/glycornascout/__init__.py`
- Version and catalog: `0.1.0`, 13 public workflows, including
  `General Pipeline`.
- `pip install --upgrade pip` and wheel installation completed in 52 seconds.
- Python dependency cache: 97,933,041 bytes; installed venv: 473,898,829 bytes.
- Public `glycornascout bootstrap --solver conda --execute --json` completed in
  8 minutes 36 seconds using the wheel's explicit Linux-64 lock and isolated
  Conda cache.
- Conda package archives downloaded: 1,305,715,221 bytes; extracted native-tool
  environments: 4,994,468,488 bytes; Conda cache including extracted packages:
  9,010,526,474 bytes.
- `glycornascout doctor --json`: all 37 checks passed.
- Scratch usage after installation and bootstrap: 10,395,906,746 bytes.
- The public Pages installation channel still serves the older 12-workflow
  wheel. This stage verifies the approved local candidate wheel only and does
  not claim that the public installation channel has caught up.
