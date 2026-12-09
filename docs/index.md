# GlycoRNAScout

GlycoRNAScout provides a Python API and command-line interface for twelve
validated RNA identification workflows and three downstream analysis tools.

## One engine, three interfaces

| Interface | Entry point | Use case |
| --- | --- | --- |
| CLI | `glycornascout` | Interactive and scheduled analyses |
| Python API | `GlycoRNAScout` | Notebooks and application integration |
| Native runtime | Unified Web registry | Scientific execution and provenance |

The package validates the package schema, sample design, reference mode and
tool inputs. Identification then runs the exact native template and reference
contract selected by the Web registry.

## Supported analysis routes

- **Site level:** GlycoRNA RT-stop mapping returns RT-stop sites with RNA identity and support counts.
- **RNA level:** eleven workflows covering glycoRNA, cell-surface RNA and
  ER-RNA.
- **Tools:** BLAST nucleotide search, RNA secondary-structure comparison and
  site-level motif analysis.

## First checks

```bash
glycornascout doctor
glycornascout catalog --route rna
glycornascout catalog --route site
```

Continue with [Installation](installation.md) and [Quick start](quickstart.md).
