#!/usr/bin/env python3
# Purpose: Build the O-workflow BLAST target database safely under a path containing spaces
# Created: 2026-10-29
# Creator: Quasimodo
# Last modified: 2026-10-29
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    source=ROOT/'reference/short-target.fa'
    # makeblastdb v5 reopens an absolute output basename internally; spaces in
    # that basename are parsed as multiple databases. Build in a temporary
    # path without spaces and move the completed, portable index components.
    with tempfile.TemporaryDirectory(prefix='spcgrna-blastdb-',dir=ROOT.parent) as tmp:
        directory=Path(tmp)
        shutil.copy2(source,directory/'short-target.fa')
        command=['makeblastdb','-in','short-target.fa','-dbtype','nucl','-out','short-target']
        subprocess.run(command,cwd=directory,check=True)
        components=[p for p in directory.glob('short-target.*') if p.suffix!='.fa']
        assert components
        for path in components:
            shutil.move(str(path),ROOT/'reference'/path.name)
    subprocess.run(['blastdbcmd','-db','reference/short-target','-info'],cwd=ROOT,check=True)
    report={'command':command,'fasta_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
            'components':[p.name for p in components],'blastdb_version':5}
    (ROOT/'reference/short-target-db-manifest.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    main()
