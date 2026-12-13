#!/usr/bin/env python3
# Purpose: Scope the shared Git safety audit to this task without inspecting parallel workspaces
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-27
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[3]
REPO=ROOT.parents[1]
PREFIX=str(ROOT.relative_to(REPO))
SKILL=Path('/mnt/raid/wutian/.codex/skills/git-hygiene/scripts/audit_git_candidates.py')

def main():
    audit=SourceFileLoader('git_audit',str(SKILL)).load_module()
    def candidates(repo):
        found={}
        for args,source in [
            (['diff','--cached','--name-only','--diff-filter=ACMRTUXB','-z','--',PREFIX],'staged'),
            (['diff','--name-only','--diff-filter=ACMRTUXB','-z','--',PREFIX],'unstaged'),
            (['ls-files','--others','--exclude-standard','-z','--',PREFIX],'untracked'),
        ]:
            audit.add_candidates(found,audit.nul_paths(audit.run_git(repo,args)),source)
        return found
    audit.changed_candidates=candidates
    result=audit.audit(REPO,10*1024*1024,100,set())
    print(json.dumps(result,indent=2))
    (ROOT/'logs/git-task-audit.json').write_text(json.dumps(result,indent=2))
    if result['findings']:
        raise SystemExit(1)

if __name__=='__main__':
    main()
