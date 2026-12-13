#!/usr/bin/env python3
# Purpose: Apply bundled Git candidate gates only to this authorized task directory
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import importlib.util
import json
import pathlib
import sys
ROOT=pathlib.Path(__file__).resolve().parents[1]
PROJECT=ROOT.parents[1]
def main():
    sys.dont_write_bytecode=True
    source=pathlib.Path('/mnt/raid/wutian/.codex/skills/git-hygiene/scripts/audit_git_candidates.py')
    spec=importlib.util.spec_from_file_location('git_candidate_audit',source)
    module=importlib.util.module_from_spec(spec);sys.modules[spec.name]=module;spec.loader.exec_module(module)
    original=module.changed_candidates
    prefix=ROOT.relative_to(PROJECT).as_posix()+'/'
    # Enumerate Git path names, then exclude other tasks before any filesystem inspection.
    module.changed_candidates=lambda repo:{p:c for p,c in original(repo).items() if p.startswith(prefix)}
    report=module.audit(PROJECT,10*1024*1024,100,set())
    report['scope']=prefix
    (ROOT/'logs/git-candidate-audit.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
    if report['findings']:raise SystemExit(1)
if __name__=='__main__':main()
