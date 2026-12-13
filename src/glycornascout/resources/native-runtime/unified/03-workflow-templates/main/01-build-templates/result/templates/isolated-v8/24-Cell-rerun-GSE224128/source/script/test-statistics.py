#!/usr/bin/env python3
# Purpose: Independently validate Fisher right-tail and BH against SciPy and R
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import importlib.util
import json
import pathlib
import subprocess
import numpy as np
from scipy.stats import fisher_exact,hypergeom
ROOT=pathlib.Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('summary',ROOT/'script/summarize-small-rna.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
tables=[(0,0,10,20),(1,0,10,20),(0,1,10,20),(9,1,10,20),(100,50,100000,150000),(1818457,31999,9922659,3110323)]
p=[];reference=[]
for a,c,nt,ni in tables:
    p.append(float(hypergeom.sf(a-1,nt+ni,a+c,nt)))
    reference.append(float(fisher_exact([[a,nt-a],[c,ni-c]],alternative='greater').pvalue))
assert np.allclose(p,reference,rtol=1e-10,atol=1e-12)
values=np.array([0.,1e-12,.002,.002,.01,.1,.9,1.])
r=subprocess.run(['/mnt/raid/wutian/.conda/envs/glycorna/bin/Rscript','-e','cat(p.adjust(c(0,1e-12,.002,.002,.01,.1,.9,1),method="BH"),sep=",")'],text=True,capture_output=True,check=True)
expected=np.fromstring(r.stdout,sep=',')
assert np.allclose(mod.bh(values),expected,atol=1e-10)
(ROOT/'config/statistics-test.json').write_text(json.dumps({'fisher_test_tables':len(tables),'hypergeom_matches_scipy_fisher':True,'BH_matches_R_p_adjust':True,'BH_ties_zeros_ones_checked':True},indent=2))
print('PASS: Fisher right tail, BH ties/zeros/ones')
