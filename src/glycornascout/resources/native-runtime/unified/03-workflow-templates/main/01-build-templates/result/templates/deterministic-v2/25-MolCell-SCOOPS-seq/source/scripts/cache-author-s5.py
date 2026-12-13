#!/usr/bin/env python3
# Purpose: Read published S5 workbook into a reproducible local comparison cache
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
from pathlib import Path
import numpy as np
import openpyxl
ROOT=Path(__file__).resolve().parents[1];RAW=ROOT.parents[1]/'rawdata/newdata-csRNA/25-MolCell-SCOOPS-seq'
def main():
 w=openpyxl.load_workbook(next((RAW/'supplementary').glob('*mmc6.xlsx')),read_only=True,data_only=True);rows=list(w.active.values)[2:];ids=[r[0] for r in rows];assert len(ids)==len(set(ids))==165002
 a=np.array([[r[i] or 0 for i in [7,8,9,10,12,13,14,15]] for r in rows],float)
 np.savez_compressed(ROOT/'work/author-s5.npz',rpm=a,ids=np.array(ids),names=np.array([r[2] for r in rows]),genes=np.array([r[1] for r in rows]),biotypes=np.array([r[5] for r in rows]),lengths=np.array([r[4] for r in rows]))
if __name__=='__main__':main()
