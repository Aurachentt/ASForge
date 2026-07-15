#!/usr/bin/env python3
"""Write a compact artifact/status summary for a smoke workflow run."""
import argparse, csv, json
from pathlib import Path

def main():
    p=argparse.ArgumentParser(); p.add_argument('--system-dir',required=True,type=Path); p.add_argument('--output',required=True,type=Path); a=p.parse_args()
    work=a.system_dir; expected=['em.gro','nvt.gro','npt.gro','prod.tpr','prod.xtc','FINAL_RESULTS_MMPBSA.dat','FINAL_RESULTS_MMPBSA.csv']
    summary={'system_dir':str(work),'artifacts':{name:(work/name).is_file() for name in expected}}
    result=work/'FINAL_RESULTS_MMPBSA.csv'
    if result.is_file():
        with result.open() as f: summary['mmpbsa_csv_preview']=list(csv.reader(f))[:5]
    a.output.write_text(json.dumps(summary,indent=2)+'\n'); print(a.output)
if __name__=='__main__': main()
