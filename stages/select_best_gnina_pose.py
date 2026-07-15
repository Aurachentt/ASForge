#!/usr/bin/env python3
"""Select one GNINA SDF record by a numeric property and write a single-pose SDF."""
import argparse
import gzip
from pathlib import Path

def records(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as handle:
        text = handle.read()
    return [item + '$$$$\n' for item in text.split('$$$$') if item.strip()]

def prop(record, name):
    marker = f'> <{name}>'
    if marker not in record: return None
    try: return float(record.split(marker, 1)[1].splitlines()[1].strip())
    except (IndexError, ValueError): return None

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--docking-dir',required=True,type=Path); p.add_argument('--output',required=True,type=Path)
    p.add_argument('--metric',default='CNN_VS'); p.add_argument('--lowest',action='store_true')
    a=p.parse_args(); best=None
    for file in sorted(a.docking_dir.glob('*_gnina.sdf.gz')):
        for rank,record in enumerate(records(file),1):
            value=prop(record,a.metric)
            if value is None: continue
            candidate=(value,file.name,rank,record)
            if best is None or (value < best[0] if a.lowest else value > best[0]): best=candidate
    if best is None: raise RuntimeError(f'No {a.metric} value found under {a.docking_dir}')
    a.output.parent.mkdir(parents=True,exist_ok=True); a.output.write_text(best[3])
    print(f'selected_file={best[1]} pose={best[2]} {a.metric}={best[0]} output={a.output}')
if __name__=='__main__': main()
