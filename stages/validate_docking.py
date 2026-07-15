#!/usr/bin/env python3
"""Calculate target-wise ROC curves from active and decoy docking results."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from sklearn.metrics import auc, roc_curve


def resolve(value: str, base: Path) -> Path:
    path = Path(value).expanduser()
    return (base / path).resolve() if not path.is_absolute() else path.resolve()


def read_best(path: Path, score_column: str, ligand_column: str, higher_better: bool) -> pd.DataFrame:
    frame = pd.read_csv(path)
    for column in (score_column, ligand_column):
        if column not in frame.columns: raise ValueError(f'Missing {column!r} in {path}; columns={list(frame.columns)}')
    frame = frame.dropna(subset=[score_column, ligand_column]).copy(); frame[score_column] = pd.to_numeric(frame[score_column], errors='raise')
    indices = frame.groupby(ligand_column)[score_column].idxmax() if higher_better else frame.groupby(ligand_column)[score_column].idxmin()
    return frame.loc[indices, [ligand_column, score_column]].reset_index(drop=True)


def labeled_scores(spec: dict, base: Path, score_column: str, ligand_column: str, higher: bool) -> pd.DataFrame:
    if spec.get('combined_results'):
        combined = read_best(resolve(spec['combined_results'], base), score_column, ligand_column, higher)
        decoy_table = pd.read_csv(resolve(spec['decoy_molecules'], base))
        decoy_column = str(spec.get('decoy_id_column', 'name'))
        if decoy_column not in decoy_table.columns: raise ValueError(f'Missing {decoy_column!r} in decoy_molecules')
        decoy_ids = set(decoy_table[decoy_column].dropna().astype(str))
        combined['label'] = (~combined[ligand_column].astype(str).isin(decoy_ids)).astype(int)
        return combined
    active = read_best(resolve(spec['active_results'], base), score_column, ligand_column, higher); active['label'] = 1
    decoy = read_best(resolve(spec['decoy_results'], base), score_column, ligand_column, higher); decoy['label'] = 0
    return pd.concat([active, decoy], ignore_index=True)


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('--config',required=True,type=Path); parser.add_argument('--output-dir',required=True,type=Path)
    args=parser.parse_args(); config_path=args.config.resolve(); cfg=json.loads(config_path.read_text()); specs=cfg.get('docking_validation',{}).get('datasets',[])
    if not specs: raise ValueError('docking_validation.datasets is empty')
    out=args.output_dir.resolve()
    if out.exists() and any(out.iterdir()): raise RuntimeError(f'Output directory is not empty: {out}')
    out.mkdir(parents=True,exist_ok=True); curves=[]; metrics=[]; scores=[]; fig,ax=plt.subplots(figsize=(7,6),dpi=200)
    for spec in specs:
        target=str(spec['target']); score_column=str(spec.get('score_column','CNN_VS')); ligand_column=str(spec.get('ligand_column','ligand_name')); higher=bool(spec.get('higher_better',True))
        combined=labeled_scores(spec,config_path.parent,score_column,ligand_column,higher)
        n_actives=int((combined.label==1).sum()); n_decoys=int((combined.label==0).sum())
        for key, observed in (('expected_actives',n_actives),('expected_decoys',n_decoys)):
            if spec.get(key) is not None and int(spec[key]) != observed: raise RuntimeError(f'{target}: {key}={spec[key]}, observed={observed}')
        decision=combined[score_column].to_numpy() if higher else -combined[score_column].to_numpy()
        fpr,tpr,thresholds=roc_curve(combined.label.to_numpy(),decision); roc_auc=float(auc(fpr,tpr))
        curves.extend({'target':target,'fpr':x,'tpr':y,'threshold':threshold} for x,y,threshold in zip(fpr,tpr,thresholds))
        scores.extend({'target':target,'ligand_id':row[ligand_column],'label':int(row.label),'score':row[score_column]} for _,row in combined.iterrows())
        record={'target':target,'score_column':score_column,'higher_better':higher,'n_actives':n_actives,'n_decoys':n_decoys,'roc_auc':roc_auc}; metrics.append(record)
        ax.plot(fpr,tpr,linewidth=2,label=f'{target} (AUC={roc_auc:.3f})')
    ax.plot([0,1],[0,1],linestyle='--',color='gray',linewidth=1); ax.set(xlabel='False positive rate',ylabel='True positive rate',xlim=(0,1),ylim=(0,1)); ax.legend(frameon=False)
    fig.tight_layout(); fig.savefig(out/'docking_roc.png',dpi=300); plt.close(fig)
    pd.DataFrame(curves).to_csv(out/'docking_roc_curves.csv',index=False); pd.DataFrame(scores).to_csv(out/'docking_validation_scores.csv',index=False); pd.DataFrame(metrics).to_csv(out/'docking_roc_metrics.csv',index=False)
    (out/'docking_roc_summary.json').write_text(json.dumps({'datasets':metrics},indent=2)+'\n'); print(json.dumps({'datasets':metrics},indent=2))
if __name__=='__main__': main()
