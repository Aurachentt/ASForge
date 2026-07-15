#!/usr/bin/env bash
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TMP="$ROOT/tests/tmp/methods"
rm -rf "$TMP"
mkdir -p "$TMP/sdf"
python "$ROOT/stages/characterize_ligands.py" \
  --generated "$ROOT/tests/data/generated_small.csv" \
  --reference "TargetA=$ROOT/tests/data/actives_a_small.csv" \
  --reference "TargetB=$ROOT/tests/data/actives_b_small.csv" \
  --output-dir "$TMP/characterization" --no-plots
python - "$TMP/sdf" <<'PY'
import sys
from pathlib import Path
from rdkit import Chem
out=Path(sys.argv[1])
for i,smi in enumerate(['CCO','CCCCCCCCCCCC','CC(=O)NC(=O)N']):
    writer=Chem.SDWriter(str(out/f'{i}.sdf')); writer.write(Chem.MolFromSmiles(smi)); writer.close()
PY
python "$ROOT/stages/filter_ligands.py" --input-dir "$TMP/sdf" --output-dir "$TMP/filter" \
  --mode lipinski-veber --lipinski-max-violations 1 --mw-max 500 --hbd-max 5 --hba-max 10 --logp-max 5.0 --rotatable-max 10 --tpsa-max 140
cat > "$TMP/roc.json" <<JSON
{"docking_validation":{"datasets":[{"target":"T","active_results":"$ROOT/tests/data/roc_active_small.csv","decoy_results":"$ROOT/tests/data/roc_decoy_small.csv","score_column":"CNN_VS","ligand_column":"ligand_name","higher_better":true,"expected_actives":3,"expected_decoys":3}]}}
JSON
python "$ROOT/stages/validate_docking.py" --config "$TMP/roc.json" --output-dir "$TMP/roc"
python - "$TMP" <<'PY'
import json,sys
from pathlib import Path
import pandas as pd
root=Path(sys.argv[1])
summary=json.loads((root/'characterization/characterization_summary.json').read_text())
assert summary['generated_valid_unique']==4
assert summary['fingerprint']=={'type':'Morgan/ECFP4','radius':2,'bits':2048}
assert len(pd.read_csv(root/'characterization/molecular_properties.csv'))==8
roc=pd.read_csv(root/'roc/docking_roc_metrics.csv')
assert roc.loc[0,'roc_auc']==1.0
manifest=pd.read_csv(root/'filter/filter_manifest.csv')
assert {'lipinski_violation_count','veber_violations'}.issubset(manifest.columns)
PY
printf 'Methods checks passed\n'
