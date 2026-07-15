#!/usr/bin/env bash
# Smoke test only: short MD and non-converged MMGBSA sampling; never use for science.
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
CONFIG=""; METRIC="CNNscore"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --config) CONFIG=$2; shift 2;;
    --metric) METRIC=$2; shift 2;;
    *) echo "Usage: $0 --config configs/run.json [--metric CNNscore]" >&2; exit 2;;
  esac
done
[[ -n "$CONFIG" ]] || { echo '--config is required' >&2; exit 2; }
SOURCE_CONFIG=$(realpath "$CONFIG")
readarray -t PATHS < <(python - "$SOURCE_CONFIG" <<'PY'
import json,sys
from pathlib import Path
p=Path(sys.argv[1]); c=json.loads(p.read_text()); b=p.parent
for key in ('target_prep_dir','generation_dir','filter_dir','docking_dir','ligand_parameter_dir','md_system_dir'):
    x=Path(c['run'][key]); print((b/x).resolve() if not x.is_absolute() else x)
PY
)
PREP=${PATHS[0]}; GEN=${PATHS[1]}; FILTER=${PATHS[2]}; DOCK=${PATHS[3]}; LIGPAR=${PATHS[4]}; SYSTEM=${PATHS[5]}; RUN_DIR=$(dirname "$DOCK")
mkdir -p "$RUN_DIR"
CONFIG="$RUN_DIR/resolved_smoke_config.json"
python - "$SOURCE_CONFIG" "$CONFIG" <<'PY'
import json,sys
from pathlib import Path
src=Path(sys.argv[1]).resolve(); dst=Path(sys.argv[2]).resolve(); base=src.parent
c=json.loads(src.read_text())
def absolutize(value):
    if not isinstance(value, str) or value == '' or value.startswith('cuda:'):
        return value
    p=Path(value).expanduser()
    if p.is_absolute() or value in {'gmx','vina'}:
        return value
    return str((base/p).resolve())
for section in ('run','target','targetdiff','docking','md','mmgbsa','filter','pocket2mol','vina','pose_selection','dual_target'):
    if isinstance(c.get(section), dict):
        for key,value in list(c[section].items()):
            if key not in {'ligand_resname','ligand_charge','ligand_multiplicity','autobox_ligand'} and any(token in key for token in ('dir','path','file','complex','protein','receptor','repository','config','input','output','gmx','bin')):
                c[section][key]=absolutize(value)
            elif key == 'autobox_ligand':
                c[section][key]=absolutize(value)
dst.write_text(json.dumps(c,indent=2)+'\n')
PY
run_stage() { "$ROOT/bin/asforge" run --config "$CONFIG" --stage "$1"; }
[[ -f "$PREP/pocket.pdb" ]] || run_stage prepare-pocket
find "$GEN/sdf" -name '*.sdf' -print -quit 2>/dev/null | grep -q . || run_stage generate
[[ -f "$FILTER/filter_manifest.csv" ]] || run_stage filter
find "$DOCK" -name '*_gnina.sdf.gz' -print -quit 2>/dev/null | grep -q . || run_stage dock
BEST="$RUN_DIR/best_gnina_pose.sdf"
[[ -f "$BEST" ]] || python "$ROOT/stages/select_best_gnina_pose.py" --docking-dir "$DOCK" --output "$BEST" --metric "$METRIC"
python - "$CONFIG" "$BEST" "$ROOT" "$RUN_DIR" <<'PY'
import json,sys
from pathlib import Path
p=Path(sys.argv[1]); c=json.loads(p.read_text())
c['md']['docked_ligand']=sys.argv[2]
c['md']['mdp_dir']=str(Path(sys.argv[3])/'configs/mdp_smoke')
c['md']['run_production']=True
inp=Path(sys.argv[4])/'mmpbsa_smoke.in'
inp.write_text('&general\n startframe=1, endframe=10, interval=1, verbose=1,\n/\n&gb\n igb=5, saltcon=0.150,\n/\n')
c['mmgbsa']['input_file']=str(inp)
p.write_text(json.dumps(c,indent=2)+'\n')
PY
[[ -f "$LIGPAR/LIG.prmtop" ]] || run_stage parameterize
[[ -f "$SYSTEM/em.tpr" ]] || run_stage solvate
[[ -f "$SYSTEM/prod.xtc" ]] || run_stage equilibrate
[[ -f "$SYSTEM/FINAL_RESULTS_MMPBSA.csv" ]] || run_stage mmgbsa
python "$ROOT/stages/analyze_smoke.py" --system-dir "$SYSTEM" --output "$RUN_DIR/smoke_summary.json"
echo "Smoke workflow complete: $RUN_DIR/smoke_summary.json"
echo "Resolved smoke config: $CONFIG"
