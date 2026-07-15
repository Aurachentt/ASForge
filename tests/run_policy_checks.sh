#!/usr/bin/env bash
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TMP="$ROOT/tests/tmp"
rm -rf "$TMP/rank" "$TMP/state" "$TMP/filter_update" "$TMP/mmgbsa"
mkdir -p "$TMP/rank" "$TMP/state" "$TMP/filter_update" "$TMP/mmgbsa"

python "$ROOT/stages/rank_dual_target_candidates.py" \
  --input "$ROOT/tests/data/dual_evidence_mixed.csv" \
  --policy "$ROOT/configs/cases/cmet_alk_policy.yaml" \
  --reference-id crizotinib \
  --output-dir "$TMP/rank"
test -s "$TMP/rank/normalized_evidence.csv"
test -s "$TMP/rank/decision_report.json"
python - "$TMP/rank/decision_report.json" <<'PY'
import json,sys
p=json.load(open(sys.argv[1]))
assert p['normalization_scope'] == 'target+backend+metric'
assert p['n_candidates_with_required_targets'] == 3
assert p['selected_candidates'][0] == 'TD3'
assert p['reference_comparison_applied'] is True
PY

CONFIG="$TMP/state/config.json"
cat > "$CONFIG" <<JSON
{
  "run": {"id": "illegal_state", "target_prep_dir": "$TMP/state/01_target_prep", "generation_dir": "$TMP/state/02_generation", "filter_dir": "$TMP/state/02_filter", "docking_dir": "$TMP/state/03_docking", "pose_selection_dir": "$TMP/state/03_pose", "dual_rank_dir": "$TMP/state/03_rank", "ligand_parameter_dir": "$TMP/state/04_lig", "md_system_dir": "$TMP/state/05_md"},
  "agent": {"enforce_policy": true},
  "policy_file": "../../configs/workflow_policy.yaml",
  "target": {"full_complex": "/missing.pdb", "ligand_resname": "LIG"},
  "md": {"docked_ligand": "/missing.sdf", "ligand_charge": 0}
}
JSON
python "$ROOT/run_stage.py" --config "$CONFIG" --stage parameterize --dry-run >/tmp/asforge_policy.out 2>/tmp/asforge_policy.err
if python "$ROOT/run_stage.py" --config "$CONFIG" --stage parameterize >/tmp/asforge_policy_real.out 2>/tmp/asforge_policy_real.err; then
  echo "Policy check failed: illegal parameterize was allowed" >&2
  exit 1
fi
grep -q "Policy rejected stage parameterize" /tmp/asforge_policy_real.err

cp "$ROOT/configs/pipeline.example.json" "$TMP/filter_update/config.json"
cp "$ROOT/configs/workflow_policy.yaml" "$TMP/filter_update/workflow_policy.yaml"
python "$ROOT/stages/update_filter_policy.py" \
  --config "$TMP/filter_update/config.json" \
  --instruction "把MW放宽到750，logP限制在0到5，HBD不超过3" >/tmp/asforge_filter_update.out
python - "$TMP/filter_update/config.json" "$TMP/filter_update/workflow_policy.yaml" <<'PY'
import json,sys
from pathlib import Path
cfg=json.loads(Path(sys.argv[1]).read_text())
assert cfg['filter']['mw_max'] == 750.0
assert cfg['filter']['hbd_max'] == 3
assert cfg['filter']['logp_min'] == 0.0
assert cfg['filter']['logp_max'] == 5.0
policy=Path(sys.argv[2]).read_text()
assert 'mw_max: 750.0' in policy
assert 'hbd_max: 3' in policy
assert 'logp_min: 0.0' in policy
assert 'logp_max: 5.0' in policy
PY

python "$ROOT/stages/update_workflow_config.py" \
  --config "$TMP/filter_update/config.json" \
  --request "做100 ns MD，对接 exhaustiveness 设为16，NPT平衡用Berendsen" \
  --updates-json '{"md.production_ps":100000,"docking.exhaustiveness":16,"md.equilibration_barostat":"berendsen"}' >/tmp/asforge_workflow_update.out
python - "$TMP/filter_update/config.json" <<'PY'
import json,sys
cfg=json.load(open(sys.argv[1]))
assert cfg['md']['production_ps'] == 100000
assert cfg['docking']['exhaustiveness'] == 16
assert cfg['md']['equilibration_barostat'] == 'Berendsen'
PY


python - "$ROOT" "$TMP/state" <<'PY'
import json, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
from stages.common import prepare_policy_transition, commit_policy_transition

work = Path(sys.argv[2])
filter_dir = work / "filtered"
filter_dir.mkdir(exist_ok=True)
config = work / "dual_state.json"
payload = {
    "run": {
        "id": "dual_state",
        "target_prep_dir": str(work / "01_target_prep"),
        "filter_dir": str(filter_dir),
    },
    "agent": {"enforce_policy": True},
    "target": {"name": "c-MET"},
    "docking": {"target": "c-MET"},
    "dual_target": {"required_targets": ["c-MET", "ALK"]},
}
config.write_text(json.dumps(payload))
(work / "agent_state.json").write_text(json.dumps({"state": "CANDIDATES_FILTERED", "history": []}))
first = prepare_policy_transition(config, "dock", False)
assert first["workflow_state_after"] == "TARGET_DOCKING_IN_PROGRESS"
commit_policy_transition(config, "dock", first, True)

payload["docking"]["target"] = "ALK"
config.write_text(json.dumps(payload))
second = prepare_policy_transition(config, "dock", False)
assert second["workflow_state_after"] == "DUAL_DOCKING_COMPLETED"
commit_policy_transition(config, "dock", second, True)
state = json.loads((work / "agent_state.json").read_text())
assert state["completed_docking_targets"] == ["ALK", "c-MET"]
try:
    prepare_policy_transition(config, "select-pose", False)
except RuntimeError as exc:
    assert "rank-dual" in str(exc)
else:
    raise AssertionError("dual-target select-pose bypass was allowed")
rank = prepare_policy_transition(config, "rank-dual", False)
assert rank["workflow_state_after"] == "MD_SELECTED"
PY

cat > "$TMP/mmgbsa/evidence.csv" <<'CSV'
candidate_id,target,binding_energy_mean,binding_energy_sd,status
reference_ligand,target_1,-50,2,success
reference_ligand,target_2,-48,2,success
candidate_A,target_1,-60,4,success
candidate_A,target_2,-55,3,success
candidate_B,target_1,-62,6,success
candidate_B,target_2,-54,2,success
CSV
python "$ROOT/stages/rank_mmgbsa_candidates.py"   --input "$TMP/mmgbsa/evidence.csv"   --policy "$ROOT/configs/cases/cmet_alk_policy.yaml"   --required-target target_1 --required-target target_2   --reference-id reference_ligand   --output-dir "$TMP/mmgbsa/results" >/tmp/asforge_mmgbsa_rank.out
python - "$TMP/mmgbsa/results/mmgbsa_decision_report.json" <<'PY'
import json, sys
report = json.load(open(sys.argv[1]))
assert report["selected_candidates"] == ["candidate_A"]
assert report["n_selected"] == 1
failures = {row["candidate_id"]: row["failure_reasons"] for row in report["decisions"]}
assert "binding_energy_sd" in failures["candidate_B"]
PY


python - "$ROOT" "$TMP/state" <<'PY'
import json, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
from run_stage import safe_target_name
from stages.common import prepare_policy_transition

root = Path(sys.argv[1])
work = Path(sys.argv[2])
assert safe_target_name("c-MET") == "c-MET"
assert safe_target_name("Target A/B") == "Target_A_B"
config = work / "finalize_state.json"
payload = {
    "run": {
        "id": "finalize_state",
        "target_prep_dir": str(work / "finalize" / "01_target_prep"),
        "mmgbsa_rank_dir": str(work / "finalize" / "07_mmgbsa_ranking"),
        "report_dir": str(work / "finalize" / "08_report"),
    },
    "agent": {"enforce_policy": True},
    "policy_file": str(root / "configs" / "cases" / "cmet_alk_policy.yaml"),
    "target": {"name": "target"},
}
config.write_text(json.dumps(payload))
state_path = work / "finalize" / "agent_state.json"
state_path.parent.mkdir(parents=True, exist_ok=True)
state_path.write_text(json.dumps({"state": "MMGBSA_COMPLETED", "history": []}))
audit = prepare_policy_transition(config, "report", False)
assert audit["workflow_state_after"] == "MMGBSA_COMPLETED"
try:
    prepare_policy_transition(config, "finalize", False)
except RuntimeError as exc:
    assert "rank-mmgbsa" in str(exc)
else:
    raise AssertionError("case workflow finalized without MM/GBSA ranking")
state_path.write_text(json.dumps({"state": "FINAL_CANDIDATES_SELECTED", "history": []}))
finalize = prepare_policy_transition(config, "finalize", False)
assert finalize["workflow_state_after"] == "WORKFLOW_COMPLETED"
PY

printf 'Policy checks passed
'
