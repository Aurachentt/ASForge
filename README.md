# ASForge

ASForge is a configuration-driven, agent-ready pipeline for structure-based molecular discovery. It connects pocket preparation, molecular generation, physicochemical filtering, molecular docking, molecular dynamics, trajectory analysis, and MM/GBSA calculation in one auditable workflow.

## Workflow

The single-target workflow is:

```text
prepare-pocket -> generate -> characterize -> filter -> dock -> select-pose
-> parameterize -> solvate -> equilibrate -> analyze-md -> mmgbsa
```

For multi-target studies, every target declared in `dual_target.required_targets` must produce successful docking evidence before deterministic `rank-dual` selection can advance candidates to MD. After per-system MM/GBSA calculations, `rank-mmgbsa` applies uncertainty and reference-ligand rules across all required targets.

Optional independently callable stages provide Pocket2Mol generation, AutoDock Vina docking, docking ROC/AUC validation, deterministic multi-target ranking, and PLIP interaction analysis.

ASForge records commands, configuration, input, and output hashes, timestamps, state transitions, and failures in `runs/<run_id>/manifest.jsonl`.

## Capabilities

### Molecular generation and filtering

- Ligand-centered pocket extraction from a protein-ligand PDB structure
- TargetDiff and optional Pocket2Mol generation
- MW, cLogP, TPSA, QED, HBD, HBA, and rotatable-bond calculation
- ECFP4 chemical-space PCA and Tanimoto similarity to reference active sets
- Lipinski/Veber or strict configurable filtering with rejection reasons

### Docking and selection

- GNINA docking with per-pose and best-per-ligand result tables
- AutoDock Vina as an alternative docking backend
- ROC curves and AUC calculation from active/decoy validation sets
- Deterministic score normalization, Pareto analysis, and multi-target ranking
- PLIP interaction analysis for selected complexes

### Molecular dynamics and free-energy calculation

- GAFF2/AM1-BCC ligand parameterization with AmberTools
- Amber14SB protein topology, TIP3P solvation, and ion addition
- Energy minimization, NVT, NPT, and production GROMACS execution
- PBC correction, centering, fitting, backbone RMSD, ligand heavy-atom RMSD policy, RMSF, radius of gyration, protein-ligand hydrogen bonds, and PCA
- gmx_MMPBSA MM/GBSA calculation over a configurable trajectory interval

## Requirements

- Linux
- Conda or Mamba
- NVIDIA GPU and compatible driver for GPU generation/docking
- An existing `gmx` or `gmx_mpi` installation
- Git, `wget`, and standard build tools

TargetDiff, GNINA, AmberTools, AutoDock Vina, PLIP, and gmx_MMPBSA are installed into three isolated Conda environments to avoid incompatible CUDA and Python dependencies. The same GROMACS executable should be used to build, simulate, and post-process a given MD system.

Verify GROMACS before installing ASForge:

```bash
/absolute/path/to/gmx_mpi --version
```

## Installation

```bash
git clone <ASFORGE_REPOSITORY_URL>
cd ASForge
./bin/asforge install \
  --gmx /absolute/path/to/gmx_mpi \
  --install-root "$HOME/asforge-runtime" \
  --download-models
./bin/asforge doctor
```

The installer creates:

| Environment | Main components |
|---|---|
| `asforge-targetdiff` | TargetDiff, RDKit, molecular characterization |
| `asforge-gnina` | GNINA and its CUDA runtime |
| `asforge-md` | AmberTools, Vina, Open Babel, PLIP, ParmEd, gmx_MMPBSA |

The installer creates or updates the three Conda environments, clones TargetDiff, downloads the GNINA 1.3.2 CUDA 12.8 binary, and writes local installation paths to `.asforge-runtime.json`. This runtime file is ignored by Git and must not be committed.

The `--download-models` option downloads the public TargetDiff model folder through `gdown`. If Google Drive is unavailable on the installation host, omit this option and place the downloaded `pretrained_models/` directory at:

```text
$INSTALL_ROOT/targetdiff/pretrained_models/
```

### Optional Pocket2Mol Installation

Pocket2Mol is optional. Point ASForge to an existing checkout:

```bash
./bin/asforge install --gmx /absolute/path/to/gmx_mpi \
  --pocket2mol-repo /absolute/path/to/Pocket2Mol
```

Alternatively, ask the installer to clone it:

```bash
./bin/asforge install --gmx /absolute/path/to/gmx_mpi --clone-pocket2mol
```

Pocket2Mol forks may expose different sampling commands. If the default wrapper does not match a checkout, set `pocket2mol.command_template` in the run configuration. The template supports `{pocket_pdb}`, `{output_dir}`, `{num_samples}`, `{device}`, `{checkpoint}`, and `{config}`.

### Installation Validation

```bash
./bin/asforge doctor
```

The doctor checks GROMACS, all three Conda environments, GNINA shared libraries, TargetDiff pretrained models, AutoDock Vina when configured, and the optional Pocket2Mol checkout.


## Docking Validation

For ROC/AUC validation, provide active and decoy docking result tables in `docking_validation.datasets`. Each dataset specifies the ligand ID column, score column, and score direction. ASForge selects one score per ligand, assigns labels, calculates ROC/AUC, and writes the curve, merged score table, and JSON summary. Active and decoy compounds must have been docked with the same receptor, pocket, and docking parameters.

## Agent-Centered Architecture

ASForge is designed as a scientific tool layer for an LLM agent rather than as a free-form autonomous decision maker. The agent interprets a research request, configures an allowlisted workflow, invokes MCP tools, monitors structured outputs, and decides whether failed operations should be retried or stopped. Scientific execution and candidate selection remain deterministic and auditable.

The separation of responsibilities is:

| Layer | Responsibility |
|---|---|
| LLM agent | understand intent, construct a workflow, supply validated parameters, invoke tools, and summarize results |
| MCP server | expose typed scientific tools through JSON-RPC stdio |
| workflow runtime | enforce prerequisites and valid state transitions |
| scientific stages | execute generation, filtering, docking, MD, analysis, and MM/GBSA |
| policy layer | apply fixed filtering, score normalization, pose selection, and multi-target ranking rules |
| provenance layer | record configuration/input hashes, commands, outputs, failures, and state changes |

This design prevents an LLM from silently bypassing docking, advancing an unqualified candidate to MD, comparing incompatible raw scores, or changing arbitrary configuration keys. GNINA and Vina evidence is normalized within each `target + backend + metric` group before consensus ranking, and dual-target selection is generated by deterministic policy code rather than natural-language judgment.

### MCP Interface

Start the stdio JSON-RPC MCP server with:

```bash
python agent/mcp_server.py
```

The server supports `initialize`, `tools/list`, and `tools/call`. Its tool surface covers:

```text
validate target -> generate -> characterize -> filter -> dock -> select/rank
-> parameterize -> prepare MD -> run MD -> analyze -> calculate MM/GBSA
-> deterministic MM/GBSA ranking -> policy-gated finalization
```

Provenance reporting is independently callable at any state and does not mark the scientific workflow complete.

TargetDiff and Pocket2Mol are exposed as generation backends; GNINA and AutoDock Vina are exposed as docking backends. Docking artifacts are isolated under backend-specific target directories, and dual-target ranking automatically discovers each required target's evidence unless explicit evidence files are configured. Docking ROC/AUC validation, PLIP interaction analysis, trajectory analysis, and provenance reporting are independently callable tools.

Agent contracts and deterministic behavior are defined in:

- `agent/tools.yaml`: MCP tool names, typed inputs, and expected outputs
- `agent/workflow_states.yaml`: permitted workflow states and transitions
- `agent/agent_protocol.md`: scientific operating rules and claim boundaries
- `configs/workflow_policy.yaml`: target-agnostic filtering, docking, MD, and ranking policy
- `run_stage.py`: policy enforcement and stage-level provenance recording

### Natural-Language Configuration

A researcher can describe a target and protocol in natural language. The agent translates that request into an allowlisted `configure_asforge_workflow` call. For example:

```text
Use the new target complex, generate 5000 molecules, retain molecules with
cLogP <= 4.5, dock 20 poses, and run 100 ns MD at 300 K.
```

The configuration tool validates field names, types, physical ranges, barostat choices, and paths before updating the run configuration. It rejects arbitrary keys and shell commands and writes every accepted change to `configuration_updates.jsonl`.

### Deterministic Execution and Audit

When `agent.enforce_policy` is enabled, each tool call is checked against the current workflow state. The runtime writes a `manifest.jsonl` record containing the command, timestamps, return code, state before and after execution, policy hash, configuration hash, and input/output file hashes. Failed stages do not silently advance the workflow.

The agent may report that a molecule received a higher docking score, showed a more favorable MM/GBSA estimate, or was computationally prioritized for follow-up. It must not infer improved potency, selectivity, or efficacy from docking or MM/GBSA alone.

## Outputs

| Stage | Representative outputs |
|---|---|
| `characterize` | molecular properties, PCA coordinates/plot, novelty tables |
| `filter` | accepted molecules, filter manifest, rejection reasons |
| `dock` | target-isolated GNINA poses, best poses, and docking evidence |
| `validate-docking` | merged scores, ROC coordinates/plot, AUC summary |
| `rank-dual` | normalized evidence, Pareto front, selected candidates |
| `analyze-md` | processed trajectories, ligand stability policy report, and RMSD/RMSF/Rg/H-bond/PCA data |
| `mmgbsa` | gmx_MMPBSA tables and standardized candidate/target evidence |
| `rank-mmgbsa` | SD/reference policy decisions and final candidate report |
| `report` | state-preserving provenance report with input/output hashes |
| `finalize` | policy-gated scientific workflow completion report |

MD analysis currently writes GROMACS XVG data but does not yet render every MD or MM/GBSA result as a publication-style figure. Inspect processed trajectories and scientific outputs before drawing conclusions.

## c-MET/ALK Case Study

The dual-target virtual-screening data are stored in [`case_studies/sbdd-cmet-alk`](case_studies/sbdd-cmet-alk). The directory contains the generation pocket/configuration, 44,384 generated molecules, c-MET and ALK docking results, and active/decoy validation data. These files are preserved as study outputs and are not required for a new target run.

Case-specific ranking policy is kept separately in `configs/cases/cmet_alk_policy.yaml`.

## Repository Layout

```text
agent/              MCP server, tool contracts, and workflow state machine
bin/                ASForge command-line entry point
case_studies/       Published case-study inputs and virtual-screening results
configs/            Generic example configuration and scientific policies
deps/               MDP templates and bundled GROMACS force-field additions
environments/       Conda environment specifications
runs/               Local run outputs (ignored except for .gitkeep)
scripts/            Environment installer and workflow helpers
stages/             Deterministic pipeline stage implementations
tests/              Small software and policy checks
```

## Testing

```bash
python -m py_compile asforge.py run_stage.py agent/mcp_server.py stages/*.py
bash -n bin/asforge scripts/install_environments.sh scripts/run_minimal_e2e.sh
tests/run_policy_checks.sh
conda run -n asforge-targetdiff tests/run_methods_checks.sh
```

The checks validate configuration policy, state transitions, multi-backend score normalization, molecular characterization/filtering, and docking ROC/AUC analysis. They are software checks, not substitutes for full scientific validation.
