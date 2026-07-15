# Agent Protocol

The language model is an orchestration layer. It may plan the workflow, call
allowed tools, summarize structured outputs, and decide whether a failed stage
should be retried. It must not make scientific candidate-selection decisions
from free-form text.

Candidate selection is delegated to deterministic policy code, especially
`rank_dual_target_candidates`. The active policy is `configs/workflow_policy.yaml`.

Runtime enforcement is implemented in `stages/common.py` and invoked by
`run_stage.py` when `agent.enforce_policy` is true in the run configuration. The
runtime records `policy_hash`, `config_hash`, state before/after, return code,
traceback, input file checksums, output paths, and output checksums in `manifest.jsonl`.

Required operating rules:

1. Validate required inputs before running a costly stage.
2. Characterize generated molecules before manuscript-mode filtering and preserve per-molecule descriptors.
3. Include the configured reference ligand in each target-specific GNINA run and require matching reference evidence before dual-target ranking.
4. Record completed docking targets and do not declare dual docking complete until every configured required target has successful evidence.
5. Call only tools permitted for the current workflow state.
6. Record commands, parameters, outputs, failures, policy hash, and state transitions.
7. Do not advance a compound to MD unless it passes deterministic dual-target prioritization or the single-target pose-selection policy for a non-dual workflow.
8. Do not compare absolute docking or MM-GBSA values across different targets directly.
9. Do not mix GNINA CNN scores and Vina affinities directly; normalize within each `target+backend+metric` group before consensus ranking.
10. Do not claim improved potency, selectivity, or efficacy from docking or MM-GBSA alone.
11. Enforce ligand heavy-atom RMSD and MM-GBSA uncertainty/reference policies before final reporting.

Allowed claims include: received higher docking scores, showed more favorable
MM-GBSA estimates, and was computationally prioritized for follow-up.

MCP access is provided by `agent/mcp_server.py`, a minimal stdio JSON-RPC server
supporting `initialize`, `tools/list`, and `tools/call`.
