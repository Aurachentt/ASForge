#!/usr/bin/env python3
"""Exercise the MCP stdio server with list_tools and a dry-run call."""
from __future__ import annotations
import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def send(proc: subprocess.Popen[str], request: dict) -> dict:
    assert proc.stdin and proc.stdout
    proc.stdin.write(json.dumps(request) + '\n')
    proc.stdin.flush()
    return json.loads(proc.stdout.readline())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, type=Path)
    args = parser.parse_args()
    server = [sys.executable, str(ROOT / 'agent/mcp_server.py'), '--stdio']
    proc = subprocess.Popen(server, cwd=ROOT, text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    try:
        transcript = []
        for request in [
            {'jsonrpc': '2.0', 'id': 1, 'method': 'initialize', 'params': {}},
            {'jsonrpc': '2.0', 'id': 2, 'method': 'tools/list', 'params': {}},
            {'jsonrpc': '2.0', 'id': 3, 'method': 'tools/call', 'params': {'name': 'validate_target_structure', 'arguments': {'config': str(args.config), 'dry_run': True}}},
        ]:
            transcript.append({'client': request})
            transcript.append({'server': send(proc, request)})
        print(json.dumps(transcript, indent=2))
    finally:
        proc.terminate()


if __name__ == '__main__':
    main()
