#!/usr/bin/env python3
"""ASForge MCP-compatible JSON-RPC stdio server."""
from __future__ import annotations
import argparse
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT=Path(__file__).resolve().parents[1]; RUN_STAGE=ROOT/'run_stage.py'
UPDATE_FILTER=ROOT/'stages/update_filter_policy.py'; UPDATE_WORKFLOW=ROOT/'stages/update_workflow_config.py'
TOOL_TO_STAGE={
    'validate_target_structure':'prepare-pocket','generate_ligands_targetdiff':'generate','characterize_ligands':'characterize',
    'generate_ligands_pocket2mol':'generate-pocket2mol','filter_ligands':'filter','validate_docking_roc':'validate-docking',
    'dock_ligands_gnina':'dock','dock_ligands_vina':'dock-vina','select_best_pose':'select-pose',
    'rank_dual_target_candidates':'rank-dual','parameterize_ligand':'parameterize','prepare_md_system':'solvate',
    'run_md':'equilibrate','analyze_md_trajectory':'analyze-md','analyze_interactions_plip':'analyze-interactions',
    'calculate_mmpbsa':'mmgbsa','rank_mmgbsa_candidates':'rank-mmgbsa','generate_provenance_report':'report','finalize_scientific_workflow':'finalize',
}


def tool_schema(name: str, stage: str|None) -> dict[str,Any]:
    if name=='configure_asforge_workflow':
        return {'name':name,'description':'Apply allowlisted, validated ASForge configuration updates. The LLM translates a natural-language request into dotted-key structured updates; the tool never permits arbitrary JSON edits.',
                'inputSchema':{'type':'object','properties':{'config':{'type':'string'},'request':{'type':'string'},
                'updates':{'type':'object','additionalProperties':True},'dry_run':{'type':'boolean','default':False}},
                'required':['config','updates'],'additionalProperties':False}}
    if name=='update_filter_policy':
        numeric={key:{'type':'number'} for key in ['mw_max','hbd_max','hba_max','rotatable_max','tpsa_max','logp_min','logp_max']}
        return {'name':name,'description':'Update physicochemical thresholds from simple natural language or structured numeric fields.',
                'inputSchema':{'type':'object','properties':{'config':{'type':'string'},'instruction':{'type':'string'},
                'dry_run':{'type':'boolean','default':False},**numeric},'required':['config'],'additionalProperties':False}}
    return {'name':name,'description':f'Run ASForge stage: {stage}. Policy/state enforcement is controlled by the run config.',
            'inputSchema':{'type':'object','properties':{'config':{'type':'string'},'dry_run':{'type':'boolean','default':False}},
            'required':['config'],'additionalProperties':False}}


def response(identifier:Any,result:Any=None,error:dict[str,Any]|None=None)->dict[str,Any]:
    payload={'jsonrpc':'2.0','id':identifier}; payload['error' if error is not None else 'result']=error if error is not None else result; return payload


def execute(command:list[str],name:str,stage:str|None=None)->dict[str,Any]:
    completed=subprocess.run(command,cwd=ROOT,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    result={'status':'success' if completed.returncode==0 else 'error','tool':name,'returncode':completed.returncode,
            'stdout':completed.stdout,'stderr':completed.stderr,'command':command}
    if stage: result['stage']=stage
    return result


def call_tool(name:str,arguments:dict[str,Any])->dict[str,Any]:
    config=Path(arguments['config']).expanduser().resolve()
    if not config.is_file(): raise FileNotFoundError(config)
    if name=='configure_asforge_workflow':
        command=[sys.executable,str(UPDATE_WORKFLOW),'--config',str(config),'--updates-json',json.dumps(arguments['updates'])]
        if arguments.get('request'): command += ['--request',str(arguments['request'])]
        if arguments.get('dry_run'): command.append('--dry-run')
        return execute(command,name)
    if name=='update_filter_policy':
        command=[sys.executable,str(UPDATE_FILTER),'--config',str(config)]
        if arguments.get('instruction'): command += ['--instruction',str(arguments['instruction'])]
        for key in ['mw_max','hbd_max','hba_max','rotatable_max','tpsa_max','logp_min','logp_max']:
            if key in arguments and arguments[key] is not None: command += [f'--{key.replace("_","-")}',str(arguments[key])]
        if arguments.get('dry_run'): command.append('--dry-run')
        return execute(command,name)
    if name not in TOOL_TO_STAGE: raise ValueError(f'Unknown tool: {name}')
    stage=TOOL_TO_STAGE[name]; command=[sys.executable,str(RUN_STAGE),'--config',str(config),'--stage',stage]
    if arguments.get('dry_run'): command.append('--dry-run')
    return execute(command,name,stage)


def all_tools():
    return [tool_schema(name,stage) for name,stage in TOOL_TO_STAGE.items()]+[tool_schema('configure_asforge_workflow',None),tool_schema('update_filter_policy',None)]


def handle(request:dict[str,Any])->dict[str,Any]:
    method=request.get('method'); identifier=request.get('id')
    try:
        if method=='initialize': return response(identifier,{'protocolVersion':'2024-11-05','serverInfo':{'name':'asforge','version':'0.2.0'},'capabilities':{'tools':{}}})
        if method=='tools/list': return response(identifier,{'tools':all_tools()})
        if method=='tools/call':
            params=request.get('params',{}); result=call_tool(params['name'],params.get('arguments',{}))
            return response(identifier,{'content':[{'type':'text','text':json.dumps(result,indent=2)}],'isError':result['status']!='success'})
        return response(identifier,error={'code':-32601,'message':f'Method not found: {method}'})
    except Exception as exc: return response(identifier,error={'code':-32000,'message':str(exc)})


def main()->None:
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('--stdio',action='store_true'); args=parser.parse_args()
    if not args.stdio: print(json.dumps({'tools':all_tools()},indent=2)); return
    for line in sys.stdin:
        if not line.strip(): continue
        try: print(json.dumps(handle(json.loads(line))),flush=True)
        except Exception as exc: print(json.dumps(response(None,error={'code':-32700,'message':str(exc)})),flush=True)
if __name__=='__main__': main()
