"""Audit archived certificates or rerun optimizers entirely outside this repository."""
import argparse
from pathlib import Path
import json
import subprocess
import sys
from materialize import prepare

ROOT=Path(__file__).resolve().parents[1]
def call(script,*args,standard=False):
    command=[sys.executable,'-B']+(['-I','-S'] if standard else [])+[str(script)]+[str(x) for x in args]
    subprocess.run(command,check=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--inputs',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--mode',choices=('check','replay'),default='check');a=p.parse_args()
    work=prepare(a.inputs,a.output)
    if a.mode=='replay':
        call(work/'primary/study.py')
        call(work/'sensitivity/study_sensitivity.py','--inputs',work/'primary/inputs','--primary',work/'primary/results.json','--protocol',work/'sensitivity/protocol.md','--output',work/'sensitivity/replayed.json')
        call(work/'fidelity/fidelity.py','--input',work/'primary/results.json','--output',work/'fidelity/replayed.json','--seconds','3')
    call(work/'primary/audit.py',work/'primary/results.json',work/'primary/audit.json',standard=True)
    sensitivity=work/'sensitivity'/('replayed.json' if a.mode=='replay' else 'results.json')
    fidelity=work/'fidelity'/('replayed.json' if a.mode=='replay' else 'results.json')
    call(work/'sensitivity/audit_sensitivity.py','--inputs',work/'primary/inputs','--primary',work/'primary/results.json','--results',sensitivity,'--output',work/'sensitivity/audit.json',standard=True)
    call(work/'fidelity/fidelity_check.py','--artifact',work/'primary','--results',fidelity,'--output',work/'fidelity/audit.json',standard=True)
    call(ROOT/'scripts/verify_theory.py','--artifact',work/'primary','--output',work/'theory.json',standard=True)
    call(ROOT/'scripts/enumerate_small.py','--output',work/'small_enumeration.json',standard=True)
    primary=json.loads((work/'primary/audit.json').read_bytes());s=json.loads((work/'sensitivity/audit.json').read_bytes());f=json.loads((work/'fidelity/audit.json').read_bytes());e=json.loads((work/'small_enumeration.json').read_bytes())
    summary={'mode':a.mode,'primary':{'cases':primary['cases'],'strict_savings':primary['bit_savings'],'row_optima':primary['row_bound_attained'],'bridge_optima':s['primary_summary']['bridge_optima'],'row_rounding_failures':primary['row_rounding_breaks_stationarity']},'sensitivity':{'cases':s['supplement_summary']['n'],'strict_savings':s['supplement_summary']['strict_savings'],'row_optima':s['supplement_summary']['row_optima'],'bridge_optima':s['supplement_summary']['bridge_optima']},'fidelity':{'cases':f['cases_verified'],'strict_improvements':f['strict_improvements'],'status_0':f['solver_status_counts'].get('0',0),'status_1':f['solver_status_counts'].get('1',0)},'enumeration':{'graphs':e['graphs'],'checked_kernels':e['checked_kernels']}}
    if a.mode=='check':
        expected=json.loads((ROOT/'data/expected_summary.json').read_bytes())
        for key in ('primary','sensitivity','fidelity','enumeration'):assert summary[key]==expected[key],key
    (work/'summary.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf8');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
