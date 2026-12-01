"""Restore graph support locally; public certificate files contain no source vertex IDs."""
from hashlib import sha256
from pathlib import Path
import json
import shutil
from selection import read_graph,extract,reconstruct,diagnostics

ROOT=Path(__file__).resolve().parents[1]
def write(path,data):path.write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')

def prepare(inputs,output):
    output=Path(output).resolve();inputs=Path(inputs).resolve()
    if output==ROOT or ROOT in output.parents:raise ValueError('Work output must be outside the repository')
    if output.exists():raise FileExistsError('Choose a new work directory')
    sources=json.loads((ROOT/'config/sources.json').read_bytes())
    for s in sources:
        if sha256((inputs/s['filename']).read_bytes()).hexdigest()!=s['sha256']:raise ValueError('Input checksum mismatch: '+s['filename'])
    output.mkdir(parents=True);(output/'primary/inputs').mkdir(parents=True);(output/'sensitivity').mkdir();(output/'fidelity').mkdir()
    for name in ('study.py','audit.py'):shutil.copy2(ROOT/'scripts'/name,output/'primary'/name)
    for name in ('study_sensitivity.py','audit_sensitivity.py'):shutil.copy2(ROOT/'scripts'/name,output/'sensitivity'/name)
    shutil.copy2(ROOT/'scripts/priority.py',output/'sensitivity/priority.py')
    for name in ('priorities.json','priority_tables.json.gz'):shutil.copy2(ROOT/'config'/name,output/'sensitivity'/name)
    shutil.copy2(ROOT/'docs/protocol.md',output/'sensitivity/protocol.md')
    for name in ('fidelity.py','fidelity_check.py'):shutil.copy2(ROOT/'scripts'/name,output/'fidelity'/name)
    primary=json.loads((ROOT/'data/primary_certificates.json').read_bytes());extra=json.loads((ROOT/'data/sensitivity_certificates.json').read_bytes())
    restored={'datasets':{}};graphs={};descriptors=[]
    for s in sources:
        source=s['filename'];shutil.copy2(inputs/source,output/'primary/inputs'/source);graphs[source]=read_graph(inputs/source)
        cases=[]
        for record,(labels,edges) in zip(primary['datasets'][source]['cases'],extract(graphs[source],source,14,16),strict=True):
            c=reconstruct(record,labels,edges);cases.append(c)
            descriptors.append(dict(source=source,patch=record['patch'],**{k:c[k] for k in ('n','m','degrees','max_degree','cycle_rank','bridges','bridge_count','reversible_rows','max_R','bridge_rows','max_L','row_lower_bits','bridge_lower_bits','reversible_bits')},feasible_bits=c['stationary_bits'],saved_bits=c['reversible_bits']-c['stationary_bits'],row_optimal=c['stationary_bits']==c['row_lower_bits'],bridge_optimal=c['stationary_bits']==c['bridge_lower_bits'],**diagnostics(c)))
        restored['datasets'][source]={'sha256':s['sha256'],'cases':cases}
    write(output/'primary/results.json',restored);primary_sha=sha256((output/'primary/results.json').read_bytes()).hexdigest()
    cache={};cases=[]
    for record in extra['cases']:
        source=record['source'];size=record['size'];salt=record['salt'];k=(source,size,salt)
        if k not in cache:cache[k]=extract(graphs[source],source,size,4,salt)
        labels,edges=cache[k][record['patch']-1];cases.append(reconstruct(record,labels,edges))
    write(output/'sensitivity/results.json',{'status':'complete','representation_note':'Restored public certificate serialization; hashes refer to the reconstructed files, not historical working files.','primary_sha256':primary_sha,'input_sha256':{s['filename']:s['sha256'] for s in sources},'primary':descriptors,'cases':cases})
    fidelity=json.loads((ROOT/'data/fidelity_certificates.json').read_bytes());fidelity['input_sha256']=primary_sha
    write(output/'fidelity/results.json',fidelity)
    return output
