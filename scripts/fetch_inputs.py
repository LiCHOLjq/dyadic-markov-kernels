"""Download original inputs directly from SNAP and reject changed archive bytes."""
import argparse
from hashlib import sha256
from pathlib import Path
import json
import urllib.request

ROOT=Path(__file__).resolve().parents[1]
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    target=a.output.resolve()
    if ROOT==target or ROOT in target.parents:p.error('Keep downloaded third-party inputs outside the repository.')
    target.mkdir(parents=True,exist_ok=True)
    for s in json.loads((ROOT/'config/sources.json').read_bytes()):
        f=target/s['filename']
        if f.exists():
            if sha256(f.read_bytes()).hexdigest()!=s['sha256']:raise ValueError('Existing input checksum mismatch: '+s['filename'])
            print(s['filename'],'verified existing');continue
        request=urllib.request.Request(s['download_url'],headers={'User-Agent':'research-reproducibility/1.0'})
        with urllib.request.urlopen(request,timeout=60) as response:data=response.read()
        if sha256(data).hexdigest()!=s['sha256']:raise ValueError('Downloaded archive checksum mismatch: '+s['filename'])
        with f.open('xb') as stream:stream.write(data)
        print(s['filename'],'downloaded and verified')
if __name__=='__main__':main()
