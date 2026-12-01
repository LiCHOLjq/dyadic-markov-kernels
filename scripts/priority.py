"""Frozen lookup priorities for the published sensitivity settings only."""
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import gzip
import json

@lru_cache(maxsize=1)
def tables():
    folder=Path(__file__).resolve().parent
    if not (folder/'priorities.json').exists():folder=folder.parent/'config'
    manifest=json.loads((folder/'priorities.json').read_bytes())
    raw=(folder/manifest['file']).read_bytes()
    if sha256(raw).hexdigest()!=manifest['sha256']:raise ValueError('Priority-table checksum mismatch')
    return json.loads(gzip.decompress(raw))

def rank(source,ordering,*ids):
    domain={1:'anchor',2:'neighbor'}.get(len(ids))
    if domain is None:raise ValueError('Invalid ordering query')
    key=sha256(json.dumps([source,domain,*ids],separators=(',',':')).encode()).hexdigest()
    try:return tables()[ordering][source][domain][key]
    except KeyError as error:raise ValueError('Ordering query outside the fixed published input/settings') from error
