from pathlib import Path
from urllib.request import urlopen
from hashlib import sha256
import csv, json, gzip
root=Path(__file__).resolve().parents[1]
cache=root/'cache'/'public';cache.mkdir(parents=True,exist_ok=True)
commit='916e431aa9888d93a4e0a3e55a57bfe74c310866'
files=['c_auris_test.fasta']+[f'fastq/{s}_{mate}.fastq.gz' for s in ['SRR13710812','SRR14802833','SRR14802854','SRR14802877'] for mate in [1,2]]
rows=[]
for name in files:
 url=f'https://raw.githubusercontent.com/CDCgov/mycosnp/{commit}/demo/{name}'
 target=cache/Path(name).name
 if not target.exists():
  with urlopen(url,timeout=120) as r:target.write_bytes(r.read())
 data=target.read_bytes()
 if name.endswith('.gz'):
  with gzip.open(target,'rt') as f:
   lines=sum(1 for _ in f)
  assert lines%4==0
 else:assert data.startswith(b'>')
 rows.append(dict(path=str(target.relative_to(root)),source_url=url,bytes=len(data),sha256=sha256(data).hexdigest()))
prov=root/'provenance';prov.mkdir(exist_ok=True)
with (prov/'public_input_manifest.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(prov/'public_source.json').write_text(json.dumps({'repository':'CDCgov/mycosnp','commit':commit,'scope':'Upstream reduced demonstration read pairs and reference, not a new clinical cohort or complete original SRA runs','samples':4},indent=2))
print('Verified',len(rows),'pinned public demonstration files')
