from pathlib import Path
import csv,json,math,hashlib
root=Path(__file__).resolve().parents[1]
def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
r=read(root/'results/simulation/replicate_metrics.csv');smoke=read(root/'results-smoke/simulation/replicate_metrics.csv');assert len(r)==2400 and len(smoke)==48
key=lambda x:(x['replicate'],x['scenario'],x['threshold'],x['method'])
lookup={key(x):x for x in r}
for x in smoke:
 for m in ['tp','fp','fn','true_edges','sensitivity']:
  assert math.isclose(float(x[m]),float(lookup[key(x)][m]),abs_tol=1e-12)
for x in r:assert int(x['tp'])+int(x['fn'])==int(x['true_edges'])
manifest=read(root/'provenance/public_input_manifest.csv');assert len(manifest)==9
raw_available=all((root/x['path']).exists() for x in manifest)
if raw_available:
 for x in manifest:assert hashlib.sha256((root/x['path']).read_bytes()).hexdigest()==x['sha256']
pub=read(root/'results/public_summary/public_read_callability.csv');assert len(pub)==4
assert all(0<=float(x['callable_fraction'])<=1 for x in pub)
assert (root/'results/phylogeny/synthetic_ml.treefile').exists()
result={'passed':True,'full_records':len(r),'smoke_records':len(smoke),'smoke_matches_full':True,'pinned_public_files':9,'raw_input_hashes_rechecked':raw_available,'public_samples':4,'public_tree_eligible':sum(float(x['callable_fraction'])>=.9 for x in pub),'synthetic_ml_tree':True}
(root/'results/audit.json').write_text(json.dumps(result,indent=2));print(json.dumps(result))
