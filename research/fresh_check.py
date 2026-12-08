"""Fresh-environment replay, separate from preservation of original raw outputs."""
from pathlib import Path
import hashlib,json,platform,shutil,subprocess,sys,tempfile
ROOT=Path(__file__).resolve().parents[1]
def run(*args):subprocess.run(list(args),check=True,stdout=subprocess.DEVNULL)
def compare(a,b):
 if isinstance(a,dict):
  assert a.keys()==b.keys();return max([compare(a[k],b[k]) for k in a]+[0])
 if isinstance(a,list):
  assert len(a)==len(b);return max([compare(x,y) for x,y in zip(a,b)]+[0])
 if isinstance(a,float):
  delta=abs(a-b);assert delta<1e-11,(a,b);return delta
 assert a==b,(a,b);return 0
original={n:hashlib.sha256((ROOT/'results'/n).read_bytes()).hexdigest() for n in ['study.json','summary.json','native-operators.json']}
binary=ROOT/'research/upstream-adapter/target/release/loss-channel-adapter'
run('cargo','build','--release','--locked','--manifest-path',str(ROOT/'research/upstream-adapter/Cargo.toml'))
with tempfile.TemporaryDirectory() as t:
 a,b=Path(t)/'a',Path(t)/'b'
 for folder in [a,b]:
  run(sys.executable,str(ROOT/'research/study.py'),'--output',str(folder))
  run(str(binary),str(ROOT/'inputs/cohort.json'),str(folder/'native-operators.json'))
 for name in original:assert (a/name).read_bytes()==(b/name).read_bytes(),name
 run(sys.executable,str(ROOT/'research/check.py'),'--results',str(a),'--report',str(ROOT/'analysis/fresh-independent-validation.json'))
 delta=compare(json.loads((a/'study.json').read_text()),json.loads((ROOT/'results/study.json').read_text()))
 assert json.loads((a/'summary.json').read_text())['paired_sector_aware_vs_uniform']==json.loads((ROOT/'results/summary.json').read_text())['paired_sector_aware_vs_uniform']
 assert original=={n:hashlib.sha256((ROOT/'results'/n).read_bytes()).hexdigest() for n in original}
 report=dict(passed=True,python=sys.version,platform=platform.platform(),two_fresh_replays_byte_identical=True,originals_preserved=True,max_original_vs_fresh_study_delta=delta,fresh_native_and_dense_independently_checked=True,scope='Same-environment byte replay is distinct from cross-environment numerical comparison at absolute tolerance 1e-11')
 (ROOT/'analysis/fresh-environment.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
