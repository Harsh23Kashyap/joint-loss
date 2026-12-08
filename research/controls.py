"""Hand cases, malformed inputs, planted corruptions and bounded replay."""
from pathlib import Path
import argparse,copy,hashlib,json,subprocess,sys,tempfile,time
import numpy as np
from study import METHODS,run_case,channel,WORDS
from check import simulate,features,initial
ROOT=Path(__file__).resolve().parents[1]
def case(initial_state,p,ops):return dict(initial=initial_state,p=p,p_fraction=[str(x) for x in p],operations=ops)
def close(a,b):assert abs(a-b)<1e-11,(a,b)
def match(state,expected):
 return all(len(state[k])==len(v) and all(abs(a-float(b))<1e-11 for a,b in zip(state[k],v)) for k,v in expected.items())
def main():
 parser=argparse.ArgumentParser();parser.add_argument('--skip-replay',action='store_true');args=parser.parse_args();start=time.perf_counter();known=0
 for method in METHODS:
  x=run_case(case('phi+',[0,0,0],['loss']),method)[-1];close(x['observables'][WORDS.index('XX')],1);close(x['observables'][WORDS.index('ZZ')],1)
 known+=1
 x=run_case(case('00',[1,0,1],['loss']),'correlated')[-1];close(x['sectors'][3],1);known+=1
 x=run_case(case('00',[1,0,1],['loss','reset0','reset1']),'correlated')[-1];close(x['populations'][0],1);known+=1
 x=run_case(case('L0',[.1,0,.5],['loss']),'correlated')[-1];close(x['sectors'][1],.5);close(x['sectors'][3],.5);known+=1
 x=run_case(case('phi+',[.1,0,0],['loss','reset0','reset1']),'correlated')[-1];close(x['observables'][WORDS.index('ZZ')],1);close(x['observables'][WORDS.index('XX')],.9);known+=1
 x=run_case(case('00',[0,.1,0],['loss']),'correlated')[-1]
 for a,b in zip(x['sectors'],[.8,.1,.1,0]):close(a,b)
 known+=1
 x=run_case(case('+i0',[0,0,0],['loss']),'correlated')[-1];close(x['observables'][WORDS.index('YI')],1);known+=1
 bad=[[-.1,0,0],[0,-.1,0],[.5,.3,0],[0,0,-.1],[0,0,1.1],[float('nan'),0,0],[0,float('inf'),0]]
 for p in bad:
  for method in METHODS:
   try:channel(p,method)
   except ValueError:pass
   else:raise AssertionError('Invalid parameters accepted')
 cases=json.loads((ROOT/'inputs/cohort.json').read_text());rows=json.loads((ROOT/'results/study.json').read_text());mutants=0
 state=rows[0]['states']['correlated'][0];expected=features(*initial(cases[0]['initial']));assert match(state,expected)
 for key in ['populations','sectors','marginals','observables']:
  m=copy.deepcopy(state);m[key][0]+=.1;assert not match(m,expected);mutants+=1
 # A lost imaginary coherence changes a genuine Y observable.
 c=next(c for c in cases if c['initial']=='+i0' and c['p']==[0.,0.,0.] and c['reset']=='none' and c['depth']==1)
 s=copy.deepcopy(rows[c['id']-1]['states']['correlated'][-1]);s['observables'][WORDS.index('YI')]=0;assert not match(s,simulate(c,'correlated')[-1]);mutants+=1
 # Native operator coefficients are evaluated against independent initial observables.
 native=json.loads((ROOT/'results/native-operators.json').read_text());m=copy.deepcopy(native[0]['observables']['II']);m[0][1]+=.1;expect0=features(*initial(cases[0]['initial']))['observables'];v=sum(a*float(expect0[WORDS.index(w)]) for w,a in m);assert abs(v-float(expected['observables'][0]))>1e-11;mutants+=1
 family=[c for c in cases if abs(c['p'][0]-(c['p'][0]+c['p'][1])**2)<1e-12 and abs(c['p'][2]-(c['p'][0]+c['p'][1]))<1e-12]
 assert len(family)==360
 for c in family:
  for m in METHODS[1:]:assert rows[c['id']-1]['metrics'][m]['max_observable_error']<1e-11
 if not args.skip_replay:
  with tempfile.TemporaryDirectory() as temp:
   target=Path(temp);subprocess.run([sys.executable,str(ROOT/'research/study.py'),'--output',str(target)],check=True,capture_output=True)
   for name in ['study.json','summary.json']:assert (target/name).read_bytes()==(ROOT/'results'/name).read_bytes(),name
   subprocess.run([str(ROOT/'research/upstream-adapter/target/release/loss-channel-adapter'),str(ROOT/'inputs/cohort.json'),str(target/'native-operators.json')],check=True)
   assert (target/'native-operators.json').read_bytes()==(ROOT/'results/native-operators.json').read_bytes()
 report=dict(passed=True,hand_cases=known,invalid_parameter_sets=len(bad),invalid_method_calls_rejected=len(bad)*3,numerical_mutants_detected=mutants,independent_family_contexts_checked=len(family),same_environment_replay=('separate fresh_check.py run required' if args.skip_replay else 'dense study and summary byte-identical; native adapter byte-identical; original outputs preserved'),seconds=time.perf_counter()-start)
 (ROOT/'analysis').mkdir(exist_ok=True);(ROOT/'analysis/controls.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
if __name__=='__main__':main()
