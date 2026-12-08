"""Independent exact-rational sector update and native-operator checks."""
from fractions import Fraction as F
from pathlib import Path
import argparse,hashlib,itertools,json,time
ROOT=Path(__file__).resolve().parents[1]
GROUPS=[[0,1,3,4],[6,7],[2,5],[8]]
NAMES=['correlated','uniform-independent','sector-aware']
LETTERS='IXYZL';WORDS=[a+b for a,b in itertools.product(LETTERS,repeat=2)]
LOCAL={'I':[[1,0,0],[0,1,0],[0,0,0]],'X':[[0,1,0],[1,0,0],[0,0,0]],'Y':[[0,-1j,0],[1j,0,0],[0,0,0]],'Z':[[1,0,0],[0,-1,0],[0,0,0]],'L':[[0,0,0],[0,0,0],[0,0,1]]}
# Sparse integer complex operator entries, independently of NumPy/Kraus code.
OP=[]
for word in WORDS:
 terms=[]
 for i,j in itertools.product(range(9),repeat=2):
  v=LOCAL[word[0]][j//3][i//3]*LOCAL[word[1]][j%3][i%3]
  if v:terms.append((i,j,int(v.real),int(v.imag)))
 OP.append(terms)
def zero():return [[F(0) for _ in range(9)] for _ in range(9)]
def initial(state):
 r=zero();im=zero()
 if state in ['00','01','11','L0','0L','LL']:r[{'00':0,'01':1,'11':4,'L0':6,'0L':2,'LL':8}[state]][{'00':0,'01':1,'11':4,'L0':6,'0L':2,'LL':8}[state]]=F(1)
 elif state in ['++','phi+','psi+']:
  ids={'++':[0,1,3,4],'phi+':[0,4],'psi+':[1,3]}[state]
  for i,j in itertools.product(ids,repeat=2):r[i][j]=F(1,len(ids))
 elif state=='+i0':r[0][0]=r[3][3]=F(1,2);im[0][3]=F(-1,2);im[3][0]=F(1,2)
 else:raise ValueError('Unknown initial state')
 return r,im
def component_update(src,weights):
 a,b,c,d=weights;out=zero()
 for i,j in itertools.product(GROUPS[0],repeat=2):out[i][j]=a*src[i][j]
 for u,v in itertools.product(range(2),repeat=2):
  out[6+u][6+v]=(1-c)*src[6+u][6+v]+b*sum(src[3*q+u][3*q+v] for q in range(2))
  out[3*u+2][3*v+2]=(1-c)*src[3*u+2][3*v+2]+b*sum(src[3*u+q][3*v+q] for q in range(2))
 out[8][8]=src[8][8]+c*sum(src[i][i] for i in GROUPS[1]+GROUPS[2])+d*sum(src[i][i] for i in GROUPS[0])
 return out
def weights(p,method):
 ll,lq,ln=p
 if method=='correlated':return 1-ll-2*lq,lq,ln,ll
 r=ll+lq
 return (1-r)**2,r*(1-r),r if method=='uniform-independent' else ln,r*r
def reset_component(src,q):
 out=zero()
 for i,j in itertools.product(range(9),repeat=2):
  ai=(i//3 if q==0 else i%3)==2;aj=(j//3 if q==0 else j%3)==2
  if not ai and not aj:out[i][j]+=src[i][j]
  elif ai and aj:out[i-(6 if q==0 else 2)][j-(6 if q==0 else 2)]+=src[i][j]
 return out
def features(r,im):
 pop=[r[i][i] for i in range(9)];sectors=[sum(pop[i] for i in g) for g in GROUPS]
 obs=[sum(r[i][j]*a-im[i][j]*b for i,j,a,b in terms) for terms in OP]
 return dict(populations=pop,sectors=sectors,marginals=[sectors[1]+sectors[3],sectors[2]+sectors[3]],observables=obs)
def simulate(c,method):
 p=list(map(F,c['p_fraction']));w=weights(p,method);r,im=initial(c['initial']);steps=[features(r,im)]
 for op in c['operations']:
  if op=='loss':r=component_update(r,w);im=component_update(im,w)
  else:q=int(op[-1]);r=reset_component(r,q);im=reset_component(im,q)
  steps.append(features(r,im))
 return steps
def main():
 parser=argparse.ArgumentParser();parser.add_argument('--results',type=Path,default=ROOT/'results');parser.add_argument('--report',type=Path,default=ROOT/'analysis/independent-validation.json');args=parser.parse_args();start=time.perf_counter();cases=json.loads((ROOT/'inputs/cohort.json').read_text());rows=json.loads((args.results/'study.json').read_text());summary=json.loads((args.results/'summary.json').read_text());native=json.loads((args.results/'native-operators.json').read_text());seal=json.loads((ROOT/'inputs/seal.json').read_text())
 assert len(cases)==len(rows)==len(native)==2700
 assert hashlib.sha256((ROOT/'inputs/cohort.json').read_bytes()).hexdigest()==seal['cohort_sha256']
 assert hashlib.sha256((args.results/'study.json').read_bytes()).hexdigest()==summary['study_sha256']
 checked=0;states=0;native_count=0;max_delta=0.;native_delta=0.;paired={k:dict(lower=0,tie=0,higher=0) for k in ['max_marginal_error','max_joint_loss_error','max_observable_error']};initial_expect={s:features(*initial(s))['observables'] for s in {c['initial'] for c in cases}}
 for c,row,n in zip(cases,rows,native):
  assert c['id']==row['id']==n['id'];exact={m:simulate(c,m) for m in NAMES};em={}
  for m in NAMES:
   actual=row['states'][m];assert len(actual)==len(exact[m])
   for j,(r,e) in enumerate(zip(actual,exact[m])):
    assert r['step']==j and r['operation']==(['initial']+c['operations'])[j]
    for field,values in e.items():
     for a,b in zip(r[field],values):
      delta=abs(a-float(b));max_delta=max(max_delta,delta);assert delta<1e-11,(c['id'],m,j,field,a,b);checked+=1
    assert sum(e['populations'])==1 and sum(e['sectors'])==1 and min(e['populations'])>=0
    assert abs(r['trace']-1)<1e-11 and r['hermiticity_error']<1e-11 and r['min_eigenvalue']>=-1e-11;states+=1
   if m!='correlated':
    refs=exact['correlated'];v=dict(max_marginal_error=max(abs(a-b) for x,y in zip(exact[m],refs) for a,b in zip(x['marginals'],y['marginals'])),max_joint_loss_error=max(abs(x['sectors'][3]-y['sectors'][3]) for x,y in zip(exact[m],refs)),max_observable_error=max(abs(a-b) for x,y in zip(exact[m],refs) for a,b in zip(x['observables'],y['observables'])))
    em[m]=v
    for key,value in v.items():assert abs(row['metrics'][m][key]-float(value))<1e-11;checked+=1
  for key in paired:
   d=float(em['sector-aware'][key]-em['uniform-independent'][key]);paired[key]['lower' if d< -1e-11 else 'higher' if d>1e-11 else 'tie']+=1
  for k,w in enumerate(WORDS):
   value=sum(coeff*float(initial_expect[c['initial']][WORDS.index(term)]) for term,coeff in n['observables'][w]);expected=float(exact['correlated'][-1]['observables'][k]);delta=abs(value-expected);native_delta=max(native_delta,delta);assert delta<1e-11,(c['id'],w,value,expected);native_count+=1
 assert paired==summary['paired_sector_aware_vs_uniform'],(paired,summary['paired_sector_aware_vs_uniform'])
 report=dict(passed=True,cases=len(cases),exact_rational_states=states,scalar_fields_checked=checked,native_observables_checked=native_count,max_dense_vs_rational_difference=max_delta,max_native_vs_rational_difference=native_delta,paired_counts_independently_match=True,seconds=time.perf_counter()-start,oracle='Exact rational block partial-trace dynamics; no scorer imports; native PPVM backward operator coefficients evaluated on exact initial-state observables')
 args.report.parent.mkdir(parents=True,exist_ok=True);args.report.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
if __name__=='__main__':main()
