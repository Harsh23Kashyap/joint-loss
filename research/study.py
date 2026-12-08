"""Dense two-qutrit Kraus study of the prospectively sealed loss/reset cases."""
from pathlib import Path
import argparse,hashlib,itertools,json,platform,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
I=np.diag([1.,1.,0.]).astype(complex);L=np.diag([0.,0.,1.]).astype(complex)
X=np.array([[0,1,0],[1,0,0],[0,0,0]],complex);Y=np.array([[0,-1j,0],[1j,0,0],[0,0,0]],complex);Z=np.diag([1.,-1.,0.]).astype(complex)
BASIS=dict(I=I,X=X,Y=Y,Z=Z,L=L);WORDS=[''.join(w) for w in itertools.product(BASIS,repeat=2)]
OBS=np.array([np.kron(BASIS[w[0]],BASIS[w[1]]) for w in WORDS]);EYE=np.eye(3,dtype=complex)
SECTORS=[np.kron(a,b) for a,b in [(I,I),(L,I),(I,L),(L,L)]]
METHODS=['correlated','uniform-independent','sector-aware']
def outer(i,j):
    a=np.zeros((3,3),complex);a[i,j]=1;return a
def initial(name):
    zero=np.array([1,0,0],complex);one=np.array([0,1,0],complex);lost=np.array([0,0,1],complex);plus=(zero+one)/np.sqrt(2);plusi=(zero+1j*one)/np.sqrt(2)
    vectors={'00':np.kron(zero,zero),'01':np.kron(zero,one),'11':np.kron(one,one),'++':np.kron(plus,plus),'phi+':(np.kron(zero,zero)+np.kron(one,one))/np.sqrt(2),'psi+':(np.kron(zero,one)+np.kron(one,zero))/np.sqrt(2),'+i0':np.kron(plusi,zero),'L0':np.kron(lost,zero),'0L':np.kron(zero,lost),'LL':np.kron(lost,lost)}
    v=vectors[name];return np.outer(v,v.conj())
def independent_kraus(rate):
    return [np.sqrt(1-rate)*I+L,np.sqrt(rate)*outer(2,0),np.sqrt(rate)*outer(2,1)]
def correlated_kraus(p):
    ll,lq,ln=p
    if not (ll>=0 and lq>=0 and ll+2*lq<=1 and 0<=ln<=1):raise ValueError('Invalid correlated loss parameters')
    ks=[np.sqrt(1-ll-2*lq)*np.kron(I,I)+np.sqrt(1-ln)*(np.kron(I,L)+np.kron(L,I))+np.kron(L,L)]
    for a in (0,1):
        ks.extend([np.sqrt(lq)*np.kron(outer(2,a),I),np.sqrt(lq)*np.kron(I,outer(2,a))])
    for a,b in itertools.product((0,1),repeat=2):ks.append(np.sqrt(ll)*np.kron(outer(2,a),outer(2,b)))
    for a in (0,1):ks.extend([np.sqrt(ln)*np.kron(outer(2,a),L),np.sqrt(ln)*np.kron(L,outer(2,a))])
    return ks
def superoperator(ks):
    k=np.array(ks);return np.einsum('kai,kbj->abij',k,k.conj(),optimize=True).reshape(81,81)
def channel(p,method):
    if len(p)!=3 or not np.all(np.isfinite(p)) or not (p[0]>=0 and p[1]>=0 and p[0]+2*p[1]<=1 and 0<=p[2]<=1):raise ValueError('Invalid correlated loss parameters')
    if method=='correlated':return superoperator(correlated_kraus(p))
    r=p[0]+p[1]
    if method=='uniform-independent':return superoperator([np.kron(a,b) for a,b in itertools.product(independent_kraus(r),repeat=2)])
    if method!='sector-aware':raise ValueError('Unknown method')
    ks=[]
    for sector,rates in zip(SECTORS,[(r,r),(0,p[2]),(p[2],0),(0,0)]):
        for a,b in itertools.product(independent_kraus(rates[0]),independent_kraus(rates[1])):ks.append(np.kron(a,b)@sector)
    return superoperator(ks)
RESET=[superoperator([np.kron(k,EYE) for k in [I,outer(0,2)]]),superoperator([np.kron(EYE,k) for k in [I,outer(0,2)]])]
def snapshot(rho,op,step):
    population=np.real(np.diag(rho));sectors=np.real(np.einsum('kab,ba->k',SECTORS,rho));obs=np.real(np.einsum('kab,ba->k',OBS,rho))
    return dict(step=step,operation=op,populations=population.tolist(),sectors=sectors.tolist(),marginals=[float(sectors[1]+sectors[3]),float(sectors[2]+sectors[3])],observables=obs.tolist(),trace=float(np.trace(rho).real),hermiticity_error=float(np.max(np.abs(rho-rho.conj().T))),min_eigenvalue=float(np.linalg.eigvalsh(rho).min()))
def run_case(c,method,kernel=None):
    kernel=channel(c['p'],method) if kernel is None else kernel;rho=initial(c['initial']);states=[snapshot(rho,'initial',0)]
    for i,op in enumerate(c['operations'],1):
        matrix=kernel if op=='loss' else RESET[int(op[-1])];rho=(matrix@rho.reshape(-1)).reshape(9,9);states.append(snapshot(rho,op,i))
    return states
def metrics(states,reference):
    return dict(max_marginal_error=max(abs(a-b) for s,r in zip(states,reference) for a,b in zip(s['marginals'],r['marginals'])),max_joint_loss_error=max(abs(s['sectors'][3]-r['sectors'][3]) for s,r in zip(states,reference)),max_observable_error=max(abs(a-b) for s,r in zip(states,reference) for a,b in zip(s['observables'],r['observables'])))
def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,default=ROOT/'results');args=parser.parse_args();out=args.output;out.mkdir(parents=True,exist_ok=True);assert not (out/'study.json').exists(),'Preserve prior outputs; use a new --output directory'
    start=time.perf_counter();raw=(ROOT/'inputs/cohort.json').read_bytes();seal=json.loads((ROOT/'inputs/seal.json').read_text());assert hashlib.sha256(raw).hexdigest()==seal['cohort_sha256'];assert hashlib.sha256((ROOT/'PROTOCOL.md').read_bytes()).hexdigest()==seal['protocol_sha256'];cases=json.loads(raw)
    rows=[];cache={};comparisons={k:dict(lower=0,tie=0,higher=0) for k in ['max_marginal_error','max_joint_loss_error','max_observable_error']};nonzero={m:{k:0 for k in comparisons} for m in METHODS[1:]};maxima={m:{k:0 for k in comparisons} for m in METHODS[1:]}
    for c in cases:
        key=tuple(c['p']);kernels=cache.setdefault(key,{m:channel(key,m) for m in METHODS})
        states={m:run_case(c,m,kernels[m]) for m in METHODS};reference=states['correlated'];measure={m:metrics(states[m],reference) for m in METHODS[1:]}
        for metric in comparisons:
            a=measure['uniform-independent'][metric];b=measure['sector-aware'][metric];delta=b-a;comparisons[metric]['lower' if delta< -1e-11 else 'higher' if delta>1e-11 else 'tie']+=1
            for m in METHODS[1:]:nonzero[m][metric]+=measure[m][metric]>1e-11;maxima[m][metric]=max(maxima[m][metric],measure[m][metric])
        rows.append(dict(id=c['id'],states=states,metrics=measure))
    data=(json.dumps(rows,separators=(',',':'),allow_nan=False)+'\n').encode();(out/'study.json').write_bytes(data)
    summary=dict(cases=len(cases),methods=METHODS,observable_order=WORDS,sector_order=['QQ','LQ','QL','LL'],paired_sector_aware_vs_uniform=comparisons,cases_with_error_above_1e_11=nonzero,max_errors=maxima,cohort_sha256=seal['cohort_sha256'],study_sha256=hashlib.sha256(data).hexdigest())
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');(out/'execution.json').write_text(json.dumps(dict(seconds=time.perf_counter()-start,python=sys.version,numpy=np.__version__,platform=platform.platform(),command='python research/study.py --output '+str(out)),indent=2)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
