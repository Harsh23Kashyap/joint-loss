"""Freeze exact rational loss/reset contexts without scoring outcomes."""
from fractions import Fraction as F
from pathlib import Path
import hashlib,itertools,json,datetime
ROOT=Path(__file__).resolve().parents[1]
def main():
    params=set(itertools.product(map(F,['0','1/25','1/5']),map(F,['0','1/50','1/10']),map(F,['0','1/10','1/2'])))
    params.update((r*r,r*(1-r),r) for r in map(F,['0','1/10','1/2','1']))
    states=['00','01','11','++','phi+','psi+','+i0','L0','0L','LL'];cases=[]
    for p in sorted(params):
        assert p[0]>=0 and p[1]>=0 and p[0]+2*p[1]<=1 and 0<=p[2]<=1
        for state,depth,schedule in itertools.product(states,[1,2,4],['none','each','final']):
            ops=[]
            for i in range(depth):
                ops.append('loss')
                if schedule=='each' or (schedule=='final' and i==depth-1):ops.extend(['reset0','reset1'])
            cases.append(dict(id=len(cases)+1,p_fraction=[str(v) for v in p],p=[float(v) for v in p],initial=state,depth=depth,reset=schedule,operations=ops))
    b=(json.dumps(cases,separators=(',',':'))+'\n').encode();(ROOT/'inputs/cohort.json').write_bytes(b)
    seal=dict(at=datetime.datetime.now(datetime.timezone.utc).isoformat(),cases=len(cases),parameter_triples=len(params),initial_states=len(states),cohort_sha256=hashlib.sha256(b).hexdigest(),protocol_sha256=hashlib.sha256((ROOT/'PROTOCOL.md').read_bytes()).hexdigest(),source_sha256='41a72f0a986cdbd4216d047b9523e4b633ffeaeed6ede5c173c47b8bbe8c97d9',upstream_head='6ced520869f2c80cf9053602e39b40409d331f42',outcomes_examined=False)
    (ROOT/'inputs/seal.json').write_text(json.dumps(seal,indent=2)+'\n');print(json.dumps(seal,indent=2))
if __name__=='__main__':main()
