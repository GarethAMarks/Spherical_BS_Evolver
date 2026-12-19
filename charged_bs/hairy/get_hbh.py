import numpy as np, pickle, sys, time
from nat2 import start
from seed_bs import seed_from_bs
from hbh_full import HB, make_xi, NV, solve_pinR
from arc_hb import arc
from drive08 import rH_path
def get_hbh(s0,qh,rH,ktarget,K=1.0,W2=4.0):
    mm,Y,D,ok=start(s0,qh,130.,W2,hf=0.03/K,hc=0.1/K); o=mm.observables(Y,D); bs=dict(Y=Y,r=mm.r_of(D),o=o)
    hb,Yh,k=seed_from_bs(bs,s0,qh,min(0.3,rH),hf=0.03/K,hc=0.1/K)
    Yh,k,ok,it=solve_pinR(hb,Yh,k); assert ok
    saved=rH_path(hb,Yh,k,[rH],K) if rH>0.3 else {rH:(hb,Yh,k)}
    hb,Y,k=saved[rH]
    d=1 if ktarget>k else -1
    stop=lambda o,out: (o['k']-ktarget)*d>=0
    out,(mm,pt)=arc(hb,Y,k,direction=d,fac=0.08/K,hmax=0.03/K,hc=0.1/K,verbose=False,stop=stop)
    Y,D,lam=pt
    # re-solve exactly at ktarget on this mesh
    Y2,D2,ok,it=mm.solve(Y,D,ktarget)
    assert ok, 'final solve failed'
    o=mm.observables(Y2,D2)
    return dict(Y=Y2,r=mm.r_of(D2),o=o,s0=s0,qh=qh,K=K)
if __name__=="__main__":
    s0,qh,rH,kt,K=[float(a) for a in sys.argv[1:6]]
    t0=time.time(); res=get_hbh(s0,qh,rH,kt,K)
    o=res['o']; print({a:float(o[a]) for a in ('k','M','Q','QM','QHMH','R','T','sig_inf','omega','aH','fR_out','Nn')},'%.0fs'%(time.time()-t0))
    pickle.dump(res,open('hbh_%g_%g_%g_%g_K%g.pkl'%(s0,qh,rH,kt,K),'wb'))
