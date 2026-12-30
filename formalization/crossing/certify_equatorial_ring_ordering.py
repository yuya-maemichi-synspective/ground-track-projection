#!/usr/bin/env python3
"""Complete ordering of equatorial-pair and two-ring family infima.
Prerequisites: the two-ring root brackets in the prior transverse certificate,
the classification of both families, and the previously established ordering
against Mercator. This checker verifies the new comparisons only.
"""
from check_equatorial_ring_ordering import *
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent

def batched(z,l,h):
    return V(np.array([rat(r[l]).l for r in z])[:,None],
             np.array([rat(r[h]).h for r in z])[:,None])

def coverage(rows,lo,hi):
    end=lo
    for a,b,*_ in rows:
        assert a==end and a<b
        end=b
    assert end==hi

def below():
    lo,hi=Q(815,1000),Q(935,1000)
    old=json.loads((HERE/'transverse-certificate.json').read_text())
    rows=[]
    for row in old['rows']:
        l,h,a,b=map(Q,row['box']);l=max(l,lo);h=min(h,hi)
        if l>=h:continue
        for i in range(8):rows.append((l+(h-l)*i/8,l+(h-l)*(i+1)/8,a,b))
    coverage(rows,lo,hi)
    results=[]
    for i in range(0,len(rows),16):
        z=rows[i:i+16];s=batched(z,0,1);a=batched(z,2,3)
        m=(ring_value(s,a,512)-pole(s,512)).l.reshape(-1)
        for r,g in zip(z,m):
            l,h,b,c=r
            if g<=0:
                a=phase_box(l,h,2048);s=iv(l,h)
                g=scalar((ring_value(s,a,2048)-pole(s,2048)).l)
                print('REFINED',l,h,a,g,flush=True)
            assert g>0,(r,g)
            results.append([str(l),str(h),float(g)])
    print('BELOW PASS',len(results),min(r[-1] for r in results),flush=True)
    return results

def above():
    lo,hi=Q(95,100),Q(997,1000);n=128
    rows=[(lo+(hi-lo)*i/n,lo+(hi-lo)*(i+1)/n) for i in range(n)]
    coverage(rows,lo,hi);results=[]
    for i in range(0,n,16):
        z=rows[i:i+16];s=batched(z,0,1)
        margins=(pole(s,1024)-ring_value(s,rat(Q(5,8)),1024)).l.reshape(-1)
        for (l,h),g in zip(z,margins):
            assert g>0,(l,h,g);results.append([str(l),str(h),float(g)])
    print('ABOVE PASS',len(results),min(r[-1] for r in results),flush=True)
    return results

def tail():
    # On the fixed phase tail U in [3*pi/16,pi/2], x>=1/2 at s0.
    # f_s(z)=z*(1/2-s*z)/(1-s^2*z^2) is decreasing in z there.
    # Thus squared pairwise differences of f(s z) grow with s on that tail.
    # Var(f) >= (5/8)^2 Var(f | tail), and the azimuthal part is nonnegative.
    lo=Q(997,1000);s=rat(lo);a=rat(Q(3,8));w=rat(Q(5,8))
    assert (s*sinv(PI/2*a)).l>0.5
    z=sinv(PI/2*(a+w*panels(4096)));x=s*z;f=(3*log(1+x)+log(1-x))/4
    f=f-V((mean(f).l+mean(f).h)/2)
    lower=w.sq()*(mean(f.sq())-mean(f).sq())
    upper=ring_value(iv(lo,Q(1)),rat(Q(5,8)),2048)
    g=scalar((lower-upper).l);assert g>0
    print('POLAR TAIL PASS',lower,upper,g,flush=True)
    return g

def bracket():
    out=[]
    for a,sign in [(Q(94,100),-1),(Q(944,1000),1)]:
        s=rat(a);A=phase_box(a,a,8192);g=pole(s,32768)-ring_value(s,A,32768)
        assert scalar((sign*g).l)>0
        print('BRACKET PASS',a,A,g,flush=True)
        out.append([str(a),scalar(g.l),scalar(g.h)])
    return out

def main():
    import argparse
    p=argparse.ArgumentParser();p.add_argument('part',choices=['below','above','tail','bracket','derivative','all']);a=p.parse_args()
    prerequisites();out={}
    for k,f in [('below',below),('above',above),('tail',tail),('bracket',bracket),('derivative',lambda:certify_region(Q(935,1000),Q(95,100),'derivative'))]:
        if a.part in [k,'all']:out[k]=f()
    (HERE/('equatorial-ring-ordering-'+a.part+'.json')).write_text(json.dumps(out,indent=2))
    print('PASS',a.part,flush=True)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    main()
