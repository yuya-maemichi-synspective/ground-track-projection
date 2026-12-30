#!/usr/bin/env python3
"""Generate outward Arb tables, then verify the closed interpolation cover."""
import math
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import tempfile
import time
import traceback

import flint
from flint import arb
import numpy as np

J, M, R = 4096, 512, 4096
BAND_SCALE, COS_SCALE = 2**30, 2**20
# Anchors are in units of 1/10000; consecutive pairs tile the target.
ANCHORS = sorted(set(range(7200,7501,30)) | set(range(7500,7641,20))
                 | set(range(7640,7681,10)) | set(range(7680,7701,5)))


def low(x):
    return int(x.lower().floor().unique_fmpz())


def intervals(values):
    a = np.array([(float(t.lower()),float(t.upper())) for t in values],dtype='<f8')
    a[:,0] = np.nextafter(a[:,0],-np.inf)
    a[:,1] = np.nextafter(a[:,1],np.inf)
    return a


def common_tables(path):
    coeff = [[arb(math.comb(2*m,m+k))/math.comb(2*m,m) for k in range(1,m+1)]
             for m in (32,40)]
    denom = [sum(((k+1)*v)**2 for k,v in enumerate(row)) for row in coeff]
    band = []
    for k in range(R+1):
        r = arb(k)/R
        val = low(BAND_SCALE*arb(2).log()**2*r**8/(1+r*r+r**4+r**6))
        for row,d in zip(coeff,denom):
            total = arb(0)
            for v in reversed(row):
                total = r*(v+total)
            total -= arb(3)/2
            if total>0:
                val=max(val,low(BAND_SCALE*total**2/d))
        band.append(max(0,val))
    cos = []
    for k in range(2*M):
        v = (arb.pi()*k/M).cos()*COS_SCALE
        c = low(v)
        assert v.upper()-c < 2
        cos.append(c)
    with path.open('wb') as out:
        np.array(band,dtype='<i8').tofile(out)
        np.array(cos,dtype='<i4').tofile(out)


def anchor_table(path,k,sine):
    s=arb(k)/10000
    t=[(s*x).atanh() for x in sine]
    w=[-v.cosh().log() for v in t]
    v=(s/(1+(1-s*s).sqrt()))**4
    em=(sum(v**i/i**2 for i in range(1,17))+v**17/(289*(1-v)))/2
    with path.open('wb') as out:
        for row in (t,w,[x.exp() for x in t],[(-x).exp() for x in t],[em]):
            intervals(row).tofile(out)


def run():
    if not __debug__ or sys.byteorder!='little':
        raise RuntimeError('Use a little-endian Python with assertions enabled')
    flint.ctx.prec=96
    start=time.monotonic()
    cc=os.environ.get('CXX','c++')
    flags=['-std=c++17','-O3','-fno-fast-math','-ffp-contract=off']
    print('Python',platform.python_version(),'NumPy',np.__version__,'python-flint',
          flint.__version__,'FLINT',flint.__FLINT_VERSION__,platform.platform(),flush=True)
    print(subprocess.check_output([cc,'--version'],text=True).splitlines()[0],
          ' '.join(flags),flush=True)
    assert ANCHORS[0]==7200 and ANCHORS[-1]==7700
    fleet = (arb.pi()*502842/1800000).sin()
    assert arb(76922337)/100000000 < fleet < arb(76922338)/100000000
    print('fleet_s: 0.76922337 < sin(50.2842 degrees) < 0.76922338',flush=True)
    leaves = vertices = angular = 0
    minimum = None
    with tempfile.TemporaryDirectory() as tmp:
        base=Path(tmp)
        binary=base/'cover'
        subprocess.run([cc,*flags,str(Path(__file__).with_name('two_cap_077_cover.cpp')),
                        '-o',str(binary)],check=True)
        common=base/'common'
        common_tables(common)
        sine=[(arb.pi()*(arb(i)/J-arb(1)/2)).sin() for i in range(J+1)]
        for i,k in enumerate(ANCHORS):
            width=max(k-ANCHORS[max(i-1,0)],ANCHORS[min(i+1,len(ANCHORS)-1)]-k)
            data=base/'anchor'
            anchor_table(data,k,sine)
            result=subprocess.run([str(binary),str(common),str(data),str(k),str(width)],
                                  check=True,text=True,stdout=subprocess.PIPE)
            print(result.stdout,end='',flush=True)
            counts=dict((name,int(value)) for name,value in re.findall(r'(\w+)=(\d+)',result.stdout))
            assert counts['unresolved']==0 and counts['min_units']>=(1<<17)
            leaves+=counts['leaves']
            vertices+=counts['vertices']
            angular+=counts['angular_cells']
            minimum=counts['min_units'] if minimum is None else min(minimum,counts['min_units'])
    print(f'anchor_leaves={leaves} vertices={vertices} angular_cells={angular} '
          f'minimum={minimum}/2^34',flush=True)
    print(f'closed_slabs={len(ANCHORS)-1} uniform_gap=1/131072 unresolved=0 '
          f'runtime_seconds={time.monotonic()-start:.3f}',flush=True)


if __name__=='__main__':
    try:
        run()
    except Exception:
        traceback.print_exc()
        print('FAIL',flush=True)
        sys.exit(1)
    print('PASS',flush=True)
