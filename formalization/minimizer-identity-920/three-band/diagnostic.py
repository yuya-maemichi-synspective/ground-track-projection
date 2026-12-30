"""Diagnostic only. Compare integer vertex scans with direct phase quadrature."""
import subprocess
import tempfile
from pathlib import Path
import numpy as np
import certify as cert

M, A = 1024, 216
s = 23/25
beta = np.arctanh(s)
n = np.arange(1,41)
theta = 2*np.pi*np.arange(A)/A
cosines = np.cos(np.outer(n,theta))
g,w = np.polynomial.legendre.leggauss(128)


def independent(indices,restricted):
    phases = (np.array(indices)/M-0.5)*np.pi
    cuts = np.unique(np.r_[-np.pi/2,phases,np.pi/2])
    half = np.diff(cuts)[:,None]/2
    u = (cuts[:-1,None]+half*(1+g)).ravel()
    weight = (half*w/np.pi).ravel()
    T = np.arctanh(s*np.sin(u))
    t = np.arctanh(s*np.sin(phases))
    q = np.abs(T[:,None]-t)
    f = q.sum(axis=1)/4-T/4-np.log(np.cosh(T))
    value = weight@(f-weight@f)**2
    charges = 0.
    pairs = []
    residuals = []
    for k in n:
        r = np.exp(-k*q)
        e = np.exp(k*(T-beta))
        proj = r-np.outer(e,((weight*e)@r)/((weight*e)@e))
        residuals.append(proj.T@(weight[:,None]*proj))
    G = np.array(residuals)
    value += np.sum(G.trace(axis1=1,axis2=2)/(8*n*n))
    for i,j in ((0,1),(0,2),(1,2)):
        pairs.append((G[:,i,j]/(4*n*n))@cosines)
        charges += G[:,i,j].sum()*(2*np.pi/A)**2/32
    a,b = np.indices((A,A))
    field = value+pairs[0][a]+pairs[1][b]+pairs[2][(a-b)%A]
    if restricted:
        # Use the whole torus and explicitly exclude both open rectangles.
        mask = (a>66)&(a<77)&(b>139)&(b<150)
        field[mask|mask.T] = np.inf
    return np.min(field)-charges


def main():
    assert __debug__
    print('NumPy',np.__version__,'order 128, full torus, binary64')
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        t = folder/'data'
        cert.make_table(cert.arb(23)/25,t,0)
        src = Path(__file__).resolve().with_name('cover.cpp')
        def build(name,flags):
            exe = folder/name
            subprocess.run(['g++','-O3','-std=c++17',*flags,str(src),'-o',str(exe)],check=True)
            return exe
        probe = build('probe',['-DPROBE_VERTICES'])
        rng = np.random.default_rng(92040)
        cases = [(0,0,0),(M,M,M),(0,0,M),(0,512,M),(0,M,M),
                 (331,331,448),(448,331,331),(389,389,389),(389,388,390)]
        cases += list(rng.integers(0,M+1,(16,3)))+list(rng.integers(331,449,(16,3)))
        tasks = [(tuple(map(int,x)),mode) for x in cases for mode in (0,1)]
        lines = ''.join('%d %d %d %d\n'%(*x,mode) for x,mode in tasks)
        inp = t.read_text()
        result = subprocess.check_output([probe],input=inp+lines,text=True)
        ints = np.array([int(i) for i in result.splitlines()])
        assert len(ints)==len(tasks)
        gaps = np.array([independent(x,mode) for x,mode in tasks])-ints/2**30
        print('vertex comparisons',len(tasks),'direct less integer min/max',
              '%.10g'%gaps.min(),'%.10g'%gaps.max())
        assert gaps.min()>0 and gaps.max()<5e-7
        # Disabling the angular exemption must expose the pole–triangle core.
        run = build('negative',[])
        header,body = inp.split('\n',1)
        fields = header.split()
        fields[6] = '67'  # no integer strictly between 66 and 67
        check = subprocess.run([run],text=True,input=' '.join(fields)+'\n'+body,
                               capture_output=True)
        print('negative control (expected failure):',check.stderr.strip())
        assert check.returncode==1 and 'UNRESOLVED' in check.stderr
    print('PASS')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    main()
