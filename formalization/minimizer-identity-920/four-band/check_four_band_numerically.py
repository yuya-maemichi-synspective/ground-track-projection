"""External binary64 evaluations of the four-mode energy. Diagnostics only."""
import subprocess
import tempfile
from pathlib import Path
from itertools import combinations
import numpy as np
import certify_four_band as proof

M, A, D = 256, 48, 2**30
axis = 2*np.pi*np.arange(A)/A
gauss, weight = np.polynomial.legendre.leggauss(96)


def direct(s,phase):
    """Compute all four source amplitudes at every node of a split quadrature."""
    cuts = np.unique(np.r_[-np.pi/2,phase,np.pi/2])
    half = np.diff(cuts)[:,None]/2
    u = (cuts[:-1,None]+half*(1+gauss)).ravel()
    w = (half*weight/np.pi).ravel()
    T = np.arctanh(s*np.sin(u))
    t = np.arctanh(s*np.sin(phase))
    q = abs(T[:,None]-t)
    f = q.sum(axis=1)/4-np.log(np.cosh(T))
    return w@((f-w@f)**2),w,np.exp(-q)


def energy(s,phase,longitude):
    zonal,w,r = direct(s,phase)
    fields = r*np.exp(1j*longitude)
    return zonal+sum(w@(abs((fields**n).sum(axis=1))**2)/(8*n*n)
                     for n in range(1,5))


def grid(indices):
    # No sorting of the four input labels, no reflection or pruning.
    phase = np.pi*(np.asarray(indices)/M-0.5)
    z,w,r = direct(0.92,phase)
    lam = [0.,axis[:,None,None],axis[None,:,None],axis[None,None,:]]
    field = np.full((A,A,A),z)
    for n in range(1,5):
        rows = r**n
        G = rows.T@(w[:,None]*rows)
        field += G.trace()/(8*n*n)
        for i,j in combinations(range(4),2):
            field += G[i,j]*(np.cos(n*(lam[i]-lam[j]))/(4*n*n)-(2*np.pi/A)**2/32)
    return field.min()


def compare(tmp,rng):
    src = Path(__file__).resolve().with_name('four_band.cpp')
    inp = tmp/'table'
    proof.write_table(inp)
    def compile_run(name,flags,data):
        exe = tmp/name
        subprocess.run(['g++','-std=c++17','-O3',*flags,str(src),'-o',str(exe)],check=True)
        return subprocess.run([exe],text=True,input=data,capture_output=True)
    vertices = [(0,0,0,0),(256,256,256,256),(128,)*4,(0,0,256,256),
                (0,128,128,256),(256,0,128,0),(72,72,184,184),(65,65,65,247)]
    vertices.extend(rng.integers(0,M+1,size=(40,4)))
    data = inp.read_text()
    trial = compile_run('probe',['-DTEST_VERTICES'],data+
                        ''.join('%d %d %d %d\n'%tuple(q) for q in vertices))
    trial.check_returncode()
    nums = trial.stdout.splitlines()
    assert len(nums)==len(vertices)
    error = np.array([grid(q)-int(k)/D for q,k in zip(vertices,nums)])
    print('mesh cases',len(error),'full grid',A**3,'min/max differences in units',
          '%.6f'%(D*error.min()),'%.6f'%(D*error.max()))
    assert error.min()>-1e-12 and error.max()<10.01/D
    # Negative control. Reduce the tabulated energy by at least 0.02.
    lines = data.splitlines()
    lines[2] = ' '.join(str(int(k)-(D+199)//200) for k in lines[2].split())
    bad = compile_run('negative',[],'\n'.join(lines)+'\n')
    print('expected rejection',bad.stderr.strip())
    assert bad.returncode==1 and bad.stderr.startswith('UNRESOLVED')


def main():
    print('NumPy',np.__version__,'96 nodes per subinterval')
    rng = np.random.default_rng(42325)
    with tempfile.TemporaryDirectory() as folder:
        compare(Path(folder),rng)
    smallest, rate, symmetry = 10., 0., 0.
    for i in range(401):
        phase = rng.uniform(-np.pi/2,np.pi/2,4)
        angles = rng.uniform(-np.pi,np.pi,4)
        if i%7==0:
            phase[0],phase[3]=-np.pi/2,np.pi/2
        if i%13==0:
            phase[1]=phase[2]
        if i==0:
            phase = np.array([-0.62,-0.62,0.62,0.62])
            angles = np.array([0,np.pi,np.pi/2,-np.pi/2])
        center = energy(0.92,phase,angles)
        for s in (0.91995,0.92005):
            value = energy(s,phase,angles)
            rate = max(rate,abs(np.sqrt(value)-np.sqrt(center))/0.00005)
            smallest = min(smallest,value,center)
        perm = rng.permutation(4)
        moved = energy(0.92,phase[perm],2.17-angles[perm])
        symmetry = max(symmetry,abs(moved-center))
    print('401 geometries, smallest sampled energy %.10f'%smallest)
    print('max sampled norm slope %.7f, max symmetry error %.3e'%(rate,symmetry))
    assert smallest>0.029 and rate<52 and symmetry<1e-12
    print('PASS')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    main()
