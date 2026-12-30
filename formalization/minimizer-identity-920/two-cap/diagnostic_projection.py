"""Floating-point comparisons only. Direct quadrature and weighted QR."""
from math import comb
import numpy as np
from scipy.special import roots_legendre

S = 23/25
X, W = roots_legendre(64)


def direct(u, v, angle, modes=4):
    # u,v are ordinary phases. Use separate panels at both corners.
    edges = np.unique([-np.pi/2, u, v, np.pi/2])
    widths = np.diff(edges)
    nodes = (edges[:-1,None] + widths[:,None]*(X+1)/2).ravel()
    w = (widths[:,None]*W/(2*np.pi)).ravel()
    t = np.arctanh(S*np.sin(nodes))
    b, c = np.arctanh(S*np.sin([u,v]))
    qb, qc = abs(t-b), abs(t-c)
    f = (qb+qc)/4 - np.log(np.cosh(t))
    result = w @ ((f-w@f)**2)
    for n in range(1, modes+1):
        design = np.column_stack([np.exp(n*t),np.exp(-n*t)])
        basis = np.linalg.qr(np.sqrt(w)[:,None]*design)[0]
        col = np.sqrt(w)*(np.exp(-n*qb)+np.exp(1j*n*angle-n*qc))
        resid = col - basis@(basis.T@col)
        result += np.vdot(resid,resid).real/(8*n*n)
    return result


def main():
    # Import the enclosure only as the object of comparison.
    import certify_projection as ref
    data = ref.projection_data()

    grid = np.linspace(-np.pi/2,np.pi/2,ref.J+1)
    rng = np.random.default_rng(230025)
    pairs = [(0,0),(0,256),(256,256),(128,128),(127,128),(1,255),(128,0),(256,128)]
    pairs += list(rng.integers(0,257,(64,2)))
    worst = 0.
    for i,j in pairs:
        a, b = sorted((int(i), int(j)))
        coeff = np.array([float(v) for v in ref.coefficients(a, b, *data)])
        for angle in np.linspace(0,np.pi,5):
            z = (1+np.cos(angle))/2
            weights = [comb(4,k)*z**k*(1-z)**(4-k) for k in range(5)]
            diff = abs(coeff@weights-direct(grid[i],grid[j],angle))
            if not diff < 1e-11:
                raise ArithmeticError(("vertex comparison",i,j,angle,diff))
            worst = max(worst,diff)
    print("64-node split quadrature with weighted QR, seed 230025")
    print("vertex comparisons",5*len(pairs),"largest absolute discrepancy",f"{worst:.3e}")
    # Off-grid: evaluate both sides of the transfer estimate directly.
    t = np.arctanh(S*np.sin(grid))
    slack = []
    for i,j in rng.integers(0,256,(96,2)):
        p,q = rng.random(2)
        angle = rng.uniform(0,np.pi)
        b,c = [(1-a)*t[k]+a*t[k+1] for k,a in [(i,p),(j,q)]]
        u,v = np.arcsin(np.tanh([b,c])/S)
        value = direct(u,v,angle)
        avg = sum(pa*pb*direct(grid[i+a],grid[j+d],angle)
                  for a,pa in enumerate([1-p,p]) for d,pb in enumerate([1-q,q]))
        slack.append((np.sqrt(value)+2*.000471)**2+9*.016**2/32-avg)
    if not np.all(np.array(slack)>0):
        raise ArithmeticError("transfer")
    print("96 off-grid checks, smallest slack in transfer upper bound",f"{min(slack):.10f}")
    low, high = [direct(0.,0.,np.pi,k) for k in (3,4)]
    if not low < .0270943+2**-17 < .029 < high:
        raise ArithmeticError("equatorial witness")
    print("equatorial antipodes, N=3 and N=4", f"{low:.14f}", f"{high:.14f}")
    print("PASS")


if __name__ == "__main__":
    main()
