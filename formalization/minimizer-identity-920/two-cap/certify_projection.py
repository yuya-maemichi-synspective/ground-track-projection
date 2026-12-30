"""Statement 3 at 23/25. Standalone Arb proof with four projected modes."""
from math import comb
import sys
import flint
from flint import acb, arb, ctx

ctx.prec = 128
J = 256
S = arb(23) / 25
PI = arb.pi()
GRID = [arb(i) / J for i in range(J+1)]
T = [-(S*(PI*y).cos()).atanh() for y in GRID]


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def prefix(fn):
    """Primitives at the grid cuts, integrating in the uniform variable."""
    result = [arb(0)]
    for lo, hi in zip(GRID, GRID[1:]):
        value = acb.integral(fn, lo, hi)
        require(value.is_finite() and value.imag.contains(0), "integral")
        result.append(result[-1] + value.real)
    return result


def zonal():
    def moment(a, b):
        def integrand(y, analytic):
            x = -S*(PI*y).cos()
            lp = (1+x).log(analytic=analytic)
            lm = (1-x).log(analytic=analytic)
            if not (lp.is_finite() and lm.is_finite()):
                return acb("nan")
            t, h = (lp-lm)/2, (lp+lm)/2
            return (t**a if a else 1) * (h**b if b else 1)
        return prefix(integrand)

    cols = [GRID] + [moment(*k) for k in [(1,0),(0,1),(2,0),(1,1),(0,2)]]

    def variance(i, j):
        a, b = T[i], T[j]
        mean = second = arb(0)
        for left, right, slope, intercept in (
            (0, i, -arb(1)/2, (a+b)/4),
            (i, j, arb(0), (b-a)/4),
            (j, J, arb(1)/2, -(a+b)/4)
        ):
            m, t, h, tt, th, hh = (p[right]-p[left] for p in cols)
            linear = h + slope*t
            mean += linear + intercept*m
            second += (hh + 2*slope*th + slope*slope*tt
                       + 2*intercept*linear + intercept*intercept*m)
        return second - mean*mean
    return variance


def mode(n):
    def exponential(y, analytic):
        x = -S*(PI*y).cos()
        return ((1+x)/(1-x))**n

    pos = prefix(exponential)
    total = pos[J]
    neg_tail = pos[::-1]  # integral of exp(-2nT) from each node to 1
    require(total > 1, "singular Gram matrix")
    inv_even, inv_odd = 1/(2*(total+1)), 1/(2*(total-1))
    p = [(n*t).exp() for t in T]
    even, odd = [], []
    for i, y in enumerate(GRID):
        left = pos[i]/p[i] + (1-y)*p[i]
        right = y/p[i] + p[i]*neg_tail[i]
        even.append(left+right)
        odd.append(left-right)

    def gram(i, j):
        raw = pos[i]/(p[i]*p[j]) + (GRID[j]-GRID[i])*p[i]/p[j] + p[i]*p[j]*neg_tail[j]
        return raw - even[i]*even[j]*inv_even - odd[i]*odd[j]*inv_odd

    diag = [gram(i, i) for i in range(J+1)]
    return diag, gram


def bernstein(n, k):
    # Degree elevation of T_n(2z-1) from the power basis to degree four.
    power = [(), (-1,2), (1,-8,8), (-1,18,-48,32), (1,-32,160,-256,128)]
    return sum(arb(c*comb(k, r))/comb(4, r) for r,c in enumerate(power[n]))


def projection_data():
    var = zonal()
    modes = [mode(n) for n in range(1,5)]
    rows = [[bernstein(n,k) for n in range(1,5)] for k in range(5)]
    return var, modes, rows


def coefficients(i, j, var, modes, rows):
    """The five degree-four Bernstein coefficients for a pair i <= j."""
    require(0 <= i <= j <= J, "vertex indices")
    const = var(i, j)
    coeff = []
    for n, (diag, gram) in enumerate(modes, 1):
        const += (diag[i]+diag[j])/(8*n*n)
        coeff.append(gram(i, j)/(4*n*n))
    return [const + sum(d*b for d, b in zip(coeff, row)) for row in rows]


def certify():
    print("Python",sys.version.split()[0],"python-flint",flint.__version__,"bits",ctx.prec)
    var, modes, rows = projection_data()
    require(len(rows) == 5 and all(len(row) == len(modes) == 4 for row in rows),
            "Bernstein dimensions")
    floor = arb(59)/2000
    threshold = arb(270943)/10**7 + arb(1)/2**17
    least = [arb(1) for _ in rows]
    vertices = 0
    for i in range(J+1):
        for j in range(i,J+1):
            values = coefficients(i, j, var, modes, rows)
            require(len(values) == 5, "coefficient count")
            for k, value in enumerate(values):
                require(value > floor, ("Bernstein",i,j,k,value))
                least[k] = least[k].min(value)
            vertices += 1
    require(vertices == (J+1)*(J+2)//2, "coverage")
    print("cells per phase",J,"unordered pairs with repetition",vertices,"coefficients",5*vertices)
    for k,x in enumerate(least):
        print("minimum coefficient",k,x.str(14))
    # Independent linear interpolation in the two ordinates.
    h = arb(2)/125
    require(all(0 < b-a < h for a,b in zip(T,T[1:])), "ordinate spacing")
    eps = 3*(h*h/2 + h/(2*arb(J).sqrt()))/4
    target = arb(29)/1000
    upper = (target.sqrt()+2*eps)**2 + 9*h*h/32
    require(upper < floor and target > threshold, "transfer")
    print("one-column error bound",eps.str(12),"vertex mean ceiling at target",upper.str(15))
    require(target-threshold > arb(1898)/10**6, "surplus")
    print("four-mode bound > 0.029, surplus over statement 3 > 0.001898")
    # Equatorial antipodes: odd modes vanish, only n=2 survives through n=3.
    mid = J//2
    require(J%2 == 0 and T[mid].contains(0), "equator")
    witness = var(mid,mid) + modes[1][0][mid]/8
    require(witness < threshold, "three-mode witness")
    print("projected sum through mode 3 at equatorial antipodes",witness.str(15))
    print("PASS")


if __name__ == "__main__":
    certify()
