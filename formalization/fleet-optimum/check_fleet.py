"""Local certificates for the STRIX fleet. Run from this directory."""
import json
import platform
import time
from pathlib import Path
import flint
from orbits import Mat, PI, R, orbit


def columns(rows):
    return Mat(rows)


P = columns([[0,0],[0,0],[1,0],[-1,0],[0,1],[0,-1],[0,0],[0,0]])
FREE = [0,1,2,3,4,5,6]  # hold the last longitude fixed
DATA = json.loads(Path(__file__).with_name("fleet_2026-12-07.json").read_text(),parse_float=str)
FLEET = [(r['OBJECT_NAME'], R(r['INCLINATION'])) for r in DATA]
ACTIVE = ['STRIX-6','STRIX-3']


def evaluate(y,names):
    c,h = y[:2]
    return {name:orbit((inc*PI/180).sin(),c,h,inc>90)
            for name,inc in FLEET if name in names}


def fleet_mean(orbits):
    value,g,H = R(0),Mat(8,1),Mat(8,8)
    for v,d,B in orbits.values():
        sd = v.sqrt()
        value += sd/12
        g += d/(24*sd)
        H += B/(24*sd) - d*d.transpose()/(48*v*sd)
    return value,g,H


def equations(y,orbits,mean):
    if mean:
        _,g,H = fleet_mean(orbits)
        return P.transpose()*g,P.transpose()*H*P
    w = y[2]
    a,g,A = orbits[ACTIVE[0]]
    b,h,B = orbits[ACTIVE[1]]
    diff = P.transpose()*(g-h)
    d = P.transpose()*(w*g+(1-w)*h)
    J = P.transpose()*(w*A+(1-w)*B)*P
    return Mat([[a-b],[d[0,0]],[d[1,0]]]),Mat([
        [diff[0,0],diff[1,0],0],
        [J[0,0],J[0,1],diff[0,0]],
        [J[1,0],J[1,1],diff[1,0]]])


def norm(M):
    return max(sum(abs(M[i,j]) for j in range(M.ncols())).abs_upper()
               for i in range(M.nrows()))


def positive(H,indices):
    A = [[H[i,j] for j in indices] for i in indices]
    n = len(A)
    pivots = []
    for i in range(n):
        p = A[i][i]
        assert p>0,(i,p)
        pivots.append(p)
        for j in range(i+1,n):
            for k in range(i+1,n):
                A[j][k] -= A[j][i]*A[i][k]/p
    print("LDL pivots",*[str(v) for v in pivots])


def certify(mean):
    center = (["1.264591073363","1.005435259214"] if mean else
              ["1.142548905044","0.913007702656","0.110862247541"])
    y = [R(x).mid() for x in center]
    radius = R("0.00000002")
    box = [x+R(0,radius) for x in y]
    names = [name for name,_ in FLEET]
    point = evaluate(y,names)
    thick = evaluate(box,names)
    F,J = equations(y,point,mean)
    _,B = equations(box,thick,mean)
    n = len(y)
    A = J.mid().inv().mid()
    identity = Mat([[int(i==j) for j in range(n)] for i in range(n)])
    contraction = norm(identity-A*B)
    shift = norm(A*F)
    print("system", "mean" if mean else "max", "center",center,"radius",radius)
    print("preconditioned displacement",shift,"Lipschitz",contraction,flush=True)
    assert shift+contraction*radius < radius
    # Enclose each objective at the root using the mean-value theorem.
    vals = {}
    for name,(v,g,H) in thick.items():
        grad = P.transpose()*g
        err = sum(abs(grad[i,0]) for i in range(2))*radius
        vals[name] = point[name][0]+R(0,err.abs_upper())
        print(name, "standard deviation", vals[name].sqrt())
    print("latitude / longitude degrees",box[0].tanh().asin()*180/PI,box[1]*180/PI)
    if mean:
        positive(fleet_mean(thick)[2],FREE)
        print("F_mean",sum(v.sqrt() for v in vals.values())/12)
    else:
        a,b = ACTIVE
        assert all(vals[a]>v for name,v in vals.items() if name not in ACTIVE)
        w = box[2]
        assert w>0 and w<1
        va,ga,Ha = thick[a]
        vb,gb,Hb = thick[b]
        print("active",a,b,"weight on first",w)
        print("orbit gradients on M",P.transpose()*ga,P.transpose()*gb)
        H = w*Ha+(1-w)*Hb
        print("weighted Hessian restricted to the family")
        positive(P.transpose()*H*P,[0,1])
        # q(z) = q(0)+z*velocity+z^2*acceleration/2 in the full coordinates.
        r = R(3)/5
        velocity = Mat([[v] for v in [r,-r,0,0,0,0,1,-1]])
        acceleration = Mat([[v] for v in [0,0,R(1)/5,-R(1)/5,0,0,0,0]])
        for name in ACTIVE:
            _,g,B = thick[name]
            raw = (velocity.transpose()*B*velocity)[0,0]
            curved = raw+(g.transpose()*acceleration)[0,0]
            print(name,"straight curvature",raw,"path curvature",curved)
            assert curved < 0
        print("F_max",vals[a].sqrt())


if __name__ == '__main__':
    start = time.monotonic()
    print("Python",platform.python_version(),"python-flint",flint.__version__,flush=True)
    try:
        if not __debug__:
            raise RuntimeError("Run with assertions enabled")
        certify(True)
        certify(False)
    except Exception:
        import traceback
        traceback.print_exc()
        print("FAIL")
        raise SystemExit(1)
    print("wall seconds",round(time.monotonic()-start,2))
    print("PASS")
