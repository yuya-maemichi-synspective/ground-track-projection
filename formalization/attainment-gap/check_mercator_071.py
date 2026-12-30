#!/usr/bin/env python3
"""Replay all three interval certificates and the fleet inclination comparison."""
from pathlib import Path
import subprocess
import sys
import time
import traceback

from flint import arb, ctx

HERE = Path(__file__).resolve().parent


def run():
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    start = time.monotonic()
    for script in ('check_two_band_071.py', 'check_three_band_071.py', 'check_four_band_071.py'):
        print('Running', script, flush=True)
        subprocess.run([sys.executable, str(HERE/script)], check=True)
    ctx.prec = 96
    # Exact decimal degrees from fleet-optimum.md, section 5.
    degrees = ('37.8667', '38.0175', '38.0495', '38.1574', '41.9280',
               '41.9900', '43.0173', '44.9085', '50.2842', '97.4284',
               '97.6519', '97.6808')
    old, new = arb(7)/10, arb(71)/100
    totals = [0,0]
    for angle in degrees:
        s = (arb(angle)*arb.pi()/180).sin()
        for k,limit in enumerate((old,new)):
            if s < limit:
                totals[k] += 1
            elif not s > limit:
                raise ArithmeticError(('undecided orbit',angle,limit))
        if old < s and s < new:
            assert angle == '44.9085' and arb('0.70597664') < s < arb('0.70597666')
            print('Newly covered fleet orbit:',angle,'degrees; s =',s,flush=True)
    assert totals == [7,8]
    print('Fleet counts at 7/10 and 71/100:', *totals)
    print(f'All three class certificates passed. runtime_seconds={time.monotonic()-start:.3f}')
    return True


if __name__ == '__main__':
    try:
        ok = run()
    except Exception:
        traceback.print_exc()
        ok = False
    print('PASS' if ok else 'FAIL',flush=True)
    sys.exit(0 if ok else 1)
