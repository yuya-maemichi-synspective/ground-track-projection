#!/usr/bin/env python3
"""Existence of an interior pole-triangle minimum over the range [.62,.99].
Cap and cap-edge variance >= V_s(A_M)+s^2/8 from the zonal term alone.
Evaluate one fixed normalized-latitude competitor xi=1/3 in the band.
"""
from fractions import Fraction as F
import numpy as np
from transverse_certificate import V,rat
from check_four_point_competitor import prerequisites,mercator
from check_triangle_crossing import exact_enclosure
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    prerequisites();worst=np.inf
    for j in range(124,198):
        a=F(j,200);b=F(j+1,200);s=V(rat(a).l,rat(b).h)
        upper=exact_enclosure(s,rat(F(1,3)),n=2048,terms=64).h
        gap=(mercator(rat(a))+rat(a)**2/8-V(upper)).l
        gap=gap.item();print(a,b,'margin',gap,flush=True);assert gap>0
        worst=min(worst,gap)
    print('PASS 74 slices',worst,flush=True)
