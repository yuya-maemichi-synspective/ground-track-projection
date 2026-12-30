"""Check exact rectangle coverage only; does not verify interval enclosures."""
import json
import sys
from fractions import Fraction as F
from pathlib import Path
p = json.loads(Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('single-crossing-certificate.json')).read_text(encoding='utf-8'))
for r in p['regions']:
    a,b,c,d = map(F,r['domain'])
    boxes = [tuple(map(F,x['box'])) for x in r['certified_boxes']]
    assert len(boxes)==r['leaves']
    assert all(a<=l<h<=b and c<=u<v<=d for l,h,u,v in boxes)
    xs = sorted({a,b,*[x for l,h,u,v in boxes for x in (l,h)]})
    for l,h in zip(xs,xs[1:]):
        spans = sorted((u,v) for x,y,u,v in boxes if x<=l and h<=y)
        cur=c
        for u,v in spans:
            assert u==cur, (r['mode'],l,h,cur,u)
            cur=v
        assert cur==d
    print(r['mode'],len(boxes),'exact coverage PASS')
