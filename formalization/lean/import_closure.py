"""Import closure of Lean modules in a Mathlib checkout (run from its root): closure.py Module ..."""
import re, os, sys
bases = ['.'] + [os.path.join('.lake/packages', d) for d in os.listdir('.lake/packages')]
def path(m):
    for base in bases:
        p = os.path.join(base, m.replace('.', '/') + '.lean')
        if os.path.exists(p): return p
def built(m):
    return any(os.path.exists(os.path.join(b, '.lake/build/lib/lean', m.replace('.', '/') + '.olean')) for b in bases)
def imports(p):
    out, comment = [], 0
    for line in open(p, encoding='utf8'):
        s = line.strip()
        if comment:
            if '-/' in s: comment = 0
            continue
        if s.startswith('/-'):
            if '-/' not in s: comment = 1
            continue
        if not s or s.startswith('--') or s == 'module': continue
        mm = re.match(r'(?:public\s+)?(?:meta\s+)?import\s+(?:all\s+)?([\w.«»]+)', s)
        if mm: out.append(mm.group(1))
        else: break
    return out
seen, stack = set(), sys.argv[1:]
while stack:
    m = stack.pop()
    if m in seen: continue
    p = path(m)
    if not p: continue
    seen.add(m); stack += imports(p)
print(len(seen), 'modules in closure;', sum(built(m) for m in seen), 'built')
