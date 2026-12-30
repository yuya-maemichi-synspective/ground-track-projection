"""Generate lean/SmtBridge.lean: every `unsat` case of the files smt/*.smt2, restated in Lean by translation of the
SMT-LIB text, and proved from the theorems of PolynomialInequalities.lean, AttainmentConstants.lean and AttainmentTwoCap779.lean.

A case is the set of assertions in force at a `check-sat` that run.py expects to answer `unsat` (every second one).
Its Lean statement is `¬ (A_1 ∧ … ∧ A_n)`, with the assertions `A_i` in their order, 0-ary `define-fun`s expanded,
numerals typed in the field `K`, and `abs` as `|·|`.  The statement is produced from the file; only the proof, a
few lines that name the theorem to apply, is supplied by hand in PROOFS below.  So Lean checks that each hand-written
theorem implies the statement the solver was given.

Usage: uv run --locked python smt_bridge.py SMT_DIR OUTPUT.lean      (no dependencies)
"""
import pathlib
import re
import sys


def tokenize(text):
    text = re.sub(r";[^\n]*", "", text)
    return re.findall(r"\(|\)|[^\s()]+", text)


def parse(tokens):
    def read(i):
        if tokens[i] == "(":
            out, i = [], i + 1
            while tokens[i] != ")":
                node, i = read(i)
                out.append(node)
            return out, i + 1
        return tokens[i], i + 1
    forms, i = [], 0
    while i < len(tokens):
        node, i = read(i)
        forms.append(node)
    return forms


def substitute(node, defs):
    if isinstance(node, str):
        return substitute(defs[node], defs) if node in defs else node
    return [substitute(x, defs) for x in node]


def symbols(node, acc):
    if isinstance(node, str):
        if not re.fullmatch(r"-?\d+(\.\d+)?", node) and node not in OPS:
            acc.append(node)
    else:
        for x in node[1:]:
            symbols(x, acc)
    return acc


OPS = {"+", "-", "*", "/", "abs", "and", "or", "not", ">", ">=", "<", "<=", "="}


def lean(node):
    """Lean text of a term or formula, fully parenthesized, with left-associated n-ary operators."""
    if isinstance(node, str):
        if re.fullmatch(r"\d+", node):
            return f"({node} : K)"
        return node
    op, args = node[0], [lean(x) for x in node[1:]]
    if op in ("+", "*", "/"):
        assert len(args) >= 2, node
        return "(" + f" {op} ".join(args) + ")"
    if op == "-":
        return f"(-{args[0]})" if len(args) == 1 else "(" + " - ".join(args) + ")"
    if op == "abs":
        return f"|{args[0]}|"
    if op == "and":
        return "(" + " ∧ ".join(args) + ")"
    if op == "or":
        return "(" + " ∨ ".join(args) + ")"
    if op == "not":
        return f"(¬ {args[0]})"
    if op in (">", ">=", "<", "<=", "="):
        assert len(args) == 2, node
        return "(" + args[0] + " " + {">=": "≥", "<=": "≤"}.get(op, op) + " " + args[1] + ")"
    raise ValueError(f"unsupported operator {op}")


def cases(path):
    """The assertion lists (after expansion of the definitions) of the `unsat` cases of one file, in order."""
    defs, stack, frames, out, checks = {}, [], [], [], 0
    for form in parse(tokenize(path.read_text())):
        head = form[0]
        if head in ("set-logic", "declare-const"):
            continue
        if head == "define-fun":
            assert form[2] == [] and form[3] == "Real", form
            defs[form[1]] = form[4]
        elif head == "assert":
            stack.append(substitute(form[1], defs))
        elif head == "push":
            frames.append((len(stack), dict(defs)))
        elif head == "pop":
            n, defs = frames.pop()
            del stack[n:]
        elif head == "check-sat-using":
            checks += 1
            if checks % 2 == 0:
                out.append(list(stack))
        else:
            raise ValueError(f"unsupported command {head}")
    return out


# For each file and case: the Lean proof after `rintro ⟨hyp1, …, hypn⟩`.  `CLOSE` finishes a goal split into the
# disjuncts `d_` of the negated conclusion once the conjuncts of the theorem are in the context; `CLOSE_EQ` does so
# for the cases with a negated equality among the disjuncts.
CLOSE = "linarith"
CLOSE_EQ = "first | linarith | exact d_ (by linarith)"


def split(k):
    return " | ".join(["d_"] * k)


def conj(k):
    return "⟨" + ", ".join(f"c{i}" for i in range(1, k + 1)) + "⟩"


def by_conj(k):
    return "⟨" + ", ".join(["by linarith"] * k) + "⟩"


PROOFS = {
    "b0": ["have := b0 u r hyp1 hyp2\nlinarith"],
    "b1": ["have := b1 u v m r hyp1 hyp2 hyp3 hyp4 hyp5 hyp6 hyp7 hyp8\nlinarith"],
    "b2": ["have := b2 u v m r hyp1 hyp2 hyp3 hyp4 hyp5 hyp6 hyp7 hyp8 hyp9\nlinarith"],
    "b3": ["have := b3_low u v m r hyp1 hyp2 hyp3 hyp4 hyp5 hyp7 hyp6 hyp8\nlinarith",
           "have := b3_high u v m r hyp1 hyp2 hyp7 hyp8 hyp3 hyp4 hyp5 hyp6 hyp9 hyp10 hyp11\nlinarith"],
    "b4": ["have := b4_low u v m r hyp1 hyp2 hyp7 hyp3 hyp4 hyp5 hyp6 hyp8\nlinarith",
           "have := b4_high u v m r hyp1 hyp2 hyp3 hyp4 hyp5 hyp6 hyp7 hyp8 hyp9\nlinarith"],
    "gamma_lower": ["have := gamma_lower s p hyp1 hyp2 hyp3 hyp4\nlinarith"],
    "gamma_upper": ["have := gamma_upper s p hyp1 hyp2 hyp3 hyp4\nlinarith"],
    "gamma_lower_terms": [
        "obtain ⟨p1, p2, p3, p4⟩ := hyp1\n"
        f"obtain {conj(5)} := gamma_lower_terms s p h0 h2 p1 p2 p3 p4 hyp2 hyp3\n"
        f"exact hyp4 {by_conj(5)}"],
    "gamma_upper_premises": [
        "obtain ⟨p1, p2, p3, p4⟩ := hyp1\n"
        f"obtain {conj(6)} := gamma_upper_premises s p h0 h2 q r p1 p2 p3 p4 hyp2 hyp3 hyp4 hyp5\n"
        f"exact hyp6 {by_conj(6)}"],
    "gamma_upper_bound": [
        "obtain ⟨p1, p2, p3, p4, p5, p6⟩ := hyp1\n"
        "have := gamma_upper_bound h0 h2 q r p1 p2 p3 p4 p5 p6\nlinarith"],
    "jppp": ["have := jppp s hyp1.1 hyp1.2\nlinarith"],
    "triangle3": ["have := triangle3 x2 y2 x3 y3 hyp1 hyp2\nlinarith"],
    "frame4_trace": ["have := frame4_trace a b d hyp1\nlinarith"],
    "antipodal": [
        "obtain ⟨p1, p2, p3⟩ := hyp1\n"
        "obtain ⟨c1, c2⟩ := antipodal p w e p1 p2 p3\n"
        f"rcases hyp2 with {split(2)} <;> linarith"],
    "attainment_track": [
        "obtain ⟨p1, p2, p3, p4, p5⟩ := hyp1\n"
        f"obtain {conj(10)} := attainment_track s g c r p1 p2 p3 p4 p5\n"
        f"rcases hyp2 with {split(10)}\nall_goals {CLOSE}"],
    "attainment_two_cap": [
        "obtain ⟨p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11, p12, p13⟩ := hyp1\n"
        f"obtain {conj(11)} := attainment_two_cap ip n y1 y2 l1 l2 t1 t2 p1 p2 p3 p4 p5 p6 p7 p8 p9 p10 p11 p12 p13\n"
        "simp only [h40, z40] at c2 c5 c8\n"
        f"rcases hyp2 with {split(11)}\nall_goals {CLOSE_EQ}"],
    "attainment_coupling": [
        "obtain ⟨p1, p2, p3, p4⟩ := hyp1\n"
        "have := coupling_difference a1 a2 w1 w2 m R p1 p2 p3 p4\nlinarith",
        "have := coupling_cauchy A x y q1 q2\nlinarith",
        "have := coupling_bound A x y q1 q2 D hyp1.1 hyp1.2 hyp2.1 hyp2.2\nlinarith"],
    "attainment_three_band": [
        "obtain ⟨p1, p2, p3, p4, p5, p6⟩ := hyp1\n"
        f"obtain {conj(9)} := attainment_three_band ip t1 t2 b p1 p2 p3 p4 p5 p6\n"
        "simp only [h20] at c1\n"
        f"rcases hyp2 with {split(9)}\nall_goals {CLOSE_EQ}"],
    "attainment_three_band_779": [
        "obtain ⟨p1, p2, p3, p4, p5, p6, p7, p8⟩ := hyp1\n"
        f"obtain {conj(10)} := attainment_track_779 s g r a b p1 p2 p3 p4 p5 p6 p7 p8\n"
        f"rcases hyp2 with {split(10)}\nall_goals {CLOSE}",
        "obtain ⟨p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11⟩ := hyp1\n"
        f"obtain {conj(11)} := attainment_three_band_779 ip a b t1 t2 th p1 p2 p3 p4 p5 p6 p7 p8 p9 p10 p11\n"
        "simp only [h20, z20] at c1 c5 c6\n"
        f"rcases hyp2 with {split(11)}\nall_goals {CLOSE}"],
    "attainment_four_band": [
        "obtain ⟨p1, p2, p3, p4, p5, p6, p7, p8⟩ := hyp1\n"
        f"obtain {conj(8)} := attainment_four_band_track s g r a b p1 p2 p3 p4 p5 p6 p7 p8\n"
        f"rcases hyp2 with {split(8)}\nall_goals {CLOSE}",
        "obtain ⟨p1, p2, p3, p4, p5⟩ := hyp1\n"
        f"obtain {conj(11)} := attainment_four_band ip a b p1 p2 p3 p4 p5\n"
        f"rcases hyp2 with {split(11)}\nall_goals {CLOSE}"],
    "attainment_four_band_779": [
        "obtain ⟨p1, p2, p3, p4, p5, p6, p7, p8⟩ := hyp1\n"
        f"obtain {conj(10)} := attainment_track_779 s g r a b p1 p2 p3 p4 p5 p6 p7 p8\n"
        f"rcases hyp2 with {split(10)}\nall_goals {CLOSE}",
        "obtain ⟨p1, p2, p3, p4, p5⟩ := hyp1\n"
        f"obtain {conj(12)} := attainment_four_band_779 ip a b p1 p2 p3 p4 p5\n"
        f"rcases hyp2 with {split(12)}\nall_goals {CLOSE}"],
    "attainment_two_cap_779": [
        "obtain ⟨p1, p2, p3, p4, p5, p6, p7, p8⟩ := hyp1\n"
        f"obtain {conj(10)} := attainment_track_779 s g r a b p1 p2 p3 p4 p5 p6 p7 p8\n"
        f"rcases hyp2 with {split(10)}\nall_goals {CLOSE}",
        "obtain ⟨p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11⟩ := hyp1\n"
        f"obtain {conj(11)} := attainment_two_cap_779 ip a b t1 t2 th p1 p2 p3 p4 p5 p6 p7 p8 p9 p10 p11\n"
        "simp only [h40, z40] at c1 c5 c6\n"
        f"rcases hyp2 with {split(11)}\nall_goals {CLOSE}"],
}

HEADER = '''/-
Generated by `smt_bridge.py` from the files `../smt/*.smt2`; do not edit.

For each case of those files that the solver answers `unsat`, the statement `¬ (A_1 ∧ … ∧ A_n)` with the assertions
of the case, translated from the SMT-LIB text, and its proof from the theorem of `PolynomialInequalities.lean`,
`AttainmentConstants.lean` or `AttainmentTwoCap779.lean` that the notes cite for it.
-/
import PolynomialInequalities
import AttainmentConstants
import AttainmentTwoCap779

set_option linter.unusedVariables false

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
'''


def main():
    smt_dir, target = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    files = sorted(p for p in smt_dir.glob("*.smt2"))
    missing = [p.stem for p in files if p.stem not in PROOFS]
    assert not missing, f"no proof recorded for {missing}"
    out, names = [HEADER], []
    for path in files:
        found = cases(path)
        assert len(found) == len(PROOFS[path.stem]), (path.stem, len(found))
        for k, (assertions, proof) in enumerate(zip(found, PROOFS[path.stem]), 1):
            name = f"smt_{path.stem}" + (f"_{k}" if len(found) > 1 else "")
            variables = []
            for a in assertions:
                for sym in symbols(a, []):
                    if sym not in variables:
                        variables.append(sym)
            hyps = ", ".join(f"hyp{i}" for i in range(1, len(assertions) + 1))
            body = "\n      ∧ ".join(lean(a) for a in assertions)
            out.append(f"/-- `smt/{path.name}`, case {k} of {len(found)} -/")
            out.append(f"theorem {name} ({' '.join(variables)} : K) :\n    ¬ ({body}) := by")
            out.append(f"  rintro ⟨{hyps}⟩" if len(assertions) > 1 else "  rintro hyp1")
            out += ["  " + line for line in proof.split("\n")]
            out.append("")
            names.append(name)
    out += [f"#print axioms {n}" for n in names]
    target.write_text("\n".join(out) + "\n")
    print(f"{len(files)} files, {len(names)} cases written to {target}")


if __name__ == "__main__":
    main()
