"""Run the SMT checks: Bernstein coefficient signs (kernel-diagonal.md, section 7) and the polynomial inequalities of
configuration-theory.md, sections 2, 3 and 6, of occupancy-covariance-kernel.md, section 9, and of the lemmas of
mercator-limit.md, sections 4, 5 and 6 (files attainment_*.smt2).

Each file smt/<name>.smt2 states semialgebraic premises, then for each case checks that the premises are
satisfiable (expected sat) and that the premises together with the negated conclusion are not (expected unsat), with
Z3's nlsat procedure for nonlinear real arithmetic (check-sat-using qfnra-nlsat).  Exits nonzero on any other outcome, including
unknown and timeout.  Usage: uv run --locked python run.py [timeout in seconds per check, default 300]
"""
import pathlib, sys, time
import z3

EXPECTED = {"b0": ["sat", "unsat"], "b1": ["sat", "unsat"], "b2": ["sat", "unsat"], "b3": ["sat", "unsat"] * 2, "b4": ["sat", "unsat"] * 2}
for _name in ("gamma_lower", "gamma_upper", "gamma_lower_terms", "gamma_upper_premises", "gamma_upper_bound", "jppp", "triangle3", "frame4_trace", "antipodal"):
    EXPECTED[_name] = ["sat", "unsat"]
EXPECTED |= {"attainment_track": ["sat", "unsat"], "attainment_two_cap": ["sat", "unsat"], "attainment_three_band": ["sat", "unsat"], "attainment_three_band_779": ["sat", "unsat"] * 2, "attainment_two_cap_779": ["sat", "unsat"] * 2}
EXPECTED |= {"attainment_four_band": ["sat", "unsat"] * 2, "attainment_four_band_779": ["sat", "unsat"] * 2, "attainment_coupling": ["sat", "unsat"] * 3}
timeout = int(sys.argv[1]) if len(sys.argv) > 1 else 300
here = pathlib.Path(__file__).parent; ok = True
print(f"z3 {z3.get_version_string()}, timeout {timeout} s per check")
for name, expected in EXPECTED.items():
    t0 = time.time(); ctx = z3.Context(); z3.set_param("timeout", timeout * 1000)
    try:
        out = z3.Z3_eval_smtlib2_string(ctx.ref(), (here / "smt" / f"{name}.smt2").read_text()).split()
    except z3.Z3Exception as e:
        out = [f"error: {e}"]
    good = out == expected; ok = ok and good
    print(f"{name}: {' '.join(out)}  expected {' '.join(expected)}  {'ok' if good else 'UNEXPECTED'}  {time.time() - t0:.2f} s")
sys.exit(0 if ok else 1)
