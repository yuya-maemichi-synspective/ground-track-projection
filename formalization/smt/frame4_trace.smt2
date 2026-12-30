(set-logic QF_NRA)
; configuration-theory.md, section 2: a symmetric 2 x 2 matrix [[a, b], [b, d]] with trace 4 has trace of its square >= 8.
; identities.py shows that for four unit vectors M = sum_j u_j u_j^T has trace 4 and tr M^2 = 4 + 2 sum_{j<l} c_jl^2.
(declare-const a Real)
(declare-const b Real)
(declare-const d Real)
(assert (= (+ a d) 4))
(check-sat-using qfnra-nlsat)
(assert (< (+ (* a a) (* 2 b b) (* d d)) 8))
(check-sat-using qfnra-nlsat)
