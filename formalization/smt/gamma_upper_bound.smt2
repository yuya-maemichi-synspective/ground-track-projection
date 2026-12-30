(set-logic QF_NRA)
; configuration-theory.md, section 6: the bound written out in the proof for the upper zero.
; Premises on h0, h2, q = 2 pi s - 2 s^2 - 4 and r = -4 s / pi + 8 s^3 / (3 pi); conclusion Gamma = -24 h0^2 + 22 h0 + h2 q + r > 21984/10000.
(declare-const h0 Real)
(declare-const h2 Real)
(declare-const q Real)
(declare-const r Real)
(assert (and (> h0 (/ 45 100)) (< h0 (/ 47 100)) (> h2 0) (< h2 (/ 1 10)) (> q (- 4)) (> r (- 2))))
(check-sat-using qfnra-nlsat)
(assert (<= (+ (- (* 24 h0 h0)) (* 22 h0) (* h2 q) r) (/ 21984 10000)))
(check-sat-using qfnra-nlsat)
