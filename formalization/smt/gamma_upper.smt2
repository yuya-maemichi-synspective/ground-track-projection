(set-logic QF_NRA)
; configuration-theory.md, section 6: sign of Gamma at a zero s of Lambda, where
;   Gamma = -24 h0^2 + 22 h0 + h2 (2 p s - 2 s^2 - 4) - 4 s / p + 8 s^3 / (3 p),  h0 = 1 / (p s),  h2 = h0 (1 / s^2 - 2),  p = pi.
; G3 = 3 p^2 s^3 Gamma is a polynomial, and 3 p^2 s^3 > 0.
(declare-const s Real)
(declare-const p Real)
(assert (> p (/ 314159 100000)))
(assert (< p (/ 314160 100000)))
(define-fun G3 () Real
  (+ (- (* 72 s)) (* 66 p s s) (* 3 p (- 1 (* 2 s s)) (- (* 2 p s) (* 2 s s) 4)) (- (* 12 p s s s s)) (* 8 p s s s s s s)))
(assert (> s (/ 69 100)))
(assert (< s (/ 70 100)))
(check-sat-using qfnra-nlsat)
(assert (<= G3 0))
(check-sat-using qfnra-nlsat)
