(set-logic QF_NRA)
; configuration-theory.md, section 3: 4 / s^3 - 8 / (1 + s)^3 > 0 on 0 < s <= 1, that is (1 + s)^3 > 2 s^3.
(declare-const s Real)
(assert (and (> s 0) (<= s 1)))
(check-sat-using qfnra-nlsat)
(assert (<= (* (+ 1 s) (+ 1 s) (+ 1 s)) (* 2 s s s)))
(check-sat-using qfnra-nlsat)
