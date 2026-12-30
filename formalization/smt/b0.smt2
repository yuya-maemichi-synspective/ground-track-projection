; B_0 = -4 r u
(set-logic QF_NRA)
; u = sin(omega), r = 1 / pi, for 0 < omega < pi/2
(declare-const u Real)
(declare-const r Real)
(assert (> u 0))
; pi < 22/7
(assert (> r (/ 7 22)))
(define-fun B () Real (- (* 4 r u)))
(push)
(check-sat-using qfnra-nlsat)
(assert (>= B 0))
(check-sat-using qfnra-nlsat)
(pop)
