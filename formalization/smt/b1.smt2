; B_1 = -4 r u - (3/4) r m v^2 + (1/8) (1 + m^2) u v
(set-logic QF_NRA)
; u = sin(omega), v = cos(omega), m = 2 omega / pi, r = 1 / pi, for 0 < omega < pi/2
(declare-const u Real)
(declare-const v Real)
(declare-const m Real)
(declare-const r Real)
(assert (> u 0))
(assert (> v 0))
(assert (< u 1))
(assert (< v 1))
; 3 < pi < 22/7
(assert (> r (/ 7 22)))
(assert (< r (/ 1 3)))
; sin(omega) <= omega, and sin is concave on [0, pi/2]
(assert (>= m (* 2 r u)))
(assert (<= m u))
(define-fun B () Real (+ (- (* 4 r u)) (- (* (/ 3 4) r m v v)) (* (/ 1 8) (+ 1 (* m m)) u v)))
(push)
(check-sat-using qfnra-nlsat)
(assert (>= B 0))
(check-sat-using qfnra-nlsat)
(pop)
