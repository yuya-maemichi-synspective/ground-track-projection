(set-logic QF_NRA)
; occupancy-covariance-kernel.md, section 9: with p = Pr(|T| < d), w = tanh d and e = E[tanh|T|; |T| > d] >= (1 - p) w,
; the mixed derivative e - p w + p^2 is at least (p - w)^2 + w (1 - w) and is positive.
(declare-const p Real)
(declare-const w Real)
(declare-const e Real)
(assert (and (> w 0) (< w 1) (>= e (* (- 1 p) w))))
(check-sat-using qfnra-nlsat)
(assert (or (< (+ e (- (* p w)) (* p p)) (+ (* (- p w) (- p w)) (* w (- 1 w)))) (<= (+ e (- (* p w)) (* p p)) 0)))
(check-sat-using qfnra-nlsat)
