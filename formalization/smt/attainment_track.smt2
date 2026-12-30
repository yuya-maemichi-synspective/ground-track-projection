(set-logic QF_NRA)
; mercator-limit.md, section 4, lemma on the second derivatives of the finite sum: the bounds on T = artanh(s sin U)
; and its derivatives for 18/25 <= s <= 77/100.  g = sin U, c = cos U, u = 1 - s^2, r = sqrt(u), den = 1 - s^2 g^2.
; dT/dU = s c / den, d2T/dU2 = s g (2 s^2 - 1 - s^2 g^2) / den^2, dT/ds = g / den, d2T/ds2 = 2 s g^3 / den^2.
(declare-const s Real)
(declare-const g Real)
(declare-const c Real)
(declare-const r Real)
(assert (and (>= s (/ 18 25)) (<= s (/ 77 100)) (= (+ (* g g) (* c c)) 1) (> r 0) (= (* r r) (- 1 (* s s)))))
(define-fun u () Real (- 1 (* s s)))
(define-fun den () Real (- 1 (* s s g g)))
(check-sat-using qfnra-nlsat)
(assert (or
  ; |dT/dU| <= 1 / (2 r), and 1 / (2 r) < 1
  (> (* 2 s r (abs c)) den)
  (<= (* 2 r) 1)
  ; |d2T/dU2| <= s / u + 2 s^3 / u^2 < 8
  (> (* (abs (* s g (- (* 2 s s) 1 (* s s g g)))) u u) (* (+ (* s u) (* 2 s s s)) den den))
  (>= (+ (* s u) (* 2 s s s)) (* 8 u u))
  ; |dT/ds| <= 1 / u < 5/2
  (> (* (abs g) u) den)
  (>= 2 (* 5 u))
  ; |d2T/ds2| <= 2 s / u^2 < 10
  (> (* (abs (* 2 s g g g)) u u) (* 2 s den den))
  (>= (* 2 s) (* 10 u u))
  ; Lipschitz constants in T: cosh(2 beta) / s = (1 + s^2) / (u s) < 6,
  ; 2 (3 sinh^2 cosh^2 + sinh^4)(beta) / s^2 = 2 (3 + s^2) / u^2 < 100, with sinh(beta) = s / r, cosh(beta) = 1 / r
  (>= (+ 1 (* s s)) (* 6 u s))
  (>= (* 2 (+ 3 (* s s))) (* 100 u u))))
(check-sat-using qfnra-nlsat)
