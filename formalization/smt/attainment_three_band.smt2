(set-logic QF_NRA)
; mercator-limit.md, section 5, lemma on the second derivatives of the finite sum with three band points: the
; constants 80 and 1200.  ip = 1 / pi with 3.14 < pi < 3.15; t1, t2 the bounds of |dT/ds| and |d2T/ds2| of section 4;
; b the bound of |T|; f_3 = sum of three |T - t_j| / 4, less T / 4, less ln cosh T, with 0 <= ln cosh T <= 1/2.
(declare-const ip Real)
(declare-const t1 Real)
(declare-const t2 Real)
(declare-const b Real)
(assert (and (> ip (/ 20 63)) (< ip (/ 50 157)) (>= t1 0) (<= t1 (/ 5 2)) (<= t2 10) (<= b (/ 103 100))))
(define-fun h20 () Real (+ (/ 1 1) (/ 1 2) (/ 1 3) (/ 1 4) (/ 1 5) (/ 1 6) (/ 1 7) (/ 1 8) (/ 1 9) (/ 1 10) (/ 1 11) (/ 1 12) (/ 1 13) (/ 1 14) (/ 1 15) (/ 1 16) (/ 1 17) (/ 1 18) (/ 1 19) (/ 1 20)))
(define-fun f1 () Real (+ (* (/ 3 4) 2 t1) (/ t1 4) t1))
(define-fun f2 () Real (+ (* (/ 3 4) 2 t2) (/ t2 4) (* t1 t1) t2))
(check-sat-using qfnra-nlsat)
(assert (or
  (>= h20 (/ 36 10))
  (>= (+ 25 (* (+ 8 (* 2 ip)) (/ 36 10))) 57)
  (> (+ 57 18) 80)
  (>= (+ (* (/ 3 4) 2 b) (/ b 4)) 2)
  (>= (+ (/ b 4) (/ 1 2)) 2)
  (>= f1 7)
  (>= f2 34)
  (not (= (+ (* 2 49) (* 8 34)) 370))
  (> (+ 760 370) 1200)))
(check-sat-using qfnra-nlsat)
