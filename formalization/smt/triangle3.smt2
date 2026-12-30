(set-logic QF_NRA)
; configuration-theory.md, section 2: three unit vectors in the plane have sum of pair products >= -3/2.
; The first vector is (1, 0) without loss of generality.
(define-fun x1 () Real 1)
(define-fun y1 () Real 0)
(declare-const x2 Real)
(declare-const y2 Real)
(assert (= (+ (* x2 x2) (* y2 y2)) 1))
(declare-const x3 Real)
(declare-const y3 Real)
(assert (= (+ (* x3 x3) (* y3 y3)) 1))
(check-sat-using qfnra-nlsat)
(assert (< (+ (+ (* x1 x2) (* y1 y2)) (+ (* x1 x3) (* y1 y3)) (+ (* x2 x3) (* y2 y3))) (- (/ 3 2))))
(check-sat-using qfnra-nlsat)
