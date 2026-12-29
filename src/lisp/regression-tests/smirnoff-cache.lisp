#+tests(in-package #:clasp-tests)

;;;; Regression: cached-smirnoff-force-field HIT energy == MISS energy
;;;;
;;;; Parameterize the SAME molecule twice through one cached-smirnoff-force-field:
;;;;   PASS 1 - cache empty -> signature uncovered -> MISS: delegates to real
;;;;            SMIRNOFF and harvests bonded + nonbond params into the cache.
;;;;   PASS 2 - same cache instance, signature now covered -> HIT: applies bonded
;;;;            terms + memoized vdw typing purely from the cache.
;;;; The total energy and every per-component energy must match to tolerance.
;;;;
;;;; The dihedral component holds BOTH proper and improper terms (split by each
;;;; term's PROPER flag), so a per-component total would hide a proper/improper
;;;; divergence in the other.  We therefore also split the dihedral energy into
;;;; proper vs improper by hand-summing the terms (impropers exercise the new
;;;; map-impropers apply path in commit-bonded-from-cache).  Both passes are
;;;; summed the identical way, so the MISS-vs-HIT comparison is valid regardless
;;;; of any kernel-formula subtlety - only self-consistency between passes matters.
;;;;
;;;; To PROVE pass 2 is a real HIT (and not a second miss that would also match),
;;;; we assert the coverage predicate is true after pass 1.  That predicate is the
;;;; exact condition define-for-molecule-using-force-field branches on, so coverage
;;;; guarantees pass 2 takes the HIT branch.  (We can't null out the wrapped real
;;;; SMIRNOFF to force it: the HIT path still needs it for the nonbond merge, whose
;;;; force-fields-as-list delegates to that slot.)

;; Keep this deliberately small test force field out of the process-wide
;; :SMIRNOFF registry.  Later regressions require the canonical OpenFF data.
(defparameter *cc-force-fields*
  (let ((leap.core:*force-fields* (make-hash-table)))
    ;; Preserve the empty aggregate-level :DEFAULT force field installed by
    ;; LEaP in a fresh image; the molecule itself uses :SMIRNOFF-CACHE-TEST.
    (leap.core:add-force-field-or-modification
     (chem:force-field/make)
     :force-field-name :default
     :combined-force-field-class-name 'chem:combined-force-field)
    (leap:load-smirnoff-params
     (probe-file "sys:extensions;cando;src;lisp;regression-tests;data;force-field.offxml"))
    leap.core:*force-fields*))
(core:set-simd-width 1)

;; a molecule with residues; give every atom a synthetic
;; :given-atom-type = (atom-name . constitution-context).  Using the residue name
;; as the context means all atoms in a residue share one context, which is exactly
;; what molecule-signature keys on.
(defparameter *cc-agg*
  (cando:load-mol2 "sys:extensions;cando;src;lisp;regression-tests;data;hexapeptide-smirnoff.mol2"))
(defparameter *cc-mol* (cando:mol *cc-agg* 0))

(chem:map-residues
 nil
 (lambda (residue)
   (let ((context (chem:get-name residue)))
     (chem:map-atoms
      nil
      (lambda (atom)
        (chem:set-property atom :given-atom-type (cons (chem:get-name atom) context)))
      residue)))
 *cc-mol*)

;; wrap real :smirnoff in a cached FF, register it, point the molecule at it
(defparameter *cc-ff*
  (let ((leap.core:*force-fields* *cc-force-fields*))
    (make-instance 'smirnoff:cached-smirnoff-force-field
                   :smirnoff (chem:find-force-field :smirnoff)
                   :smirnoff-name :smirnoff)))
(let ((leap.core:*force-fields* *cc-force-fields*))
  (leap.core:add-combined-force-field *cc-ff* :smirnoff-cache-test))
(chem:setf-force-field-name *cc-mol* :smirnoff-cache-test)

;; Hand-sum the dihedral component's terms, bucketed by the PROPER flag.
;; Per-term kernel energy is  v * (1 + cos(n*phi - phase))  (_Dihedral_termCode.cc).
;; Returns (values proper-energy improper-energy).
(defun dihedral-bucket-energies (ef pos)
  (let ((proper 0.0) (improper 0.0)
        (dih (chem:energy-function/get-dihedral-component ef)))
    (when dih
      (chem:walk-dihedral-terms
       dih
       (lambda (index a1 a2 a3 a4 i3x1 i3x2 i3x3 i3x4 v n phase proper-p)
         (declare (ignore index a1 a2 a3 a4))
         (let* ((phi (geom:calculate-dihedral (geom:vec-array pos i3x1)
                                              (geom:vec-array pos i3x2)
                                              (geom:vec-array pos i3x3)
                                              (geom:vec-array pos i3x4)))
                (e   (* v (+ 1.0 (cos (- (* n phi) phase))))))
           (if proper-p (incf proper e) (incf improper e))))))
    (values proper improper)))

#+tests
(test-true smirnoff-improper-divisors
  (and (= 3 (smirnoff::improper-divisor "auto" 1))
       (= 5 (smirnoff::improper-divisor nil 5))
       (< (abs (- 2d0 (smirnoff::improper-divisor "2.0" 3))) 1d-14)))

(defun cc-check-improper-trefoils (ef)
  ;; The fixture has one Fourier component per site and k in {1, 1.1, 10.5}.
  ;; Check both passes independently so a shared ordering bug cannot cancel.
  (let ((neighbors (make-hash-table :test #'eq))
        (terms (make-hash-table :test #'equal)))
    (chem:map-bonds nil (lambda (a b order bond)
                          (declare (ignore order bond))
                          (push b (gethash a neighbors))
                          (push a (gethash b neighbors)))
                    *cc-mol*)
    (chem:walk-dihedral-terms
     (chem:energy-function/get-dihedral-component ef)
     (lambda (index x a b c ix ia ib ic v n phase proper)
       (declare (ignore ix ia ib ic phase))
       (unless proper
         ;; All fixture impropers are 180 degrees. A round-trip through a
         ;; single-float phase would introduce a spurious sine near 9e-8.
         (multiple-value-bind (cosine sine)
             (chem:safe-amber-energy-dihedral-term
              (chem:energy-function/get-dihedral-component ef) index)
           (assert (and (< (abs (+ cosine 1d0)) 1d-12)
                        (< (abs sine) 1d-12))))
         (assert (subsetp (list a b c) (gethash x neighbors)))
         (assert (= n 2))
         (assert (some (lambda (k) (< (abs (- (* 3 v) k)) 1d-6))
                       '(1d0 1.1d0 10.5d0)))
         (let ((key (list x a b c)))
           (assert (null (gethash key terms)))
           (setf (gethash key terms) v)))))
    (assert (plusp (hash-table-count terms)))
    (maphash (lambda (key v)
               (destructuring-bind (x a b c) key
                 (assert (= v (gethash (list x b c a) terms)))
                 (assert (null (gethash (list x a c b) terms)))))
             terms)))

;; Parameterize + evaluate.  Returns four values:
;;   total-energy, component-ht (class-name -> energy), proper-dih, improper-dih
(defun cc-energy ()
  (let ((leap.core:*force-fields* *cc-force-fields*))
    (let* ((ef  (chem:make-energy-function :matter *cc-agg*))
           (pos (chem:make-nvector (chem:get-nvector-size ef)))
           (ht  (make-hash-table)))
      (cc-check-improper-trefoils ef)
      (chem:load-coordinates-into-vector ef pos)
      (let ((total (chem:evaluate-energy ef pos)))
        (loop for comp in (chem:all-components ef)
              for e = (chem:energy-component-evaluate-energy ef comp pos)
              do (setf (gethash (class-name (class-of comp)) ht) e))
        (multiple-value-bind (proper improper) (dihedral-bucket-energies ef pos)
          (values total ht proper improper))))))

;; --- PASS 1: MISS + harvest ---
(multiple-value-bind (total ht proper improper) (cc-energy)
  (defparameter *energy-miss* total)
  (defparameter *components-miss* ht)
  (defparameter *proper-miss* proper)
  (defparameter *improper-miss* improper))

;; the molecule is now covered -> pass 2 is guaranteed to take the HIT branch
(defparameter *covers-after-miss*
  (and (smirnoff::bonded-cache-covers-molecule-p *cc-mol* (smirnoff::cache *cc-ff*)) t))

;; --- PASS 2: HIT (cache only) ---
(multiple-value-bind (total ht proper improper) (cc-energy)
  (defparameter *energy-hit* total)
  (defparameter *components-hit* ht)
  (defparameter *proper-hit* proper)
  (defparameter *improper-hit* improper))

(defparameter *cc-delta* (abs (- *energy-miss* *energy-hit*)))
(format t "cache MISS energy = ~f~%cache HIT  energy = ~f~%total delta = ~g~%"
        *energy-miss* *energy-hit* *cc-delta*)

;; --- per-component MISS-vs-HIT breakdown ------------------------------------
;; Union of component class-names seen in either pass; a term that appears in one
;; pass but not the other (missing/extra) is itself a failure via the |diff| test.
(defparameter *cc-component-names*
  (let ((names '()))
    (maphash (lambda (k v) (declare (ignore v)) (pushnew k names)) *components-miss*)
    (maphash (lambda (k v) (declare (ignore v)) (pushnew k names)) *components-hit*)
    names))

(defparameter *cc-worst-component-delta* 0.0)
(dolist (name *cc-component-names*)
  (let* ((em (gethash name *components-miss* 0.0))
         (eh (gethash name *components-hit* 0.0))
         (d  (abs (- em eh))))
    (setf *cc-worst-component-delta* (max *cc-worst-component-delta* d))
    (format t "~30s  miss=~14,6f  hit=~14,6f  |diff|=~g~%" name em eh d)))

;; --- proper vs improper dihedral split --------------------------------------
(defparameter *proper-delta*   (abs (- *proper-miss*   *proper-hit*)))
(defparameter *improper-delta* (abs (- *improper-miss* *improper-hit*)))
(format t "dihedral PROPER    miss=~14,6f  hit=~14,6f  |diff|=~g~%"
        *proper-miss* *proper-hit* *proper-delta*)
(format t "dihedral IMPROPER  miss=~14,6f  hit=~14,6f  |diff|=~g~%"
        *improper-miss* *improper-hit* *improper-delta*)
;; self-consistency: the two buckets should sum to the dihedral component total
;; (informational - loose tol absorbs the kernel's linear-dihedral guard/clamping)
(let ((split-vs-comp
        (abs (- (+ *proper-miss* *improper-miss*)
                (gethash 'chem:energy-dihedral *components-miss* 0.0)))))
  (format t "dihedral split-vs-component (miss) |diff|=~g~%" split-vs-comp))

;; --- assertions -------------------------------------------------------------
;; pass 1 really harvested (0 signatures -> at least 1), proving it missed
;; ...and the molecule is now covered, so pass 2 provably takes the HIT branch
#+tests(test-true smirnoff-cache-covered-after-miss *covers-after-miss*)
;; the cache-only HIT reproduces the real-SMIRNOFF total energy
#+tests(test-true smirnoff-cache-hit-equals-miss (< *cc-delta* 1.0e-6))
;; ...and reproduces it component by component (localizes any divergence)
#+tests(test-true smirnoff-cache-hit-components (< *cc-worst-component-delta* 1.0e-6))
;; ...and the proper and improper dihedral buckets each match independently,
;; so an improper-only regression (the map-impropers apply path) can't hide
;; inside the combined dihedral component total
#+tests(test-true smirnoff-cache-hit-proper-dihedral   (< *proper-delta*   1.0e-6))
#+tests(test-true smirnoff-cache-hit-improper-dihedral (< *improper-delta* 1.0e-6))

;; The fixture includes proper torsions with phase pi. A single-precision
;; round trip changes their sine by about 8.7e-8 on cache hits.
#+tests
(test-true smirnoff-cache-proper-phase-precision
  (let* ((leap.core:*force-fields* *cc-force-fields*)
         (ef (chem:make-energy-function :matter *cc-agg*))
         (dih (chem:get-dihedral-component ef))
         (checked 0))
    (assert *covers-after-miss*)
    (chem:walk-dihedral-terms
     dih
     (lambda (index a b c d i j k l v n phase proper)
       (declare (ignore a b c d i j k l v n phase))
       (when proper
         (multiple-value-bind (cosine sine)
             (chem:safe-amber-energy-dihedral-term dih index)
           (when (< cosine -0.999999d0)
             (assert (< (abs sine) 1d-12))
             (incf checked))))))
    (plusp checked)))

;; Reproduce a worker that populates the cache before loading partial charges.
#+tests
(test-true smirnoff-cache-current-atom-charge
  (let* ((leap.core:*force-fields* *cc-force-fields*)
         (saved (smirnoff:cache *cc-ff*))
         (cache (make-instance 'smirnoff:parameter-cache)))
    (flet ((build-table ()
             (chem:atom-table (chem:make-energy-function :matter *cc-agg*))))
      (unwind-protect
           (progn
             (setf (smirnoff:cache *cc-ff*) cache)
             (let* ((atom (chem:elt-atom (build-table) 0))
                    (original (chem:get-charge atom))
                    (key (smirnoff::atom-cache-key atom))
                    (entry (gethash key (smirnoff:nonbond-table cache))))
               (assert entry)
               (unwind-protect
                    (progn
                      ;; Force a miss while retaining every nonbond entry.
                      (clrhash (smirnoff:bond-table cache))
                      (assert (not (smirnoff::bonded-cache-covers-molecule-p *cc-mol* cache)))
                      (chem:set-charge atom -0.625d0)
                      (assert (= -0.625d0 (chem:elt-charge (build-table) 0)))
                      (assert (eq entry (gethash key (smirnoff:nonbond-table cache))))
                      ;; A subsequent hit must pick up another change.
                      (assert (smirnoff::bonded-cache-covers-molecule-p *cc-mol* cache))
                      (chem:set-charge atom 0.375d0)
                      (let ((table (build-table)))
                        (and (eq atom (chem:elt-atom table 0))
                             (= 0.375d0 (chem:get-charge atom) (chem:elt-charge table 0)))))
                 (chem:set-charge atom original))))
        (setf (smirnoff:cache *cc-ff*) saved)))))

#+tests
(test-true smirnoff-cache-rejects-vdw-conflict
  (let* ((cache (make-instance 'smirnoff:parameter-cache))
         (table (smirnoff:nonbond-table cache))
         (key (cons :NG :example)))
    (flet ((install (type)
             (smirnoff::install-parameter-cache-entry
              cache :nonbond table key
              (make-instance 'smirnoff:nonbond-parameters :vdw-type type) nil)))
      (install :type-a)
      (and (handler-case (progn (install :type-b) nil)
             (simple-error (e)
               (search "Conflicting SMIRNOFF parameters" (princ-to-string e))))
           (eq :type-a (smirnoff:vdw-type (gethash key table)))))))


;; The test force field omits some acetylene bond/torsion parameters.
;; Exercise angle harvest and replay directly, independent of bond coverage.
#+tests
(test-true smirnoff-cache-linear-bends
  (let* ((leap.core:*force-fields* *cc-force-fields*)
         (agg (cando:load-mol2 "sys:extensions;cando;src;lisp;regression-tests;data;acetylene.mol2"))
         (mol (cando:mol agg 0))
         (cache (make-instance 'smirnoff:parameter-cache)))
    (chem:setf-force-field-name mol :smirnoff)
    (chem:do-atoms (a mol)
      (chem:set-property a :given-atom-type (cons (chem:get-name a) :acetylene)))
    (let* ((real (handler-bind ((chem:parameterization-error
                                 (lambda (c)
                                   (let ((r (find-restart 'chem:skip-missing-parameters c)))
                                     (when r (invoke-restart r))))))
                   (chem:make-energy-function :matter agg)))
           (replay (chem:make-energy-function :matter agg :keep-interaction-factory nil)))
      (smirnoff::harvest-into-cache real mol cache)
      (assert (= 2 (hash-table-count (smirnoff:angle-table cache))))
      (smirnoff::commit-bonded-from-cache
       replay mol cache (lambda (class) (eq class (find-class 'chem:energy-angle))) nil)
      (flet ((coefficients (ef)
               (let ((component (chem:find-component-or-nil ef 'chem::energy-linear-angle)))
                 (assert (= 2 (chem:number-of-terms component)))
                 (cdr (assoc :kt (chem:extract-vectors-as-alist component))))))
        (and (zerop (chem:number-of-terms (chem:get-angle-component replay)))
             (equalp (coefficients real) (coefficients replay)))))))
