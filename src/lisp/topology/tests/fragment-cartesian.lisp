(defpackage #:topology-fragment-cartesian-tests (:use #:cl) (:export #:run-tests))
(in-package #:topology-fragment-cartesian-tests)

(defun make-fixture ()
  "A fused 5/6-ring system crossing residues, plus a terminal sidechain CM."
  (let* ((molecule (chem:make-molecule :test)) (aggregate (chem:make-aggregate))
         (table (chem:make-atom-table))
         (names '((:CG :P :CB :D :E :HG1 :HG2 :H) (:NG :CGC :F :G :OG) (:CM)))
         (atoms (make-hash-table :test #'eq))
         (residues (loop for group in names for i from 0
                         collect (let ((residue (chem:make-residue (nth i '(:previous :current :side)))))
                                   (dolist (name group)
                                     (let ((atom (chem:make-atom name (cond ((member name '(:HG1 :HG2 :H)) :H)
                                                                         ((eq name :OG) :O) ((eq name :NG) :N) (t :C)))))
                                       (setf (gethash name atoms) atom)
                                       (chem:add-atom residue atom)))
                                   (chem:add-matter molecule residue)
                                   residue))))
    (dolist (pair '((:CG :P) (:P :CB) (:CB :D) (:D :E) (:E :CG)
                    (:P :NG) (:NG :CGC) (:CGC :F) (:F :G) (:G :CG)
                    (:CG :HG1) (:E :HG2) (:CB :H) (:NG :CM)))
      (chem:bond-to (gethash (first pair) atoms) (gethash (second pair) atoms) :single-bond))
    (chem:bond-to (gethash :CGC atoms) (gethash :OG atoms) :double-bond)
    (chem:add-molecule aggregate molecule)
    (chem:construct-from-molecule table molecule nil nil (make-hash-table :test #'eq))
    (let* ((atresidues
             (coerce (loop for residue in residues for group in names for ri from 0
                           collect (make-instance 'topology::atresidue :residue residue
                                     :joints (coerce (loop for name in group for ai from 0
                                                          collect (kin:make-bonded-joint (list 0 ri ai) name table)) 'vector))) 'vector))
           (previous (make-instance 'topology:monomer :monomers '(:previous)))
           (current (make-instance 'topology:monomer :monomers '(:current)))
           (positions (make-hash-table :test #'eq))
           (assembler (make-instance 'topology::assembler-base :aggregate aggregate :monomer-positions positions
                        :ataggregate (make-instance 'topology:ataggregate
                                       :atmolecules (vector (make-instance 'topology::atmolecule :atresidues atresidues))))))
      (setf (gethash previous positions) (make-instance 'topology::monomer-position :molecule-index 0 :residue-index 0)
            (gethash current positions) (make-instance 'topology::monomer-position :molecule-index 0 :residue-index 1))
      (topology::register-coupling-with-monomers
       (make-instance 'topology:directional-coupling :source-monomer previous :source-plug-name :+dkp
                      :target-monomer current :target-plug-name :-dkp))
      (values assembler current atresidues))))

(defun context-for (&optional (selectors '((:ring :CGC) (:ring (preceding :CB)))))
  (topology:parse-training-context
   `(topology:training-context :name "fused" :context ((current :as current) :-dkp (previous :as preceding))
     :fragment (:coordinate-system :external
                :anchors (:origin (preceding :CG) :x (preceding :HG1) :xy (preceding :HG2))
                :build ,selectors))))

(defun expect-error (thunk)
  (assert (handler-case (progn (funcall thunk) nil) (error () t))))

(defun set-position (joint coords xyz)
  (loop for value in xyz for i from (kin:joint/position-index-x3 joint)
        do (setf (aref coords i) (coerce value 'double-float))))

(defun run-tests ()
  (multiple-value-bind (assembler current atresidues) (make-fixture)
    (let* ((context (context-for))
           (fragment (topology:resolve-cartesian-context-fragment context assembler current))
           (joints (topology:resolved-cartesian-fragment-joints fragment))
           (anchors (topology:resolved-cartesian-fragment-anchors fragment))
           (source (topology:make-coordinates-for-assembler assembler))
           (destination (topology:make-coordinates-for-assembler assembler))
           (ready (make-hash-table :test #'eq)))
      ;; Exact membership, including H/OG but excluding anchors and foreign CM.
      (assert (equal '(:CGC :F :G :NG :OG :CB :D :E :H :P) (map 'list #'kin:joint/name joints)))
      (assert (= 2 (length (topology:resolved-cartesian-fragment-rings fragment))))
      ;; Explicit atoms do not trigger terminal expansion.
      (let ((explicit (topology:resolve-cartesian-context-fragment
                       (context-for '((:atom :CGC))) assembler current)))
        (assert (equal '(:CGC) (map 'list #'kin:joint/name (topology:resolved-cartesian-fragment-joints explicit)))))
      ;; Overlapping selectors form a set; they do not duplicate coordinates.
      (let ((duplicate (topology:resolve-cartesian-context-fragment
                        (context-for '((:ring :CGC) (:ring (preceding :CB)) (:atom :CGC))) assembler current)))
        (assert (equalp joints (topology:resolved-cartesian-fragment-joints duplicate))))
      (expect-error
       (lambda ()
         (topology:resolve-cartesian-context-fragment
          (topology:parse-training-context
           '(topology:training-context :name "shared orientation atom"
             :context ((current :as current) :-dkp (previous :as preceding))
             :fragment (:coordinate-system :external
                        :anchors (:origin (preceding :CG) :x (preceding :P) :xy (preceding :HG2))
                        :build ((:ring :CGC))))) assembler current)))
      (let ((reversed (topology:resolve-cartesian-context-fragment
                       (context-for '((:ring (preceding :CB)) (:ring :CGC))) assembler current)))
        (assert (equalp joints (topology:resolved-cartesian-fragment-joints reversed))))
      (dolist (selectors '(((:ring (preceding :CG))) ((:ring :MISSING)) ((:ring (preceding :H)))))
        (expect-error (lambda () (topology:resolve-cartesian-context-fragment (context-for selectors) assembler current))))
      ;; A partial context cannot silently import unnamed ring atoms.
      (expect-error
       (lambda ()
         (topology:resolve-cartesian-context-fragment
          (topology:parse-training-context
           '(topology:training-context :name "missing neighbor" :context ((current :as current))
             :fragment (:coordinate-system :external :anchors (:origin :F :x :G :xy :NG)
                        :build ((:ring :CGC))))) assembler current)))
      (loop for joint across joints for i from 1
            do (set-position joint source (list (* .3d0 i) (sin i) (cos i))))
      (loop for anchor across anchors for xyz in '((0 0 0) (1 0 0) (0 1 0))
            do (set-position anchor source xyz) (setf (gethash anchor ready) t))
      (fill destination 73d0)
      ;; Rotate 90 degrees about Z, translate, and change anchor triangle dimensions.
      (loop for anchor across anchors for xyz in '((10 20 30) (10 22 30) (7 21 30))
            do (set-position anchor destination xyz))
      (let ((values (topology:extract-cartesian-fragment-values fragment source))
            (before (copy-seq destination)))
        (expect-error (lambda () (topology:place-cartesian-fragment fragment values destination
                                  :available-joints (make-hash-table :test #'eq))))
        (assert (equalp before destination))
        (setf (gethash (aref joints 0) ready) t)
        (expect-error (lambda () (topology:place-cartesian-fragment fragment values destination :available-joints ready)))
        (assert (equalp before destination))
        (remhash (aref joints 0) ready)
        (multiple-value-bind (result extended)
            (topology:place-cartesian-fragment fragment values destination :available-joints ready)
          (assert (eq result destination))
          (assert (= 3 (hash-table-count ready)))
          (assert (= 13 (hash-table-count extended)))
          (loop for joint across joints for i = (kin:joint/position-index-x3 joint)
                do (assert (< (abs (- (aref destination i) (- 10d0 (aref source (+ i 1))))) 1d-9))
                   (assert (< (abs (- (aref destination (+ i 1)) (+ 20d0 (aref source i)))) 1d-9))
                   (assert (< (abs (- (aref destination (+ i 2)) (+ 30d0 (aref source (+ i 2))))) 1d-9)))
          (loop for atres across atresidues
                do (loop for joint across (topology::joints atres)
                         unless (find joint joints :test #'eq)
                           do (loop for i from (kin:joint/position-index-x3 joint) repeat 3
                                    do (assert (= (aref before i) (aref destination i))))))
          (let ((roundtrip (topology:extract-cartesian-fragment-values fragment destination)))
            (loop for a across values for b across roundtrip do (assert (< (abs (- a b)) 1d-9))))
          ;; Pairwise distances of built atoms and the shared ring origin are preserved.
          (let ((ring-joints (concatenate 'vector joints (subseq anchors 0 1))))
            (loop for a across ring-joints do
              (loop for b across ring-joints
                    for ia = (kin:joint/position-index-x3 a) for ib = (kin:joint/position-index-x3 b)
                    do (assert (< (abs (- (loop for k below 3 sum (expt (- (aref source (+ ia k)) (aref source (+ ib k))) 2))
                                         (loop for k below 3 sum (expt (- (aref destination (+ ia k)) (aref destination (+ ib k))) 2)))) 1d-8)))))
          (expect-error (lambda () (topology:place-cartesian-fragment fragment values destination :available-joints extended))))
        (let ((snapshot (copy-seq destination)))
          (expect-error (lambda () (topology:place-cartesian-fragment fragment (subseq values 0 3) destination :available-joints ready)))
          (assert (equalp snapshot destination)))
        (dolist (bad-point '((10 20 30) (10 24 30) (10.000000001d0 24 30)))
          (set-position (aref anchors 2) destination bad-point)
          (let ((snapshot (copy-seq destination)))
            (expect-error (lambda () (topology:place-cartesian-fragment fragment values destination :available-joints ready)))
            (assert (equalp snapshot destination)))))))
  (format t "Cartesian fragment tests passed.~%")
  t)
