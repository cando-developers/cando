(defpackage #:topology-fragment-joint-tests
  (:use #:cl)
  (:export #:run-tests))
(in-package #:topology-fragment-joint-tests)

(defun make-fixture (&key methyl)
  "Real C++ joints: a PRO-style root seed and a PRE4-style branched subset.
No force field, trained rotamers, or database files are required."
  (let* ((molecule (chem:make-molecule :test))
         (aggregate (chem:make-aggregate))
         (table (chem:make-atom-table))
         (names (list '(:HG1 :CG :HG2 :UNSELECTED)
                      (if methyl '(:CGC :OG :CM :HM1 :HM2 :HM3) '(:CGC :OG :CG :NG :UNSELECTED))))
         (residues (loop for local in names for ri from 0
                         collect (let ((residue (chem:make-residue (if (zerop ri) :seed :pre4))))
                                   (dolist (name local)
                                     (chem:add-atom residue (chem:make-atom name :C)))
                                   (chem:add-matter molecule residue)
                                   residue))))
    (chem:add-molecule aggregate molecule)
    (chem:construct-from-molecule table molecule nil nil (make-hash-table :test #'eq))
    (let* ((seed (coerce (loop for name in (first names) for i from 0
                               collect (cond ((zerop i) (kin:make-jump-joint (list 0 0 i) name table))
                                             ((< i 3) (kin:make-complex-bonded-joint (list 0 0 i) name table))
                                             (t (kin:make-bonded-joint (list 0 0 i) name table)))) 'vector))
           (tail (coerce (loop for name in (second names) for i from 0
                               collect (kin:make-bonded-joint (list 0 1 i) name table)) 'vector))
           (monomers (list (make-instance 'topology:monomer :monomers '(:linker))
                           (make-instance 'topology:monomer :monomers '(:pre4))))
           (positions (make-hash-table :test #'eq))
           (assembler (make-instance 'topology::assembler-base :aggregate aggregate
                        :monomer-positions positions
                        :ataggregate
                        (make-instance 'topology:ataggregate :atmolecules
                          (vector (make-instance 'topology::atmolecule :atresidues
                                    (vector (make-instance 'topology::atresidue :residue (first residues) :joints seed)
                                            (make-instance 'topology::atresidue :residue (second residues) :joints tail)))))))
           (internals (topology:make-internals-for-assembler assembler)))
      (loop for monomer in monomers for ri from 0
            do (setf (gethash monomer positions)
                     (make-instance 'topology::monomer-position :molecule-index 0 :residue-index ri)))
      (topology::register-coupling-with-monomers
       (make-instance 'topology:directional-coupling
         :source-monomer (first monomers) :source-plug-name :+amide
         :target-monomer (second monomers) :target-plug-name :-amide))
      (kin:joint/add-child (aref seed 0) (aref seed 1))
      (kin:joint/add-child (aref seed 1) (aref seed 2))
      (kin:set-input-stub-joint1 (aref seed 2) (aref seed 0))
      (kin:joint/add-child (aref seed 2) (aref seed 3))
      (kin:joint/add-child (aref seed 2) (aref tail 0))
      (kin:joint/add-child (aref tail 0) (aref tail 1))
      (kin:joint/add-child (aref tail 0) (aref tail 2))
      (kin:joint/add-child (aref tail 2) (aref tail 3))
      (if methyl
          (progn (kin:joint/add-child (aref tail 2) (aref tail 4))
                 (kin:joint/add-child (aref tail 2) (aref tail 5)))
          (kin:joint/add-child (aref tail 3) (aref tail 4)))
      (loop for joint across (concatenate 'vector seed tail)
            for i = (kin:joint/position-index-x3 joint)
            do (setf (aref internals i) 1.4d0
                     (aref internals (+ i 1)) 1.8d0
                     (aref internals (+ i 2)) 0.6d0))
      ;; Root-seed construction needs no three-point frame.
      (let ((i (kin:joint/position-index-x3 (aref seed 1))))
        (setf (aref internals (+ i 1)) 0d0 (aref internals (+ i 2)) 0d0))
      (let ((i (kin:joint/position-index-x3 (aref seed 2))))
        (setf (aref internals (+ i 2)) 0d0))
      (values assembler seed tail internals (first monomers) (second monomers)))))

(defun equal-position (joint actual expected)
  (loop for i from (kin:joint/position-index-x3 joint) repeat 3
        do (assert (< (abs (- (aref actual i) (aref expected i))) 1d-6))))

(defun expect-error (thunk)
  (assert (handler-case (progn (funcall thunk) nil) (error () t))))

(defun run-tests ()
  (multiple-value-bind (assembler seed tail internals seed-monomer tail-monomer) (make-fixture)
    (let* ((expected (topology:make-coordinates-for-assembler assembler))
           (coords (topology:make-coordinates-for-assembler assembler))
           (seed-context (topology:parse-training-context
                          '(topology:training-context :name "PRO subset" :context ((pro :as current))
                            :fragment (:coordinate-system :internal
                                       :build ((:atom (current :HG2 :HG1 :CG)))))))
           (tail-context (topology:parse-training-context
                          '(topology:training-context :name "PRE4 subset"
                            :context ((pre4 :as current) :-amide (linker :as preceding))
                            :fragment (:coordinate-system :internal
                                       :build ((:atom (current :NG :OG :CG :CGC))))))))
      (kin:joint/update-xyz-coords (aref seed 0) internals expected)
      (fill coords 73d0)
      (multiple-value-bind (result ready)
          (topology:build-internal-context-fragment seed-context assembler seed-monomer internals coords)
        (assert (eq coords result))
        (assert (= 3 (hash-table-count ready)))
        (loop for joint across (subseq seed 0 3) do (equal-position joint coords expected))
        (assert (loop for i from 9 below (length coords) always (= 73d0 (aref coords i))))
        (let* ((map (topology:fragment-context-residues tail-context assembler tail-monomer))
               (ordered (topology:resolve-internal-fragment-joints tail-context map))
               (before (copy-seq coords)))
          (assert (equal '(:CGC :OG :CG :NG) (map 'list #'kin:joint/name ordered)))
          ;; Missing references must not be inferred from finite coordinates.
          (expect-error (lambda () (topology:build-internal-fragment-joints ordered internals coords)))
          (assert (equalp before coords))
          (multiple-value-bind (built extended)
              (topology:build-internal-fragment-joints (reverse ordered) internals coords :available-joints ready)
            (assert (eq built coords))
            (assert (= 3 (hash-table-count ready)))
            (assert (= 7 (hash-table-count extended)))
            (loop for joint across ordered do (equal-position joint coords expected))
            (loop for joint across seed do (equal-position joint coords before))
            (equal-position (aref tail 4) coords before)
            (expect-error (lambda () (topology:build-internal-fragment-joints ordered internals coords
                                      :available-joints extended))))
          ;; A full-default context still selects every joint of its focus residue.
          (let* ((default (topology:parse-training-context
                           '(topology:training-context :name "default" :context (pre4))))
                 (default-map (topology:fragment-context-residues default assembler tail-monomer)))
            (assert (= 5 (length (topology:resolve-internal-fragment-joints default default-map)))))
          ;; Selection errors must not silently produce an incomplete fragment.
          (dolist (selector '((:atom :MISSING) (:ring :CGC)))
            (let* ((bad (topology:parse-training-context
                         `(topology:training-context :name "bad" :context ((pre4 :as current))
                           :fragment (:coordinate-system :internal :build (,selector)))))
                   (bad-map (topology:fragment-context-residues bad assembler tail-monomer)))
              (expect-error (lambda () (topology:resolve-internal-fragment-joints bad bad-map)))))
          ;; Failure after an earlier selected joint was computed is transactional.
          (let ((snapshot (copy-seq coords)))
            ;; A too-short internal vector fails when a later joint is reached.
            (expect-error (lambda () (topology:build-internal-fragment-joints ordered
                                      (subseq internals 0 (+ 3 (kin:joint/position-index-x3 (aref tail 0))))
                                      coords :available-joints ready)))
            (assert (equalp snapshot coords)))))
      ;; Complex-joint explicit references, not just parent chains, determine order.
      (kin:set-input-stub-joint1 (aref seed 1) (aref seed 2))
      (kin:set-input-stub-joint2 (aref seed 1) (aref seed 0))
      (expect-error (lambda () (topology:order-internal-fragment-joints (subseq seed 0 3))))))
  (format t "Internal fragment joint tests passed.~%")
  t)
