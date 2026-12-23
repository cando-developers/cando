(defpackage #:topology-fragment-builder-tests (:use #:cl) (:export #:run-tests))
(in-package #:topology-fragment-builder-tests)

(defun packed-values (joints values)
  (coerce (loop for joint across joints for i = (kin:joint/position-index-x3 joint)
                append (loop for k below 3 collect (aref values (+ i k)))) 'vector))

(defun expect-error (thunk)
  (assert (handler-case (progn (funcall thunk) nil) (error () t))))

(defun near-arrays (a b)
  (loop for x across a for y across b do (assert (< (abs (- x y)) 1d-8))))

(defun run-tests ()
  (multiple-value-bind (assembler seed tail source-internals seed-monomer tail-monomer)
      (topology-fragment-joint-tests::make-fixture :methyl t)
    (declare (ignore seed-monomer tail-monomer))
    (let* ((source (topology:make-coordinates-for-assembler assembler))
           (cart-joints (subseq tail 0 2))
           (late-joints (subseq tail 2))
           (cartesian (topology::make-resolved-cartesian-fragment :joints cart-joints :anchors (subseq seed 0 3)))
           (adjustment (make-instance 'topology::planar-adjustment :joint (aref tail 2)
                         :specification '(:planar :references (:HG2 :OG)))))
      (setf (topology::reference-joints adjustment) (list (aref seed 2) (aref tail 1)))
      (kin:joint/update-xyz-coords (aref seed 0) source-internals source)
      (let* ((seed-step (topology:make-fragment-build-step :name :seed :joints seed
                          :coordinate-values (packed-values seed source-internals)))
             (cart-step (topology:make-fragment-build-step :name :cartesian :joints cart-joints :cartesian cartesian
                          :coordinate-values (topology:extract-cartesian-fragment-values cartesian source)))
             (late-step (topology:make-fragment-build-step :name :methyl :joints late-joints
                          :coordinate-values (packed-values late-joints source-internals)))
             (steps (list late-step cart-step seed-step)) ; deliberately reverse dependency order
             (internals (topology:make-internals-for-assembler assembler))
             (coords (topology:make-coordinates-for-assembler assembler))
             (available (make-hash-table :test #'eq)))
        (fill coords 73d0)
        (multiple-value-bind (result ready)
            (topology:update-fragment-externals assembler steps internals coords
                                                :adjustments (list adjustment) :available-joints available)
          (assert (eq result coords))
          (assert (= 10 (hash-table-count ready)))
          (assert (zerop (hash-table-count available))))
        ;; Neither root geometry nor the rigidly placed fragment changes in the late pass.
        (loop for joint across (concatenate 'vector seed cart-joints)
              do (topology-fragment-joint-tests::equal-position joint coords source))
        ;; Compare with the explicit early-build / supplied-geometry-adjust / late-build sequence.
        (let ((expected (copy-seq source)) (expected-internals (copy-seq source-internals)))
          (topology:internal-adjust-from-externals adjustment assembler expected-internals expected)
          (kin:joint/update-xyz-coords (aref tail 2) expected-internals expected)
          (near-arrays expected coords)
          (near-arrays expected-internals internals))
        ;; Reordering steps must not change the result.
        (let ((again (copy-seq source)) (again-internals (copy-seq source-internals)))
          (topology:update-fragment-externals assembler (reverse steps) again-internals again :adjustments (list adjustment))
          (near-arrays again coords))
        ;; Cartesian-owned adjusted atoms also get measured before the late pass.
        (let* ((all-cart (topology::make-resolved-cartesian-fragment :joints tail :anchors (subseq seed 0 3)))
               (all-cart-step (topology:make-fragment-build-step :name :whole-tail :joints tail :cartesian all-cart
                                :coordinate-values (topology:extract-cartesian-fragment-values all-cart source)))
               (again (copy-seq source)) (again-internals (copy-seq source-internals)))
          (topology:update-fragment-externals assembler (list all-cart-step seed-step) again-internals again
                                              :adjustments (list adjustment))
          (near-arrays again coords))
        ;; Missing early producer and duplicate ownership are rejected without writes.
        (dolist (bad (list (list cart-step late-step) (append steps (list seed-step))))
          (let ((before (copy-seq coords)) (before-internals (copy-seq internals)))
            (expect-error (lambda () (topology:update-fragment-externals assembler bad internals coords :adjustments (list adjustment))))
            (assert (equalp before coords)) (assert (equalp before-internals internals))))
        ;; Failure in the late adjustment rolls back earlier fragment construction too.
        (let ((before (copy-seq coords)) (before-internals (copy-seq internals))
              (bad-values (copy-seq (topology:fragment-build-step-coordinate-values late-step))))
          (setf (aref bad-values 0) -1d0)
          (let ((bad-step (topology:make-fragment-build-step :name :bad-methyl :joints late-joints :coordinate-values bad-values)))
            (expect-error (lambda () (topology:update-fragment-externals assembler (list seed-step cart-step bad-step)
                                                                       internals coords :adjustments (list adjustment)))))
          (assert (equalp before coords)) (assert (equalp before-internals internals))))))
  (format t "Mixed fragment builder tests passed.~%")
  t)
