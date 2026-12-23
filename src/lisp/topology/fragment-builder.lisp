(in-package #:topology)

(defstruct fragment-build-step
  "Transient resolved input. Packed coordinate-values follow JOINTS order.
CARTESIAN is a resolved-cartesian-fragment, or NIL for internal coordinates."
  name joints coordinate-values cartesian)

(defun make-context-fragment-build-step (context assembler focus-monomer coordinate-values &key foldamer)
  (let* ((declaration (training-context-fragment context))
         (cartesian (when (and declaration (eq :cartesian (fragment-coordinate-system declaration)))
                      (resolve-cartesian-context-fragment context assembler focus-monomer :foldamer foldamer)))
         (joints (if cartesian (resolved-cartesian-fragment-joints cartesian)
                     (resolve-internal-fragment-joints context
                       (fragment-context-residues context assembler focus-monomer)))))
    (make-fragment-build-step :name (training-context-name context) :joints joints
                              :coordinate-values coordinate-values :cartesian cartesian)))

(defun update-fragment-externals (assembler steps internals coords &key adjustments available-joints)
  "Build supplied fragments by dependency, then run initialized new-style ADJUSTMENTS.
Internal inputs load all triples but defer adjusted targets and descendants.
Cartesian inputs are placed rigidly, then measured into internals; adjusted atoms
are finalized only in the late pass. No whole-tree reconstruction is performed.
Return COORDS and a new EQ readiness table. Both caller arrays and the caller's
readiness table remain unchanged on failure. This explicit-plan API does not
perform database lookup, legacy adjustment discovery, or ligand transforms."
  (unless (= (length internals) (length coords)) (error "Internal/external array lengths differ"))
  (when (and available-joints
             (not (and (hash-table-p available-joints) (eq 'eq (hash-table-test available-joints)))))
    (error "Expected EQ availability table"))
  (let* ((steps (coerce steps 'list))
         (all (apply #'concatenate 'vector (mapcar #'fragment-build-step-joints steps)))
         (working-internals (copy-seq internals)) (working-coords (copy-seq coords))
         (ready (make-hash-table :test #'eq)) (placed (make-hash-table :test #'eq))
         (indices (make-hash-table)) (late (make-hash-table :test #'eq)))
    (when available-joints
      (maphash (lambda (joint value)
                 (when value
                   (check-fragment-joint-position joint coords)
                   (setf (gethash joint ready) t (gethash joint placed) t
                         (gethash (kin:joint/position-index-x3 joint) indices) :existing))) available-joints))
    ;; Ownership and value validation precede all geometry operations.
    (loop for joint across all for index = (kin:joint/position-index-x3 joint)
          do (when (gethash index indices) (error "Overlapping fragment ownership at ~s" (kin:joint/name joint)))
             (unless (and (<= 0 index) (<= (+ index 3) (length coords))) (error "Invalid fragment coordinate index"))
             (setf (gethash index indices) joint))
    (multiple-value-bind (early deferred) (split-deferred-adjustment-joints all adjustments)
      (declare (ignore early))
      (loop for joint across deferred do (setf (gethash joint late) t)))
    (dolist (step steps)
      (let ((joints (fragment-build-step-joints step)) (values (fragment-build-step-coordinate-values step))
            (cartesian (fragment-build-step-cartesian step)))
        (unless (and (plusp (length joints)) (= (length values) (* 3 (length joints))))
          (error "Invalid coordinate count for fragment ~s" (fragment-build-step-name step)))
        (loop for value across values
              unless (and (realp value) (<= (- most-positive-double-float) value most-positive-double-float))
                do (error "Non-finite fragment value"))
        (if cartesian
            (progn
              (unless (equalp joints (resolved-cartesian-fragment-joints cartesian))
                (error "Cartesian fragment joint order mismatch"))
              (loop for anchor across (resolved-cartesian-fragment-anchors cartesian)
                    when (gethash anchor late) do (error "A deferred atom cannot anchor a backbone fragment")))
            (loop for joint across joints for n from 0 for index = (kin:joint/position-index-x3 joint)
                  do (dotimes (axis 3) (setf (aref working-internals (+ index axis)) (aref values (+ (* 3 n) axis))))))))
    (labels ((early-joints (step)
               (remove-if (lambda (joint) (gethash joint late)) (fragment-build-step-joints step)))
             (references (step)
               (if (fragment-build-step-cartesian step)
                   (coerce (resolved-cartesian-fragment-anchors (fragment-build-step-cartesian step)) 'list)
                   (let ((selected (early-joints step)))
                     (loop for joint across selected
                           append (remove-if (lambda (ref) (find ref selected :test #'eq))
                                             (internal-fragment-joint-dependencies joint)))))))
      (let ((pending (copy-list steps)))
        (loop while pending
              for step = (find-if (lambda (step) (every (lambda (ref) (gethash ref ready)) (references step))) pending)
              do (unless step (error "Fragment plan has missing or cyclic references"))
                 (let ((cartesian (fragment-build-step-cartesian step)))
                   (if cartesian
                       (progn
                         (place-cartesian-fragment cartesian (fragment-build-step-coordinate-values step)
                                                   working-coords :available-joints ready)
                         (loop for joint across (fragment-build-step-joints step)
                               do (setf (gethash joint placed) t)
                                  (unless (gethash joint late) (setf (gethash joint ready) t))))
                       (progn
                         (setf ready (nth-value 1 (build-internal-fragment-joints (early-joints step) working-internals
                                                                                working-coords :available-joints ready)))
                         (loop for joint across (early-joints step) do (setf (gethash joint placed) t)))))
                 (setf pending (remove step pending :test #'eq)))))
    ;; Cartesian ring closure references may lie in another fragment: measure
    ;; only after all early geometry is present. Do not rebuild the placed rings.
    (dolist (step steps)
      (when (fragment-build-step-cartesian step)
        (loop for joint across (fragment-build-step-joints step)
              do (dolist (ref (internal-fragment-joint-dependencies joint))
                   (unless (gethash ref placed) (error "Cartesian internal extraction needs an unbuilt reference"))
                   (check-fragment-joint-position ref working-coords))
                 (kin:update-internal-coord joint working-internals working-coords)
                 (check-fragment-joint-position joint working-internals))))
    (setf ready (nth-value 1 (build-deferred-adjustment-branches assembler adjustments working-internals working-coords
                                                               :available-joints ready)))
    (replace internals working-internals)
    (replace coords working-coords)
    (values coords ready)))
