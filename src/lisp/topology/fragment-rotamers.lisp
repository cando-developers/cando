(in-package #:topology)

(defgeneric make-fragment-shape-cache (foldamer catalogue assembler focus-monomer coords))
(defgeneric fragment-binning-policy (foldamer))
(defgeneric fragment-cache-dihedral-joints (foldamer context assembler focus-monomer))

(defclass trained-fragment-rotamer (rotamer)
  ((trainer-index :initarg :trainer-index :initform nil :reader trainer-index)
   (energy :initarg :energy :initform nil :reader energy)
   (shape-cache :initarg :shape-cache :initform nil :reader fragment-shape-cache
                :documentation "Fragment-only cache with ordered context-relative component identities and binning policy. Never a legacy monomer cache.")))
(defclass internal-fragment-rotamer (trained-fragment-rotamer) ())
(defclass cartesian-fragment-rotamer (trained-fragment-rotamer) ())
(defclass fragment-rotamers (rotamers)
  ((training-context :initarg :training-context :reader fragment-training-context)
   (coordinate-system :initarg :coordinate-system :reader fragment-catalogue-coordinate-system)
   (atom-identities :initarg :atom-identities :reader fragment-atom-identities)
   (anchor-identities :initarg :anchor-identities :reader fragment-anchor-identities))
  (:documentation "Independent fragment catalogue; indexes need not match legacy rotamers.
Identity is (context-plug-path atom-name), never an assembled atom index."))

(defun resolve-fragment-catalogue-layout (context assembler focus-monomer)
  "Return a resolved step, built identities, and ordered anchor identities."
  (let* ((step (make-context-fragment-build-step context assembler focus-monomer #()))
         (residues (fragment-context-residues context assembler focus-monomer))
         (identities (make-hash-table :test #'eq)))
    (labels ((walk (node path)
               (loop for joint across (joints (gethash node residues))
                     do (when (gethash joint identities) (error "Ambiguous context-relative joint identity"))
                        (setf (gethash joint identities) (list path (kin:joint/name joint))))
               (dolist (edge (training-context-connections context))
                 (when (eq node (training-context-connection-source edge))
                   (walk (training-context-connection-target edge)
                         (append path (list (training-context-connection-plug edge))))))))
      (walk (training-context-focus context) nil))
    (flet ((key-for (joint) (or (gethash joint identities) (error "Joint has no context-relative identity"))))
      (values step (map 'vector #'key-for (fragment-build-step-joints step))
              (when (fragment-build-step-cartesian step)
                (map 'vector #'key-for (resolved-cartesian-fragment-anchors (fragment-build-step-cartesian step))))))))

(defun make-fragment-rotamer-catalogue (context monomer-context assembler focus-monomer)
  (check-type monomer-context symbol)
  (multiple-value-bind (step identities anchors) (resolve-fragment-catalogue-layout context assembler focus-monomer)
    (make-instance 'fragment-rotamers :monomer-context monomer-context
                   ;; Do not serialize a foldamer training-space subclass and its live graphs.
                   :training-context (make-instance 'training-context
                                       :name (training-context-name context) :focus (training-context-focus context)
                                       :nodes (training-context-nodes context) :connections (training-context-connections context)
                                       :caps (training-context-caps context) :fragment (training-context-fragment context)
                                       :shape-kind-properties (training-context-shape-kind-properties context)
                                       :expression (training-context-expression context))
                   :coordinate-system (if (fragment-build-step-cartesian step) :cartesian :internal)
                   :atom-identities identities :anchor-identities anchors)))

(defun fragment-layout-permutation (catalogue identities anchors)
  "Map resolved atom order to catalogue order, rejecting changed ownership/anchors."
  (let ((stored (fragment-atom-identities catalogue)) (seen (make-hash-table :test #'equal)))
    (unless (and (= (length stored) (length identities))
                 (equalp anchors (fragment-anchor-identities catalogue)))
      (error "Fragment ownership or anchors changed for ~s" (monomer-context catalogue)))
    (map 'vector (lambda (identity)
                   (when (gethash identity seen) (error "Duplicate fragment atom identity"))
                   (setf (gethash identity seen) t)
                   (or (position identity stored :test #'equal)
                       (error "Unknown fragment atom identity ~s" identity))) identities)))

(defun capture-fragment-conformation (catalogue assembler focus-monomer internals coords
                                     &key (free-energy 1.0s0) (probability 1.0s0) energy trainer-index foldamer)
  "Capture without mutating the catalogue. Returned geometry is an independent copy."
  (multiple-value-bind (step identities anchors)
      (resolve-fragment-catalogue-layout (fragment-training-context catalogue) assembler focus-monomer)
    (let* ((permutation (fragment-layout-permutation catalogue identities anchors))
           (cartesian (fragment-build-step-cartesian step))
           (values (make-array (* 3 (length identities)) :element-type 'double-float))
           (local (when cartesian (extract-cartesian-fragment-values cartesian coords))))
      (unless (eq (fragment-catalogue-coordinate-system catalogue) (if cartesian :cartesian :internal))
        (error "Fragment coordinate system changed"))
      (loop for joint across (fragment-build-step-joints step) for source-index from 0
            for destination-index across permutation
            do (unless cartesian (check-fragment-joint-position joint internals))
               (dotimes (axis 3)
                 (setf (aref values (+ (* 3 destination-index) axis))
                       (coerce (if cartesian (aref local (+ (* 3 source-index) axis))
                                   (aref internals (+ (kin:joint/position-index-x3 joint) axis))) 'double-float))))
      (make-instance (if cartesian 'cartesian-fragment-rotamer 'internal-fragment-rotamer)
                     :coordinate-values values :free-energy free-energy :probability probability
                     :shape-cache (when foldamer (make-fragment-shape-cache foldamer catalogue assembler focus-monomer coords))
                     :energy energy :trainer-index trainer-index))))

(defun record-fragment-conformation (catalogue assembler focus-monomer internals coords &rest options)
  "Append a copied conformation; return its independent fragment catalogue index."
  (vector-push-extend (apply #'capture-fragment-conformation catalogue assembler focus-monomer internals coords options)
                      (rotamer-vector catalogue)))

(defun attach-training-fragment-conformation (legacy definition assembler focus-monomer internals coords &key foldamer)
  "Call only after acceptance, before appending LEGACY. Capture failure leaves LEGACY unchanged.
The empty DEFINITION catalogue and captured record are shared as immutable data by legacy copies."
  (unless (eq (monomer-context legacy) (monomer-context definition)) (error "Training fragment context mismatch"))
  (let ((record (capture-fragment-conformation definition assembler focus-monomer internals coords
                  :energy (energy legacy) :trainer-index (trainer-index legacy) :foldamer foldamer
                  :free-energy (free-energy legacy) :probability (probability legacy))))
    (setf (captured-fragment-definition legacy) definition
          (captured-fragment-conformation legacy) record))
  legacy)

(defun fragment-catalogue-from-training-fragments (context records &key probabilities)
  "Gather paired captures in selected legacy order. All-legacy input returns NIL.
Mixed captured/uncaptured input is an error; no silently incomplete catalogue."
  (let ((captured (remove-if-not #'captured-fragment-conformation records)))
    (unless captured (return-from fragment-catalogue-from-training-fragments nil))
    (unless (= (length captured) (length records)) (error "Mixed old and fragment-aware training records for ~s" context))
    (when (and probabilities (/= (length probabilities) (length records))) (error "Probability count mismatch"))
    (let* ((first-definition (captured-fragment-definition (first records)))
           (result (make-instance 'fragment-rotamers :monomer-context context
                     :training-context (fragment-training-context first-definition)
                     :coordinate-system (fragment-catalogue-coordinate-system first-definition)
                     :atom-identities (copy-seq (fragment-atom-identities first-definition))
                     :anchor-identities (copy-seq (fragment-anchor-identities first-definition)))))
      (loop for legacy in records for i from 0
            for definition = (captured-fragment-definition legacy)
            for record = (captured-fragment-conformation legacy)
            do (unless (equal (getf (fragment-shape-cache record) :policy)
                              (getf (fragment-shape-cache (captured-fragment-conformation (first records))) :policy))
                 (error "Cannot gather fragment caches with different binning policies"))
            do (unless (and (eq context (monomer-context legacy)) (eq context (monomer-context definition))
                            (eq (fragment-catalogue-coordinate-system result) (fragment-catalogue-coordinate-system definition))
                            (equal (training-context-expression (fragment-training-context result))
                                   (training-context-expression (fragment-training-context definition))))
                 (error "Incompatible fragment definition while gathering ~s" context))
               (let* ((permutation (fragment-layout-permutation definition (fragment-atom-identities result)
                                                                (fragment-anchor-identities result)))
                      (source (coordinate-values record)) (values (make-array (* 3 (length permutation)) :element-type 'double-float)))
                 (unless (= (length source) (length values)) (error "Captured fragment value count mismatch"))
                 (loop for source-index across permutation for destination-index from 0
                       do (dotimes (axis 3)
                            (setf (aref values (+ (* 3 destination-index) axis)) (aref source (+ (* 3 source-index) axis)))))
                 (vector-push-extend
                  (make-instance (class-of record) :coordinate-values values :energy (energy record)
                    :shape-cache (copy-tree (fragment-shape-cache record))
                    :trainer-index (trainer-index record) :free-energy (free-energy legacy)
                    :probability (if probabilities (elt probabilities i) (probability legacy)))
                  (rotamer-vector result))))
      result)))

(defun lookup-fragment-rotamers (database monomer-context)
  (or (gethash monomer-context (context-to-fragment-rotamers database))
      (error "No fragment catalogue for ~s" monomer-context)))

(defun selected-fragment-build-step (catalogue index assembler focus-monomer)
  (let ((rotamers (rotamer-vector catalogue)))
    (unless (and (integerp index) (<= 0 index) (< index (length rotamers)))
      (error "Invalid fragment rotamer index ~s for ~s" index (monomer-context catalogue)))
    (multiple-value-bind (step identities anchors)
        (resolve-fragment-catalogue-layout (fragment-training-context catalogue) assembler focus-monomer)
      (let* ((permutation (fragment-layout-permutation catalogue identities anchors))
             (cartesian (fragment-build-step-cartesian step))
             (rotamer (aref rotamers index))
             (source (coordinate-values rotamer))
             (values (make-array (* 3 (length identities)) :element-type 'double-float)))
        (unless (and (eq (fragment-catalogue-coordinate-system catalogue) (if cartesian :cartesian :internal))
                     (typep rotamer (if cartesian 'cartesian-fragment-rotamer 'internal-fragment-rotamer))
                     (= (length source) (length values)))
          (error "Fragment rotamer representation mismatch"))
        (loop for source-index across permutation for destination-index from 0
              do (dotimes (axis 3)
                   (setf (aref values (+ (* 3 destination-index) axis)) (aref source (+ (* 3 source-index) axis)))))
        (setf (fragment-build-step-coordinate-values step) values)
        step))))

(defun update-selected-fragment-externals (assembler database selections internals coords
                                         &key adjustments available-joints)
  "SELECTIONS contains (focus-monomer context-symbol fragment-index) triples.
Selection indexes belong to the new catalogue, never implicitly to legacy shapes."
  (let ((steps
          (mapcar (lambda (selection)
                    (destructuring-bind (monomer context index) selection
                      (selected-fragment-build-step (lookup-fragment-rotamers database context) index assembler monomer)))
                  selections)))
    (update-fragment-externals assembler steps internals coords
                              :adjustments adjustments :available-joints available-joints)))
