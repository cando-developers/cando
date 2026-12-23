(in-package #:topology)

(defun fragment-context-residues (context assembler focus-monomer)
  "Map declaration nodes to instantiated atresidues, following context plugs.
Training-only caps do not participate in fragment references."
  (let ((result (make-hash-table :test #'eq)))
    (labels ((walk (node monomer)
               (when (gethash node result) (error "Repeated fragment context node ~s" node))
               (setf (gethash node result) (assembler-atresidue assembler monomer))
               (dolist (edge (training-context-connections context))
                 (when (eq node (training-context-connection-source edge))
                   (walk (training-context-connection-target edge)
                         (monomer-on-other-side monomer (training-context-connection-plug edge)))))))
      (walk (training-context-focus context) focus-monomer))
    result))

(defgeneric internal-fragment-joint-dependencies (joint)
  (:documentation "Return joints whose external coordinates/frame are needed to build JOINT.
Specialize for additional joint types; never silently infer special-joint references."))

(defmethod internal-fragment-joint-dependencies ((joint kin:joint))
  (error "Unsupported internal-fragment joint type ~s for ~s" (type-of joint) (kin:joint/name joint)))

(defmethod internal-fragment-joint-dependencies ((joint kin:jump-joint))
  ;; The existing orientation transform supplies the root frame.
  nil)

(defmethod internal-fragment-joint-dependencies ((joint kin:bonded-joint))
  (let ((ancestor joint) (result nil))
    (dotimes (i 3)
      (unless (kin:joint/parent-bound-p ancestor)
        (error "Joint ~s is missing internal-coordinate reference ~d" (kin:joint/name joint) (1+ i)))
      (setf ancestor (kin:joint/parent ancestor))
      (when (typep ancestor '(or kin:anchored-bonded-joint kin:stub-joint))
        (error "Cached anchor frames are not yet supported by the internal fragment builder"))
      (push ancestor result))
    (nreverse result)))

(defmethod internal-fragment-joint-dependencies ((joint kin:anchored-bonded-joint))
  (error "Anchored bonded joint ~s needs a cached-frame dependency implementation" (kin:joint/name joint)))

(defmethod internal-fragment-joint-dependencies ((joint kin:complex-bonded-joint))
  (unless (kin:joint/parent-bound-p joint)
    (error "Complex joint ~s has no parent" (kin:joint/name joint)))
  (let ((parent (kin:joint/parent joint))
        (first-p (kin:input-stub-joint1bound-p joint))
        (second-p (kin:input-stub-joint2bound-p joint)))
    ;; Match ComplexBondedJoint_O::getInputStub, including root seed cases.
    (cond
      ((and first-p second-p)
       (list parent (kin:input-stub-joint1 joint) (kin:input-stub-joint2 joint)))
      ((typep parent 'kin:jump-joint) (list parent))
      ((and first-p (not second-p) (typep (kin:input-stub-joint1 joint) 'kin:jump-joint))
       (list parent (kin:input-stub-joint1 joint)))
      (t (error "Incomplete input frame for complex joint ~s" (kin:joint/name joint))))))

(defun order-internal-fragment-joints (selected)
  "Order selected joints by their real dependencies; never add unselected joints.
Position indexes give a deterministic tie-break independent of selector order."
  (let* ((joints (sort (remove-duplicates (coerce selected 'list) :test #'eq)
                       #'< :key #'kin:joint/position-index-x3))
         (members (make-hash-table :test #'eq))
         (states (make-hash-table :test #'eq))
         (indexes (make-hash-table))
         (result nil))
    (dolist (joint joints)
      (let ((index (kin:joint/position-index-x3 joint)))
        (when (gethash index indexes) (error "Distinct fragment joints share coordinate index ~d" index))
        (setf (gethash index indexes) joint (gethash joint members) t)))
    (labels ((visit (joint)
               (case (gethash joint states)
                 (:done (return-from visit))
                 (:visiting (error "Cycle in fragment joint dependencies at ~s" (kin:joint/name joint))))
               (setf (gethash joint states) :visiting)
               (dolist (ref (internal-fragment-joint-dependencies joint))
                 (when (gethash ref members) (visit ref)))
               (setf (gethash joint states) :done)
               (push joint result)))
      (dolist (joint joints) (visit joint)))
    (coerce (nreverse result) 'vector)))

(defun resolve-internal-fragment-joints (context node-residues)
  "Resolve explicit :ATOM selectors using a declaration-node -> atresidue map.
Without :FRAGMENT, select all focus joints. Ring selectors require the later
chemical resolver; reject them here rather than return an incomplete subset."
  (let ((fragment (training-context-fragment context)))
    (labels ((residue-for (node)
               (or (gethash node node-residues)
                   (error "No assembled residue for context ~s node ~s"
                          (training-context-name context) (training-context-node-label node)))))
      (when (and fragment (not (eq :internal (fragment-coordinate-system fragment))))
        (error "Context ~s is not an internal-coordinate fragment" (training-context-name context)))
      (order-internal-fragment-joints
       (if (null fragment)
           (joints (residue-for (training-context-focus context)))
           (loop for selector in (fragment-build-selectors fragment)
                 append
                 (progn
                   (unless (eq :atom (fragment-build-selector-kind selector))
                     (error "Ring selection requires the chemical fragment resolver"))
                   (loop for ref in (fragment-build-selector-references selector)
                         collect (joint-with-name (residue-for (fragment-atom-reference-node ref))
                                                  (fragment-atom-reference-atom-name ref))))))))))

(defun check-fragment-joint-position (joint coords)
  (let ((index (kin:joint/position-index-x3 joint)))
    (unless (and (<= 0 index) (<= (+ index 3) (length coords)))
      (error "Coordinate array does not contain joint ~s" (kin:joint/name joint)))
    (dotimes (axis 3)
      (let ((value (aref coords (+ index axis))))
        (unless (and (realp value) (<= (- most-positive-double-float) value most-positive-double-float))
          (error "Non-finite coordinates for reference/built joint ~s" (kin:joint/name joint)))))))

(defun build-internal-fragment-joints (selected internals coords &key available-joints)
  "Build only SELECTED joints using already-populated assembler INTERNALS.
AVAILABLE-JOINTS is an EQ hash table identifying already-built reference joints;
finite/zero coordinates alone do not establish availability. Return COORDS and
a new availability table. Neither coordinates nor the caller's table changes on
failure. No recursive updates or global external adjustments are performed."
  (when (and available-joints (not (eq (hash-table-test available-joints) 'eq)))
    (error "AVAILABLE-JOINTS must be an EQ hash table"))
  (let ((ordered (order-internal-fragment-joints selected))
        (ready (make-hash-table :test #'eq))
        (members (make-hash-table :test #'eq)))
    (when available-joints
      (maphash (lambda (joint value) (when value (setf (gethash joint ready) t))) available-joints))
    (loop for joint across ordered
          do (when (gethash joint ready)
               (error "Fragment would overwrite already-built joint ~s" (kin:joint/name joint)))
             (setf (gethash joint members) t))
    ;; Reject missing external references before performing any build operations.
    (loop for joint across ordered
          do (dolist (ref (internal-fragment-joint-dependencies joint))
               (unless (gethash ref members)
                 (unless (gethash ref ready)
                   (error "Joint ~s requires unbuilt reference ~s" (kin:joint/name joint) (kin:joint/name ref)))
                 (check-fragment-joint-position ref coords))))
    (let ((working (copy-seq coords)))
      (loop for joint across ordered
            for index = (kin:joint/position-index-x3 joint)
            do (unless (and (<= 0 index) (<= (+ index 3) (length working))
                            (<= (+ index 3) (length internals)))
                 (error "Coordinate/internal array too small for joint ~s" (kin:joint/name joint)))
               (dolist (ref (internal-fragment-joint-dependencies joint))
                 (unless (gethash ref ready) (error "Unbuilt dependency ~s" (kin:joint/name ref)))
                 (check-fragment-joint-position ref working))
               (kin:joint/update-xyz-coord joint internals working)
               (check-fragment-joint-position joint working)
               (setf (gethash joint ready) t))
      ;; Copy back only owned coordinates, even if a future joint implementation
      ;; unexpectedly writes elsewhere in the scratch vector.
      (loop for joint across ordered for index = (kin:joint/position-index-x3 joint)
            do (dotimes (axis 3) (setf (aref coords (+ index axis)) (aref working (+ index axis))))))
    (values coords ready)))

(defun build-internal-context-fragment (context assembler focus-monomer internals coords &key available-joints)
  "Resolve an internal context fragment in ASSEMBLER and build its selected joints."
  (build-internal-fragment-joints
   (resolve-internal-fragment-joints context (fragment-context-residues context assembler focus-monomer))
   internals coords :available-joints available-joints))

(defun deferred-adjustment-branch-joints (adjustment)
  "All target descendants must follow their adjusted root, e.g. SAR's methyl Hs."
  (let ((seen (make-hash-table :test #'eq)) (result nil))
    (labels ((walk (joint)
               (when (gethash joint seen) (error "Overlapping or cyclic deferred branches"))
               (setf (gethash joint seen) t)
               (push joint result)
               (dolist (child (kin:joint/joint-children joint)) (walk child))))
      (dolist (target (adjustment-target-joints adjustment)) (walk target)))
    (coerce (nreverse result) 'vector)))

(defun split-deferred-adjustment-joints (selected adjustments)
  "Return early and deferred subsets. SELECTED must contain complete target branches.
Reject an early joint that needs a deferred joint as a build reference."
  (let ((late (make-hash-table :test #'eq)))
    (dolist (adjustment adjustments)
      (loop for joint across (deferred-adjustment-branch-joints adjustment)
            do (unless (find joint selected :test #'eq) (error "Incomplete deferred branch at ~s" (kin:joint/name joint)))
               (when (gethash joint late) (error "Overlapping deferred adjustment ownership"))
               (setf (gethash joint late) t)))
    (let ((early (remove-if (lambda (joint) (gethash joint late)) (coerce selected 'vector))))
      (loop for joint across early
            do (dolist (reference (internal-fragment-joint-dependencies joint))
                 (when (gethash reference late) (error "Early joint ~s depends on deferred joint ~s"
                                                     (kin:joint/name joint) (kin:joint/name reference)))))
      (values early (remove-if-not (lambda (joint) (gethash joint late)) (coerce selected 'vector))))))

(defun build-deferred-adjustment-branches (assembler adjustments internals coords &key available-joints)
  "Adjust targets from built reference geometry, then build each target and descendants.
INTERNALS already holds rotamer values. Targets and descendants must be unbuilt.
Return COORDS and a new EQ availability table. Both arrays are unchanged on error.
This is the late pass for the fragment path, not a replacement for legacy updates."
  (unless (and (hash-table-p available-joints) (eq 'eq (hash-table-test available-joints)))
    (error "Deferred adjustments require an EQ availability table"))
  (let ((ready (make-hash-table :test #'eq)) (owned (make-hash-table))
        (working-internals (copy-seq internals)) (working-coords (copy-seq coords))
        (pending (mapcar (lambda (adjustment) (cons adjustment (deferred-adjustment-branch-joints adjustment))) adjustments)))
    (maphash (lambda (joint value)
               (when value (setf (gethash joint ready) t
                                (gethash (kin:joint/position-index-x3 joint) owned) :built))) available-joints)
    (dolist (entry pending)
      (loop for joint across (cdr entry) for index = (kin:joint/position-index-x3 joint)
            do (when (gethash index owned) (error "Deferred target is already built or multiply owned"))
               (unless (and (<= 0 index) (<= (+ index 3) (length coords)) (<= (+ index 3) (length internals)))
                 (error "Deferred joint index outside coordinate arrays"))
               (setf (gethash index owned) t)))
    (labels ((references (entry)
               (remove-duplicates
                (append (adjustment-reference-joints (car entry))
                        (loop for joint across (cdr entry)
                              append (remove-if (lambda (ref) (find ref (cdr entry) :test #'eq))
                                                (internal-fragment-joint-dependencies joint)))) :test #'eq)))
      (loop while pending
            for entry = (find-if (lambda (entry) (every (lambda (ref) (gethash ref ready)) (references entry))) pending)
            do (unless entry (error "Deferred adjustments have missing or cyclic reference dependencies"))
               (dolist (ref (references entry)) (check-fragment-joint-position ref working-coords))
               (let* ((adjustment (car entry)) (targets (adjustment-target-joints adjustment))
                      (before (copy-seq working-internals)) (before-coords (copy-seq working-coords))
                      (allowed (make-hash-table)))
                 (dolist (target targets)
                   (check-fragment-joint-position target working-internals)
                   (loop for i from (kin:joint/position-index-x3 target) repeat 3 do (setf (gethash i allowed) t)))
                 (internal-adjust-from-externals adjustment assembler working-internals working-coords)
                 (unless (equalp before-coords working-coords) (error "Internal adjustment changed supplied externals"))
                 (loop for a across before for b across working-internals for i from 0
                       unless (or (gethash i allowed) (eql a b)) do (error "Adjustment wrote unrelated internals"))
                 (dolist (target targets) (check-fragment-joint-position target working-internals))
                 (setf ready (nth-value 1 (build-internal-fragment-joints (cdr entry) working-internals working-coords
                                                                         :available-joints ready))))
               (setf pending (remove entry pending :test #'eq))))
    (replace internals working-internals)
    (replace coords working-coords)
    (values coords ready)))
