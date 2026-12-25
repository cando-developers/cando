(in-package #:clasp-tests)

;; Compare the same compiled SMARTS/VF2 path used by SMIRNOFF with RDKit.
;; Each row contains the molecular graph and the expected ordered mapped atoms.
;; Running Cando tests requires no Python installation.
(defun check-smarts-ring-case (name elements bonds queries shift)
  (let* ((mol (chem:make-molecule :rings))
         (res (chem:make-residue :rings))
         (atoms (make-array (length elements))))
    (chem:add-matter mol res)
    ;; Rotate insertion order independently of the RDKit atom indices.
    (loop for j below (length elements)
          for i = (mod (+ j shift) (length elements))
          for atom = (chem:make-atom (intern (format nil "A~d" i) :keyword)
                                     (nth i elements))
          do (chem:add-atom res atom)
             (setf (aref atoms i) atom))
    (loop for (i j order) in (if (oddp shift) (reverse bonds) bonds)
          do (chem:bond-to (aref atoms i) (aref atoms j) order))
    (chem:with-perception (mol :smirnoff)
      (let ((graph (chem:make-molecule-graph-from-molecule mol))
            (chem:*smirks-kekulized-bond-matching* t))
        (loop for (smarts expected) in queries
              for query = (chem:make-chem-info-graph (chem:compile-smarts smarts))
              for hits = (chem:boost-graph-vf2 query graph)
              ;; The fixture uses consecutive map numbers starting at one.
              for actual = (loop for hit in hits
                                 collect (loop for tag from 1 to (count #\: smarts)
                                               collect (position (aref hit tag) atoms)))
              unless (null (set-exclusive-or actual expected :test #'equal))
                do (error "~a ~a RDKit expected ~s, Cando got ~s"
                          name smarts expected actual))))
    (length queries)))

(defun check-smarts-rings ()
  (with-open-file (stream #.(merge-pathnames "data/smarts-rings.sexp"
                                            (or *compile-file-truename* *load-truename*)))
    (let ((*read-eval* nil))
      (loop for (name elements bonds . queries) in (read stream)
            sum (loop for shift below (length elements)
                      sum (check-smarts-ring-case name elements bonds queries shift))))))

(test smarts-rings-rdkit (check-smarts-rings) (944))
