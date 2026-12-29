(defpackage #:topology-derivation-tests
  (:use #:cl)
  (:export #:run-tests))

(in-package #:topology-derivation-tests)

(defun atom-graph (topology)
  (loop for atom across (topology:constitution-atoms (topology:constitution topology))
        collect (list (topology:atom-name atom) (topology:element atom)
                      (topology:index atom)
                      (loop for bond in (topology:bonds atom)
                            collect (list (topology:to-atom-index bond)
                                          (topology:order bond))))))

(defun expect-error (function)
  (handler-case (progn (funcall function) nil)
    (error () t)))

(defun stereo-data (topology)
  (mapcar (lambda (configuration)
            (list (topology:atom-name configuration)
                  (topology::configuration configuration)))
          (topology::stereoconfigurations (topology:stereoisomer topology))))

(defun test-explicit-build-order ()
  (flet ((node (name element &rest properties)
           (make-instance 'topology::atom-node :name name :element element :property-list properties)))
    (let* ((h (node :HG2 :H)) (c (node :CB :C)) (input (list h c)))
      (assert (equal (list c h) (topology::order-children input)))
      (assert (equal input (list h c))))
    (let* ((h (node :HG2 :H :build-order 0))
           (c (node :CB :C :build-order 1)) (input (list c h)))
      (assert (equal (list h c) (topology::order-children input)))
      (assert (equal input (list c h)))
      (assert (expect-error (lambda () (topology::order-children (list h (node :CB :C))))))
      (assert (expect-error (lambda () (topology::order-children (list h (node :CB :C :build-order 0)))))))
    (dolist (bad '(nil 0.5 :first))
      (assert (expect-error (lambda () (topology::order-children (list (node :HG2 :H :build-order bad))))))))
  ;; Exercise the parser and template factory together, including CB.2HB shorthand.
  (let* ((graph (topology::parse-atom-graph
                 '(HG1 - CG (- (HG2 H :build-order 0)) - (CB.2HB C :build-order 1))))
         (root (topology::root-node graph)))
    (change-class root 'topology::ordered-atom-node :constitution-atom-index 0)
    (topology::recursively-order-children-atom-nodes root 0)
    (let* ((hg1 (topology::build-joint-template graph nil))
           (cg (first (topology::children hg1)))
           (hg2 (first (topology::children cg)))
           (cb (second (topology::children cg)))
           (stubs (topology::input-stub-joints hg2)))
      (assert (eq :HG2 (topology:atom-name hg2)))
      (assert (eq :CB (topology:atom-name cb)))
      (assert (= 2 (topology::constitution-atoms-index hg2)))
      (assert (eq cg (topology::parent hg2)))
      (assert (eq hg1 (aref stubs 0)))
      (assert (null (aref stubs 1)))))
  (format t "Explicit sibling build-order tests passed.~%"))

(defun test-monomer-context-atoms (top)
  (let* ((sa (first (chem:stereoisomer-atoms top)))
         (name (topology:atom-name sa))
         (original (topology:atom-charge sa))
         (had-lk-type (slot-boundp sa 'topology:lk-solvation-atom-type))
         (fallback (and had-lk-type (topology:lk-solvation-atom-type sa))))
    (labels ((context (type)
               (topology:make-monomer-context-atoms
                top (lambda (n) (when (eq n name) type))))
             (build (records)
               (topology::build-residue-for-monomer-name
                top (topology:name top) :monomer-context-atoms records))
             (check (records expected)
               (let ((atom (chem:atom-with-name (build records) name)))
                 (assert (= -0.375d0 (chem:get-charge atom)))
                 (assert (eq expected (chem:matter-get-property-or-default
                                       atom :lk-solvation-atom-type nil))))))
      (unwind-protect
           (let* ((a (context :A))
                  (b (context :B))
                  (v (topology:monomer-context-atom-vector a))
                  (record (aref v (topology:constitution-atom-index sa))))
             (assert (typep record 'topology:monomer-context-atom))
             (assert (eq name (topology:atom-name record)))
             (assert (eq :A (topology:lk-solvation-type record)))
             ;; Charges arrive after LK registration in a synthesis worker.
             (setf (topology:atom-charge sa) -0.375d0)
             (check a :A)
             (check b :B)
             (check nil :B)
             (assert (expect-error
                      (lambda () (build (make-instance 'topology:monomer-context-atoms
                                                       :atoms #())))))
             (rotatef (aref v 0) (aref v 1))
             (assert (expect-error (lambda () (build a)))))
        (setf (topology:atom-charge sa) original)
        (if had-lk-type
            (setf (topology:lk-solvation-atom-type sa) fallback)
            (slot-makunbound sa 'topology:lk-solvation-atom-type))))))

(defun test-formal-and-partial-charges ()
  (topology:define-topology (dgt-zwitterion)
      ((NG N :charge 1) (- H1) (- H2) (- H3)
       - CA.2HA - (C C) (= O) - (OAX O :charge -1))
    :xyz-joints :all)
  (let* ((top (chem:find-topology 'dgt-zwitterion))
         (atoms (chem:stereoisomer-atoms top))
         (context (topology:make-monomer-context-atoms top (constantly nil))))
    ;; Simulate loading charges after context registration.
    (flet ((set-partial (name q)
             (setf (topology:atom-charge (find name atoms :key #'topology:atom-name)) q)))
      (set-partial :NG -0.625d0)
      (set-partial :CA 0.875d0)
      (set-partial :OAX -0.25d0))
    (dolist (residue (list (topology::build-residue-for-topology top)
                           (topology::build-residue-for-monomer-name top (topology:name top))
                           (topology::build-residue-for-monomer-name
                            top (topology:name top) :monomer-context-atoms context)))
      (flet ((check (name ion q)
               (let ((atom (chem:atom-with-name residue name)))
                 (assert (= ion (chem:get-ionization atom)))
                 (assert (= q (chem:get-charge atom))))))
        (check :NG 1 -0.625d0)
        (check :CA 0 0.875d0)
        (check :OAX -1 -0.25d0))))
  (let ((bad (make-instance 'topology::constitution-atom
                            :atom-name :NG :properties '(:charge 0.5d0))))
    (assert (expect-error (lambda () (topology::constitution-atom-formal-charge bad))))))

(defun run-tests ()
  "Exercise derivation in a private group registry with synthetic chemistry."
  (test-explicit-build-order)
  (let ((topology:*topology-groups* (make-hash-table :test #'eq)))
    (test-formal-and-partial-charges)
    (topology:define-topology (dgt-chiral dgt-side)
        ((CM C :plugs (:-side) :stereochemistry-type :both)
         (- HM) (- (F :F)) - (C1 C :plugs (:+tail)) (- H11) (- H12))
      :dihedrals ((((:-side :+tail) :phi-1) :phi)
                  (:CM :chi0) (:C1 :chi1))
      :cluster-dihedrals (:chi1 :phi :chi0)
      :protection-caps ((:-side amineh) (:+tail fmoc))
      :rotamer-limits (:grid-search ((C1 (-180.0 0.0))))
      :rings (:start (:+tail (:CM :C1)))
      ;; C1 is the central atom (third position) of this synthetic improper.
      :restraints ((:dihedral-restraints (CM H11 C1 H12 0.0 1.0 :improper)))
      :code original-code)
    (destructuring-bind (left right)
        (mapcar #'chem:find-topology (gethash 'dgt-chiral topology:*topology-groups*))
      (let* ((a (topology:stereoisomer-atoms (topology:stereoisomer left)))
             (b (topology:stereoisomer-atoms (topology:stereoisomer right)))
             (original (topology:atom-charge (first a))))
        (assert (and a (= (length a) (length b))))
        (loop for x in a for y in b do
          (assert (eq (topology:atom-name x) (topology:atom-name y)))
          (assert (not (eq x y))))
        (unwind-protect
             (progn
               (setf (topology:atom-charge (first a)) 0.25d0)
               (assert (= 0.25d0 (topology:atom-charge (first a))))
               (assert (zerop (topology:atom-charge (first b)))))
          (setf (topology:atom-charge (first a)) original))))
    (topology:define-topology (dgt-simple dgt-side)
        ((CM C :plugs (:-side) :adjust topology:internal-planar-adjustment)
         (- H1) (- H2) - H3)
      :dihedrals ((:CM :chi0)))
    (test-monomer-context-atoms (chem:find-topology 'dgt-simple))
    (let* ((source-names (copy-list (gethash 'dgt-side topology:*topology-groups*)))
           (sources (mapcar #'chem:find-topology source-names))
           (source-groups
             (loop for key being the hash-keys of topology:*topology-groups*
                     using (hash-value members)
                   collect (cons key (copy-list members))))
           (source-data
             (mapcar (lambda (source)
                       (copy-tree
                        (getf (topology:property-list source) :%topology-definition)))
                     sources))
           (name-function
             (lambda (name)
               (intern (concatenate 'string "E" (symbol-name name))
                       (symbol-package name))))
           (copies
             (topology:derive-topology-group
              'dgt-eside :from 'dgt-side :name-transform name-function
              :plug-name-transform
              (lambda (name)
                (case name (:-side :-eside) (:+tail :+etail) (otherwise name))))))
      (assert (= 3 (length sources) (length copies)
                 (length (gethash 'dgt-eside topology:*topology-groups*))))
      (dolist (source sources)
        (let ((copy (chem:find-topology (funcall name-function (topology:name source)))))
          (when (topology:protection-caps source)
            (assert (equal (topology:protection-caps source) '((:-side amineh) (:+tail fmoc))))
            (assert (equal (topology:protection-caps copy) '((:-eside amineh) (:+etail fmoc))))
            (assert (not (eq (topology:protection-caps source) (topology:protection-caps copy)))))))
      (dolist (group source-groups)
        (assert (equal (cdr group) (gethash (car group) topology:*topology-groups*))))
      (loop for source in sources
            for definition in source-data
            for copy = (chem:find-topology (funcall name-function (topology:name source)))
            do (assert (eq source (chem:find-topology (topology:name source))))
               (assert (equal definition
                              (getf (topology:property-list source) :%topology-definition)))
               (assert (equal (atom-graph source) (atom-graph copy)))
               (assert (not (eq (topology:constitution source) (topology:constitution copy))))
               (assert (not (eq (topology:joint-template source) (topology:joint-template copy))))
               (assert (eq :-side (topology:name (topology:find-in-plug source))))
               (assert (eq :-eside (topology:name (topology:find-in-plug copy))))
               (assert (eq :-eside
                           (topology:name (topology::in-plug (topology:joint-template copy)))))
               (assert (equal (stereo-data source) (stereo-data copy))))
      (let* ((source (first (gethash 'dgt-chiral topology:*topology-groups*)))
             (copy (chem:find-topology (funcall name-function source)))
             (properties (topology:residue-properties (topology:constitution copy)))
             (phi (find :phi (getf properties :dihedrals) :key #'topology:name)))
        (assert (equal '(:-eside :+etail) (topology::plug-path phi)))
        (assert (equal '(:chi1 :phi :chi0) (getf properties :cluster-dihedrals)))
        (assert (eq 'original-code (getf properties :code)))
        (assert (topology:has-plug-named copy :+etail))
        (assert (not (topology:has-plug-named copy :+tail)))
        (assert (= 1 (length (topology::restraints copy))))
        (assert (= 1 (length (topology:rotamer-limits copy))))
        (assert (equal '(:start (:+etail (:CM :C1)))
                       (getf (getf (getf (topology:property-list copy)
                                        :%topology-definition)
                                  :options)
                             :rings))))
      ;; Refresh existing variants, remove only selected annotations, and keep
      ;; the explicit cluster order rather than treating it as a set.
      (let ((refreshed
              (topology:derive-topology-group
               'dgt-eside :from 'dgt-side :name-prefix "E"
               :rename-plugs '((:-side . :-eside) (:+tail . :+etail))
               :omit-dihedrals '(:phi))))
        (assert (= 3 (length refreshed)
                   (length (gethash 'dgt-eside topology:*topology-groups*))))
        (let* ((name (first (gethash 'dgt-chiral topology:*topology-groups*)))
               (copy (chem:find-topology (funcall name-function name)))
               (properties (topology:residue-properties (topology:constitution copy))))
          (assert (not (find :phi (getf properties :dihedrals) :key #'topology:name)))
          (assert (equal '(:chi1 :chi0) (getf properties :cluster-dihedrals)))))
      ;; A subset group must not publish the other stereoisomer.
      (let ((selected (first (gethash 'dgt-chiral topology:*topology-groups*))))
        (setf (gethash 'dgt-subset topology:*topology-groups*) (list selected))
        (assert (= 1 (length (topology:derive-topology-group
                              'dgt-derived-subset :from 'dgt-subset
                              :name-prefix "SUB-" :rename-plugs '((:-side . :-eside))))))
        (assert (= 1 (length (gethash 'dgt-derived-subset topology:*topology-groups*)))))
      (let* ((selected (first (gethash 'dgt-chiral topology:*topology-groups*)))
             (copy (first
                    (topology:derive-topology-group
                     'dgt-suffix :from 'dgt-subset
                     :name-transform
                     (lambda (name)
                       (intern (concatenate 'string (symbol-name name) "-SUFFIX")
                               (symbol-package name)))
                     :rename-plugs '((:-side . :-eside))))))
        (assert (string= (symbol-name (topology:name copy))
                         (concatenate 'string (symbol-name selected) "-SUFFIX")))
        (assert (eq (topology:name copy)
                    (topology:name (topology:stereoisomer copy)))))
      ;; Failure after another family was prepared must publish nothing.
      (topology:define-topology cdgt-simple ((C C) (- H1) (- H2) (- H3) - H4))
      (assert (expect-error
               (lambda ()
                 (topology:derive-topology-group
                  'dgt-collision :from 'dgt-side :name-prefix "C"))))
      (assert (not (gethash 'dgt-collision topology:*topology-groups*)))
      (dolist (name (gethash 'dgt-chiral topology:*topology-groups*))
        (assert (not (chem:find-topology
                      (intern (concatenate 'string "C" (symbol-name name))
                              (symbol-package name))
                      nil))))
      (assert (expect-error
               (lambda ()
                 (topology:derive-topology-group
                  'dgt-bad :from 'dgt-side :name-prefix "BAD-"
                  :name-transform #'identity))))
      (assert (expect-error
               (lambda ()
                 (topology:derive-topology-group
                  'dgt-bad :from 'dgt-side :name-transform (constantly nil)))))
      (assert (expect-error
               (lambda ()
                 (topology:derive-topology-group
                  'dgt-bad :from 'dgt-side :name-prefix "BAD-"
                  :plug-name-transform (lambda (name)
                                         (if (eq name :-side) :+eside name))))))
      (assert (not (gethash 'dgt-bad topology:*topology-groups*))))
    ;; Explicit omission of all dihedrals must survive further derivation.
    (let* ((copy (first
                  (topology:derive-topology-group
                   'dgt-no-dihedrals :from 'dgt-simple
                   :name-prefix "NONE-" :omit-dihedrals '(:chi0))))
           (copy-of-copy (first
                          (topology:derive-topology-group
                           'dgt-no-dihedrals-again :from 'dgt-no-dihedrals
                           :name-prefix "AGAIN-"))))
      (assert (null (getf (topology:residue-properties (topology:constitution copy))
                         :dihedrals)))
      (assert (null (getf (topology:residue-properties (topology:constitution copy-of-copy))
                         :dihedrals))))
    (topology:define-topology (dgt-ion dgt-ion-source)
        ((N N :plugs (:-side) :charge 1) (- H1) (- H2) - H3)
      :residue-properties (:residue-net-charge 1))
    (let* ((copy (first (topology:derive-topology-group
                        'dgt-ion-target :from 'dgt-ion-source :name-prefix "E"
                        :rename-plugs '((:-side . :-eside)))))
           (constitution (topology:constitution copy)))
      (assert (= 1 (getf (topology:residue-properties constitution) :residue-net-charge)))
      (assert (= 1 (getf (topology:properties
                          (topology:constitution-atom-named constitution :N))
                         :charge))))
    ;; Destructive atom callbacks affect only copied declarations. Nested
    ;; properties (including plug lists) must not be passed to the callback.
    (let* ((source (chem:find-topology 'dgt-simple))
           (definition (copy-tree (getf (topology:property-list source) :%topology-definition)))
           (visited nil)
           (copy (first
                  (topology:derive-topology-group
                   'dgt-no-adjust :from 'dgt-simple :name-prefix "NOADJ-"
                   :rename-plugs '((:-side . :-eside))
                   :atom-transform
                   (lambda (atom)
                     (push (if (consp atom) (first atom) atom) visited)
                     (when (consp atom)
                       (assert (eq (first (getf (cddr atom) :plugs)) :-eside))
                       (remf (cddr atom) :adjust))
                     atom)))))
      (assert (= 4 (length visited)))
      (assert (equal (atom-graph source) (atom-graph copy)))
      (assert (equal definition (getf (topology:property-list source) :%topology-definition)))
      (assert (eq (getf (cddr (first (getf definition :sexp))) :adjust)
                  'topology:internal-planar-adjustment))
      (assert (null (getf (cddr (first (getf (getf (topology:property-list copy)
                                                  :%topology-definition) :sexp)))
                         :adjust)))
      (assert (expect-error
               (lambda ()
                 (topology:derive-topology-group
                  'dgt-bad-atom :from 'dgt-simple :name-prefix "BADATOM-"
                  :atom-transform (lambda (atom) (declare (ignore atom)) nil)))))
      (assert (null (gethash 'dgt-bad-atom topology:*topology-groups*))))
    ;; Indexed two-bond incoming plugs keep both attachment atoms.
    (topology:define-topology (dgt-dual dgt-dual-source)
        ((C C :plugs (:-side.0)) (= O)
         - CA (- HA)
         - CB (- HB1) (- HB2)
         - CG (- HG1) (- HG2)
         - CD (- HD1) (- HD2)
         - (N N :plugs (:-side.1)) - CA))
    (let* ((copy (first (topology:derive-topology-group
                        'dgt-dual-target :from 'dgt-dual-source
                        :name-prefix "E" :rename-plugs '((:-side . :-eside)))))
           (plug (topology:find-in-plug copy)))
      (assert (eq :-eside (topology:name plug)))
      (assert (equal '(:C :N)
                     (map 'list #'topology:atom-name (topology:plug-bonds plug))))))
  (format t "~&Topology derivation regression checks passed.~%")
  t)
