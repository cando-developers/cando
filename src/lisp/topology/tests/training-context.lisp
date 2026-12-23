(in-package #:cl-user)

(defun test-training-context-parser ()
  (test-legacy-training-context-parser)
  (test-training-fragment-parser)
  (let* ((expression
           '(training-context :name "branched"
             :context (side :-side (body :as current)
                       (:+dkp (body :as following))
                       :-dkp (body :as preceding))
             :training-caps ((preceding :-dkp pros) (preceding :+side bnz))
             :shape-kind (sidechain :paired-with "pro->BODY"
                          :shape-key-sources ((current :first-ring) (preceding :second-ring)))))
         (context (topology::parse-training-context expression))
         (edges (topology::training-context-connections context))
         (current (topology::training-context-connection-target (first edges))))
    (assert (= 4 (length (topology::training-context-nodes context))))
    (assert (eq :sidechain (topology::training-context-shape-kind context)))
    (assert (equal "pro->BODY" (topology::training-context-paired-with context)))
    (assert (= 3 (length edges)))
    (assert (eq current (topology::training-context-connection-source (second edges))))
    (assert (eq current (topology::training-context-connection-source (third edges))))
    (assert (eq current (topology::training-context-selector-node
                        (first (topology::training-context-selectors context)))))
    (assert (= 2 (length (topology::training-context-caps context))))
    ;; Preserve shared node identity, not just node contents, on round-trip.
    (let* ((*readtable* cando.serialize::*cando-readtable*)
           (copy (cando.serialize:from-string (cando.serialize:as-string context)))
           (nodes (topology::training-context-nodes copy))
           (edges (topology::training-context-connections copy)))
      (assert (typep copy 'topology::training-context))
      (assert (equal expression (topology::training-context-expression copy)))
      (assert (equal "branched" (topology::training-context-name copy)))
      (assert (eq :sidechain (topology::training-context-shape-kind copy)))
      (assert (equal "pro->BODY" (topology::training-context-paired-with copy)))
      (assert (eq (first nodes) (topology::training-context-focus copy)))
      (assert (eq (second nodes) (topology::training-context-connection-source (third edges))))
      (assert (eq (fourth nodes) (topology::training-context-cap-node
                                  (first (topology::training-context-caps copy)))))
      (assert (eq (second nodes) (topology::training-context-selector-node
                                 (first (topology::training-context-selectors copy)))))))
  (dolist (path '( (side) ((body :as root))
                  (side :-side body (:+dkp body) :-dkp pro)))
    (topology::parse-training-context `(training-context :name "valid" :context ,path)))
  (dolist (options
            '((:name "x" :context (side :-side))
              (:name "x" :context (side (body :as wrong)))
              (:name "x" :context (side :-side (body :label x)))
              (:name "x" :context ((body :as x) :-dkp (body :as x)))
              (:name "x" :context (side) :training-caps ((missing :+side bnz)))
              (:name "x" :context ((body :as x) :+side side)
               :training-caps ((x :+side bnz)))
              (:name "x" :context ((body :as x))
               :shape-kind (sidechain :shape-key-sources ((x :ring :ring))))
              (:name "x" :context ((body :as x))
               :shape-kind (sidechain :shape-key-sources ((missing :ring))))
              (:name "x" :context (side) :unknown t)
              (:name "x" :name "y" :context (side))
              (:name "x" :context (side . bad))
              (:name "x" :context (side) :training-caps ((x :+dkp)))
              (:name "x" :context (side) :shape-kind (sidechain :paired-with 42))
              (:name "x" :context (side) :training-caps)
              (:context (side))))
    (assert (handler-case
                (progn (topology::parse-training-context (cons 'training-context options)) nil)
              (topology::training-context-parse-error () t))))
  (dolist (kind '((backbone) (:backbone) (backbone :paired-with-sidechains nil)
                  (backbone :paired-with-sidechains t)))
    (let ((context (topology::parse-training-context
                    `(training-context :name "backbone" :context (body) :shape-kind ,kind))))
      (assert (eq :backbone (topology::training-context-shape-kind context)))
      (assert (eq (getf (rest kind) :paired-with-sidechains)
                  (topology::training-context-paired-with-sidechains context)))
      (assert (null (topology::training-context-selectors context)))))
  (dolist (kind '((sidechain) (:sidechain)))
    (assert (eq :sidechain
                (topology::training-context-shape-kind
                 (topology::parse-training-context
                  `(training-context :name "side" :context (side) :shape-kind ,kind))))))
  (dolist (kind '(nil backbone (unknown) (backbone :paired-with "x")
                  (backbone :shape-key-sources nil)
                  (backbone :paired-with-sidechains 1)
                  (sidechain :paired-with-sidechains t)
                  (sidechain :paired-with "") (sidechain :paired-with :absent)
                  (sidechain :paired-with)
                  (sidechain :paired-with "a" :paired-with "b")
                  (sidechain :unknown t) (sidechain . bad)
                  (sidechain :shape-key-sources 42)))
    (assert (handler-case
                (progn (topology::parse-training-context
                        `(training-context :name "bad" :context (body) :shape-kind ,kind)) nil)
              (topology::training-context-parse-error () t))))
  (dolist (option '(:paired-with :shape-key-sources))
    (assert (handler-case
                (progn (topology::parse-training-context
                        `(training-context :name "bad" :context (body) ,option nil)) nil)
              (topology::training-context-parse-error () t))))
  ;; Foldamer-specific options must not be accepted by the default hook.
  (assert (handler-case
              (progn (topology::parse-training-context
                      '(training-context :name "unknown option" :context (body)
                        :shape-kind (backbone :domain-option t))) nil)
            (topology::training-context-parse-error () t)))
  (format t "Training-context parser tests passed.~%")
  t)

(defun test-training-fragment-parser ()
  (let* ((context (topology::parse-training-context
                   '(training-context :name "external alias"
                     :context ((body :as current) :-dkp (body :as preceding))
                     :fragment
                     (:coordinate-system :external
                      :anchors (:origin (preceding :CG) :x (preceding :CGC) :xy (preceding :NG))
                      :build ((:ring (current :CGC)) (:ring (preceding :CB)))))))
         (fragment (topology::training-context-fragment context)))
    (assert (eq :cartesian (topology::fragment-coordinate-system fragment))))
  ;; No explicit declaration keeps the existing focus/internal convention,
  ;; including contexts whose focus has no label at all.
  (assert (null (topology::training-context-fragment
                 (topology::parse-training-context
                  '(training-context :name "default" :context (pro))))))
  (assert (null (topology::training-context-fragment
                 (topology::parse-legacy-training-context
                  '(:description "legacy" :pattern (pro))))))
  (let* ((context (topology::parse-training-context
                   '(training-context :name "PRO seed" :context ((pro :as current))
                     :fragment (:coordinate-system :internal
                                :build ((:atom (current :CG :HG1 :HG2)))))))
         (fragment (topology::training-context-fragment context))
         (selector (first (topology::fragment-build-selectors fragment))))
    (assert (eq :internal (topology::fragment-coordinate-system fragment)))
    (assert (null (topology::fragment-anchors fragment)))
    (assert (eq :atom (topology::fragment-build-selector-kind selector)))
    (assert (equal '(:CG :HG1 :HG2)
                   (mapcar #'topology::fragment-atom-reference-atom-name
                           (topology::fragment-build-selector-references selector)))))
  ;; CURRENT is a label, not the focus. PRECEDING is not an alias for PREVIOUS.
  (let* ((expression
           '(training-context :name "cross-monomer"
             :context (side :-side (body :as current) :-dkp (pro :as preceding))
             :fragment
             (:coordinate-system :cartesian
              :anchors (:xy (preceding :HG2) :origin (preceding :CG) :x (preceding :HG1))
              :build ((:ring :CB) (:ring (preceding :C)) (:atom :OG)))))
         (before (copy-tree expression))
         (context (topology::parse-training-context expression)))
    (assert (equal before expression))
    (labels ((check (context)
               (let* ((nodes (topology::training-context-nodes context))
                      (fragment (topology::training-context-fragment context))
                      (selectors (topology::fragment-build-selectors fragment))
                      (anchors (topology::fragment-anchors fragment)))
                 (assert (eq :cartesian (topology::fragment-coordinate-system fragment)))
                 (assert (eq (first nodes) (topology::training-context-focus context)))
                 (assert (eq (second nodes)
                             (topology::fragment-atom-reference-node
                              (first (topology::fragment-build-selector-references (first selectors))))))
                 (assert (eq (third nodes)
                             (topology::fragment-atom-reference-node
                              (first (topology::fragment-build-selector-references (second selectors))))))
                 (assert (equal '(:origin :x :xy) (loop for key in anchors by #'cddr collect key)))
                 (loop for key in '(:origin :x :xy) for name in '(:CG :HG1 :HG2)
                       for ref = (getf anchors key)
                       do (assert (eq (third nodes) (topology::fragment-atom-reference-node ref)))
                          (assert (eq name (topology::fragment-atom-reference-atom-name ref)))))))
      (check context)
      ;; New data must round-trip, preserving node identity within the object graph.
      (let ((*readtable* cando.serialize::*cando-readtable*))
        (check (cando.serialize:from-string (cando.serialize:as-string context))))))
  (flet ((reject (fragment &optional (path '((body :as current) :-dkp (pro :as preceding))))
           (assert
            (handler-case
                (progn
                  (topology::parse-training-context
                   `(training-context :name "invalid fragment" :context ,path :fragment ,fragment))
                  nil)
              (topology::training-context-parse-error () t)))))
    (dolist (fragment
              '(nil
                (:build ((:atom :CG)))
                (:coordinate-system :unknown :build ((:atom :CG)))
                (:coordinate-system :internal)
                (:coordinate-system :internal :build nil)
                (:coordinate-system :internal :build ((:atom :CG)) :anchors nil)
                (:coordinate-system :internal :build ((:atom :CG)) :unexpected t)
                (:coordinate-system :internal :build ((:atom :CG)) :build ((:atom :HG1)))
                (:coordinate-system :internal :build ((:atom :CG)) :anchors)
                (:coordinate-system :internal :build ((:unknown :CG)))
                (:coordinate-system :internal :build ((:atom (current))))
                (:coordinate-system :internal :build ((:atom (current CG))))
                (:coordinate-system :internal :build ((:atom (previous :CG))))
                (:coordinate-system :internal :build ((:atom (nil :CG))))
                (:coordinate-system :internal :build ((:ring (current :CB :CG))))
                (:coordinate-system :internal :build ((:ring :CB :extra)))
                (:coordinate-system :internal :build ((:atom (current :CG . bad))))
                (:coordinate-system :internal :build ((:atom :CG) . bad))
                (:coordinate-system :cartesian :build ((:ring :CB)))
                (:coordinate-system :external :build ((:ring :CB)))
                (:coordinate-system :cartesian :build ((:ring :CB))
                 :anchors (:origin (preceding :CG) :x (preceding :HG1)))
                (:coordinate-system :cartesian :build ((:ring :CB))
                 :anchors (:origin (preceding :CG) :x (preceding :HG1) :xy (preceding :CG)))
                (:coordinate-system :cartesian :build ((:ring :CB))
                 :anchors (:origin (preceding :CG) :x (preceding :HG1) :xy (preceding :HG2) :x :CB))
                (:coordinate-system :cartesian :build ((:ring :CB))
                 :anchors (:origin (preceding :CG :HG1) :x :CB :xy :CG))))
      (reject fragment))
    (reject '(:coordinate-system :internal :build ((:atom :CG))) '(pro))
    ;; Multiple packages can declare the same printed label. Explicit labels
    ;; remain EQ-based, but bare-atom shorthand must not select one arbitrarily.
    (reject '(:coordinate-system :internal :build ((:atom :CG)))
            '((body :as current) :-dkp (pro :as topology::current)))
    (let ((circular (list :coordinate-system :internal)))
      (setf (cddr circular) circular)
      (reject circular)))
  (format t "Training-fragment parser tests passed.~%")
  t)

(defun test-legacy-training-context-parser ()
  (let* ((context (topology::parse-legacy-training-context
                   '(:description "source on cap"
                     :pattern (side :-side naa :+amide (:cap caa) :+side (:cap ala))
                     :shape-kind (:sidechain :shape-key-sources
                                  (:path (:-side :phi) (:+amide (:psi-1 :psi)))))))
         (selector (second (topology::training-context-selectors context))))
    (assert (= 2 (length (topology::training-context-nodes context))))
    (assert (eq (topology::training-context-selector-node selector)
                (first (topology::training-context-caps context)))))
  (let* ((expression
           '(pattern :description "legacy sidechain"
             :pattern (side :-side body (:-dkp pro) :+dkp (:cap cgly))
             :shape-kind (:sidechain :paired-with "PRO"
                          :shape-key-sources (:path (:-side :first-ring)
                                                   (:-dkp (:ring :second-ring))))))
         (before (copy-tree expression))
         (context (topology::parse-legacy-training-context expression))
         (nodes (topology::training-context-nodes context))
         (selectors (topology::training-context-selectors context)))
    (assert (equal before expression))
    (assert (= 3 (length nodes)))
    (assert (null (topology::training-context-node-label (first nodes))))
    (assert (eq 'topology::foo (topology::training-context-node-label (second nodes))))
    (assert (eq 'topology::bar (topology::training-context-node-label (third nodes))))
    (assert (eq (third nodes) (topology::training-context-selector-node (second selectors))))
    (assert (eq :ring (topology::training-context-selector-cache-field (second selectors))))
    (assert (eq :second-ring (topology::training-context-selector-output-name (second selectors)))))
  (let* ((context (topology::parse-legacy-training-context
                   '(:description "cap chain" :pattern (body :+amide (:cap caa) :+side (:cap ala))
                     :shape-kind (:backbone :backbone-shape-key-selector protein-backbone))))
         (caps (topology::training-context-caps context)))
    (assert (= 1 (length (topology::training-context-nodes context))))
    (assert (eq (first caps) (topology::training-context-cap-node (second caps))))
    (assert (eq 'protein-backbone
                (topology::shape-kind-backbone-shape-key-selector
                 (topology::training-context-shape-kind-properties context)))))
  (dolist (expression
            '((:description "bad" :pattern (side :-side))
              (:description "bad" :pattern (side :+a (:ring-cap x)))
              (:description "bad" :pattern (side) :shape-kind
               (:sidechain :shape-key-sources (:path (:-side :ring))))
              (:description "bad" :pattern (side :-side body) :shape-kind
               (:sidechain :shape-key-sources (:path (:-side :ring :ring))))))
    (assert (handler-case (progn (topology::parse-legacy-training-context expression) nil)
              (topology::training-context-parse-error () t))))
  t)
