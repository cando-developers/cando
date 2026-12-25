(asdf:defsystem "force-field-validation"
  :description "Export SMIRNOFF assignments and Cando energy terms for independent validation"
  :depends-on ("smirnoff")
  :serial t
  :components ((:file "packages") (:file "export")))
