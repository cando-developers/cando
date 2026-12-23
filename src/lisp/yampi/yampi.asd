(in-package :asdf-user)

(defsystem "yampi"
  :description "Yet Another (Yitzi's Awesome) Message Passing Interface"
  :version "0.1.0"
  :author "Tarn W. Burton"
  :licence "LGPL-3.0"
  :depends-on ("bordeaux-threads"
               "babel"
               "pzmq"
               "uiop")
  :serial t
  :in-order-to ((test-op (test-op "yampi/tests")))
  :components ((:file "packages")
               (:file "connection")
               (:file "message")))

(defsystem "yampi/tests"
  :depends-on ("yampi")
  :components ((:file "tests"))
  :perform (test-op (operation component)
             (declare (ignore operation component))
             (uiop:symbol-call :yampi-tests :run-tests)))
