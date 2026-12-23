(defpackage #:yampi-tests
  (:use #:cl)
  (:export #:run-tests))
(in-package #:yampi-tests)

;; No live YAMPI channel is needed: exercise its actual receive-frame reader
;; over ZeroMQ sockets without starting background threads.
(defclass test-channel () ())

(defclass measured-channel ()
  ((enabled :initform t :accessor enabled)
   (events :initform nil :accessor events)))
(defmethod yampi:message-metrics-enabled-p ((channel measured-channel))
  (enabled channel))
(defmethod yampi:report-message-metrics ((channel measured-channel) metrics)
  (push metrics (events channel)))

(defun test-metrics ()
  (let ((channel (make-instance 'measured-channel)))
    (pzmq:with-sockets ((sender (:pair :linger 0 :sndtimeo 2000))
                       (receiver (:pair :linger 0 :rcvtimeo 2000)))
      (pzmq:bind receiver "inproc://yampi-metrics-tests")
      (pzmq:connect sender "inproc://yampi-metrics-tests")
      (pzmq:with-message msg
        (dolist (text (list "" "hello" (string (code-char #x3bb))
                           (concatenate 'string "a" (string (code-char 0)) "b")))
          (pzmq:send sender text)
          (let ((original (yampi::read-part receiver msg channel 3)))
            (setf (events channel) nil)
            (yampi::send-part sender channel :text 3 text)
            (assert (string= original (yampi::read-part receiver msg channel 3 :text))))
          (let ((sent (find :send (events channel) :key (lambda (event) (getf event :phase))))
                (received (find :receive (events channel) :key (lambda (event) (getf event :phase)))))
            (assert (= (getf sent :bytes) (getf received :bytes)
                       (length (babel:string-to-octets text :encoding cffi:*default-foreign-encoding*))))
            (assert (= (length text) (getf sent :chars)))
            (dolist (event (events channel))
              (assert (eq :text (getf event :code)))
              (dolist (key '(:serialize-seconds :convert-seconds :send-seconds :parse-seconds))
                (assert (>= (getf event key 0d0) 0d0))))))
        (setf (enabled channel) nil (events channel) nil)
        (yampi::send-part sender channel :text 3 "disabled")
        (assert (string= "disabled" (yampi::read-part receiver msg channel 3)))
        (assert (null (events channel))))))
  (format t "~&YAMPI message metrics transport tests passed.~%"))

(defmethod yampi:deserialize ((channel test-channel) (position (eql 0)) (part string))
  (intern part :keyword))

(defmethod yampi:translate ((channel test-channel) (position (eql 2)) pointer length)
  (parse-integer (call-next-method)))

(defmethod yampi:translate-frame ((channel test-channel) (code (eql :assign-group))
                                 (position (eql 3)) pointer length)
  (cffi:foreign-array-to-lisp pointer (list :array :uint8 length)
                            :element-type '(unsigned-byte 8)))

(defmethod yampi:translate-frame ((channel test-channel) (code (eql :group-results))
                                 (position (eql 3)) pointer length)
  ;; Decode during the foreign buffer's lifetime, as tasks/result-codec does.
  (list :decoded (loop for i below length collect (cffi:mem-aref pointer :uint8 i))))

(defun send-frames (socket frames)
  (loop for (frame . remaining) on frames
        do (pzmq:send socket frame :sndmore (not (null remaining)))))

(defun run-tests ()
  (test-metrics)
  (let* ((context (pzmq:ctx-new))
         (router nil) (dealer nil)
         (channel (make-instance 'test-channel))
         (bytes (make-array 5 :element-type '(unsigned-byte 8)
                             :initial-contents '(0 255 128 195 40))))
    (unwind-protect
         (progn
           (setf router (pzmq:socket context :router)
                 dealer (pzmq:socket context :dealer))
           (dolist (socket (list router dealer))
             (pzmq:setsockopt socket :linger 0)
             (pzmq:setsockopt socket :rcvtimeo 2000)
             (pzmq:setsockopt socket :sndtimeo 2000))
           (pzmq:bind router "inproc://yampi-frame-tests")
           (pzmq:connect dealer "inproc://yampi-frame-tests")
           ;; Server path: raw routing identity precedes code at position zero.
           (send-frames dealer (list "GROUP-RESULTS" "timestamp" "42" bytes))
           (let (identity result)
             (pzmq:with-message msg
               (setf identity (yampi::read-part router msg channel nil)
                     result (yampi::read-message router msg channel)))
             (assert (typep identity '(vector (unsigned-byte 8))))
             (assert (equal result '(:group-results "timestamp" 42 (:decoded (0 255 128 195 40)))))
             ;; Client/inspector path: message starts directly with code.
             (send-frames router (list identity "ASSIGN-GROUP" "timestamp" "43" bytes))
             (let ((assigned (pzmq:with-message msg (yampi::read-message dealer msg channel))))
               (assert (equal (subseq assigned 0 3) '(:assign-group "timestamp" 43)))
               ;; Check after message disposal: result must own its bytes.
               (assert (equalp (fourth assigned) bytes)))
             ;; Message code must reset; frame 3 of the next message is text.
             (send-frames router (list identity "TEXT" "timestamp" "44" "hello"))
             (assert (equal (pzmq:with-message msg (yampi::read-message dealer msg channel))
                            '(:text "timestamp" 44 "hello")))
             ;; A code-only message must not wait for nonexistent payloads.
             (send-frames router (list identity "STOP"))
             (assert (equal (pzmq:with-message msg (yampi::read-message dealer msg channel))
                            '(:stop)))))
      (when dealer (pzmq:close dealer))
      (when router (pzmq:close router))
      (pzmq:ctx-destroy context)))
  (format t "~&YAMPI frame decoding transport tests passed.~%")
  t)
