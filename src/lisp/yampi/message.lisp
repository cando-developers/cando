(in-package #:yampi)

(defconstant +zmq-poll-timeout+ 500)

(defparameter *receive-batch-limit* 64
  "Maximum messages per receive batch for callers that drain ready sockets.")

(defgeneric message-metrics-enabled-p (channel)
  (:method (channel) (declare (ignore channel)) nil))

(defgeneric report-message-metrics (channel metrics)
  (:documentation "Receive frame sizes and timings, never payload contents.")
  (:method (channel metrics) (declare (ignore channel metrics)) nil))

(defun message-clock ()
  (/ (get-internal-real-time) (float internal-time-units-per-second 1d0)))

(defun ascii-frame-octets (text)
  "Return identical UTF-8 octets for short ASCII strings, or NIL to defer."
  (when (and (eq cffi:*default-foreign-encoding* :utf-8)
             (<= (length text) 64))
    (let ((bytes (make-array (length text) :element-type '(unsigned-byte 8))))
      (dotimes (i (length text) bytes)
        (let ((code (char-code (char text i))))
          (when (> code 127) (return nil))
          (setf (aref bytes i) code))))))

(defun send-wire-frame (socket wire sndmore)
  ;; ZMQ_SEND copies the frame during this call. Never retain the pointer.
  ;; Other implementations may require CFFI:MAKE-SHAREABLE-BYTE-VECTOR.
  #+(or clasp sbcl)
  (when (typep wire '(simple-array (unsigned-byte 8) (*)))
    (return-from send-wire-frame
      (if (zerop (length wire))
          (pzmq:send socket nil :sndmore sndmore)
          (cffi:with-pointer-to-vector-data (ptr wire)
            (pzmq:send socket ptr :len (length wire) :sndmore sndmore)))))
  (pzmq:send socket wire :sndmore sndmore))

(defun send-part (socket channel code position part &key sndmore)
  "Serialize and send a frame, optionally measuring wire conversion and send."
  (let* ((measure (message-metrics-enabled-p channel))
         (start (when measure (message-clock)))
         (serialized (serialize channel position part))
         (serialized-at (when measure (message-clock)))
         (wire (if (stringp serialized)
                   (or (ascii-frame-octets serialized)
                       (if measure
                           (babel:string-to-octets serialized :encoding cffi:*default-foreign-encoding*)
                           serialized))
                   serialized))
         (converted-at (when measure (message-clock))))
    (multiple-value-prog1 (send-wire-frame socket wire sndmore)
      (when measure
        (report-message-metrics
         channel (list :phase :send :code code :position position
                       :chars (if (stringp serialized) (length serialized) 0)
                       :bytes (if (typep wire 'sequence) (length wire) 0)
                       :serialize-seconds (- serialized-at start)
                       :convert-seconds (- converted-at serialized-at)
                       :send-seconds (- (message-clock) converted-at)))))))

(defun more-parts-p (msg)
  (not (zerop (pzmq::%msg-more msg))))

(defgeneric start (channel connection-path &rest initargs &key))

(defgeneric stop (channel))

(defgeneric send (channel identity code &rest parts))

(defgeneric receive (channel identity code &rest parts))

(defgeneric idle (channel)
  (:method (channel)
    (declare (ignore channel))))

(defgeneric initialize (channel)
  (:method (channel)
    (declare (ignore channel))))

(defgeneric serialize (channel position part)
  (:method (channel position part)
    (declare (ignore channel position))
    part)
  (:method (channel position (part symbol))
    (declare (ignore channel position))
    (symbol-name part)))

(defgeneric translate (channel position part length)
  (:method (channel position part length)
    (declare (ignore channel position))
    (handler-case
        (cffi:foreign-string-to-lisp part
                                     :count length
                                     :encoding :utf-8)
      (babel-encodings:character-decoding-error ()
        "")))
  (:method (channel (position (eql nil)) part length)
    (cffi:foreign-array-to-lisp part
                                (list :array :uint8 length)
                                :element-type '(unsigned-byte 8))))

(defgeneric translate-frame (channel code position part length)
  (:documentation "Translate a payload frame using its deserialized message CODE.
PART is a foreign buffer valid only during this call; copy or decode it before
returning. The default preserves existing TRANSLATE specializations.")
  (:method (channel code position part length)
    (declare (ignore code))
    (translate channel position part length)))

(defgeneric deserialize (channel position part)
  (:method (channel position part)
    (declare (ignore channel position))
    part))

(defun read-part (socket msg channel position &optional (code nil code-p))
  (pzmq:msg-recv msg socket)
  ;; Begin timing after MSG-RECV: waiting for traffic is not decoding time.
  (let* ((enabled (message-metrics-enabled-p channel))
         (start (when enabled (message-clock)))
         (str (if code-p
                 (translate-frame channel code position
                                  (pzmq:msg-data msg) (pzmq:msg-size msg))
                 (translate channel position
                            (pzmq:msg-data msg) (pzmq:msg-size msg))))
         (converted-at (when enabled (message-clock)))
         (result (deserialize channel position str)))
    (when enabled
      (report-message-metrics
       channel (list :phase :receive :code (if (eql position 0) result code)
                     :position position :bytes (pzmq:msg-size msg)
                     :chars (if (stringp str) (length str) 0)
                     :convert-seconds (- converted-at start)
                     :parse-seconds (- (message-clock) converted-at))))
    result))

(defun read-message (socket msg channel)
  "Read code and payload after any routing identity has been consumed."
  (let ((code (read-part socket msg channel 0)))
    (cons code
          (loop for position from 1
                while (more-parts-p msg)
                collect (read-part socket msg channel position code)))))

(defun read-message-parts (socket msg channel)
  "Compatibility entry point for receiving a code and its payload frames."
  (read-message socket msg channel))

(defclass channel ()
  ((context :reader context
            :initform (pzmq:ctx-new))
   (control :accessor control)
   (control-send-lock :reader control-send-lock
                      :initform (bordeaux-threads:make-lock))
   (broadcast :accessor broadcast)
   (broadcast-send-lock :reader broadcast-send-lock
                        :initform (bordeaux-threads:make-lock))
   (thread :accessor thread
           :initform nil)))

(defmethod stop ((channel channel))
  (if (thread channel)
      (bordeaux-threads:interrupt-thread
       (thread channel)
       (lambda ()
         (throw 'shutdown nil)))
      (throw 'shutdown nil)))

(defclass server (channel)
  ((connection-path :initarg :connection-path :accessor connection-path)))

(defmethod initialize-instance :after ((instance server) &rest initargs &key)
  (declare (ignore initargs))
  (setf (control instance) (pzmq:socket (context instance) :router)
        (broadcast instance) (pzmq:socket (context instance) :pub))
  instance)

(defun server-message-loop (channel)
  (catch 'shutdown
    (with-accessors ((control control)
                     (broadcast broadcast))
        channel
      (unwind-protect
           (pzmq:with-poll-items items ((control :pollin))
             (loop for poll = (pzmq:poll items +zmq-poll-timeout+)
                   unless (zerop poll)
                     do (pzmq:with-message msg
                          (let* ((identity (read-part control msg channel nil))
                                 (args (when (more-parts-p msg)
                                         (read-message control msg channel))))
                            (apply #'receive channel identity args)))
                   do (idle channel)))
        (pzmq:close control)
        (pzmq:close broadcast)
        (pzmq:ctx-destroy (context channel))))))

(defmethod start ((channel server) connection-path &rest initargs
                  &key (backend t) threaded control-endpoint broadcast-endpoint
                    heartbeat-ivl heartbeat-ttl heartbeat-timeout
                    disconnect-msg hello-msg)
  (declare (ignore initargs))
  (with-accessors ((control control)
                   (broadcast broadcast)
                   (thread thread))
      channel
    (when disconnect-msg
      (pzmq:setsockopt control :disconnect-msg disconnect-msg))
    (when hello-msg
      (pzmq:setsockopt control :hello-msg hello-msg))
    (when heartbeat-ivl
      (pzmq:setsockopt control :heartbeat-ivl heartbeat-ivl))
    (when heartbeat-ttl
      (pzmq:setsockopt control :heartbeat-ttl heartbeat-ttl))
    (when heartbeat-timeout
      (pzmq:setsockopt control :heartbeat-timeout heartbeat-timeout))
    (finish-output)
    (pzmq:bind control control-endpoint)
    (pzmq:bind broadcast broadcast-endpoint)
    (write-connection-file connection-path
                           (pzmq:getsockopt control :last-endpoint)
                           (pzmq:getsockopt broadcast :last-endpoint)
                           backend)
    (initialize channel)
    (if threaded
        (setf thread
              (bordeaux-threads:make-thread
               (lambda ()
                 (unwind-protect
                      (handler-case
                          (server-message-loop channel)
                        (error (condition)
                          (format t "~a" condition)))
                   (delete-connection-file connection-path backend)))))
        (unwind-protect
             (server-message-loop channel)
          (delete-connection-file connection-path backend)))))

(defmethod send ((channel server) (identity null) code &rest parts)
  (bordeaux-threads:with-lock-held ((broadcast-send-lock channel))
    (let ((broadcast (broadcast channel)))
      (send-part broadcast channel code 0 code :sndmore (and parts t))
      (loop for (part . remaining) on parts
            for position from 1
            do (send-part broadcast channel code position part
                          :sndmore (and remaining t))))))

(defmethod send ((channel server) identity code &rest parts)
  (bordeaux-threads:with-lock-held ((control-send-lock channel))
    (let ((control (control channel)))
      (send-part control channel code nil identity :sndmore t)
      (send-part control channel code 0 code :sndmore (and parts t))
      (loop for (part . remaining) on parts
            for position from 1
            do (send-part control channel code position part
                          :sndmore (and remaining t))))))

(defclass client (channel) ())

(defmethod initialize-instance :after ((instance client) &rest initargs &key)
  (declare (ignore initargs))
  (setf (control instance) (pzmq:socket (context instance) :dealer)
        (broadcast instance) (pzmq:socket (context instance) :sub))
  instance)

(defun client-message-loop (channel)
  (catch 'shutdown
    (with-accessors ((control control)
                     (broadcast broadcast))
        channel
      (unwind-protect
           (flet ((recv (socket)
                    (pzmq:with-message msg
                      (apply #'receive channel nil
                             (read-message socket msg channel)))))
             (pzmq:with-poll-items items ((control :pollin) (broadcast :pollin))
               (loop for poll = (pzmq:poll items +zmq-poll-timeout+)
                     when (pzmq:revents items 0)
                       do (recv control)
                     when (pzmq:revents items 1)
                       do (recv broadcast)
                     do (idle channel))))
        (pzmq:close control)
        (pzmq:close broadcast)
        (pzmq:ctx-destroy (context channel))))))

(defmethod start ((channel client) connection-path &rest initargs
                  &key (backend t) threaded
                    heartbeat-ivl heartbeat-ttl heartbeat-timeout
                    disconnect-msg hello-msg)
  (declare (ignore initargs))
  (with-accessors ((control control)
                   (broadcast broadcast)
                   (thread thread))
      channel
    (when disconnect-msg
      (pzmq:setsockopt control :disconnect-msg disconnect-msg))
    (when hello-msg
      (pzmq:setsockopt control :hello-msg hello-msg))
    (when heartbeat-ivl
      (pzmq:setsockopt control :heartbeat-ivl heartbeat-ivl))
    (when heartbeat-ttl
      (pzmq:setsockopt control :heartbeat-ttl heartbeat-ttl))
    (when heartbeat-timeout
      (pzmq:setsockopt control :heartbeat-timeout heartbeat-timeout))
;;; Wait for file to be created
    (multiple-value-bind (control-endpoint broadcast-endpoint)
        (wait-for-connection-file connection-path backend)
      (pzmq:connect control control-endpoint)
      (pzmq:connect broadcast broadcast-endpoint))
    (initialize channel)
    (if threaded
        (setf thread
              (bordeaux-threads:make-thread
               (lambda ()
                 (handler-case
                     (client-message-loop channel)
                   (error (condition)
                     (format t "~a" condition))))))
        (client-message-loop channel))))

(defmethod send ((channel client) (identity null) code &rest parts)
  (bordeaux-threads:with-lock-held ((control-send-lock channel))
    (let ((control (control channel)))
      (send-part control channel code 0 code :sndmore (and parts t))
      (loop for (part . remaining) on parts
            for position from 1
            do (send-part control channel code position part
                          :sndmore (and remaining t))))))

(defun subscribe (channel code)
  (pzmq:setsockopt (broadcast channel)
                   :subscribe
                   (typecase code
                     (symbol (symbol-name code))
                     (string code)
                     (otherwise (prin1-to-string code)))))

(defun unsubscribe (channel code)
  (pzmq:setsockopt (broadcast channel)
                   :unsubscribe
                   (typecase code
                     (symbol (symbol-name code))
                     (string code)
                     (otherwise (prin1-to-string code)))))





(defclass inspector (channel) ())

(defmethod initialize-instance :after ((instance inspector) &rest initargs &key)
  (declare (ignore initargs))
  (setf (control instance) (pzmq:socket (context instance) :dealer)
        (broadcast instance) (pzmq:socket (context instance) :sub))
  instance)

(defun inspector-message-loop (channel)
  (catch 'shutdown
    (with-accessors ((control control)
                     (broadcast broadcast))
        channel
      (unwind-protect
           (flet ((recv (socket)
                    (pzmq:with-message msg
                      (apply #'receive channel nil
                             (read-message socket msg channel)))))
             (pzmq:with-poll-items items ((control :pollin) (broadcast :pollin))
               (loop for poll = (pzmq:poll items +zmq-poll-timeout+)
                     when (pzmq:revents items 0)
                       do (recv control)
                     when (pzmq:revents items 1)
                       do (recv broadcast)
                     do (idle channel))))
        (pzmq:close control)
        (pzmq:close broadcast)
        (pzmq:ctx-destroy (context channel))))))

(defmethod start ((channel inspector) connection-path &rest initargs
                  &key (backend t) threaded
                       heartbeat-ivl heartbeat-ttl heartbeat-timeout
                       disconnect-msg hello-msg)
  (declare (ignore initargs))
  (with-accessors ((control control)
                   (broadcast broadcast)
                   (thread thread))
      channel
    (when disconnect-msg
      (pzmq:setsockopt control :disconnect-msg disconnect-msg))
    (when hello-msg
      (pzmq:setsockopt control :hello-msg hello-msg))
    (when heartbeat-ivl
      (pzmq:setsockopt control :heartbeat-ivl heartbeat-ivl))
    (when heartbeat-ttl
      (pzmq:setsockopt control :heartbeat-ttl heartbeat-ttl))
    (when heartbeat-timeout
      (pzmq:setsockopt control :heartbeat-timeout heartbeat-timeout))
    ;;; Wait for file to be created
    (multiple-value-bind (control-endpoint broadcast-endpoint)
        (wait-for-connection-file connection-path backend)
      (pzmq:connect control control-endpoint)
      (pzmq:connect broadcast broadcast-endpoint))
    (initialize channel)
    (inspector-message-loop channel)))

(defmethod send ((channel inspector) (identity null) code &rest parts)
  (bordeaux-threads:with-lock-held ((control-send-lock channel))
    (let ((control (control channel)))
      (send-part control channel code 0 code :sndmore (and parts t))
      (loop for (part . remaining) on parts
            for position from 1
            do (send-part control channel code position part
                          :sndmore (and remaining t))))))

(defun subscribe (channel code)
  (pzmq:setsockopt (broadcast channel)
                   :subscribe
                   (typecase code
                     (symbol (symbol-name code))
                     (string code)
                     (otherwise (prin1-to-string code)))))

(defun unsubscribe (channel code)
  (pzmq:setsockopt (broadcast channel)
                   :unsubscribe
                   (typecase code
                     (symbol (symbol-name code))
                     (string code)
                     (otherwise (prin1-to-string code)))))
