(defpackage :cl-mpm/particle
  (:use :cl
        :cl-mpm/utils)
  (:export
    #:make-particle
    #:make-particle-elastic
    #:make-particle-elastic-damage
    #:mp-mass
    #:mp-volume
    #:mp-position
    #:mp-velocity
    #:mp-stress
    #:mp-strain
    #:mp-strain-n
    #:mp-strain-rate
    #:mp-vorticity
    #:mp-gravity
    #:mp-body-force
    #:mp-damage
    #:mp-temperature
    #:mp-heat-capacity
    #:mp-critical-stress
    #:mp-deformation-gradient
    #:mp-penalty-contact
    #:mp-penalty-frictional-force
    #:constitutive-model
    #:particle
    #:particle-damage
    #:post-stress-step
    ))

(in-package :cl-mpm/particle)

;; (declaim (optimize (debug 0) (safety 0) (speed 3)))
(declaim #.cl-mpm/settings:*optimise-setting*)

;; (deftype array-of-particles ())

(declaim (inline make-node-cache))
(defstruct (node-cache
            (:constructor make-node-cache
                (node
                 weight
                 grads
                 weight-fbar
                 grads-fbar)))
  (node nil :type (or null cl-mpm/mesh::node))
  (weight 0d0 :type double-float)
  (grads (cl-mpm/utils::make-gradients 0d0 0d0 0d0) :type cl-mpm/utils::gradients)
  (weight-fbar 0d0 :type double-float)
  (grads-fbar (cl-mpm/utils::make-gradients 0d0 0d0 0d0) :type cl-mpm/utils::gradients))


(defstruct corner
  (contact nil)
  (stick nil)
  (offset (cl-mpm/utils::vector-zeros))
  (position (cl-mpm/utils::vector-zeros))
  (trial-position (cl-mpm/utils::vector-zeros))
  (penalty-normal-force 0d0)
  (penalty-frictional-force (cl-mpm/utils::vector-zeros))
  (penalty-frictional-force-prev (cl-mpm/utils::vector-zeros)))

(defun safe-copy-corner (corner)
  (make-corner
   :contact (corner-contact corner)
   :stick (corner-stick corner)
   :offset (cl-mpm/utils:vector-copy (corner-offset corner))
   :position (cl-mpm/utils:vector-copy (corner-position corner))
   :trial-position (cl-mpm/utils:vector-copy (corner-trial-position corner))
   :penalty-normal-force (corner-penalty-normal-force corner)
   :penalty-frictional-force (cl-mpm/utils:vector-copy (corner-penalty-frictional-force corner))
   :penalty-frictional-force-prev (cl-mpm/utils:vector-copy (corner-penalty-frictional-force-prev corner))))



(defun make-empty-node-cache ()
  (make-node-cache nil 0d0 (cl-mpm/utils::make-gradients 0d0 0d0 0d0) 0d0 (cl-mpm/utils::make-gradients 0d0 0d0 0d0)))
(defun reset-mp-node-cache (mp)
  (setf (fill-pointer (cl-mpm/particle::mp-cached-nodes mp)) 0))

;(defun make-node-cache (&key node weight grads weight-fbar grads-fbar))

;; (defun push-mp-cache-node (mp &key node weight grads weight-fbar grads-fbar)
;;   (declare (particle mp))
;;   (with-slots ((nc cached-nodes))
;;       mp
;;     (when (< (fill-pointer nc) (array-total-size nc))
;;       ()
;;       ))

;;   )
;; (defstruct particle-core
;;   (position (cl-mpm/utils:vector-zeros) :type MAGICL:MATRIX/DOUBLE-FLOAT)
;;   (size
;;     :type magicl:matrix/double-float
;;     :initarg :size
;;     :initform (cl-mpm/utils:vector-zeros))
;;   )


(defclass particle ()
  (;; (nd
   ;;  :accessor mp-nd
   ;;  :initform 3)
   (position
    :accessor mp-position
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils:vector-zeros)
    :initarg :position)
   (size
    :accessor mp-domain-size
    :type magicl:matrix/double-float
    :initarg :size
    :initform (cl-mpm/utils:vector-zeros))
   (true-domain
    :accessor mp-true-domain
    :type (or magicl:matrix/double-float null)
    :initarg :true-domain
    :initform nil
    ;; (cl-mpm/utils::matrix-eye 1d0)
    )
   (mass
     :accessor mp-mass
     :type double-float
     :initarg :mass
     :initform 1d0)
   (velocity
    :accessor mp-velocity
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initarg :velocity
    :initform (cl-mpm/utils:vector-zeros))
   (velocity-gradient
    :accessor mp-velocity-gradient
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils:matrix-zeros))
   (acceleration
    :accessor mp-acceleration
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils:vector-zeros))
   (volume
    :accessor mp-volume
    :type double-float
    :initarg :volume
    :initform 1d0)
   (index
     :accessor mp-index
     :type integer
     :initform -1
     :initarg :index)
   (unique-index
    :accessor mp-unique-index
    :type integer
    :initform -1
    :initarg :unique-index)
   (mpi-index
    :accessor mp-mpi-index
    :type integer
    :initform -1
    :initarg :mpi-index)
   (mesh-index
    :accessor mp-mesh-index
    :type integer
    :initform 0
    :initarg :mesh-index)
   (volume-0
    :accessor mp-volume-0
    :type double-float
    ;;By specifying both :volume and :volume-0 as initargs, it will capture volume by default
    ;;but it also allows for direct specification
    :initarg :volume
    :initarg :volume-0
    :initform 1d0)
   (volume-n
    :accessor mp-volume-n
    :type double-float
    ;;By specifying both :volume and :volume-0 as initargs, it will capture volume by default
    ;;but it also allows for direct specification
    :initarg :volume
    :initarg :volume-n
    :initform 1d0)
   (size-0
    :accessor mp-domain-size-0
    :type magicl:matrix/double-float
    :initarg :size-0
    :initform (cl-mpm/utils:vector-zeros))
   (stress
     :accessor mp-stress
     :type MAGICL:MATRIX/DOUBLE-FLOAT
     :initarg :stress
     :initform (cl-mpm/utils::voigt-zeros))
   (stress-kirchoff
    :accessor mp-stress-kirchoff
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initarg :stress
    :initform (cl-mpm/utils:voigt-zeros))
   (stress-eigenvalues
    :initform nil
    :accessor mp-stress-eigenvalues)
   (stress-eigenvectors
    :initform nil
    :accessor mp-stress-eigenvectors)
   (strain-n
    :accessor mp-strain-n
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils:voigt-zeros))
   (strain
     :accessor mp-strain
     :type MAGICL:MATRIX/DOUBLE-FLOAT
     :initarg :strain
     :initform (cl-mpm/utils:voigt-zeros))
   (trial-elastic-strain
     :accessor mp-trial-elastic-strain
     :type MAGICL:MATRIX/DOUBLE-FLOAT
     :initform (cl-mpm/utils:voigt-zeros))
   (stretch-tensor
    :accessor mp-stretch-tensor
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils::matrix-zeros))
   (stretch-tensor-fbar
    :accessor mp-stretch-tensor-fbar
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils::matrix-zeros))
   (strain-rate
     :accessor mp-strain-rate
     :type MAGICL:MATRIX/DOUBLE-FLOAT
     :accessor mp-strain-rate
     :initarg :strain-rate
     :initform (cl-mpm/utils:voigt-zeros))
   (deformation-gradient
     :accessor mp-deformation-gradient
     :type MAGICL:MATRIX/DOUBLE-FLOAT
     :initarg :deformation-gradient
     :initform (cl-mpm/utils:matrix-eye 1d0))
   (deformation-gradient-0
       :accessor mp-deformation-gradient-0
       :type MAGICL:MATRIX/DOUBLE-FLOAT
       :initarg :deformation-gradient
       :initform (cl-mpm/utils:matrix-eye 1d0))
   (deformation-gradient-increment
       :accessor mp-deformation-gradient-increment
       :type MAGICL:MATRIX/DOUBLE-FLOAT
       :initarg :deformation-gradient-increment
       :initform (cl-mpm/utils:matrix-eye 1d0))
   (deformation-gradient-increment-inverse
       :accessor mp-deformation-gradient-increment-inverse
       :type MAGICL:MATRIX/DOUBLE-FLOAT
       :initform (cl-mpm/utils:matrix-eye 1d0))
   (deformation-jacobian-strain-n
       :accessor mp-deformation-jacobian-strain-n
       :type double-float
       :initform 1d0)
   (deformation-jacobian-strain
       :accessor mp-deformation-jacobian-strain
       :type double-float
       :initform 1d0)
   (deformation-gradient-strain-increment
       :accessor mp-deformation-gradient-strain-increment
       :type MAGICL:MATRIX/DOUBLE-FLOAT
       :initform (cl-mpm/utils:matrix-eye 1d0))
   (deformation-gradient-strain-increment-inverse
       :accessor mp-deformation-gradient-strain-increment-inverse
       :type MAGICL:MATRIX/DOUBLE-FLOAT
       :initform (cl-mpm/utils:matrix-eye 1d0))
   (gravity
     :type double-float
     :accessor mp-gravity
     :initform 0d0;-9.8d0
     :initarg :gravity)
   (pressure
    :type double-float
    :accessor mp-pressure
    :initform 0d0)
   (pressure-n
    :type double-float
    :accessor mp-pressure-n
    :initform 0d0)
   (delay-pressure
    :type double-float
    :accessor mp-delay-pressure
    :initform 0d0)
   (delay-pressure-n
    :type double-float
    :accessor mp-delay-pressure-n
    :initform 0d0)
   (pressure-stiffness
    :type double-float
    :accessor mp-pressure-stiffness
    :initform 0d0)
   (boundary
    :type double-float
    :accessor mp-boundary
    :initform 0d0)
   (gravity-axis
    :type magicl:matrix/double-float
    :accessor mp-gravity-axis
    :initform (vector-from-list '(0d0 1d0 0d0))
    :initarg :gravity-axis)
   (body-force
     :accessor mp-body-force
     :type MAGICL:MATRIX/DOUBLE-FLOAT
     :initarg :body-force
     :initform (cl-mpm/utils::vector-zeros))
   (displacement-increment
    :accessor mp-displacement-increment
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils::vector-zeros))
   (position-trial
    :accessor mp-position-trial
    ;; :initarg :position
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils:vector-zeros))
   (displacement
    :accessor mp-displacement
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils::vector-zeros))
   (cached-nodes
    :accessor mp-cached-nodes
    :initarg :nc
    :initform (make-array 8 :fill-pointer 0 :element-type 'node-cache :initial-element (make-empty-node-cache)))
   (corners
    :accessor mp-corners
    :initarg :corners
    :initform nil
    ;; (make-array 8 :fill-pointer 8 :element-type 'corner :initial-element (make-corner))
    )
   (p-modulus
    :accessor mp-p-modulus
    :initform 1d0
    )
   (p-modulus-0
    :accessor mp-p-modulus-0
    :initform 1d0)
   (damage
    :accessor mp-damage
    :type DOUBLE-FLOAT
    :initarg :damage
    :initform 0d0)
   (damage-n
    :accessor mp-damage-n
    :type DOUBLE-FLOAT
    :initarg :damage
    :initform 0d0)
   (damage-prev-trial
    :accessor mp-damage-prev-trial
    :type DOUBLE-FLOAT
    :initarg :damage
    :initform 0d0)
   (j-fbar
    :accessor mp-j-fbar
    :initform 1d0)
   (split-depth
    :accessor mp-split-depth
    :type integer
    :initarg :split-depth
    :initform 0)
   (single-particle
    :accessor mp-single-particle
    :type boolean
    :initform nil)
   (fbar-j
    :accessor mp-debug-j
    :type double-float
    :initform 0d0)
   (fbar-j-gather
    :accessor mp-debug-j-gather
    :type double-float
    :initform 0d0)
   (penalty-frictional-force
    :accessor mp-penalty-frictional-force
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils::vector-zeros))
   (penalty-frictional-force-prev
    :accessor mp-penalty-frictional-force-prev
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils::vector-zeros))
   (penalty-normal-force
    :accessor mp-penalty-normal-force
    :type double-float
    :initform 0d0)
   (penalty-friction-stick
    :accessor mp-penalty-friction-stick
    :type boolean
    :initform nil)
   ;;This reports whether we had contact over the course of the last timestep
   (penalty-contact-step
    :accessor mp-penalty-contact-step
    :type boolean
    :initform nil)
   ;;This is for keeping track of whether we will be having contact coming up
   (penalty-contact
    :accessor mp-penalty-contact
    :type boolean
    :initform nil)
   (penalty-contact-point
    :accessor mp-penalty-contact-point
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils::vector-zeros)))
  (:documentation "A single material point"))

;; (defun mp-mass (mp)
;;   (sb-mop:standard-instance-access mp 0))
;; (defun mp-volume (mp)
;;   (sb-mop:standard-instance-access mp 4))
;; (defun mp-volume-0 (mp)
;;   (sb-mop:standard-instance-access mp 5))
;; (defun mp-deformation-gradient (mp)
;;   (sb-mop:standard-instance-access mp 22))

(defclass particle-elastic (particle)
  ((E
    :type double-float
    :accessor mp-E
    :initarg :E)
   (nu
    :type double-float
    :accessor mp-nu
    :initarg :nu)
   (elastic-matrix
    :accessor mp-elastic-matrix
    :type magicl:matrix/double-float)
   (tangent-stiffness
    :accessor mp-tangent-stiffness
    :initform (cl-mpm/utils::tensor-voigt-4th-zeros)
    :type magicl:matrix/double-float)
   (2d-approximation
    :accessor mp-elastic-approximation
    :initarg :elastic-approxmation
    :initform :plane-strain
    :type t
    )
   )
  (:documentation "A Hencky hyperelastic material point"))

(defclass particle-linear-elastic (particle-elastic)
  ()
  (:documentation "A true linear-elastic material point"))

(declaim (ftype (function (double-float double-float) double-float) calculate-bulk-modulus))
(defun calculate-bulk-modulus (E nu)
  (cl-mpm/utils::calculate-bulk-modulus E nu))
(declaim (ftype (function (double-float double-float) double-float) calculate-shear-modulus))
(defun calculate-shear-modulus (E nu)
  (cl-mpm/utils::calculate-shear-modulus E nu))
(declaim (ftype (function (double-float double-float) double-float) calculate-p-wave-modulus))
(defun calculate-p-wave-modulus (E nu)
  (cl-mpm/utils::calculate-p-wave-modulus E nu))

(declaim (ftype (function (particle) double-float) compute-p-modulus))
(defun compute-p-modulus (particle)
  (with-accessors ((E  mp-E)
                   (nu mp-nu))
      particle
    (calculate-p-wave-modulus E nu)))

(defun update-p-modulus (particle)
  (with-accessors ((de mp-elastic-matrix)
                   (E  mp-E)
                   (nu mp-nu)
                   (p mp-p-modulus)
                   (p-0 mp-p-modulus-0))
      particle
    (setf p (compute-p-modulus particle))
    (setf p-0 p)))


(defun update-elastic-matrix (particle)
  (with-accessors ((de mp-elastic-matrix)
                   (dep mp-tangent-stiffness)
                   (E  mp-E)
                   (nu mp-nu)
                   (p mp-p-modulus))
      particle
    (update-p-modulus particle)
    (setf de (cl-mpm/constitutive::linear-elastic-matrix E nu))
    (cl-mpm/utils::copy-into de dep)))

(defmethod (setf mp-E) :after (value (p particle-elastic))
  (update-elastic-matrix p))
(defmethod (setf mp-nu) :after (value (p particle-elastic))
  (update-elastic-matrix p))

(defmethod (setf mp-domain-size) :after (value (p particle))
  )

(defmethod initialize-instance :after ((p particle) &key)
  (with-accessors ((domain mp-domain-size)
                   (domain-true mp-true-domain)
                   (position mp-position)
                   (position-trial mp-position-trial)
                   (gravity-axis mp-gravity-axis)
                   (corners mp-corners))
      p
    ;;(cl-mpm/utils:matrix-copy-into position position-trial)
    (setf position-trial (cl-mpm/utils:vector-copy position))
    (setf gravity-axis (cl-mpm/utils::vector-copy gravity-axis))
    (unless domain-true
      (setf domain-true (cl-mpm/utils::matrix-eye 1d0))
      (setf
       (mtref domain-true 0 0) (varef domain 0)
       (mtref domain-true 1 1) (varef domain 1)
       (mtref domain-true 2 2) (varef domain 2)))))



(defun iterate-over-mp-corners (mp func)
  (declare (particle mp) (function func))
  (when (mp-corners mp)
    (loop for c across (mp-corners mp)
          do (funcall func c))))

(defun reset-corners (mp)
  (when (mp-corners mp)
    (iterate-over-mp-corners
     mp
     (lambda (corner)
       (setf (corner-contact corner) nil)
       (setf (corner-stick corner) nil)
       (setf (corner-penalty-normal-force corner) 0d0)
       (cl-mpm/utils:vector-copy-into
        (corner-penalty-frictional-force-prev corner)
        (corner-penalty-frictional-force corner))))))

(defun compute-friction-force (mp)
  (let ((f (cl-mpm/utils:vector-zeros)))
    (iterate-over-mp-corners
     mp
     (lambda (corner)
       (cl-mpm/fastmaths::fast-.+
        (corner-penalty-frictional-force corner)
        f
        f)))
    f))
(defun compute-normal-force (mp)
  (let ((f 0d0))
    (iterate-over-mp-corners
     mp
     (lambda (corner)
       (incf f (corner-penalty-normal-force corner))))
    f))


(defun finalise-corners (mesh mp)
  (declare (particle mp) (cl-mpm/mesh::mesh mesh))
  (cl-mpm/fastmaths::fast-zero (mp-penalty-frictional-force mp))
  (cl-mpm/fastmaths::fast-zero (mp-penalty-frictional-force-prev mp))
  (setf (mp-penalty-normal-force mp) 0d0
        (mp-penalty-friction-stick mp) nil)
  (iterate-over-mp-corners
   mp
   (lambda (corner)
     (unless (corner-contact corner)
       (cl-mpm/fastmaths:fast-zero (corner-penalty-frictional-force corner))
       (cl-mpm/fastmaths:fast-zero (corner-penalty-frictional-force-prev corner))
       (setf (corner-penalty-normal-force corner) 0d0))

     (cl-mpm/utils::vector-copy-into
      (corner-penalty-frictional-force corner)
      (corner-penalty-frictional-force-prev corner))

     (setf (corner-contact corner) nil)
     (incf (mp-penalty-normal-force mp) (corner-penalty-normal-force corner))
     (setf (mp-penalty-friction-stick mp) (or
                                           (not (mp-penalty-friction-stick mp))
                                           (corner-stick corner)))
     (cl-mpm/fastmaths::fast-.+
      (corner-penalty-frictional-force corner)
      (mp-penalty-frictional-force mp)
      (mp-penalty-frictional-force mp))
     (cl-mpm/fastmaths::fast-.+
      (corner-penalty-frictional-force-prev corner)
      (mp-penalty-frictional-force-prev mp)
      (mp-penalty-frictional-force-prev mp))
     )))


(defmethod reinitialize-instance :after ((p particle) &rest initargs &key)
  (with-accessors ((domain mp-domain-size)
                   (domain-true mp-true-domain)
                   (position mp-position)
                   (position-trial mp-position-trial)
                   (gravity-axis mp-gravity-axis)
                   (corners mp-corners))
      p
    (setf position-trial (cl-mpm/utils:vector-copy position))
    (unless domain-true
      (setf domain-true (cl-mpm/utils::matrix-eye 1d0)))
    (when corners
      (let ((nc (make-array (length corners) :element-type 'corner :initial-element (make-corner))))
        (dotimes (i (length corners))
          (setf (aref nc i) (safe-copy-corner (aref corners i))))
        (setf corners nc)))))

(defmethod initialize-instance :after ((p particle-elastic) &key)
  (update-elastic-matrix p))

(defmethod (setf mp-elastic-approximation) :after (value (p particle-elastic))
  (update-elastic-matrix p))

(defclass particle-fluid (particle)
  ((rest-density
    :accessor mp-rest-density
    :initarg :rest-density
    )
   (stiffness
    :accessor mp-stiffness
    :initarg :stiffness)
   (adiabatic-index
    :accessor mp-adiabatic-index
    :initarg :adiabatic-index)
   (viscosity
    :accessor mp-viscosity
    :initarg :viscosity))
  (:documentation "A fluid material point"))

(defclass particle-viscoelastic (particle-elastic)
  (
   (viscosity
    :accessor mp-viscosity
    :initarg :viscosity)
   )
  (:documentation "A visco-elastic material point"))

(defclass particle-viscoplastic (particle-elastic)
  ((visc-factor
    :accessor mp-visc-factor
    :initarg :visc-factor)
   (visc-power
    :accessor mp-visc-power
    :initarg :visc-power)
   (true-visc
    :accessor mp-true-visc
    :initform 0d0)
   (time-averaged-visc
    :accessor mp-time-averaged-visc
    :initform 0d0)
   )
  (:documentation "A visco-plastic material point"))

(defclass particle-thermal (particle)
  (
   (temperature
    :accessor mp-temperature
    :type DOUBLE-FLOAT
    :initarg :temperature
    :initform 0d0)
   (heat-capacity
    :accessor mp-heat-capacity
    :type DOUBLE-FLOAT
    :initarg :heat-capacity
    :initform 0d0)
   (thermal-conductivity
    :accessor mp-thermal-conductivity
    :type DOUBLE-FLOAT
    :initarg :thermal-conductivity
    :initform 1d0)
   )
  (:documentation "A material point with a thermal properties"))



;; (defclass particle-thermoelastic-damage (particle-elastic particle-damage particle-thermal)
;;   ()
;;   (:documentation "A mp with elastic mechanics with variable thermal fields"))
;; (defclass particle-thermoviscoplastic-damage (particle-viscoplastic particle-damage particle-thermal)
;;   ()
;;   (:documentation "A mp with viscoplastic mechanics with variable thermal fields"))

;; (defclass particle-thermofluid-damage (particle-fluid particle-damage particle-thermal)
;;   ()
;;   (:documentation "A mp with viscoplastic mechanics with variable thermal fields"))
;; (defclass particle-viscoelastic-fracture (particle-viscoelastic particle-fracture)
;;   ()
;;   (:documentation "A viscoelastic mp with fracture mechanics"))


(defun make-particle (nD &optional (constructor 'particle) &rest args &key  (position nil) (volume 1) (mass 1) &allow-other-keys)
  (progn
    (if (eq position nil)
        (setf position (magicl:zeros (list nD 1)))
        (setf position (magicl:from-list (mapcar (lambda (x) (coerce x 'double-float)) position) (list nD 1))))
    (let ((stress-size 3))
      (let ((mp (apply #'make-instance constructor
                      :volume (coerce volume 'double-float)
                      :mass (coerce mass 'double-float)
                      :position position
                      args)))
        (progn
          (setf (mp-domain-size-0 mp) (magicl:scale (mp-domain-size-0 mp) 1d0))
          mp)))))
;; (defun make-particle (nD &rest args &key (constructor 'particle) (pos nil) (volume 1) (mass 1))
;;   (progn
;;     (if (eq pos nil)
;;         (setf pos (magicl:zeros (list nD 1)))
;;         (setf pos (magicl:from-list (mapcar (lambda (x) (coerce x 'double-float)) pos) (list nD 1))))
;;     (let ((stress-size 3))
;;       (make-instance constructor
;;                      :nD nD
;;                      :volume (coerce volume 'double-float)
;;                      :mass (coerce mass 'double-float)
;;                      :position pos))))
(defun make-particle-elastic (nD E nu &key (pos nil) (volume 1) (mass 1))
    (let ((p (make-particle nD 'particle-elastic :position pos :volume volume :mass mass) ))
        (progn
            (setf (mp-E p) E)
            (setf (mp-nu p) nu)
        p)))

(defgeneric estimate-stiffness (mp)
    (:documentation "Estimate stiffness P-wave at current state"))

(defun estimate-stiffness-hencky (mp)
  (*
   (the double-float (/ 1d0 (cl-mpm/particle::mp-deformation-jacobian-strain mp)))
   ;; (the double-float (/ 1d0 (cl-mpm/fastmaths::det-3x3 (cl-mpm/particle::mp-deformation-gradient mp))))
   (the double-float (estimate-log-enhancement mp))
   (the double-float (mp-p-modulus-0 mp))))

(defmethod estimate-stiffness ((mp particle-elastic))
  (estimate-stiffness-hencky mp))

(defmethod estimate-stiffness ((mp particle-linear-elastic))
  (mp-p-modulus-0 mp))

(declaim (ftype (function (particle) double-float)
                estimate-log-enhancement
                ))
(defun estimate-log-enhancement (particle)
  (with-accessors ((def-inc mp-deformation-gradient-increment)
                   (def mp-deformation-gradient)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (eps mp-strain))
      particle
    (declare (double-float j))
    ;; (multiple-value-bind (l v) (cl-mpm/utils::eig  (cl-mpm/utils::voight-to-matrix eps))
    ;;   (let ((lmax (reduce #'min l)))
    ;;     (the double-float (expt (the double-float (exp (- lmax))) 1))))
    ;; (multiple-value-bind (s1 s2 s3) (cl-mpm/fastmaths::eigenvalues-3x3 eps)
    ;;   (declare (double-float s1 s2 s3))
    ;;   (let ((lmax (min s1 s2 s3)))
    ;;     (format t "~E ~E ~E~%" s1 s2 s3)
    ;;     (the double-float (expt (the double-float (exp (- lmax))) 1))))
    (let ((lmax (cl-mpm/fastmaths::min-eigenvalue-3x3 eps)))
      ;; (the double-float (expt (the double-float (exp (- lmax))) 1))
      (* 
       (the double-float (expt (the double-float (exp (- lmax))) 1))
       (-
        1d0
        lmax))
      ;; (the double-float (expt (the double-float (exp (- lmax))) 1))
      ;; (-
      ;;  (the double-float (expt (the double-float (exp (- lmax))) 1))
      ;;  (/ lmax j))
      )))


(defgeneric constitutive-model (mp elastic-trial-strain dt)
    (:documentation "Compute new stress state given elastic strain")
    (:method (mp strain dt)
        (magicl:scale strain 0)))

(defmethod constitutive-model ((mp particle-elastic) strain dt)
  "Strain intergrated elsewhere, just using elastic tensor"
  (with-slots ((de elastic-matrix)
               (stress stress)
               (stress-kirchoff stress-kirchoff))
      mp
    (cl-mpm/constitutive::linear-elastic-mat strain de stress-kirchoff)))


(defclass particle-elastic-inc (particle-elastic)
  ()
  (:documentation "A linear-elastic material point"))
(defmethod constitutive-model ((mp particle-elastic-inc) strain dt)
  "Strain intergrated elsewhere, just using elastic tensor"
  (with-slots ((E E)
               (nu nu)
               (de elastic-matrix)
               (stress stress)
               (strain-rate strain-rate)
               (velocity-rate velocity-rate)
               (vorticity vorticity)
               (def deformation-gradient)
               )
      mp
    ;; Non-objective stress intergration
    ;; (cl-mpm/fastmaths::fast-.+
    ;;  stress
    ;;  (cl-mpm/constitutive::linear-elastic-mat strain-rate de))
    (magicl:.+ stress (magicl:@ de strain-rate))
    ))
(defclass particle-elastic-jaumann (particle-elastic)
  ()
  (:documentation "A linear-elastic material point"))
(defmethod constitutive-model ((mp particle-elastic-jaumann) strain dt)
  "Strain intergrated elsewhere, just using elastic tensor"
  (with-slots ((E E)
               (nu nu)
               (de elastic-matrix)
               (stress stress)
               (strain-rate strain-rate)
               (velocity-rate velocity-rate)
               (vorticity vorticity)
               (def deformation-gradient)
               )
      mp
    ;;Jaumann rate equation
    (cl-mpm/fastmaths::fast-.+
     stress
     (objectify-stress-jaumann
      (cl-mpm/constitutive::linear-elastic-mat strain-rate de)
      stress
      vorticity))
    ))
(defclass particle-elastic-truesdale (particle-elastic)
  ()
  (:documentation "A linear-elastic material point"))
(defmethod constitutive-model ((mp particle-elastic-truesdale) strain dt)
  "Strain intergrated elsewhere, just using elastic tensor"
  (with-slots ((E E)
               (nu nu)
               (de elastic-matrix)
               (stress stress)
               (strain-rate strain-rate)
               (velocity-rate velocity-rate)
               (vorticity vorticity)
               (def deformation-gradient)
               )
      mp
    ;; Truesdale rate
    (cl-mpm/fastmaths::fast-.+
     stress
     (objectify-stress-kirchoff-truesdale
      (cl-mpm/constitutive::linear-elastic-mat strain-rate de)
      stress
      strain-rate))
    ))
(defclass particle-elastic-logspin (particle-elastic)
  ()
  (:documentation "A linear-elastic material point"))
(defmethod constitutive-model ((mp particle-elastic-logspin) strain dt)
  "Strain intergrated elsewhere, just using elastic tensor"
  (with-slots ((E E)
               (nu nu)
               (de elastic-matrix)
               (stress stress-kirchoff)
               (strain-rate strain-rate)
               (D stretch-tensor)
               (vorticity vorticity)
               (def deformation-gradient))
      mp
    (let (
          ;; (strain-rate (magicl:scale strain-rate (/ 1d0 dt)))
          ;; (vorticity (magicl:scale vorticity (/ 1d0 dt)))
          )
      (cl-mpm/fastmaths::fast-.+
       stress
       (objectify-stress-logspin
        (cl-mpm/constitutive::linear-elastic-mat strain-rate de)
        stress
        def
        vorticity
        ;; strain-rate
        D
        )))
    ))

(defmethod constitutive-model ((mp particle-fluid) strain dt)
  "Strain intergrated elsewhere, just using elastic tensor"
  (with-slots ((viscosity viscosity)
               (mass mass)
               (volume volume)
               (rest-density rest-density)
               (stiffness stiffness)
               (adiabatic-index adiabatic-index)
               )
      mp
    (let* ((density (/ mass volume))
           (pressure (* stiffness (expt (- (/ density rest-density) 1) adiabatic-index))))
      (cl-mpm/constitutive:newtonian-fluid strain pressure viscosity))))

(defmethod constitutive-model ((mp particle-viscoelastic) strain dt)
  "Function for modelling stress intergrated viscoelastic maxwell material"
  (with-slots ((E E)
               (nu nu)
               (viscosity viscosity)
               (strain-rate strain-rate) ;Note strain rate is actually strain increment through dt
               (vorticity vorticity)
               (stress stress))
      mp
    (cl-mpm/constitutive:maxwell strain-rate stress E nu viscosity dt vorticity)))

(defmethod constitutive-model ((mp particle-viscoplastic) strain dt)
  "Function for modeling stress intergrated viscoplastic norton-hoff material"
  (with-slots ((E E)
               (nu nu)
               (de elastic-matrix)
               (visc-factor visc-factor)
               (visc-power visc-power)
               (strain-rate strain-rate) ;Note strain rate is actually strain increment through dt
               (velocity-rate velocity-rate) ;Note strain rate is actually strain increment through dt
               (strain-plastic strain-plastic)
               (def deformation-gradient)
               (vorticity vorticity)
               (D stretch-tensor)
               (stress stress)
               (temp true-visc)
               (eng-strain-rate eng-strain-rate)
               )
      mp
    (declare (double-float E visc-factor visc-power))
    (let* ((eng-strain-rate (cl-mpm/fastmaths::fast-.* (magicl:map (lambda (x) (* x (exp x))) strain) velocity-rate
                                                  (cl-mpm/utils:voigt-from-list '(1d0 1d0 1d0 0.5d0 0.5d0 0.5d0))))
          (viscosity (cl-mpm/constitutive::glen-viscosity-strain eng-strain-rate visc-factor visc-power))
          ;(viscosity (cl-mpm/constitutive::glen-viscosity-stress stress visc-factor visc-power))
          )
      ;; stress
      (setf temp viscosity)
      (cl-mpm/fastmaths::fast-.+
       stress
       (objectify-stress-logspin
        (if (> viscosity 0d0)
            (cl-mpm/constitutive::maxwell strain-rate stress E nu de viscosity dt)
            (cl-mpm/constitutive::linear-elastic-mat strain-rate de))
        stress
        def
        vorticity
        D
        )))))

(defgeneric post-stress-step (mesh mp dt)
  (:documentation "This step gets called after full stress state resolved and allows for other processing"))

(defmethod post-stress-step (mesh mp dt)
  ())

;; (declaim (inline assemble-vorticity-matrix)
;;          (ftype (function (magicl:matrix/double-float)
;;                           magicl:matrix/double-float
;;                           ) assemble-vorticity-matrix))
(defun assemble-vorticity-matrix (vorticity)
  (let ((dx (magicl:tref vorticity 0 0))
        (dy (magicl:tref vorticity 1 0))
        (dxdy (magicl:tref vorticity 2 0))
        )
    (declare (double-float dx dy dxdy))
    (cl-mpm/utils::matrix-from-list (list dx dxdy 0d0
                                          (- dxdy) dy 0d0
                                          0d0 0d0 0d0))))

(defun objectify-stress (mp)
  (cl-mpm/particle:mp-stress mp))

(defun objectify-stress-jaumann (stress-inc stress vorticity)
  (magicl:.-
   stress-inc
   (matrix-to-voight
    (magicl::.- (magicl:@ (voight-to-matrix stress) (assemble-vorticity-matrix vorticity))
                (magicl:@ (assemble-vorticity-matrix vorticity) (voight-to-matrix stress)))))
             )

(defun objectify-stress-kirchoff-truesdale (stress-inc stress velocity-rate)
  (magicl:.-
   stress-inc
   (matrix-to-voight
    (magicl::.- (magicl:@ (voight-to-matrix stress) (voight-to-matrix velocity-rate))
                (magicl:@ (voight-to-matrix velocity-rate) (voight-to-matrix stress))
                ))))

;; (declaim (inline objectify-stress-logspin)
;;          (ftype (function (magicl:matrix/double-float
;;                            magicl:matrix/double-float
;;                            magicl:matrix/double-float
;;                            magicl:matrix/double-float
;;                            magicl:matrix/double-float
;;                            )
;;                           magicl:matrix/double-float
;;                           )
;;                 objectify-stress-logspin))
(defun objectify-stress-logspin (stress-inc stress def vorticity D)
    (let ((b (magicl:@ def (cl-mpm/utils:transpose def)))
          ;; (omega (assemble-vorticity-matrix vorticity))
          (omega (magicl:scale! (magicl:.- D (cl-mpm/utils:transpose D)) 0.5d0))
          (D (magicl:scale! (cl-mpm/fastmaths::fast-.+ D (cl-mpm/utils:transpose D)) 0.5d0))
          ;; (D (cl-mpm/utils::voigt-to-matrix D))
          )
        (multiple-value-bind (l v) (cl-mpm/utils::eig b)
          (loop for i from 0 to 2
                do (loop for j from 0 to 2
                         do
                            ;;For all the pairs of eigenvalues
                            (when (not (= i j))
                              (let ((l_i (nth i l))
                                    (l_j (nth j l))
                                    (v_i (magicl:column v i))
                                    (v_j (magicl:column v j)))
                                ;; (declare (double-float l_i l_j)
                                ;;          (magicl:matrix/double-float v_i v_j))
                                ;;When the eigenvalues are distinct
                                (when (and
                                       ;;When they are nonzero
                                       (> (abs (- l_i l_j)) 1d-6)
                                       )
                                  ;; When we have pairs of unique nonzero eigenvalues
                                  (setf omega
                                        (cl-mpm/fastmaths::fast-.+ omega
                                                   (magicl:scale!
                                                    (magicl:@
                                                     (magicl:@
                                                      v_i
                                                      (cl-mpm/utils:transpose v_i))
                                                     D
                                                     (magicl:@
                                                      v_j
                                                      (cl-mpm/utils:transpose v_j)))
                                                    (+
                                                     (/ (+ 1d0 (/ l_i l_j)) (- 1d0 (/ l_i l_j)))
                                                     (/ 2d0 (the double-float (log (/ l_i l_j)))))
                                                    )))
                                  ))))))
      (magicl:.-
       stress-inc
       (cl-mpm/utils::matrix-to-voight
        (magicl::.- (magicl:@ (cl-mpm/utils::voight-to-matrix stress) omega)
                    (magicl:@ omega (cl-mpm/utils::voight-to-matrix stress)))))
      ))



(defun matrix-sqrt (mat)
  (multiple-value-bind (l v) (cl-mpm/utils::eig mat)
    (magicl:@ v
              (cl-mpm/utils::matrix-from-list
               (list
                (the double-float (sqrt (the double-float (nth 0 l)))) 0d0 0d0
                0d0 (the double-float (sqrt (the double-float (nth 1 l)))) 0d0
                0d0 0d0 (the double-float (sqrt (the double-float (nth 2 l))))
                ))
              (cl-mpm/utils:transpose v)
              )))


;; (defclass particle-elastic-damage-ideal (particle-concrete)
;;   )




(defclass particle-damage-fundemental ()
  ())
(defclass particle-damage (particle particle-damage-fundemental)
  ((local-damage
    :accessor mp-local-damage
    :type DOUBLE-FLOAT
    :initform 0d0)
   (local-damage-increment
    :accessor mp-local-damage-increment
    :type DOUBLE-FLOAT
    :initarg :damage-y
    :initform 0d0)
   (damage-increment
    :accessor mp-damage-increment
    :type DOUBLE-FLOAT
    :initform 0d0)
   (undamaged-stress
    :accessor mp-undamaged-stress
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils:voigt-zeros))
   (initiation-stress
    :accessor mp-initiation-stress
    :type DOUBLE-FLOAT
    :initarg :initiation-stress
    :initform 0d0)
   (critical-stress
    :accessor mp-critical-stress
    :type DOUBLE-FLOAT
    :initarg :critical-stress
    :initform 0d0)
   (damage-rate
    :accessor mp-damage-rate
    :type DOUBLE-FLOAT
    :initarg :damage-rate
    :initform 0d0)
   (critical-damage
    :accessor mp-critical-damage
    :type DOUBLE-FLOAT
    :initarg :critical-damage
    :initform 1d0)
   (damage-ybar
    :accessor mp-damage-ybar
    :type DOUBLE-FLOAT
    :initform 0d0
    :initarg :damage-ybar)
   (damage-ybar-instant
    :accessor mp-damage-ybar-instant
    :type DOUBLE-FLOAT
    :initform 0d0)
   (damage-ybar-instant-n
    :accessor mp-damage-ybar-instant-n
    :type DOUBLE-FLOAT
    :initform 0d0)
   (damage-ybar-n
    :accessor mp-damage-ybar-n
    :type DOUBLE-FLOAT
    :initform 0d0
    :initarg :damage-ybar)

   (damage-ybar-res
    :accessor mp-damage-ybar-res
    :type DOUBLE-FLOAT
    :initform 0d0)
   (damage-ybar-res-n
    :accessor mp-damage-ybar-res-n
    :type DOUBLE-FLOAT
    :initform 0d0)

   (damage-ybar-prev
    :accessor mp-damage-ybar-prev
    :type DOUBLE-FLOAT
    :initform 0d0
    :initarg :damage-ybar-prev)
   (damage-y-local
    :accessor mp-damage-y-local
    :type DOUBLE-FLOAT
    :initform 0d0
    :initarg :damage-y
    )
   (damage-y-local-prev
    :accessor mp-damage-y-local-prev
    :type DOUBLE-FLOAT
    :initform 0d0
    :initarg :damage-y)
   (time-averaged-ybar
    :accessor mp-time-averaged-ybar
    :initform 1d0)
   (time-averaged-damage-inc
    :accessor mp-time-averaged-damage-inc
    :initform 1d0)
   (time-averaged-counter
    :accessor mp-time-averaged-counter
    :initform 0d0)
   (local-length
    :accessor mp-local-length
    :type DOUBLE-FLOAT
    :initarg :local-length
    :initform 1d0)
   (local-length-damaged
    :accessor mp-local-length-damaged
    :type DOUBLE-FLOAT
    :initarg :local-length-damaged
    :initform 1d0)
   (true-local-length
    :accessor mp-true-local-length
    :type DOUBLE-FLOAT
    :initarg :local-length
    :initform 1d0)
   (damage-position
    :accessor mp-damage-position
    :initform nil
    )
   (average-damage
    :accessor mp-av-damage
    :type DOUBLE-FLOAT
    :initform 0d0)
   (average-damage-gradient
    :accessor mp-av-damage-gradient
    :type MAGICL:MATRIX/DOUBLE-FLOAT
    :initform (cl-mpm/utils:vector-zeros))
   (enable-damage
    :accessor mp-enable-damage
    :initarg :enable-damage
    :initform t)
   (damage-domain-update-rate
    :accessor mp-damage-domain-update-rate
    :initarg :damage-domain-rate
    :initform 0d0)
   (buoyancy-gimp-length
    :accessor mp-buoyancy-gimp-length
    :initform 0d0)
   (undamaged-tangent-stiffness
    :accessor mp-undamaged-tangent-stiffness
    :initform (cl-mpm/utils::tensor-voigt-4th-zeros)
    :type magicl:matrix/double-float)
   (mp-local-list
    :accessor mp-local-list
    :initform (make-array 0 :fill-pointer 0 :adjustable t)))
  (:documentation "A material point with a damage tensor"))





(defgeneric reset-loadstep-mp (mp)
  (:documentation "Finalise a dynamic relaxation loadstep, setting converged values to previous values"))

(defmethod reset-loadstep-mp ((mp particle))
  (with-accessors ((strain cl-mpm/particle:mp-strain)
                   (strain-n cl-mpm/particle:mp-strain-n)
                   (disp cl-mpm/particle::mp-displacement-increment)
                   (def    cl-mpm/particle:mp-deformation-gradient)
                   (def-0 cl-mpm/particle::mp-deformation-gradient-0)
                   (df-inc    cl-mpm/particle::mp-deformation-gradient-increment)
                   (j-n cl-mpm/particle::mp-deformation-jacobian-strain-n)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (volume    cl-mpm/particle::mp-volume)
                   (volume-n    cl-mpm/particle::mp-volume-n)
                   (pressure    cl-mpm/particle::mp-pressure)
                   (pressure-n  cl-mpm/particle::mp-pressure-n)
                   (delay-pressure    cl-mpm/particle::mp-delay-pressure)
                   (delay-pressure-n  cl-mpm/particle::mp-delay-pressure-n)
                   (position    cl-mpm/particle::mp-position)
                   (position-trial    cl-mpm/particle::mp-position-trial)
                   (fric-force cl-mpm/particle::mp-penalty-frictional-force)
                   (fric-force-n cl-mpm/particle::mp-penalty-frictional-force-prev))
      mp
    (cl-mpm/utils:matrix-copy-into def-0 def)
    (cl-mpm/utils:matrix-copy-into (cl-mpm/utils:matrix-eye 1d0) df-inc)
    (cl-mpm/utils:voigt-copy-into strain-n strain)
    (cl-mpm/utils:vector-copy-into position position-trial)
    ;; (cl-mpm/utils:vector-copy-into fric-force-n fric-force)
    (cl-mpm/particle::reset-corners mp)
    (setf delay-pressure delay-pressure-n)
    (setf pressure pressure-n)
    (setf volume volume-n)
    (setf j j-n)
    ))

(defgeneric new-loadstep-mp (mp)
  (:documentation "Finalise a dynamic relaxation loadstep, setting converged values to previous values"))

(defmethod new-loadstep-mp ((mp particle))
  (with-accessors ((strain cl-mpm/particle:mp-strain)
                   (strain-n cl-mpm/particle:mp-strain-n)
                   (disp cl-mpm/particle::mp-displacement-increment)
                   (def    cl-mpm/particle:mp-deformation-gradient)
                   (def-0 cl-mpm/particle::mp-deformation-gradient-0)
                   (df-inc    cl-mpm/particle::mp-deformation-gradient-increment)
                   (volume    cl-mpm/particle::mp-volume)
                   (volume-n    cl-mpm/particle::mp-volume-n)
                   (position    cl-mpm/particle::mp-position)
                   (position-trial    cl-mpm/particle::mp-position-trial)
                   (j-n cl-mpm/particle::mp-deformation-jacobian-strain-n)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (fric-force cl-mpm/particle::mp-penalty-frictional-force)
                   (p-wave cl-mpm/particle::mp-p-modulus)
                   (fric-force-n cl-mpm/particle::mp-penalty-frictional-force-prev))
      mp
    (cl-mpm/utils:matrix-copy-into def def-0)
    (cl-mpm/utils:matrix-copy-into (cl-mpm/utils:matrix-eye 1d0) df-inc)
    (cl-mpm/utils:voigt-copy-into strain strain-n)
    ;; (cl-mpm/utils:vector-copy-into fric-force fric-force-n)
    (cl-mpm/utils:vector-copy-into position position-trial)
    (setf p-wave (estimate-stiffness mp))
    (setf j-n j)
    (setf volume-n volume)))

(defmethod new-loadstep-mp ((mp particle-damage))
  (with-accessors ((strain cl-mpm/particle:mp-strain)
                   (strain-n cl-mpm/particle:mp-strain-n)
                   (disp cl-mpm/particle::mp-displacement-increment)
                   (def    cl-mpm/particle:mp-deformation-gradient)
                   (def-0 cl-mpm/particle::mp-deformation-gradient-0)
                   (df-inc    cl-mpm/particle::mp-deformation-gradient-increment)
                   (ybar    cl-mpm/particle::mp-damage-ybar)
                   (ybar-prev    cl-mpm/particle::mp-damage-ybar-prev)
                   (damage    cl-mpm/particle::mp-damage)
                   (damage-n    cl-mpm/particle::mp-damage-n)
                   (y    cl-mpm/particle::mp-damage-y-local)
                   (y-prev    cl-mpm/particle::mp-damage-y-local-prev)
                   (volume    cl-mpm/particle::mp-volume)
                   (volume-n    cl-mpm/particle::mp-volume-n)
                   (delay-pressure   cl-mpm/particle::mp-delay-pressure)
                   (delay-pressure-n cl-mpm/particle::mp-delay-pressure-n)
                   (pressure   cl-mpm/particle::mp-pressure)
                   (pressure-n cl-mpm/particle::mp-pressure-n)
                   )
      mp
    ;; (cl-mpm/utils:matrix-copy-into def def-0)
    ;; (cl-mpm/utils:matrix-copy-into (cl-mpm/utils:matrix-eye 1d0) df-inc)
    ;; (cl-mpm/utils:voigt-copy-into strain strain-n)
    ;; (cl-mpm/fastmaths:fast-zero disp)
    (setf ybar-prev ybar)
    (setf y-prev y)
    (setf damage-n damage)
    (setf delay-pressure-n delay-pressure)
    (setf pressure-n pressure)
    (call-next-method)))




(defgeneric compute-mp-energy-release (mp))
(defmethod compute-mp-energy-release ((mp cl-mpm/particle::particle))
  0d0)


(defun p-wave-from-tangent (mp tang &key (min-inelastic-ratio 1d-6))
  (declare (double-float min-inelastic-ratio))
  (let ()
    (max
     (* min-inelastic-ratio (cl-mpm/particle::compute-p-modulus mp))
     (max
      (cl-mpm/utils::mtref tang 0 0)
      (cl-mpm/utils::mtref tang 1 1)
      ;; (cl-mpm/fastmaths::dot nxy (cl-mpm/fastmaths::fast-@-arb-arb tang nxy :res temp))
      ;; (cl-mpm/fastmaths::dot nyx (cl-mpm/fastmaths::fast-@-arb-arb tang nyx :res temp))
      ))))
