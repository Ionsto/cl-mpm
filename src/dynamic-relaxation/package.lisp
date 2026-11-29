(defpackage :cl-mpm/dynamic-relaxation
  (:use :cl)
  (:export
   #:estimate-energy-norm
   #:estimate-power-norm
   #:estimate-oobf
   #:converge-quasi-static))
(in-package :cl-mpm/dynamic-relaxation)
(declaim #.cl-mpm/settings:*optimise-setting*)



(defclass mpm-sim-dr (cl-mpm/aggregate::mpm-sim-aggregated)
  ((dt-loadstep
    :initform 1d0
    :initarg :dt-loadstep
    :accessor sim-dt-loadstep)
   (damping-scale
    :initform 1d0
    :initarg :damping-scale
    :accessor sim-damping-scale)
   (convergence-critera
    :initform 1d-3
    :initarg :conv-crit
    :accessor sim-convergence-critera)
   (kinetic-damping
    :initform nil
    :accessor sim-kinetic-damping)
   (solve-count
    :initform 0
    :accessor sim-solve-count)
   (mass-update-count
    :initform 1
    :accessor sim-mass-update-count
    :initarg :mass-update-count)
   (damping-update-count
    :initform 1
    :accessor sim-damping-update-count
    :initarg :damping-update-count)
   (ke
    :initform 0d0
    :accessor sim-ke)
   (ke-prev
    :initform 0d0
    :accessor sim-ke-prev)
   (inertia-critera
    :initform nil
    :initarg :inertia-criteria
    :accessor sim-inertia-criteria)
   (tangent-average-factor
    :initform 0.5d0
    :initarg :tangent-average-factor
    :accessor sim-tangent-average-factor)
   )
  (:default-initargs
   :vel-algo :QUASI-STATIC)
  (:documentation "DR psudo-linear step with update stress last update"))

(defclass mpm-sim-dr-damage (mpm-sim-dr cl-mpm/damage::mpm-sim-damage)
  ((damage-conv-criteria
    :initform 1d-3
    :initarg :damage-conv-crit
    :accessor sim-damage-conv-criteria)
   )
  (:documentation "DR-damage mixin"))

(defclass mpm-sim-dr-ul (mpm-sim-dr cl-mpm/aggregate::mpm-sim-aggregated)
  ((initial-setup
    :initform nil
    :accessor sim-initial-setup)
   (mass-matrix-form
    :initform :P-WAVE
    :initarg :mass-matrix
    :accessor sim-mass-matrix-form))
  (:documentation "DR solved quasi-static implicit mpm"))

(defclass mpm-sim-dr-dynamic (mpm-sim-dr-ul mpm-sim-dr-damage)
  ((enable-dynamics
    :initform t
    :accessor sim-enable-dynamics)
   (true-damping
    :initform 0d0
    :accessor sim-true-damping))
  (:documentation "DR implicit-dynamic mpm base class"))


(defclass mpm-sim-quasi-static (mpm-sim-dr-ul)
  ()
  (:documentation "DR implicit quasi-static wrapper class"))


(defclass mpm-sim-dr-paper (mpm-sim-dr-ul)
  ()
  (:documentation "DR implicit quasi-static wrapper class"))

(defclass mpm-sim-implict-dynamic (mpm-sim-dr-dynamic)
  ((sub-stepping
    :initform nil
    :accessor sim-sub-stepping))
  (:default-initargs
   :vel-algo :TBLEND)
  (:documentation "DR implicit-dynamic wrapper class - acts just like an explicit solver"))

(defclass mpm-sim-dr-usf (mpm-sim-dr)
  ()
  (:documentation "DR explicit-dynamics with damage"))

(defclass mpm-sim-dr-damage-usf (mpm-sim-dr-damage)
  ()
  (:documentation "DR explicit-dynamics with damage"))

(defclass mpm-sim-dr-damage-ul (mpm-sim-dr-ul mpm-sim-dr-damage)
  ()
  (:documentation "DR implicit damage"))

(defclass mpm-sim-dr-multigrid (mpm-sim-dr-damage-ul cl-mpm::mpm-sim-multigrid)
  ()
  (:documentation "Dynamic relaxation with multigrid"))

;; (defclass mpm-sim-dr-multigrid (mpm-sim-dr-ul cl-mpm::mpm-sim-multigrid)
;;   ()
;;   (:documentation "Dynamic relaxation with multigrid"))



(define-condition non-convergence-error (cl-mpm/errors:error-simulation)
  ((text :initarg :text :reader text)
   (ke-norm :initarg :ke-norm :reader ke-norm)
   (oobf-norm :initarg :oobf-norm :reader oobf-norm)))

(define-condition error-damage-criteria (non-convergence-error)
  ((max-damage-inc :initarg :max-damage-inc :reader max-damage-inc)))

(define-condition error-plastic-criteria (non-convergence-error)
  ((max-plastic-inc :initarg :max-plastic-inc :reader max-plastic-inc)))

(define-condition error-inertia-criteria (non-convergence-error)
  ((inertia-norm :initarg :inertia-norm :reader inertia-norm)))

(define-condition error-velocity-criteria (non-convergence-error)
  ((velocity :initarg :velocity :reader velocity)))

(define-condition error-deformation-gradient (non-convergence-error)
  ((def-grad :initarg :deformation-gradient :reader def-grad)))

(define-condition error-damage-localisation (non-convergence-error)
  ((y-conv :initarg :y-conv :reader y-conv)))
