(defpackage :cl-mpm/examples/damage/fragmentation
  (:use :cl
   :cl-mpm/example
        :cl-mpm/utils))
(in-package :cl-mpm/examples/damage/fragmentation)

;; (sb-ext:restrict-compiler-policy 'speed  3 3)
;; (sb-ext:restrict-compiler-policy 'debug  0 0)
;; (sb-ext:restrict-compiler-policy 'safety 0 0)
(sb-ext:restrict-compiler-policy 'speed  0 0)
(sb-ext:restrict-compiler-policy 'debug  3 3)
(sb-ext:restrict-compiler-policy 'safety 3 3)
;; (defmethod cl-mpm/dynamic-relaxation::damage-increment-criteria ((sim cl-mpm/dynamic-relaxation::mpm-sim-dr-ul))
;;   (cl-mpm/dynamic-relaxation::damage-increment-criteria sim))

(declaim (notinline plot-domain))


(defmethod cl-mpm/damage::damage-model-calculate-y ((mp cl-mpm/particle::particle-plastic-damage-frictional) dt)
  (with-accessors ((strain cl-mpm/particle::mp-strain)
                   (undamaged-stress cl-mpm/particle::mp-undamaged-stress)
                   (E cl-mpm/particle::mp-e)
                   (de cl-mpm/particle::mp-elastic-matrix)
                   (y cl-mpm/particle::mp-damage-y-local)
                   (angle cl-mpm/particle::mp-friction-angle)
                   (def cl-mpm/particle::mp-deformation-gradient)
                   (model cl-mpm/particle::mp-friction-model)
                   (pd-inc cl-mpm/particle::mp-plastic-damage-evolution)
                   (ps-vm cl-mpm/particle::mp-strain-plastic-vm))
      mp
    (let ((stress
            undamaged-stress
            ;; (cl-mpm/fastmaths:fast-scale-voigt undamaged-stress (/ 1d0 (cl-mpm/fastmaths:det-3x3 def)))
                  )
          (ps-y (sqrt (* E (expt ps-vm 2))))
          )
      (setf
       y
       (+
        (if pd-inc ps-y 0d0)
        (ecase model
          (:SE (cl-mpm/damage::tensile-energy-norm strain e de))
          (:RANKINE (cl-mpm/damage::criterion-rankine stress))
          (:RANKINE-SMOOTH (cl-mpm/damage::criterion-rankine-smooth stress))
          (:PRINC-STRAIN (cl-mpm/damage::criterion-max-principal-strain strain e))
          (:PRINC-STRESS (cl-mpm/damage::criterion-max-principal-stress stress))
          (:DP (cl-mpm/damage::drucker-prager-criterion stress angle))
          (:MC (cl-mpm/damage::criterion-mohr-coloumb-stress-tensile stress angle))
          (:MCR (cl-mpm/damage::criterion-mohr-coloumb-rankine-stress-tensile stress angle))
          ))))))


(defun plot-domain ()
  (when *sim*
    (cl-mpm/plotter:simple-plot
     *sim*
     :plot :deformed
     :trial t
     :colour-func (lambda (mp) (cl-mpm/particle::mp-damage mp)))))


(declaim (notinline setup))
(defun setup (&key
                (refine 1)
                (mps 3)
                (enable-fbar t)
                (multigrid-refines 0)
                (gf 10d0)
                (kt (- 1d0 1d-6))
                (kc 0d0)
                (angle 40d0)
                (angle-r 10d0)
                (oversize-factor (- 1d0 1d-3))
                (local-length 0.01d0)
                (epsilon-scale 1d1)
                (initial-velocity 0d0)
                (model :MCR)
                )
  (let* ((width 2d0)
         (domain-height 10d0)
         (domain-width 10d0)
         (h (/ 1d0 refine))
         (offset (* 0.5d0 (- domain-width width)))
         (density 1d3)
         (E 1d7)
         (nu 0.240d0)
         (domain-size (list domain-width domain-height))
         (element-count (mapcar (lambda (x) (round x h)) domain-size))
         (block-size (list width width)))
    (format t "Mesh size ~E~%" h)
    (setf
     *sim*
     (cl-mpm/setup::make-simple-sim
      h
      element-count
      :sim-type
       ;; 'cl-mpm/dynamic-relaxation::mpm-sim-dr-damage-ul
       ;; 'cl-mpm/damage::mpm-sim-agg-damage
       ;; 'cl-mpm/dynamic-relaxation::mpm-sim-implict-dynamic
       'cl-mpm/dynamic-relaxation::mpm-sim-dr-dynamic
      :args-list
      (list
       :enable-aggregate t
       :ghost-factor nil
       :enable-split t
       :max-split-depth 3
       :split-factor (* 1d0 (sqrt 2) (/ 1d0 mps))
       :enable-fbar enable-fbar
       :enable-length-localisation t
       :vel-algo :TBLEND
       ;; :gravity 0d0
       )))

    (setf h (cl-mpm/mesh:mesh-resolution (cl-mpm:sim-mesh *sim*)))
    (let* (;; (init-stress (cl-mpm/damage::mohr-coloumb-coheasion-to-tensile 40d3 angle))
           (init-stress 100d3)
           ;; (L 10d-3)
           ;; (L h)
           ;(L local-length)
           (L (* 2d0 h))
           (ductility 10d0)
           ;; (ductility (cl-mpm/damage::estimate-ductility-jirsek2004 gf L init-stress E))
           )
      (format t "Ductility ~E~%" ductility)
      (format t "Init stress ~E~%" init-stress)
      (assert (> ductility 1d0))
      (pprint block-size)
      (pprint (mapcar (lambda (e) (* (/ e h) mps)) block-size))
      (cl-mpm:add-mps
       *sim*
       (cl-mpm/setup:make-block-mps
                                        ;(list (* 0.5d0 (- domain-width width)) (- domain-height (* 2d0 width)))
        (list (* 0.5d0 (- domain-width width)) 2d0)
        block-size
        (mapcar (lambda (e) (* (/ e h) mps)) block-size)
        density

        'cl-mpm/particle::particle-plastic-damage-frictional
        :E E
        :nu nu
        :local-length L
        :ductility ductility
        :friction-angle (cl-mpm/utils:deg-to-rad angle)
        :residual-friction (cl-mpm/utils:deg-to-rad angle-r)
        :initiation-stress init-stress
        :oversize oversize-factor
        :kt-res-ratio kt
        :kc-res-ratio kc
        :psi (cl-mpm/utils:deg-to-rad angle-r)
        :plastic-damage-evolution nil
        ;; :residual-strength (- 1d0 1d-3)
        ;; :delay-time 1d0
        ;; :delay-exponent 1d0
        )
       ))
    (cl-mpm::iterate-over-mps
     (cl-mpm:sim-mps *sim*)
     (lambda (mp)
       (setf (varef (cl-mpm/particle::mp-velocity mp) 1) initial-velocity)))
    (cl-mpm/setup::set-mass-filter *sim* density :proportion 1d-15)
    (cl-mpm/setup::setup-bcs
     *sim*
     :left '(0 nil nil)
     :right '(0 nil nil)
     :bottom '(nil 0 nil))

    (let* ((friction 0d0)
           (normal (cl-mpm/utils:vector-from-list '(0d0 1d0 0d0)))
           (epsilon (* (cl-mpm/particle::calculate-p-wave-modulus E nu) epsilon-scale)))
      (defparameter *penalty*
        (cl-mpm/penalty::make-bc-penalty-distance-point
         *sim*
         normal
         (cl-mpm/utils:vector-from-list (list (* 0.5d0 domain-width) 1d0 0d0))
         domain-width
         epsilon
         friction
         0d0))
      )
    (cl-mpm:add-bcs-force-list
     *sim*
     *penalty*)
    )
  (cl-mpm/output:add-node-output
   *sim*
   :VECTOR
   "inertia"
   #'cl-mpm/mesh::node-inertia-force)
  (cl-mpm/output:add-node-output
   *sim*
   :VECTOR
   "true-velocity"
   #'cl-mpm/mesh::node-true-velocity)
  (format t "MPs ~D~%" (length (cl-mpm:sim-mps *sim*)))
  )

(defun output-disp-header (output-dir)
  (with-open-file (stream (merge-pathnames "disp.csv" output-dir) :direction :output :if-exists :supersede)
    (format stream "disp,load~%")))

(defun output-disp-data (output-dir)
  (with-open-file (stream (merge-pathnames "disp.csv" output-dir) :direction :output :if-exists :append)
    (format stream "~f,~f~%"
            *displacement*
            (get-load))))

(defun plot-load-disp ()
  (vgplot:plot
   (mapcar (lambda (x) (* x -1d3)) *data-disp*)
   (mapcar (lambda (x) x) *data-load*)
   "Solution"
   )
  (vgplot:xlabel "Displacement (mm)")
  )

(defun save-csv (output-dir filename data-disp data-load)
  (with-open-file (stream (merge-pathnames filename output-dir) :direction :output :if-exists :supersede)
    (format stream "disp,load~%")
    (loop for disp in data-disp
          for load in data-load
          do (format stream "~E,~E~%" (float disp 0e0) (float load 0e0)))))
(declaim (notinline run))


(defun test ()
  (cl-mpm/utils::set-workers 8)
  (setup
   :mps 3
   :refine 4
   :initial-velocity -5d0)
  ;; (change-class *sim* 'cl-mpm/damage::mpm-sim-agg-damage)
  (change-class *sim* 'cl-mpm/dynamic-relaxation::mpm-sim-implict-dynamic)
  ;; (setf (cl-mpm/dynamic-relaxation::sim-convergence-critera *sim*) 1d-9)
  (let ((step 0)
        (output-dir "./output/"))
    (loop for f in (uiop:directory-files (uiop:merge-pathnames* "./outframes/")) do (uiop:delete-file-if-exists f))
    (cl-mpm/dynamic-relaxation::run-time
     *sim*
     :output-dir output-dir
     :plotter (lambda (sim)
                (plot-domain)
                (vgplot:print-plot (merge-pathnames (format nil "outframes/frame_~5,'0d.png" step)) :terminal "png size 1920,1080")
                (incf step))
     :enable-damage nil
     :enable-plastic nil
     :total-time 100d0
     :damping 0d-3
     :dt 0.01d0
     :initial-quasi-static nil
     :dt-scale 0.5d0)))



(defun test-implicit ()
  (cl-mpm/utils::set-workers 8)
  (setup :mps 3
         :refine 4
         :initial-velocity -5d0)
  (let ((step 0)
        (output-dir "./output/"))
    (loop for f in (uiop:directory-files (uiop:merge-pathnames* "./outframes/")) do (uiop:delete-file-if-exists f))
    ;; (cl-mpm/dynamic-relaxation::run-quasi-time
    ;;  *sim*
    ;;  :output-dir output-dir
    ;;  :plotter (lambda (sim)
    ;;             (plot-domain)
    ;;             (vgplot:print-plot (merge-pathnames (format nil "outframes/frame_~5,'0d.png" step)) :terminal "png size 1920,1080")
    ;;             (incf step))
    ;;  ;; :min-adaptive-steps 0
    ;;  ;; :max-adaptive-steps 0
    ;;  :min-adaptive-steps 0
    ;;  :max-adaptive-steps 12
    ;;  :max-damage-inc 0.5d0
    ;;  :adaption-constant 4
    ;;  :adaption-easy-steps 8
    ;;  :total-time 100d0
    ;;  :substeps 1
    ;;  :enable-damage nil
    ;;  :enable-plastic nil
    ;;  :dt (cl-mpm/setup::estimate-elastic-dt *sim* :dt-scale 5d0)
    ;;  :conv-criteria 1d-9
    ;;  :initial-quasi-static nil
    ;;  :dt-scale 0.9d0)
    ))


(defun test ()
  (let ((output-dir "./output/"))
    (setup
     :mps 3
     :refine 4
     :initial-velocity -5d0)
    (setf (cl-mpm::sim-velocity-algorithm *sim*) :TPIC)
    (loop for f in (uiop:directory-files (uiop:merge-pathnames* output-dir)) do (uiop:delete-file-if-exists f))
    (setf (cl-mpm/dynamic-relaxation::sim-dt-loadstep *sim*) (cl-mpm/setup::estimate-elastic-dt *sim* :dt-scale 5d0))
    (loop for step from 0 to 100
          do
             (progn
               ;; (setf (cl-mpm/dynamic-relaxation::sim-damping-scale *sim*) (sqrt 2d0))
               (setf (cl-mpm/dynamic-relaxation::sim-true-damping *sim*) 0d0)
               (let ((iter 0))
                 (dotimes (j 10)
                   (handler-case
                       (cl-mpm/dynamic-relaxation::generalised-staggered-solve
                        *sim*
                        :crit 1d-9
                        :enable-damage nil
                        :enable-plastic nil
                        :dt-scale 0.9d0
                        :substeps 1
                        :damping (sqrt 2d0)
                        :sub-conv-steps 50
                        :post-iter-step
                        (lambda (i energy oobf)
                          (cl-mpm/dynamic-relaxation::check-deformation-gradient *sim* :max-deformation-gradient 5d0)
                          (cl-mpm/dynamic-relaxation::save-vtks-dr-step *sim* output-dir 0 step iter)
                          (plot-domain)
                          (incf iter)))
                     (cl-mpm/errors:error-simulation (c)
                       (princ c)
                       (cl-mpm::reset-loadstep *sim*)
                       (setf (cl-mpm/dynamic-relaxation::sim-dt-loadstep *sim*)
                             (* 0.25d0 (cl-mpm/dynamic-relaxation::sim-dt-loadstep *sim*)))
                       (values nil 0)))))
               (cl-mpm::finalise-loadstep *sim*)
               (cl-mpm/dynamic-relaxation::save-vtks *sim* output-dir step))
             (swank.live:update-swank))))
