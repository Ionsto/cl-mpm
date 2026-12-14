
(defpackage :cl-mpm/examples/domain/collapse
  (:use :cl))

(declaim (notinline plot-domain))
(defun plot-domain ()
  (when *sim*
    (cl-mpm/plotter:simple-plot
     *sim*
     :plot :deformed
     :trial t
     :colour-func (lambda (mp) (cl-mpm/particle::mp-index mp)))))

(defmethod cl-mpm::update-particle (mesh (mp cl-mpm/particle::particle-elastic) dt)
  (cl-mpm::update-particle-kirchoff mesh mp dt)
  ;; (cl-mpm::update-domain-polar-2d mesh mp dt)
  (cl-mpm::update-domain-polar mesh mp dt)
  ;; (cl-mpm::update-domain-max-corner-2d mesh mp dt)
  ;; (cl-mpm::update-domain-midpoint mesh mp dt)
  ;; (cl-mpm::update-domain-stretch mesh mp dt)
  ;; (cl-mpm::update-domain-deformation mesh mp dt)
  ;; (cl-mpm::scale-domain-size mesh mp)
  )

(defun setup (&key (refine 1) (mps 3)
                (friction 1d0)
                )
  (let* ((L 10d0)
         (d 1d0)
         (domain-width 30d0)
         (h (/ 1d0 refine))
         (height 10d0)
         (domain-height (+ height (* 2 h)))
         (density 1000d3)
         (E 1d6)
         (domain-size (list domain-width domain-height))
         (element-count (mapcar (lambda (x) (round x h)) domain-size))
         (block-size (list height height)))

    (setf *sim* (cl-mpm/setup::make-simple-sim
                 h
                 element-count
                 :sim-type 'cl-mpm/dynamic-relaxation::mpm-sim-dr-ul
                 :args-list (list :enable-aggregate t
                                  :enable-fbar t
                                  :enable-split nil
                                  :max-split-depth 6
                                  :mp-removal-size nil
                                  :split-factor (* 1.1d0 (sqrt 1d0) (/ 1d0 mps))
                                  )))
    (cl-mpm:add-mps
     *sim*
     (cl-mpm/setup:make-block-mps
      (list 0 0)
      block-size
      (mapcar (lambda (e m) (* (/ e h) m)) block-size
              (list (* 1 mps)
                    mps))
      density
      'cl-mpm/particle::particle-vm
      :E E
      :nu 0.3d0
      :rho 20d3
      ;; 'cl-mpm/particle::particle-elastic
      ;; :E E
      ;; :nu 0.2d0
      ;; :index 0
      ;; :gravity-axis (cl-mpm/utils:vector-zeros)
      ))
    (setf (cl-mpm::sim-gravity *sim*) 0d0)
    (cl-mpm/setup::set-mass-filter *sim* 1d3 :proportion 1d-15)
    (cl-mpm/setup::setup-bcs
     *sim*
     :left '(0 nil nil)
     :bottom '(nil 0 nil)
     )

    (let ((epsilon-scale 1d2))
      (defparameter *penalty*
        (cl-mpm/penalty::make-bc-penalty-distance-point
         *sim*
         (cl-mpm/utils:vector-from-list '(0d0 -1d0 0d0))
         (cl-mpm/utils:vector-from-list (list (* 0.5d0 domain-width)
                                              height
                                              0d0))
         (/ domain-width 2)
         (* E epsilon-scale)
         friction
         0d0)))
    (defparameter *current-inc* 0d0)
    (cl-mpm:add-bcs-force-list
     *sim*
     *penalty*)
    (setf (cl-mpm:sim-dt *sim*)
          (* 0.5d0 (cl-mpm/setup:estimate-elastic-dt *sim*)))
    (setf *run-sim* t))
  (format t "MPs ~D~%" (length (cl-mpm:sim-mps *sim*)))
  )

(defun test-splitting ()
  (cl-mpm/utils:set-workers 8)
  (dolist (split (list nil t))
    (dolist (mps (list 3))
      (setup :mps mps :refine 1)
      (setf (cl-mpm::sim-allow-mp-split *sim*) t)
      (setf *split-cartesian* split)
      (setf (cl-mpm::sim-mp-removal-size *sim*) nil)
      (run :output-dir (format nil "./output-split-~A/" (if *split-cartesian* "cartesian" "eigenvalue"))))))
