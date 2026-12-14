(defpackage :cl-mpm/examples/domain/polar
  (:use :cl))
(in-package :cl-mpm/examples/domain/polar)

(declaim (notinline plot-domain))
(defparameter *sim* nil)
(defun plot-domain ()
  (when *sim*
    (cl-mpm/plotter:simple-plot
     *sim*
     :plot :deformed
     :trial t
     :colour-func (lambda (mp) (cl-mpm/utils::varef (cl-mpm/particle::mp-stress mp) 5)))))


(defparameter *domain-polar* nil)
(defmethod cl-mpm::update-particle (mesh (mp cl-mpm/particle::particle-vm) dt)
  (cl-mpm::update-particle-kirchoff mesh mp dt)
  (if *domain-polar*
      (cl-mpm::update-domain-polar mesh mp dt)
      (cl-mpm::update-domain-stretch mesh mp dt)))

(defun setup (&key (refine 1) (mps 3) (friction 1d0))
  (let* ((L 8d0)
         (d 1d0)
         (domain-width 30d0)
         (h (/ 1d0 refine))
         (height 8d0)
         (domain-height (+ height (* 2 h)))
         (density 1000d0)
         (E 1d6)
         (domain-size (list domain-width domain-height))
         (element-count (mapcar (lambda (x) (round x h)) domain-size))
         (block-size (list height height)))
    (setf *sim* (cl-mpm/setup::make-simple-sim
                 h
                 element-count
                 :sim-type 'cl-mpm/dynamic-relaxation::mpm-sim-dr-ul
                 :args-list (list :enable-aggregate t
                                  :enable-fbar nil
                                  :enable-split nil
                                  :max-split-depth 6
                                  :mp-removal-size nil
                                  :split-factor (* 1.1d0 (sqrt 1d0) (/ 1d0 mps)))))
    (cl-mpm:add-mps
     *sim*
     (cl-mpm/setup:make-block-mps
      (list 0 0)
      block-size
      (mapcar (lambda (e m) (* (/ e h) m)) block-size
              (list (* 2 mps)
                    mps))
      density
      'cl-mpm/particle::particle-vm-implicit
      :E E
      :nu 0.3d0
      :rho 20d3
      ))
    (setf (cl-mpm::sim-gravity *sim*) -15d0)
    (cl-mpm/setup::set-mass-filter *sim* 1d3 :proportion 1d-15)
    (cl-mpm/setup::setup-bcs
     *sim*
     :left '(0 nil nil)
     :bottom '(nil 0 nil)))
  (format t "MPs ~D~%" (length (cl-mpm:sim-mps *sim*))))

(defun run (&key (output-dir (format nil "./output/")))
  (let* ((lstps 10)
         (step 0))
    (loop for f in (uiop:directory-files (uiop:merge-pathnames* "./outframes/")) do (uiop:delete-file-if-exists f))
    (defparameter *disp* 0d0)
    (cl-mpm/dynamic-relaxation::run-load-control
     *sim*
     :output-dir output-dir
     :plotter (lambda (sim) (plot-domain))
     :post-conv-step
     (lambda (sim)
       (plot-domain)
       (vgplot:title (format nil "Step ~D" step))
       (vgplot:print-plot (merge-pathnames (format nil "outframes/frame_~5,'0d.png" step)) :terminal "png size 1920,1080")
       (incf step))
     :load-steps lstps
     :enable-plastic t
     :damping (sqrt 2d0)
     :substeps 50
     :conv-steps 100
     :criteria 1d-3
     :save-vtk-dr t
     :save-vtk-loadstep t
     :dt-scale 0.9d0)))



(defparameter *split-cartesian* nil)
;; (defun cl-mpm::split-mps (sim)
;;   "Split mps that match the split-criteria"
;;   (dotimes (d (cl-mpm/mesh::mesh-nd (cl-mpm::sim-mesh sim)))
;;     (if *split-cartesian*
;;         (cl-mpm::split-mps-cartesian sim)
;;         (cl-mpm::split-mps-eigenvalue sim))))

(defun test-domains ()
  (cl-mpm/utils:set-workers 12)
  (dolist (split (list nil t))
    (dolist (mps (list 3))
      (setup :mps mps :refine 1)
      (setf (cl-mpm::sim-allow-mp-split *sim*) nil)
      (setf *domain-polar* split)
      (setf (cl-mpm::sim-mp-removal-size *sim*) nil)
      (run :output-dir (format nil "./output-~A/" (if *domain-polar* "polar" "stretch"))))))

(defun test-splitting ()
  (cl-mpm/utils:set-workers 8)
  (dolist (split (list nil t))
    (dolist (mps (list 3))
      (setup :mps mps :refine 1)
      (setf (cl-mpm::sim-allow-mp-split *sim*) t)
      (setf *split-cartesian* split)
      (setf (cl-mpm::sim-mp-removal-size *sim*) nil)
      (run :output-dir (format nil "./output-split-~A/" (if *split-cartesian* "cartesian" "eigenvalue"))))))
