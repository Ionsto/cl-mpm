(defpackage :cl-mpm/examples/bounce
  (:use :cl
   :cl-mpm/example
   :cl-mpm/utils))

(in-package :cl-mpm/examples/bounce)

(defclass mpm-sim-bounce (cl-mpm::mpm-sim)
  ()
  (:documentation "Bounce simulation with gravity and damping"))

(defclass mpm-sim-bounce-usf (cl-mpm/aggregate::mpm-sim-usf mpm-sim-bounce)
  ())

(defclass mpm-sim-bounce-usl (cl-mpm::mpm-sim-usl mpm-sim-bounce)
  ())

(defclass mpm-sim-bounce-musl (cl-mpm::mpm-sim-musl mpm-sim-bounce)
  ())

(defclass mpm-sim-bounce-implicit-dr (cl-mpm/dynamic-relaxation::mpm-sim-dr-dynamic mpm-sim-bounce)
  ())
(defclass mpm-sim-bounce-implicit-dynamic (cl-mpm/dynamic-relaxation::mpm-sim-implict-dynamic mpm-sim-bounce)
  ())

(defmethod cl-mpm::update-stress-mp (mesh (mp cl-mpm/particle::particle-elastic) dt fbar)
  (cl-mpm::update-stress-kirchoff-dynamic-relaxation mesh mp dt fbar)
  ;; (cl-mpm::update-stress-linear mesh mp dt fbar)
  )
(defmethod cl-mpm::update-particle (mesh (mp cl-mpm/particle::particle-elastic) dt)
  (cl-mpm::update-particle-kirchoff mesh mp dt)
  ;; (cl-mpm::update-domain-det mesh mp dt)
  (cl-mpm::update-domain-stretch mesh mp dt)
  ;; (cl-mpm::update-domain-corner mesh mp dt)
  ;; (cl-mpm::co-domain-corner-2d mesh mp dt)
  ;; (cl-mpm::update-domain-polar-2d mesh mp dt)
  ;; (cl-mpm::scale-domain-size mesh mp)
  )

(sb-ext:restrict-compiler-policy 'speed  0 0)
(sb-ext:restrict-compiler-policy 'debug  3 3)
(sb-ext:restrict-compiler-policy 'safety 3 3)
(declaim (optimize (debug 3) (safety 0) (speed 3)))
(defun plot (sim)
  (multiple-value-bind (x y)
    (loop for mp across (cl-mpm:sim-mps sim)
          collect (magicl:tref (cl-mpm::mp-position mp) 0 0) into x
          collect (magicl:tref (cl-mpm::mp-position mp) 1 0) into y
          finally (return (values x y)))
    (vgplot:plot x y ";;with points pt 7"))
  (vgplot:replot))
;; Setup
(defun setup (&key (mps 2) (refine 1))
  "Column setup"
  (let* ((L 10d0)
         (size (list 40 40))
         ;; (block-offset 20)
         (e-scale refine)
         (h (/ 1d0 e-scale))
         (block-size (list h L))
         (mp-scale mps)
         (sim (cl-mpm/setup::make-simple-sim
               (/ 1d0 e-scale)
               (list 1 (/ L h))
               ;; :sim-type 'cl-mpm/aggregate:mpm-sim-agg-usf
               :sim-type 'cl-mpm:mpm-sim-usf
               ;; :sim-type 'cl-mpm:mpm-sim-musl
               ;; :sim-type 'cl-mpm/dynamic-relaxation::mpm-sim-implict-dynamic
               :args-list
               (append
                (list
                 ;; :enable-aggregate t
                 :vel-algo :FLIP
                 ))))
         (h (cl-mpm/mesh:mesh-resolution (cl-mpm:sim-mesh sim)))
         (density 1d4)
         (offset (* h 0)))

    (declare (double-float h density))
    (format t "Element count ~D~%" (/ L h))
    (defparameter *sim* sim)
    (progn
      (let* ((E 1d7))
        (cl-mpm::add-mps
         sim
         (cl-mpm/setup::make-block-mps
          (mapcar #'+ (mapcar (lambda (x) 0) size) (list 0 0))
          block-size
          ;; (mapcar (lambda (e) (* e e-scale mp-scale)) block-size)
          (list 1 (* (second block-size) e-scale mp-scale))
          ;; (list h 10d0)
          density
          'cl-mpm/particle::particle-elastic
          :E E
          :nu 0d0)))

      (cl-mpm/setup::set-mass-filter sim density :proportion 1d-9)

      (format t "Estimated dt ~F~%" (cl-mpm:sim-dt sim))


      (setf (cl-mpm::sim-damping-factor sim) 0d0)
      (cl-mpm/setup::setup-bcs
       sim
       :top '(nil 0 nil)
       :bottom '(nil 0 nil))
      sim))

  (let ((v0 -0.1d0)
        (L 10d0)
        )

    (setf (cl-mpm::sim-gravity *sim*) 0d0)
    (cl-mpm:iterate-over-mps
     (cl-mpm:sim-mps *sim*)
     (lambda (mp)
       (setf (varef (cl-mpm/particle:mp-velocity mp) 1)
             (* v0 (sin (*
                         ;; 0.5
                         pi
                         (/ (varef (cl-mpm/particle:mp-position mp) 1)
                            L))))))))
  (defparameter *velocity* '())
  (defparameter *time* '())
  (defparameter *t* 0)
  )
(defun setup-beam (&key (mps 2) (refine 1))
  (let* ((L 20d0)
         (size (list 40 40))
         (block-size (list L 5))
         (block-offset 20)
         (e-scale refine)
         (mp-scale mps)
         (sim (cl-mpm/setup::make-simple-sim
               (/ 1d0 e-scale)
               (mapcar (lambda (x) (* x e-scale)) size)
               ;; :sim-type 'cl-mpm/aggregate:mpm-sim-agg-usf
               ;; :sim-type 'cl-mpm:mpm-sim-usf
               :sim-type 'cl-mpm/dynamic-relaxation::mpm-sim-implict-dynamic
               :args-list
               (append
                (list
                 :enable-aggregate t
                 :vel-algo :FLIP
                 ))))
         (h (cl-mpm/mesh:mesh-resolution (cl-mpm:sim-mesh sim)))
         (h-x (/ h 1d0))
         (h-y (/ h 1d0))
         (density 1d2)
         (elements (mapcar (lambda (s) (* e-scale (/ s 2))) size))
         (offset (* h 0)))
    (declare (double-float h density))
    (defparameter *sim* sim)
    (progn
      (let* ((E 1d7))
        (cl-mpm::add-mps
         sim
         (cl-mpm/setup::make-block-mps
          (mapcar #'+ (mapcar (lambda (x) 0) size) (list 0 (+ offset block-offset) 0))
          block-size
          (mapcar (lambda (e) (* e e-scale mp-scale)) block-size)
          density
          'cl-mpm/particle::particle-elastic
          :E E
          :nu 0.30d0)))
      (cl-mpm/setup::set-mass-filter sim density :proportion 1d-15)
      ;; (setf (cl-mpm:sim-mass-filter *sim*) 0d0)

      (format t "Estimated dt ~F~%" (cl-mpm:sim-dt sim))

      (cl-mpm/setup::setup-bcs
       sim
       :left '(0 0 nil)
       :top '(nil nil nil)
       :bottom '(nil 0 nil))
      ;; (let ((v0 -0.1d0)
      ;;       )
      ;;   (cl-mpm:iterate-over-mps
      ;;    (cl-mpm:sim-mps *sim*)
      ;;    (lambda (mp)
      ;;      (setf (varef (cl-mpm/particle:mp-velocity mp) 1)
      ;;            (* v0 (sin (*
      ;;                        0.5
      ;;                        pi
      ;;                        (/ (varef (cl-mpm/particle:mp-position mp) 0)
      ;;                           L))))))))
      sim))

  (defparameter *velocity* '())
  (defparameter *time* '())
  (defparameter *t* 0)
  )

(defun compute-energy (sim)
  ;; (cl-mpm::sim-stats-energy sim)
  ;; (compute-mesh-energy sim)
  (compute-mp-energy sim)
  )

(defun compute-mp-energy (sim)
  (cl-mpm::reduce-over-mps
   (cl-mpm:sim-mps sim)
   (lambda (mp)
     (* 0.5d0
        (cl-mpm/particle::mp-mass mp)
        (cl-mpm/fastmaths::mag-squared (cl-mpm/particle::mp-velocity mp))))
   #'+))
(defun compute-mesh-energy (sim)
  (typecase
      sim
      (cl-mpm::mpm-sim
       (multiple-value-bind (energy oobf power) (cl-mpm/dynamic-relaxation::combi-stats sim)
         energy)
       )
    (cl-mpm/aggregate::mpm-sim-aggregated
     (multiple-value-bind (energy oobf power) (cl-mpm/dynamic-relaxation::combi-stats sim)
       energy)
     )
    )
  ;; (multiple-value-bind (energy oobf power) (cl-mpm/dynamic-relaxation::combi-stats-aggregated sim)
  ;;   energy)
  ;; (cl-mpm::reduce-over-mps
  ;;  (cl-mpm:sim-mps sim)
  ;;  (lambda (mp)
  ;;    (* 0.5d0
  ;;       (cl-mpm/particle::mp-mass mp)
  ;;       (cl-mpm/fastmaths::mag-squared (cl-mpm/particle::mp-velocity mp))))
  ;;  #'+)
  )

(defun compute-strain-energy (sim)
  (cl-mpm::reduce-over-mps
   (cl-mpm:sim-mps sim)
   (lambda (mp)
     (* 0.5d0
        (cl-mpm/particle::mp-volume mp)
        (cl-mpm/fastmaths:dot
         ;; (cl-mpm/fastmaths:fast-scale-voigt (cl-mpm/particle::mp-stress mp)
         ;;                                    (* 1.0d0 (the double-float (cl-mpm/fastmaths:det-3x3 (cl-mpm/particle::mp-deformation-gradient mp))))
         ;;                                    )
         ;(cl-mpm/particle::mp-stress-kirchoff mp)
         (cl-mpm/particle::mp-stress mp)
         (cl-mpm/particle::mp-strain mp)
         ;; (cl-mpm/fastmaths:fast-.*
         ;;  ;; (cl-mpm/utils:voigt-from-list (list 1d0 1d0 1d0 2d0 2d0 2d0))
         ;;  (cl-mpm/particle::mp-strain mp))
         )))
   #'+))
(defun compute-gpe-diff (sim)
  (cl-mpm::reduce-over-mps
   (cl-mpm:sim-mps sim)
   (lambda (mp)
     (* -1d0
        (cl-mpm::sim-gravity sim)
        (cl-mpm/particle::mp-mass mp)
        (varef (cl-mpm/particle::mp-displacement mp) 1)))
   #'+))

(defun save-timestep-preamble (output-dir)
  (with-open-file (stream (merge-pathnames output-dir "./timesteps.csv") :direction :output :if-exists :supersede)
    (format stream "steps,time,ke,se,gpe~%")))

(defmethod cl-mpm/dynamic-relaxation::save-timestep-preamble ((sim mpm-sim-bounce) output-dir)
  (with-open-file (stream (merge-pathnames output-dir "./timesteps.csv") :direction :output :if-exists :supersede)
    (format stream "steps,time,ke,se,gpe~%")))

(defmethod cl-mpm/dynamic-relaxation::save-timestep ((sim mpm-sim-bounce) output-dir step type)
  (when (uiop:file-exists-p (merge-pathnames output-dir "timesteps.csv"))
    (with-open-file (stream (merge-pathnames "timesteps.csv" output-dir) :direction :output :if-exists :append)
      (format stream "~D,~f,~f,~f,~f~%"
              step
              (cl-mpm::sim-time sim)
              (compute-energy sim)
              (compute-strain-energy sim)
              (compute-gpe-diff sim)))))

(defun save-timestep (sim output-dir step)
  (unless (uiop:file-exists-p (merge-pathnames output-dir "timesteps.csv"))
    (save-timestep-preamble output-dir))
  (with-open-file (stream (merge-pathnames "timesteps.csv" output-dir) :direction :output :if-exists :append)
    (format stream "~D,~f,~f,~f,~f~%"
            step
            (cl-mpm::sim-time sim)
            ;; (cl-mpm::sim-stats-energy sim)
            (compute-energy sim)
            (compute-strain-energy sim)
            (compute-gpe-diff sim))))


(defparameter *run-sim* t)
(defparameter *data-time* (list))
(defparameter *data-ke* (list))
(defparameter *data-se* (list))
(defparameter *data-gpe* (list))

(defun run (&key (output-dir "./output/")
              (dt-scale 1d0)
              (total-time 10d0))
  (let* ((target-time 1d0))
    (defparameter *run-sim* t)
    (defparameter *data-time* (list))
    (defparameter *data-ke* (list))
    (defparameter *data-se* (list))
    (defparameter *data-gpe* (list))

    ;; (setf (cl-mpm::sim-dt-scale *sim*) dt-scale)
    (setf (cl-mpm:sim-dt *sim*)
          (* dt-scale (cl-mpm/setup::estimate-elastic-dt *sim*)))
    (uiop:ensure-all-directories-exist (list output-dir))
    (loop for f in (uiop:directory-files (uiop:merge-pathnames* output-dir)) do (uiop:delete-file-if-exists f))
    (cl-mpm/output::save-simulation-parameters (merge-pathnames "settings.json" output-dir)
                                               *sim*
                                               (list :dt target-time))
    (vgplot:close-all-plots)
    (let ((initial-energy (compute-energy *sim*))
          (steps (ceiling total-time (cl-mpm:sim-dt *sim*))))
      (defparameter *initial-energy* initial-energy)
      (format t "Steps ~D~%" steps)
      (dotimes (total-iter steps)
        (progn
          (save-timestep *sim* output-dir total-iter)
          (cl-mpm::update-sim *sim*)
          (push (cl-mpm::sim-time *sim*) *data-time*)
          (push (compute-energy *sim*) *data-ke*)
          (push (compute-strain-energy *sim*) *data-se*)
          (push (compute-gpe-diff *sim*) *data-gpe*)
          (when (= (mod total-iter 100) 0)
            (cl-mpm/dynamic-relaxation::save-vtks *sim* output-dir total-iter))
          )
        (swank.live:update-swank))
      (flet ((norm (m) (mapcar (lambda (x) (/ x initial-energy)) m)))
        (vgplot:plot
         *data-time*
         (norm
          (mapcar #'+
                  *data-ke*
                  *data-se*
                  *data-gpe*))
         "error"))
      (format t
              "Root mean squared error ~E~%"
              (sqrt
               (reduce #'+
                       (mapcar (lambda (x) (* x x))
                               (mapcar #'+
                                       *data-ke*
                                       *data-se*))))))
    ;; (let ((initial-energy (compute-energy *sim*)))
    ;;   (let ((total-iter 0)
    ;;         (dt-accumulator 0d0))
    ;;     (time (loop for steps from 0 to (round total-time target-time)
    ;;                 while *run-sim*
    ;;                 do
    ;;                    (let ()
    ;;                      (format t "Step ~d substep est ~D~%" steps (floor target-time (cl-mpm::sim-dt *sim*)))
    ;;                      (cl-mpm/dynamic-relaxation::save-vtks *sim* output-dir steps)
    ;;                      (incf dt-accumulator target-time)
    ;;                      (setf dt-accumulator (min (- total-time (cl-mpm::sim-time *sim*)) dt-accumulator))
    ;;                      (time
    ;;                       (loop while (> dt-accumulator 0d0)
    ;;                             do
    ;;                                (progn
    ;;                                  (save-timestep *sim* output-dir total-iter)
    ;;                                  (cl-mpm::update-sim *sim*)
    ;;                                  (push (cl-mpm::sim-time *sim*) *data-time*)
    ;;                                  (push (compute-energy *sim*) *data-ke*)
    ;;                                  (push (compute-strain-energy *sim*) *data-se*)
    ;;                                  (push (compute-gpe-diff *sim*) *data-gpe*)
    ;;                                  (incf total-iter)
    ;;                                  (decf dt-accumulator (cl-mpm::sim-dt *sim*)))))
    ;;                      (flet ((norm (m) (mapcar (lambda (x) (/ x initial-energy)) m))) 
    ;;                        (vgplot:plot
    ;;                         ;; *data-time* *data-ke* "ke"
    ;;                         ;; *data-time* *data-se* "se"
    ;;                         ;; *data-time* *data-gpe* "gpe"
    ;;                         *data-time*
    ;;                         (norm
    ;;                          (mapcar #'+
    ;;                                  *data-ke*
    ;;                                  *data-se*
    ;;                                  ;; *data-gpe*
    ;;                                  ))
    ;;                         "error"))
    ;;                      (swank.live:update-swank)
    ;;                      )))))

    )
  )

(defun run-rt (&key (output-dir "./output/")
              (dt-scale 1d0)
              (total-time 10d0))
  (let* ((target-time 1d0)
         (substeps 0))
    (defparameter *run-sim* t)
    (defparameter *data-time* (list))
    (defparameter *data-ke* (list))
    (defparameter *data-se* (list))
    (defparameter *data-gpe* (list))
    (setf (cl-mpm:sim-dt *sim*)
          (* dt-scale (cl-mpm/setup::estimate-elastic-dt *sim*)))
    (uiop:ensure-all-directories-exist (list output-dir))
    (loop for f in (uiop:directory-files (uiop:merge-pathnames* output-dir)) do (uiop:delete-file-if-exists f))
    (cl-mpm/output::save-simulation-parameters (merge-pathnames "settings.json" output-dir)
                                               *sim*
                                               (list :dt target-time))
    (vgplot:close-all-plots)
    (let ((initial-energy (compute-energy *sim*))
          (steps (ceiling total-time (cl-mpm:sim-dt *sim*))))
      (defparameter *initial-energy* initial-energy)
      (format t "Steps ~D~%" steps)
      (cl-mpm/dynamic-relaxation::run-time
       *sim*
        :total-time total-time
        :dt (cl-mpm:sim-dt *sim*)
        :dt-scale dt-scale
        :output-dir output-dir
        :post-iter-step
        (lambda (sim)
          (push (cl-mpm::sim-time *sim*) *data-time*)
          (push (compute-energy *sim*) *data-ke*)
          (push (compute-strain-energy *sim*) *data-se*)
          (push (compute-gpe-diff *sim*) *data-gpe*)))
      (flet ((norm (m) (mapcar (lambda (x) (/ x initial-energy)) m)))
        (vgplot:plot
         *data-time*
         (norm
          (mapcar #'+
                  *data-ke*
                  *data-se*
                  *data-gpe*))
         "error"))
      (format t
              "Root mean squared error ~E~%"
              (sqrt
               (reduce #'+
                       (mapcar (lambda (x) (* x x))
                               (mapcar #'+
                                       *data-ke*
                                       *data-se*))))))

    )
  )

(defun run-qs (&key (output-dir "./output/")
              (dt-scale 1d0)
              (total-time 10d0))
  (let* ((target-time 1d0)
         (substeps 0))
    (defparameter *run-sim* t)
    (defparameter *data-time* (list))
    (defparameter *data-ke* (list))
    (defparameter *data-se* (list))
    (defparameter *data-gpe* (list))
    (setf (cl-mpm:sim-dt *sim*)
          (* dt-scale (cl-mpm/setup::estimate-elastic-dt *sim*)))
    (uiop:ensure-all-directories-exist (list output-dir))
    (loop for f in (uiop:directory-files (uiop:merge-pathnames* output-dir)) do (uiop:delete-file-if-exists f))
    (cl-mpm/output::save-simulation-parameters (merge-pathnames "settings.json" output-dir)
                                               *sim*
                                               (list :dt target-time))
    (vgplot:close-all-plots)
    (let ((initial-energy (compute-energy *sim*))
          (steps (ceiling total-time (cl-mpm:sim-dt *sim*))))
      (defparameter *initial-energy* initial-energy)
      (format t "Steps ~D~%" steps)
      (cl-mpm/dynamic-relaxation::run-quasi-time
       *sim*
        :total-time total-time
        :dt (cl-mpm:sim-dt *sim*)
        :dt-scale 0.9d0
        :output-dir output-dir
        :initial-quasi-static nil
        :max-adaptive-steps 0
        :min-adaptive-steps 0
        :conv-crit 1d-9
        :post-load-step
        (lambda (sim)
          (push (cl-mpm::sim-time *sim*) *data-time*)
          (push (compute-energy *sim*) *data-ke*)
          (push (compute-strain-energy *sim*) *data-se*)
          (push (compute-gpe-diff *sim*) *data-gpe*)))
      (flet ((norm (m) (mapcar (lambda (x) (/ x initial-energy)) m)))
        (vgplot:plot
         *data-time*
         (norm
          (mapcar #'+
                  *data-ke*
                  *data-se*
                  *data-gpe*))
         "error"))
      (format t
              "Root mean squared error ~E~%"
              (sqrt
               (reduce #'+
                       (mapcar (lambda (x) (* x x))
                               (mapcar #'+
                                       *data-ke*
                                       *data-se*))))))

    )
  )

(defun test ()
  (setup :mps 4)
  (run :dt-scale 0.5d0
       :total-time 10d0
       ))

(defun make-csv (output-dir filename)
  (with-open-file (stream (merge-pathnames filename output-dir) :direction :output :if-exists :supersede)
    (format stream "time, energy~%")
    (loop for time in *data-time*
          for ke in *data-ke*
          for se in *data-se*
          for gpe in *data-gpe*
          do
             (let ((energy (+ ke se gpe)))
               (format stream "~E, ~E~%" (float time 0e0) (float energy 0e0))))))

(defun test-range ()
  (cl-mpm/utils:set-workers 16)
  (let* ((classes (list
                   ;; 'cl-mpm/aggregate::mpm-sim-usf
                   ;; 'cl-mpm::mpm-sim-usl
                   ;; 'cl-mpm::mpm-sim-musl
                   ;; 'cl-mpm/dynamic-relaxation::mpm-sim-implict-dynamic
                   ;; 'mpm-sim-bounce-usf
                   ;; 'mpm-sim-bounce-usl
                   ;; 'mpm-sim-bounce-musl
                   ;; 'mpm-sim-bounce-implicit-dr
                   'mpm-sim-bounce-implicit-dynamic
                   ))
         (names (list
                 ;; "USF"
                 ;; "USL"
                 ;; "MUSL"
                 "IMPLICIT"
                 )))
    (loop for c in classes
          for n in names
          do
             (progn
               (let ((output-dir (format nil "output-~A/" n)))
                 ;; (setup-beam :refine 0.5 :mps 2)
                 (setup :refine 2 :mps 2)
                 ;; (setf (cl-mpm::sim-damping-factor *sim*) (* 0.01d0 (cl-mpm/setup:estimate-critical-damping *sim*)))
                 (change-class *sim* c)
                 ;; (setf (cl-mpm/dynamic-relaxation::sim-convergence-critera *sim*) 1d-6)
                 ;; (setf (cl-mpm/dynamic-relaxation::sim-sub *sim*) 1d-9)

                 (run :output-dir output-dir
                         :dt-scale 2d0
                         :total-time 10d0)
                 ;; (run-rt :output-dir output-dir
                 ;;         :dt-scale 0.1d0
                 ;;         :total-time 10d0)
                 ;; (run-qs :output-dir output-dir
                 ;;         :dt-scale 5d0
                 ;;         :total-time 10d0)
                 (make-csv "./energy-data/" (format nil "energy-~A.csv" n)))))
    (make-combined-data-file "./energy-data/")))

(defun make-combined-data-file (folder)
  (let ((file-list (uiop:directory-files (uiop:merge-pathnames* folder))))
    (with-open-file (stream "./combined-data.csv" :direction :output :if-exists :supersede)
      (pprint file-list)
      (let ((energy-list (list))
            (time-list (list))
            (name-list (list)))
        (dolist (f file-list)
          (when (string= (pathname-type f) "csv")
            (let ((name (pathname-name f)))
              (let ((df (lisp-stat:read-csv f)))
                (push (lisp-stat:column df 'time) time-list)
                (push (lisp-stat:column df 'energy) energy-list)
                (push name name-list)))))
        (pprint name-list)
        (format stream "time,~{~a,~}~%" name-list)
        (loop for i from 0 below (length (first time-list))
              do
                 (progn
                                        ;(format stream "~E,~{~E~}~%" (nth i energy-list))
                   (format stream "~E," (float (aref (first time-list) i) 0e0))
                   (loop for elist in energy-list
                         do (format stream "~E," (float (aref elist i) 0e0)))
                   (format stream "~%")
                   ))))
      ))

(defun test-dt-scale ()
  (let* ((dt-scales (list
                     0.9d0
                     0.5d0
                     0.1d0
                     0.01d0
                     ;; 2d0
                     ;; 10d0
                     )))
    (loop for d in dt-scales
          do
             (progn
               (let ((output-dir (format nil "output-~A/" d)))
                 (setup :mps 2)
                 ;; (setf (cl-mpm::sim-damping-factor *sim*) (* 0.01d0 (cl-mpm/setup:estimate-critical-damping *sim*)))
                 ;; (change-class *sim* c)
                 (change-class *sim* 'cl-mpm/aggregate:mpm-sim-agg-usf)
                 (run :dt-scale d :output-dir output-dir)))))
  )
(defun test-refine ()
  (let* ((dt-scales (list
                     0.5
                     1
                     2
                     )))
    (loop for d in dt-scales
          do
             (progn
               (let ((output-dir (format nil "output-~A/" d)))
                 (setup :refine d :mps 2)
                 (setf (cl-mpm::sim-damping-factor *sim*) (* 0d0 (cl-mpm/setup:estimate-critical-damping *sim*)))
                 ;; (change-class *sim* c)
                 (change-class *sim* 'cl-mpm/aggregate::mpm-sim-agg-usf)
                 (run :dt-scale 0.50d0
                      :total-time 100d0
                      :output-dir output-dir)))))
  )
