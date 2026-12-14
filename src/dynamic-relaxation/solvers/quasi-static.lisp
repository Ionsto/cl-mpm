(in-package :cl-mpm/dynamic-relaxation)

(let ((global-k-values (make-array 0 :fill-pointer 0 :adjustable t :element-type 'double-float))
      (global-k-rows (make-array 0 :fill-pointer 0 :adjustable t :element-type 'fixnum))
      (global-k-cols (make-array 0 :fill-pointer 0 :adjustable t :element-type 'fixnum))
      (global-k-lock (sb-thread:make-mutex)))
  (defun implicit-assemble-stiffness (sim)

    (let ((active-nodes
            (cl-mpm/implicit::filter-nodes sim #'cl-mpm/mesh::node-active)))
      (cl-mpm/utils::bpdotimes
       (i (length active-nodes))
       (progn
         (setf (cl-mpm/mesh::node-stiffness-fd (aref active-nodes i)) i)))
      (setf
       (fill-pointer global-k-values) 0
       (fill-pointer global-k-rows) 0
       (fill-pointer global-k-cols) 0)
      (with-accessors ((mesh cl-mpm::sim-mesh)
                       (mps cl-mpm::sim-mps))
          sim
        (with-accessors ((nd cl-mpm/mesh::mesh-nd))
            mesh
          (cl-mpm::iterate-over-nodes
           mesh
           (lambda (node)
             (when (cl-mpm/mesh:node-active node)
               (cl-mpm/fastmaths:fast-zero (cl-mpm/mesh::node-mass-vector node))
               (setf (cl-mpm/mesh:node-mass node) 0d0))))
          (let ((mass-scale (the double-float (/ 1d0 (the double-float (cl-mpm::sim-dt-scale sim))))))
            (declare (double-float mass-scale))
            (cl-mpm::iterate-over-mps
             mps
             (lambda (mp)
               (let ((stiffness (cl-mpm/implicit::assemble-mp-stiffness mesh mp))
                     (df-inv (cl-mpm/particle::mp-deformation-gradient-increment-inverse mp))
                     (mp-volume (cl-mpm/particle::mp-volume mp))
                     (g-a (cl-mpm/utils::stretch-dsvp-3d-zeros))
                     (g-b (cl-mpm/utils::stretch-dsvp-3d-zeros)))
                 (declare (double-float mp-volume))
                 (cl-mpm::iterate-over-neighbours
                  mesh
                  mp
                  (lambda (node svp grads fsvp fgrads)
                    (with-accessors ((node-active  cl-mpm/mesh:node-active)
                                     (node-lock  cl-mpm/mesh:node-lock))
                        node
                      (declare (boolean node-active)
                               (sb-thread:mutex node-lock))
                      (when node-active
                        (let* ((g-a (cl-mpm/implicit::assemble-g-3d-prealloc
                                     (cl-mpm::gradient-push-forwards-cached
                                      grads
                                      df-inv)
                                     g-a))
                               (gpa (cl-mpm/fastmaths::fast-@-arbt-arb g-a stiffness)))
                          (cl-mpm::iterate-over-neighbours
                           mesh
                           mp
                           (lambda (node-b svp-b grads-b fsvp fgrads)
                             (when (cl-mpm::node-active node-b)
                               (let ((g-b (cl-mpm/implicit::assemble-g-3d-prealloc
                                           (cl-mpm::gradient-push-forwards-cached
                                            grads-b
                                            df-inv)
                                           g-b)))
                                 (let ((stiff (cl-mpm/fastmaths::fast-@-arb-arb gpa g-b)))
                                   (sb-thread:with-mutex (global-k-lock)
                                     (dotimes (i nd)
                                       (declare (fixnum i))
                                       (dotimes (j nd)
                                         (declare (fixnum j))
                                         (let* ((na (the fixnum (* nd (cl-mpm/mesh::node-stiffness-fd node))))
                                                (nb (the fixnum (* nd (cl-mpm/mesh::node-stiffness-fd node-b))))
                                                (gi (+ na i))
                                                (gj (+ nb j))
                                                (stiff-entry
                                                  (the double-float
                                                       (* (the double-float mp-volume)
                                                          (the double-float (cl-mpm/utils:mtref stiff i j))))))
                                           (vector-push-extend stiff-entry global-k-values)
                                           (vector-push-extend gi global-k-rows)
                                           (vector-push-extend gj global-k-cols))))))
                                 ))))))))))))
            (let* ((global-k (cl-mpm/utils::build-sparse-matrix
                              global-k-values
                              global-k-rows
                              global-k-cols
                              (the fixnum (* nd (length active-nodes)))
                              (the fixnum (* nd (length active-nodes)))))
                   (sum  (cl-mpm/utils::sparse-row-abs-sum global-k)))
              (cl-mpm/utils::bpdotimes
               (i (length active-nodes))
               (let ((n (aref active-nodes i)))
                 (let ((na (cl-mpm/mesh::node-stiffness-fd n)))
                   (dotimes (ndi nd)
                     (setf (cl-mpm/mesh::node-mass n)
                           (max
                            (cl-mpm/mesh::node-mass n)
                            (* mass-scale
                               0.25d0
                               (cl-mpm/utils:varef sum (+ ndi (* nd na)))))))))))))))))

(cl-mpm/utils::with-arb-pool
    (defun implicit-approx-assemble-stiffness (sim)
      (with-accessors ((mesh cl-mpm::sim-mesh)
                       (mps cl-mpm::sim-mps))
          sim
        (with-accessors ((nd cl-mpm/mesh::mesh-nd))
            mesh
          (cl-mpm::iterate-over-nodes
           mesh
           (lambda (node)
             (when (cl-mpm/mesh:node-active node)
               (cl-mpm/fastmaths:fast-zero (cl-mpm/mesh::node-mass-vector node))
               (setf (cl-mpm/mesh:node-mass node) 0d0))))
          (let ((mass-scale (the double-float (/ 1d0 (the double-float (cl-mpm::sim-dt-scale sim))))))
            (declare (double-float mass-scale))
            (cl-mpm::iterate-over-mps
             mps
             (lambda (mp)
               (let ((stiffness (cl-mpm/implicit::assemble-mp-stiffness mesh mp))
                     (df-inv (cl-mpm/particle::mp-deformation-gradient-increment-inverse mp))
                     (mp-volume (cl-mpm/particle::mp-volume mp))
                     (g-a (cl-mpm/utils::resize-matrix (grab-new) 9 3))
                     (g-b (cl-mpm/utils::resize-matrix (grab-new) 9 3)))
                 (declare (double-float mp-volume))
                 (cl-mpm::iterate-over-neighbours
                  mesh
                  mp
                  (lambda (node svp grads fsvp fgrads)
                    (with-accessors ((node-active  cl-mpm/mesh:node-active)
                                     (node-lock  cl-mpm/mesh:node-lock)
                                     (node-mass cl-mpm/mesh:node-mass)
                                     (node-mass-vector cl-mpm/mesh::node-mass-vector))
                        node
                      (declare (boolean node-active)
                               (sb-thread:mutex node-lock))
                      (when node-active
                        (let* ((g-a (cl-mpm/implicit::assemble-g-3d-prealloc
                                     (cl-mpm::gradient-push-forwards-cached
                                      grads
                                      df-inv)
                                     g-a))
                               (gpa (cl-mpm/fastmaths::fast-@-arbt-arb g-a stiffness)))

                          (cl-mpm::iterate-over-neighbours
                           mesh
                           mp
                           (lambda (node-b svp-b grads-b fsvp fgrads)
                             (when (cl-mpm::node-active node-b)
                               (let ((g-b (cl-mpm/implicit::assemble-g-3d-prealloc
                                           (cl-mpm::gradient-push-forwards-cached
                                            grads-b
                                            df-inv)
                                           g-b)))
                                 (let ((stiff (cl-mpm/fastmaths::fast-@-arb-arb gpa g-b)))
                                   (sb-thread:with-mutex (node-lock)
                                     (dotimes (i nd)
                                       (incf
                                        (cl-mpm/utils:varef node-mass-vector i)
                                        (* 0.25d0
                                           mass-scale
                                           (* mp-volume
                                              (+ (the double-float (abs (cl-mpm/utils::mtref stiff i 0)))
                                                 (the double-float (abs (cl-mpm/utils::mtref stiff i 1))))))))
                                     ))))))))))))))
            (cl-mpm::iterate-over-nodes
             mesh
             (lambda (node)
               (when (cl-mpm/mesh:node-active node)
                 (setf (cl-mpm/mesh:node-mass node)
                       (max
                        (cl-mpm/utils::varef (cl-mpm/mesh::node-mass-vector node) 0)
                        (cl-mpm/utils::varef (cl-mpm/mesh::node-mass-vector node) 1)))))))))))

(defun map-stiffness-quasi-static (sim)
  (with-accessors ((mesh cl-mpm:sim-mesh)
                   (mps cl-mpm:sim-mps))
      sim
    (cl-mpm::iterate-over-nodes
     mesh
     (lambda (node)
       (declare (cl-mpm/mesh::node node))
       (when t
         (cl-mpm/fastmaths:fast-zero (cl-mpm/mesh::node-mass-vector node))
         (setf (the double-float (cl-mpm/mesh::node-mass node)) 0d0))))

    (let* ((h (cl-mpm/mesh::mesh-resolution mesh))
           (nd (cl-mpm/mesh::mesh-nd mesh))
           (mass-scale (the double-float (/ 1d0 (the double-float (cl-mpm::sim-dt-scale sim))))))
      (declare (double-float h mass-scale)
               (fixnum nd))
      (cl-mpm::iterate-over-mps
       mps
       (lambda (mp)
         (let* ((mp-volume (cl-mpm/particle::mp-volume mp))
                (mp-pmod (cl-mpm/particle::estimate-stiffness mp))
                (df-inv (cl-mpm/particle::mp-deformation-gradient-increment-inverse mp))
                (mp-factor (* mp-pmod
                              mp-volume
                              mass-scale)))
           (declare (type double-float mp-factor mp-pmod mp-volume))
           (setf (cl-mpm/particle::mp-p-modulus mp) mp-pmod)
           (cl-mpm::iterate-over-neighbours
            mesh mp
            (lambda (node svp grads fsvp fgrads)
              (declare
               (cl-mpm/particle:particle mp)
               (cl-mpm/mesh::node node)
               (double-float svp)
               (ignore fsvp fgrads))
              (declare (type double-float mp-pmod mp-volume))
              (with-slots ((node-active cl-mpm/mesh::active)
                           (node-mass cl-mpm/mesh::mass))
                  node
                (declare (type double-float mp-volume mp-pmod svp)
                         (double-float node-mass))
                (when node-active
                  (let ((grads (cl-mpm::gradient-push-forwards-cached
                                grads
                                df-inv))
                        )
                    (when t;(> svp 0d-25)
                      (sb-thread::with-mutex ((cl-mpm/mesh::node-lock node))
                        (incf
                         (cl-mpm/utils:varef (cl-mpm/mesh::node-mass-vector node) 0)
                         (the double-float
                              (*
                               0.5d0
                               (max
                                 (expt (cl-mpm/utils::gradients-dx grads) 2)
                                 (expt (cl-mpm/utils::gradients-dy grads) 2)
                                 (expt (cl-mpm/utils::gradients-dz grads) 2))
                               mp-factor)))
                        ;; (dotimes (i nd)
                        ;;   (incf
                        ;;    (cl-mpm/utils:varef (cl-mpm/mesh::node-mass-vector node) i)
                        ;;    (the double-float
                        ;;         (*
                        ;;          0.5d0
                        ;;          (abs
                        ;;           (case i
                        ;;             (0 (expt (cl-mpm/utils::gradients-dx grads) 2))
                        ;;             (1 (expt (cl-mpm/utils::gradients-dy grads) 2))
                        ;;             (2 (expt (cl-mpm/utils::gradients-dz grads) 2))))
                        ;;          mp-factor))))
                        ))))))))))
      (cl-mpm::iterate-over-nodes
       mesh
       (lambda (node)
         (when (cl-mpm/mesh:node-active node)
           (setf (cl-mpm/mesh:node-mass node)
                 (max
                  (cl-mpm/utils::varef (cl-mpm/mesh::node-mass-vector node) 0)
                  (cl-mpm/utils::varef (cl-mpm/mesh::node-mass-vector node) 1)
                  (cl-mpm/utils::varef (cl-mpm/mesh::node-mass-vector node) 2)
                  ))))))))

(defun map-stiffness-original-quasi-static (sim)
  (with-accessors ((mesh cl-mpm:sim-mesh)
                   (mps cl-mpm:sim-mps))
      sim
    (cl-mpm::iterate-over-nodes
     mesh
     (lambda (node)
       (declare (cl-mpm/mesh::node node))
       (setf (the double-float (cl-mpm/mesh::node-mass node)) 0d0)))
    (let* ((h (cl-mpm/mesh::mesh-resolution mesh))
           (nd (cl-mpm/mesh::mesh-nd mesh))
           (mass-scale (the double-float (/ 1d0 (the double-float (cl-mpm::sim-dt-scale sim))))))
      (declare (double-float h mass-scale)
               (fixnum nd))
      (cl-mpm::iterate-over-mps
       mps
       (lambda (mp)
         (let* ((mp-volume (cl-mpm/particle::mp-volume mp))
                (mp-pmod (cl-mpm/particle::estimate-stiffness mp))
                (ul (estimate-ul-enhancement mp nd))
                (mp-factor (* mp-pmod
                              mp-volume
                              ul
                              mass-scale
                              (/ 1d0 (* h h)))))
           (declare (type double-float mp-factor mp-pmod ul mp-volume))
           (setf (cl-mpm/particle::mp-p-modulus mp) mp-pmod)
           (cl-mpm::iterate-over-neighbours
            mesh mp
            (lambda (node svp grads fsvp fgrads)
              (declare
               (cl-mpm/particle:particle mp)
               (cl-mpm/mesh::node node)
               (double-float svp))
              (declare (type double-float mp-pmod mp-volume ul))
              (with-slots ((node-active cl-mpm/mesh::active)
                           (node-mass cl-mpm/mesh::mass))
                  node
                (declare (type double-float mp-volume mp-pmod svp)
                         (double-float node-mass))
                (when node-active
                  (when (> svp 1d-25)
                    (sb-thread::with-mutex ((cl-mpm/mesh::node-lock node))
                      (incf node-mass
                            (the double-float
                                 (*
                                  0.25d0
                                  mp-factor)))))))))))))))






(defmethod map-stiffness ((sim cl-mpm/dynamic-relaxation::mpm-sim-dr-ul))
  (case (cl-mpm/dynamic-relaxation::sim-mass-matrix-form sim)
    (:P-WAVE (map-stiffness-quasi-static sim))
    (:P-WAVE-PAPER (map-stiffness-original-quasi-static sim))
    (:IMPLICIT-APPROX (implicit-approx-assemble-stiffness sim))
    (:IMPLICIT (implicit-assemble-stiffness sim)))
  ;; (map-stiffness-quasi-static sim)
  ;; (map-stiffness-original-quasi-static sim)
  ;; (map-stiffness-quasi-static sim)
  ;; (implicit-assemble-stiffness sim)
  )


(defgeneric update-node-fictious-mass (sim))

(defmethod update-node-fictious-mass ((sim cl-mpm/dynamic-relaxation::mpm-sim-dr))
  (with-accessors ((mesh cl-mpm::sim-mesh)
                   (dt cl-mpm::sim-dt)
                   (dt-true cl-mpm/dynamic-relaxation::sim-dt-loadstep)
                   (bcs-force-list cl-mpm::sim-bcs-force-list))
      sim
    (map-stiffness sim)
    (loop for bc across bcs-force-list
          do (cl-mpm/bc::assemble-bc-stiffness sim bc dt-true))
    (cl-mpm/ghost::apply-ghost-stiffness sim)
    (cl-mpm/aggregate::update-mass-matrix sim)
    (setf dt 1d0)))

(defmethod cl-mpm::finalise-loadstep ((sim cl-mpm/dynamic-relaxation::mpm-sim-dr-ul))
  ;;DR algorithm requires that finalisation is called once
  (setf (sim-initial-setup sim) nil)
  (with-accessors ((mesh cl-mpm:sim-mesh)
                   (mps cl-mpm:sim-mps)
                   (dt cl-mpm:sim-dt)
                   )
      sim
    (when (eq (cl-mpm::sim-velocity-algorithm sim) :QUASI-STATIC)
      (cl-mpm::iterate-over-nodes
       mesh
       (lambda (n)
         (when (cl-mpm/mesh:node-active n)
           (cl-mpm/fastmaths::fast-zero (cl-mpm/mesh::node-velocity n))))))
    (cl-mpm::g2p
     mesh
     mps
     dt
     (cl-mpm:sim-damping-factor sim)
     (cl-mpm::sim-velocity-algorithm sim)))
  (call-next-method)
  (when (cl-mpm::sim-allow-mp-damage-removal sim)
    (cl-mpm::remove-material-damaged sim))
  )
(defun midpoint-starter (sim)
  (with-slots ((mesh cl-mpm::mesh)
               (mps cl-mpm::mps)
               (bcs cl-mpm::bcs)
               (bcs-force cl-mpm::bcs-force)
               (dt cl-mpm::dt)
               (fbar cl-mpm::enable-fbar)
               (dt-loadstep dt-loadstep)
               (agg cl-mpm/aggregate::enable-aggregate))
      sim
    (progn
      (setf dt 1d0)
      (cl-mpm/penalty::reset-penalty sim)
      (cl-mpm::reset-nodes-force sim)
      (cl-mpm::apply-essential-bcs sim)
      (cl-mpm::update-stress mesh mps dt-loadstep fbar)
      (cl-mpm::apply-force-bcs sim dt-loadstep)
      (cl-mpm/damage::calculate-damage sim dt-loadstep)
      (cl-mpm::p2g-force-fs sim)
      (let ((dt-scale (cl-mpm::sim-dt-scale sim)))
        (setf (cl-mpm::sim-dt-scale sim) (* 1d0 dt-scale))
        (update-node-fictious-mass sim)
        ;; (update-node-forces-midpoint-starter sim)
        (cl-mpm::update-node-forces sim)
        (setf (cl-mpm::sim-dt-scale sim) dt-scale)
        ;; (cl-mpm::reset-node-displacement sim)
        )
      ;; (cl-mpm/aggregate::project-displacement sim)
      (cl-mpm::iterate-over-nodes
       mesh
       (lambda (n)
         (when (cl-mpm/mesh:node-active n)
           (cl-mpm/fastmaths::fast-zero (cl-mpm/mesh::node-force n))
           (cl-mpm/fastmaths::fast-zero (cl-mpm/mesh::node-residual n))
           (cl-mpm/fastmaths::fast-zero (cl-mpm/mesh::node-residual-prev n))
           (cl-mpm/fastmaths::fast-zero (cl-mpm/mesh::node-velocity n))
           (cl-mpm/fastmaths::fast-zero (cl-mpm/mesh::node-displacment n))
           (cl-mpm/fastmaths:fast-fmacc
            (cl-mpm/mesh::node-velocity n)
            (cl-mpm/mesh::node-acceleration n)
            (- 0.5d0)
            )
           ;; (cl-mpm/fastmaths::fast-zero (cl-mpm/mesh::node-force n))
           ;; (cl-mpm/utils::vector-copy-into (cl-mpm/mesh::node-force n)
           ;;                                 (cl-mpm/mesh::node-residual n))
           )))
      (cl-mpm::reset-nodes-force sim)
      (cl-mpm::apply-essential-bcs sim))))

(defmethod cl-mpm::reset-loadstep ((sim mpm-sim-dr-ul))
  (setf (sim-initial-setup sim) nil)
  (setf (cl-mpm::sim-stats-oobf sim) (cl-mpm/dynamic-relaxation::sim-convergence-critera sim))
  ;; (format t "RESET--------------------------------------~%")
  (call-next-method))

(defgeneric pre-step (sim))
(defmethod pre-step ((sim mpm-sim-dr-ul))
  (with-slots ((mesh cl-mpm::mesh)
               (mps cl-mpm::mps)
               (bcs cl-mpm::bcs)
               (bcs-force cl-mpm::bcs-force)
               (dt cl-mpm::dt)
               (dt-loadstep dt-loadstep)
               (mass-filter cl-mpm::mass-filter)
               (split cl-mpm::allow-mp-split)
               (enable-damage cl-mpm::enable-damage)
               (nonlocal-damage cl-mpm::nonlocal-damage)
               (fbar cl-mpm::enable-fbar)
               (initial-setup initial-setup)
               (enable-aggregate cl-mpm/aggregate::enable-aggregate)
               (damping cl-mpm::damping-factor)
               (ghost-factor cl-mpm::ghost-factor)
               (vel-algo cl-mpm::velocity-algorithm))
      sim
    (setf (cl-mpm/dynamic-relaxation::sim-solve-count sim) 0)
    ;; (cl-mpm::reset-mesh-active sim)
    (cl-mpm::reset-grid mesh :reset-displacement t)
    (cl-mpm::reset-node-displacement sim)
    (cl-mpm::p2g mesh mps vel-algo)
    (setf (cl-mpm::sim-dt sim) 1d0)
    (when (> mass-filter 0d0)
      (cl-mpm::filter-grid mesh (cl-mpm::sim-mass-filter sim)))
    ;; (cl-mpm::compact-mesh-active sim)
    (cl-mpm::apply-essential-bcs sim)
    ;; (cl-mpm::compact-mesh-active sim)
    (cl-mpm::filter-cells sim)
    ;; (cl-mpm::update-cells sim)
    (when ghost-factor
      (cl-mpm/ghost::build-ghost-cache sim))
    (cl-mpm::apply-essential-bcs sim)
    (cl-mpm::iterate-over-nodes
     mesh
     (lambda (n)
       (when (cl-mpm/mesh::node-active n)
         (setf
          (cl-mpm/mesh::node-true-mass n) (cl-mpm/mesh:node-mass n)))
       (cl-mpm/fastmaths:fast-zero (cl-mpm/mesh::node-true-velocity n))))
    ;; (cl-mpm::reset-grid mesh :reset-displacement t)
    (cl-mpm::reset-node-displacement sim)
    (cl-mpm::zero-grid-velocity (cl-mpm:sim-mesh sim))
    (midpoint-starter sim)
    ;; (cl-mpm::zero-grid-velocity (cl-mpm:sim-mesh sim))
    ;; (cl-mpm::reset-node-displacement sim)
    (setf (cl-mpm::sim-damping-factor sim) 0d0)
    (setf initial-setup t)))

(defmethod cl-mpm::update-nodes ((sim cl-mpm/dynamic-relaxation::mpm-sim-dr-ul))
  (with-accessors ((mesh cl-mpm::sim-mesh)
                   (dt cl-mpm::sim-dt)
                   (agg cl-mpm/aggregate::sim-enable-aggregate))
      sim
    (cl-mpm::iterate-over-nodes
     mesh
     (lambda (node)
       (when (and (cl-mpm/mesh:node-active node)
                  (or (not (cl-mpm/mesh::node-agg node))
                      (cl-mpm/mesh::node-interior node)))
         (cl-mpm::update-node node dt))))
    (when agg
      (cl-mpm/aggregate::project-displacement sim))))

(defmethod cl-mpm::update-sim ((sim mpm-sim-dr-ul))
  "Update stress last algorithm"
  (declare (cl-mpm::mpm-sim sim))
  (with-slots ((mesh cl-mpm::mesh)
               (mps cl-mpm::mps)
               (bcs cl-mpm::bcs)
               (bcs-force cl-mpm::bcs-force)
               (dt cl-mpm::dt)
               (dt-loadstep dt-loadstep)
               (mass-filter cl-mpm::mass-filter)
               (split cl-mpm::allow-mp-split)
               (enable-damage cl-mpm::enable-damage)
               (nonlocal-damage cl-mpm::nonlocal-damage)
               (fbar cl-mpm::enable-fbar)
               (ghost-factor cl-mpm::ghost-factor)
               (initial-setup initial-setup)
               (enable-aggregate cl-mpm/aggregate::enable-aggregate)
               (damping cl-mpm::damping-factor)
               (damping-scale cl-mpm/dynamic-relaxation::damping-scale)
               (solve-count cl-mpm/dynamic-relaxation::solve-count)
               (mass-update-iter cl-mpm/dynamic-relaxation::mass-update-count)
               (vel-algo cl-mpm::velocity-algorithm))
      sim
    (declare (fixnum solve-count mass-update-iter))
    (unless initial-setup
      (pre-step sim))
    (setf dt 1d0)
    (cl-mpm/penalty::reset-penalty sim)
    (cl-mpm::reset-nodes-force sim)
    (cl-mpm::apply-essential-bcs sim)
    (cl-mpm::update-stress mesh mps dt-loadstep fbar)
    (cl-mpm::apply-force-bcs sim dt-loadstep)
    ;; (cl-mpm/damage::calculate-damage mesh mps dt-loadstep fbar)
    (cl-mpm::p2g-force-fs sim)
    (when ghost-factor
      (cl-mpm/ghost::apply-ghost-cached sim))
    (when (= (mod solve-count mass-update-iter) 0)
      (update-node-fictious-mass sim))
    ;;Update our nodes after force mapping
    (update-node-forces-quasi-static sim)
    (cl-mpm::apply-essential-bcs sim)
    (cl-mpm::update-nodes sim)
    (cl-mpm::update-filtered-cells sim)
    (cl-mpm::g2p mesh mps dt damping :TRIAL)
    (setf (cl-mpm::sim-velocity-algorithm sim) :QUASI-STATIC)
    (incf solve-count)
    )
  )






(defmethod pre-step ((sim mpm-sim-dr-damage-ul))
  (with-accessors ((mesh cl-mpm:sim-mesh)
                   (mps cl-mpm:sim-mps)
                   (delocal-counter cl-mpm/damage::sim-damage-delocal-counter-max))
      sim
    (call-next-method)
    (setf delocal-counter -1)
    (format t "Update localisation list~%")
    (cl-mpm/damage::update-delocalisation-list sim)))



(defmethod cl-mpm::update-sim ((sim mpm-sim-dr-damage-ul))
  "Update stress last algorithm"
  (declare (cl-mpm::mpm-sim sim))
  (with-slots ((mesh cl-mpm::mesh)
               (mps cl-mpm::mps)
               (bcs cl-mpm::bcs)
               (bcs-force cl-mpm::bcs-force)
               (dt cl-mpm::dt)
               (dt-loadstep dt-loadstep)
               (mass-filter cl-mpm::mass-filter)
               (split cl-mpm::allow-mp-split)
               (enable-damage cl-mpm::enable-damage)
               (nonlocal-damage cl-mpm::nonlocal-damage)
               (fbar cl-mpm::enable-fbar)
               (ghost-factor cl-mpm::ghost-factor)
               (initial-setup initial-setup)
               (enable-aggregate cl-mpm/aggregate::enable-aggregate)
               (damping cl-mpm::damping-factor)
               (damping-scale cl-mpm/dynamic-relaxation::damping-scale)
               (vel-algo cl-mpm::velocity-algorithm)
               (solve-count cl-mpm/dynamic-relaxation::solve-count)
               (mass-update-iter cl-mpm/dynamic-relaxation::mass-update-count)
               )
      sim
    (declare (double-float damping-scale damping))
    (unless initial-setup
      (pre-step sim))
    (when cl-mpm/utils::*workers-nesting*
      (format t "Threads are nested at beginning of step?~A~%" cl-mpm/utils::*workers-nesting*))
    (cl-mpm/penalty::reset-penalty sim)
    (setf dt 1d0)
    (cl-mpm::reset-nodes-force sim)
    (cl-mpm::apply-essential-bcs sim)
    (cl-mpm::update-stress mesh mps dt-loadstep fbar)
    (cl-mpm::apply-force-bcs sim dt-loadstep)
    (cl-mpm/damage::calculate-damage sim dt-loadstep)
    (cl-mpm::p2g-force-fs sim)
    (when ghost-factor
      (cl-mpm/ghost::apply-ghost-cached sim)
      (cl-mpm::apply-essential-bcs sim))
    (when (= (mod solve-count mass-update-iter) 0)
      (update-node-fictious-mass sim))
    ;; ;;Update our nodes after force mapping
    (update-node-forces-quasi-static sim)
    (cl-mpm::apply-essential-bcs sim)
    (cl-mpm::update-nodes sim)
    (cl-mpm::update-filtered-cells sim)
    ;; (cl-mpm::g2p mesh mps dt damping :TRIAL)
    (incf solve-count)
    (setf (cl-mpm::sim-velocity-algorithm sim) :QUASI-STATIC)
    ;; (cl-mpm::update-dynamic-stats sim)
    ))

(cl-mpm/utils::with-arb-pool
  (defun update-node-forces-midpoint-starter (sim)
    (with-accessors ((mesh cl-mpm:sim-mesh)
                     (mass-scale cl-mpm:sim-mass-scale)
                     (damping cl-mpm:sim-damping-factor)
                     (damping-scale cl-mpm/dynamic-relaxation::sim-damping-scale)
                     (damping-algo cl-mpm::sim-damping-algorithm)
                     (agg-elems cl-mpm/aggregate::sim-agg-elems)
                     (dt cl-mpm:sim-dt)
                     (solve-count sim-solve-count)
                     (damping-update-count sim-damping-update-count)
                     (enable-aggregate cl-mpm/aggregate::sim-enable-aggregate))
        sim
      (declare (fixnum solve-count damping-update-count)
               (double-float dt damping damping-scale))
      ;; (cl-mpm::apply-essential-bcs sim)
      (cl-mpm:iterate-over-nodes
       mesh
       (lambda (node)
         (when (cl-mpm/mesh:node-active node)
           (cl-mpm::calculate-forces-midpoint node 0d0 0d0 mass-scale))))
      (cl-mpm::compute-reaction-force sim)
      ;;For each aggregated element set solve mass matrix and velocity
      (when enable-aggregate
        (let* ()
          (cl-mpm/aggregate::iterate-over-dimensions
           (cl-mpm::mesh-nd mesh)
           (lambda (d)
             (let* ((f (cl-mpm/aggregate::aggregate-vec
                        sim
                        (cl-mpm/aggregate::assemble-global-vec sim #'cl-mpm/mesh::node-force d) d))
                    (et (cl-mpm/aggregate::sim-global-sparse-et sim))
                    (e (cl-mpm/aggregate::sim-global-sparse-e sim))
                    (sma (cl-mpm/aggregate::sim-global-sparse-ma sim))
                    (bcs-int (aref (cl-mpm/aggregate::sim-global-bcs-int sim) d))
                    (bcs (aref (cl-mpm/aggregate::sim-global-bcs sim) d))
                    (work-vec (grab-new))
                    (work-vec-agg (grab-new))
                    (fg (grab-new))
                    (f (grab-new))
                    )
               (cl-mpm/utils::resize-vector fg (cl-mpm/utils::sparse-matrix-nrows e))
               (cl-mpm/utils::resize-vector f (cl-mpm/utils::sparse-matrix-nrows et))
               (cl-mpm/aggregate::aggregate-vec
                sim (cl-mpm/aggregate::assemble-global-vec sim #'cl-mpm/mesh::node-force d fg) d
                f)
               (cl-mpm/utils::resize-vector work-vec (cl-mpm/utils::sparse-matrix-nrows e))
               (cl-mpm/utils::resize-vector work-vec-agg (cl-mpm/utils::sparse-matrix-nrows et))
               (let* ((acc
                        (cl-mpm/linear-solver::solve-conjugant-gradients
                         (lambda (v)
                           (cl-mpm/fastmaths::fast-@-sparse-mat-dense-vec-masked-multithread
                            e
                            v
                            bcs
                            bcs-int
                            work-vec
                            )
                           (cl-mpm/fastmaths::fast-.*
                            sma
                            work-vec
                            work-vec)
                           (cl-mpm/fastmaths::fast-@-sparse-mat-dense-vec-masked-multithread
                            et
                            work-vec
                            bcs-int
                            bcs
                            work-vec-agg))
                         f
                         :tol 1d-35
                         :max-iters 10000
                         :mask bcs-int)))
                 (cl-mpm/aggregate::zero-global sim #'cl-mpm/mesh::node-acceleration d)
                 (cl-mpm/aggregate::project-int-vec sim acc #'cl-mpm/mesh::node-acceleration d)))))))
      (setf damping 0d0)
      (cl-mpm:iterate-over-nodes
       mesh
       (lambda (node)
         (when (cl-mpm/mesh:node-active node)
           (with-accessors ((mass cl-mpm::node-mass)
                            (vel cl-mpm::node-velocity)
                            (force cl-mpm::node-force)
                            (internal cl-mpm/mesh::node-interior)
                            (agg cl-mpm/mesh::node-agg)
                            (acc cl-mpm::node-acceleration))
               node
             (when (or (not agg)
                       internal)
               (cl-mpm::integrate-vel-euler vel acc mass mass-scale -0.5d0 damping)
               ;; (cl-mpm/fastmaths:fast-zero acc)
               ;; (cl-mpm/fastmaths:fast-zero force)
               )))))
      (cl-mpm::apply-essential-bcs sim)
      )))
(cl-mpm/utils::with-arb-pool
  (defun update-node-forces-quasi-static (sim)
    (with-accessors ((mesh cl-mpm:sim-mesh)
                     (mass-scale cl-mpm:sim-mass-scale)
                     (damping cl-mpm:sim-damping-factor)
                     (damping-scale cl-mpm/dynamic-relaxation::sim-damping-scale)
                     (damping-algo cl-mpm::sim-damping-algorithm)
                     (agg-elems cl-mpm/aggregate::sim-agg-elems)
                     (dt cl-mpm:sim-dt)
                     (solve-count sim-solve-count)
                     (damping-update-count sim-damping-update-count)
                     (enable-aggregate cl-mpm/aggregate::sim-enable-aggregate))
        sim
      (declare (fixnum solve-count damping-update-count)
               (double-float dt damping damping-scale))
      ;; (cl-mpm::apply-essential-bcs sim)
      (cl-mpm:iterate-over-nodes
       mesh
       (lambda (node)
         (when (cl-mpm/mesh:node-active node)
           (cl-mpm::calculate-forces-midpoint node 0d0 0d0 mass-scale))))
      (cl-mpm::compute-reaction-force sim)
      ;;For each aggregated element set solve mass matrix and velocity
      (when enable-aggregate
        (let* ()
          (cl-mpm/aggregate::iterate-over-dimensions
           (cl-mpm::mesh-nd mesh)
           (lambda (d)
             (let* ((f (cl-mpm/aggregate::aggregate-vec
                        sim
                        (cl-mpm/aggregate::assemble-global-vec sim #'cl-mpm/mesh::node-force d) d))
                    (et (cl-mpm/aggregate::sim-global-sparse-et sim))
                    (e (cl-mpm/aggregate::sim-global-sparse-e sim))
                    (sma (cl-mpm/aggregate::sim-global-sparse-ma sim))
                    (bcs-int (aref (cl-mpm/aggregate::sim-global-bcs-int sim) d))
                    (bcs (aref (cl-mpm/aggregate::sim-global-bcs sim) d))
                    (work-vec (grab-new))
                    (work-vec-agg (grab-new))
                    (fg (grab-new))
                    (f (grab-new))
                    ;; (work-vec (cl-mpm/utils::arb-vector (length (cl-mpm/aggregate::sim-agg-nodes-fd sim))))
                    ;; (work-vec-agg (cl-mpm/utils::arb-vector (length (cl-mpm/aggregate::sim-agg-nodes-fdc sim))))
                    )
               (cl-mpm/utils::resize-vector fg (cl-mpm/utils::sparse-matrix-nrows e))
               (cl-mpm/utils::resize-vector f (cl-mpm/utils::sparse-matrix-nrows et))
               (cl-mpm/aggregate::aggregate-vec
                sim (cl-mpm/aggregate::assemble-global-vec sim #'cl-mpm/mesh::node-force d fg) d
                f)
               (cl-mpm/utils::resize-vector work-vec (cl-mpm/utils::sparse-matrix-nrows e))
               (cl-mpm/utils::resize-vector work-vec-agg (cl-mpm/utils::sparse-matrix-nrows et))
               (let* ((acc (grab-new)))
                 (cl-mpm/utils::resize-vector acc (cl-mpm/utils::sparse-matrix-nrows et))
                 (cl-mpm/linear-solver::solve-conjugant-gradients
                  (lambda (v)
                    (cl-mpm/fastmaths::fast-@-sparse-mat-dense-vec-masked-multithread
                     e
                     v
                     bcs
                     bcs-int
                     work-vec
                     )
                    (cl-mpm/fastmaths::fast-.*
                     sma
                     work-vec
                     work-vec)
                    (cl-mpm/fastmaths::fast-@-sparse-mat-dense-vec-masked-multithread
                     et
                     work-vec
                     bcs-int
                     bcs
                     work-vec-agg))
                  f
                  :tol 1d-25
                  :max-iters 10000
                  :mask bcs-int
                  :result acc)
                 (cl-mpm/aggregate::zero-global sim #'cl-mpm/mesh::node-acceleration d)
                 (cl-mpm/aggregate::project-int-vec sim acc #'cl-mpm/mesh::node-acceleration d))
               )))))
      (when (= (mod solve-count damping-update-count) 0)
        ;; (pprint "!Hello")
        (setf damping (the double-float (cl-mpm/dynamic-relaxation::dr-estimate-damping sim))))
      (when (sim-kinetic-damping sim)
        (setf damping 0d0))
      (cl-mpm:iterate-over-nodes
       mesh
       (lambda (node)
         (when (cl-mpm/mesh:node-active node)
           (with-accessors ((mass cl-mpm::node-mass)
                            (vel cl-mpm::node-velocity)
                            (force cl-mpm::node-force)
                            (internal cl-mpm/mesh::node-interior)
                            (agg cl-mpm/mesh::node-agg)
                            (acc cl-mpm::node-acceleration))
               node
             (when (or (not agg)
                       internal)
               (cl-mpm::integrate-vel-midpoint vel acc mass mass-scale dt damping))))))
      (cl-mpm::apply-essential-bcs sim)

      (with-accessors ((ke-prev sim-ke-prev)
                       (ke sim-ke)
                       (ke-damping sim-kinetic-damping))
          sim
        (when ke-damping
          (setf ke (calculate-ke sim))
          (setf damping 0d0)
          ;; (setf ke (cl-mpm::sim-stats-energy sim))
          (when (> ke-prev ke)
            (cl-mpm::zero-grid-velocity (cl-mpm:sim-mesh sim))
            (cl-mpm::reset-grid-acceleration (cl-mpm:sim-mesh sim))
            ;; (cl-mpm::reset-nodes-force sim)
            (setf ke 0d0))
          (setf ke-prev ke)))
      ;; (cl-mpm::apply-essential-bcs sim)
      )))
(defmethod cl-mpm::update-node-forces ((sim cl-mpm/dynamic-relaxation::mpm-sim-dr-ul))
  (update-node-forces-quasi-static sim))




(defmethod cl-mpm::finalise-loadstep ((sim cl-mpm/dynamic-relaxation::mpm-sim-dr-usf))
  ;;DR algorithm requires that finalisation is called once
  (reset-mp-velocity sim)
  (call-next-method)
  )

(defmethod cl-mpm::update-sim ((sim cl-mpm/dynamic-relaxation::mpm-sim-dr-usf))
  "update stress first algorithm"
  (with-slots ((mesh cl-mpm::mesh)
               (mps cl-mpm::mps)
               (bcs cl-mpm::bcs)
               (bcs-force cl-mpm::bcs-force)
               (dt cl-mpm::dt)
               (dt-loadstep dt-loadstep)
               (mass-filter cl-mpm::mass-filter)
               (split cl-mpm::allow-mp-split)
               (enable-damage cl-mpm::enable-damage)
               (nonlocal-damage cl-mpm::nonlocal-damage)
               (fbar cl-mpm::enable-fbar)
               
               (ghost-factor cl-mpm::ghost-factor)
               (initial-setup initial-setup)
               (enable-aggregate cl-mpm/aggregate::enable-aggregate)
               (damping cl-mpm::damping-factor)
               (damping-scale cl-mpm/dynamic-relaxation::damping-scale)
               (time cl-mpm::time)
               (vel-algo cl-mpm::velocity-algorithm))
                sim
    (progn
      (cl-mpm::reset-grid mesh)
      (when (> (length mps) 0)
        (cl-mpm::p2g mesh mps vel-algo)
        (when (> mass-filter 0d0)
          (cl-mpm::filter-grid mesh mass-filter))
        (setf (cl-mpm:sim-dt sim) (* (cl-mpm::sim-dt-scale sim) (cl-mpm::calculate-min-dt sim)))
        (cl-mpm::filter-cells sim)
        (cl-mpm::apply-essential-bcs sim)
        (cl-mpm::update-node-kinematics sim)
        (cl-mpm::apply-essential-bcs sim)
        ;;trial update displacements
        (cl-mpm::update-nodes sim)
        (cl-mpm::update-cells sim)

        (cl-mpm::update-stress mesh mps dt fbar)
        (cl-mpm::apply-force-bcs sim dt-loadstep)
        ;; (update-node-fictious-mass sim)
        ;; (setf (cl-mpm:sim-dt sim) 1d0)
        ;; map forces onto nodes
        (cl-mpm::p2g-force sim)

        (cl-mpm::update-node-forces sim)
        (cl-mpm::reset-node-displacement sim)
        (cl-mpm::update-nodes sim)
        (cl-mpm::apply-essential-bcs sim)
        (cl-mpm::update-dynamic-stats sim)
        ;; Also updates mps inline
        (cl-mpm::g2p mesh mps dt damping vel-algo)
        (cl-mpm::update-particles sim)
        (cl-mpm::new-loadstep sim)
        )
      (incf time dt))))

(defmethod estimate-static-oobf ((sim mpm-sim-implict-dynamic))
  (with-accessors ((mesh cl-mpm:sim-mesh)
                   (sim-agg cl-mpm/aggregate::sim-enable-aggregate))
      sim
    (destructuring-bind (energy
                         oobf-num
                         oobf-denom
                         power)
        (cl-mpm::reduce-over-nodes
         (cl-mpm:sim-mesh sim)
         (lambda (node)
           (if (and (cl-mpm/mesh:node-active node)
                    (not (cl-mpm/mesh::node-agg node)))
               (with-accessors ((active cl-mpm/mesh::node-active)
                                (f-ext cl-mpm/mesh::node-external-force)
                                (f-int cl-mpm/mesh::node-internal-force)
                                (node-oobf cl-mpm/mesh::node-oobf)
                                (mass cl-mpm/mesh::node-mass)
                                (volume cl-mpm/mesh::node-volume)
                                (volume-t cl-mpm/mesh::node-volume-true)
                                (vel cl-mpm/mesh::node-velocity)
                                (disp cl-mpm/mesh::node-displacment)
                                )
                   node
                 (declare (double-float mass))
                 (let ()
                   (list
                    (* 0.5d0 mass (cl-mpm/fastmaths::mag-squared vel))
                    (cl-mpm/fastmaths::mag-squared (cl-mpm/fastmaths::fast-.+-vector f-ext f-int))
                    (cl-mpm/fastmaths::mag-squared f-ext)
                    (cl-mpm/fastmaths:dot disp f-ext))))
               (list 0d0 0d0 0d0 0d0)))
         (lambda (a b) (mapcar (lambda (x y) (declare (double-float x y)) (+ x y)) a b)))
      (declare (double-float  energy oobf-num oobf-denom power))
      (when sim-agg
        (cl-mpm/aggregate::iterate-over-dimensions-with-mutex
         (cl-mpm/mesh::mesh-nd mesh)
         (lambda (d mut)
           (let* ((f-int (cl-mpm/aggregate::assemble-global-vec sim #'cl-mpm/mesh::node-internal-force d))
                  (f-ext (cl-mpm/aggregate::assemble-global-vec sim #'cl-mpm/mesh::node-external-force d))
                  (ma (cl-mpm/aggregate::sim-global-ma sim))
                  (mv (cl-mpm/aggregate::assemble-global-scalar sim #'cl-mpm/mesh::node-mass))
                  (vi (cl-mpm/aggregate::assemble-internal-vec sim #'cl-mpm/mesh::node-velocity d))
                  (disp (cl-mpm/aggregate::assemble-global-vec sim #'cl-mpm/mesh::node-displacment d)))
             (let ((doobf-num (cl-mpm/fastmaths::mag-squared
                               (cl-mpm/aggregate::aggregate-vec sim (cl-mpm/fastmaths:fast-.+ f-int f-ext) d)
                               ))
                   (doobf-denom (cl-mpm/fastmaths::mag-squared
                                 (cl-mpm/aggregate::aggregate-vec sim f-ext d)))
                   (dpower (cl-mpm/fastmaths:dot
                            disp f-ext))
                   (denergy (* 0.5d0 (cl-mpm/fastmaths::dot vi (cl-mpm/aggregate::@-mass-matrix-vec sim vi d)))))
               (sb-thread:with-mutex (mut)
                 (incf oobf-num doobf-num)
                 (incf oobf-denom doobf-denom)
                 (incf power dpower)
                 (incf energy denergy)))))))
      (let ((oobf 0d0)
            (oobf-num (sqrt oobf-num))
            (oobf-denom (sqrt oobf-denom))
            )
        (if (> oobf-denom 0d0)
            (setf oobf (/ oobf-num oobf-denom))
            (setf oobf (if (> oobf-num 0d0) sb-ext:double-float-positive-infinity 0d0)))
        oobf))))

(defmethod cl-mpm::update-sim ((sim mpm-sim-dr-paper))
  "Update stress last algorithm"
  (declare (cl-mpm::mpm-sim sim))
  (with-slots ((mesh cl-mpm::mesh)
               (mps cl-mpm::mps)
               (bcs cl-mpm::bcs)
               (bcs-force cl-mpm::bcs-force)
               (dt cl-mpm::dt)
               (dt-loadstep dt-loadstep)
               (mass-filter cl-mpm::mass-filter)
               (split cl-mpm::allow-mp-split)
               (enable-damage cl-mpm::enable-damage)
               (nonlocal-damage cl-mpm::nonlocal-damage)
               (fbar cl-mpm::enable-fbar)
               
               (ghost-factor cl-mpm::ghost-factor)
               (initial-setup initial-setup)
               (enable-aggregate cl-mpm/aggregate::enable-aggregate)
               (damping cl-mpm::damping-factor)
               (damping-scale cl-mpm/dynamic-relaxation::damping-scale)
               (solve-count cl-mpm/dynamic-relaxation::solve-count)
               (mass-update-iter cl-mpm/dynamic-relaxation::mass-update-count)
               (vel-algo cl-mpm::velocity-algorithm))
      sim
    (declare (fixnum solve-count mass-update-iter))
    (unless initial-setup
      (pre-step sim)
      (with-accessors ((ke-prev sim-ke-prev)
                       (ke sim-ke))
          sim
        (setf ke 0d0
              ke-prev 0d0)))
    (setf dt 1d0)

    (cl-mpm::reset-nodes-force sim)
    (cl-mpm::apply-essential-bcs sim)
    (cl-mpm::update-stress mesh mps dt-loadstep fbar)
    (cl-mpm::p2g-force-fs sim)

    (when (= (mod solve-count mass-update-iter) 0)
      (update-node-fictious-mass sim))
    (incf solve-count)
    ;;Update our nodes after force mapping
    (update-node-forces-quasi-static sim)
    (cl-mpm::update-nodes sim)
    (setf (cl-mpm::sim-velocity-algorithm sim) :QUASI-STATIC))
  )
(defmethod update-node-fictious-mass ((sim cl-mpm/dynamic-relaxation::mpm-sim-dr-paper))
  (with-accessors ((mesh cl-mpm::sim-mesh)
                   (dt cl-mpm::sim-dt)
                   )
      sim
    (map-stiffness-quasi-static sim)
    (cl-mpm/aggregate::update-mass-matrix sim)
    (setf dt 1d0)))

