(in-package :cl-mpm/damage)
(declaim #.cl-mpm/settings:*optimise-setting*)

(defun apply-isotropic-degredation (mp)
  (with-accessors ((damage        cl-mpm/particle::mp-damage)
                   (undamaged-stress        cl-mpm/particle::mp-undamaged-stress)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (stress        cl-mpm/particle::mp-stress)
                   (enable-damage cl-mpm/particle::mp-enable-damage)
                   (p-mod cl-mpm/particle::mp-p-modulus-0)
                   (e cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu))
      mp
    (declare (double-float damage j))
    (when (> damage 0.0d0)
      (cl-mpm/utils:voigt-copy-into undamaged-stress stress)
      (cl-mpm/fastmaths:fast-scale! stress (/ (- 1d0 damage) j))
      (setf p-mod
            (*
             (max 1d-9 (- 1d0 damage))
             (cl-mpm/particle::compute-p-modulus mp))))))

(defun apply-tensile-stress-degredation (mp)
  (with-accessors ((damage cl-mpm/particle::mp-damage)
                   (undamaged-stress cl-mpm/particle::mp-undamaged-stress)
                   (stress cl-mpm/particle::mp-stress)
                   (def cl-mpm/particle::mp-deformation-gradient)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (enable-damage cl-mpm/particle::mp-enable-damage)
                   (p-mod cl-mpm/particle::mp-p-modulus-0)
                   (e cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu))
      mp
    (let ()
      (when (> damage 0.0d0)
        (cl-mpm/utils::copy-into undamaged-stress stress)
        (cl-mpm/fastmaths:fast-scale! stress (/ 1d0 j))
        (multiple-value-bind (l v) (cl-mpm/utils::eig
                                    (cl-mpm/utils::voight-to-matrix
                                     stress))

          (let* ((degredation (expt (- 1d0 damage) 1d0)))
            (loop for i from 0 to 2
                  do (let* ((sii (nth i l)))
                       (when (> sii 0d0)
                         ;;Tensile damage -> unbounded
                         (setf (nth i l) (* sii degredation)))))
            (setf stress
                  (cl-mpm/utils:matrix-to-voight
                   (magicl:@
                    v
                    (cl-mpm/utils::matrix-diag l)
                    (cl-mpm/utils:transpose v))
                   stress))))))))

(defun apply-tensile-strain-degredation (mp)
  (with-accessors ((damage        cl-mpm/particle::mp-damage)
                   (stress        cl-mpm/particle::mp-stress)
                   (strain        cl-mpm/particle::mp-strain)
                   (enable-damage cl-mpm/particle::mp-enable-damage)
                   (p-mod cl-mpm/particle::mp-p-modulus-0)
                   (def cl-mpm/particle::mp-deformation-gradient)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (e cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu)
                   (de cl-mpm/particle::mp-elastic-matrix))
      mp
    (when t;;(> damage 0.0d0)
      (multiple-value-bind (l v) (cl-mpm/utils::eig (cl-mpm/utils::voight-to-matrix strain))
        (let* ()
          ;; (cl-mpm/utils::copy-into undamaged-stress stress)
          (loop for i from 0 to 2
                do (let* ((sii (nth i l)))
                     ;;Tensile damage -> unbounded
                     (when (> sii 0d0)
                       (setf (nth i l)
                             (* (nth i l)
                                0.01d0
                                ;; (expt (- 1d0 damage) 1)
                                )))))
          ;; (pprint strain)
          (let ((strain+ (cl-mpm/utils:matrix-to-voigt
                          (magicl:@
                           v
                           (cl-mpm/utils::matrix-diag l)
                           (cl-mpm/utils:transpose v))))
                )
            ;; (pprint strain+)
            (setf stress
                  (cl-mpm/constitutive::linear-elastic-mat
                   strain+
                   de
                   stress))
            (cl-mpm/fastmaths:fast-scale! stress (/ 1d0 j))))))))


(defun apply-vol-degredation (mp)
  (with-accessors ((damage        cl-mpm/particle::mp-damage)
                   (stress        cl-mpm/particle::mp-stress)
                   (enable-damage cl-mpm/particle::mp-enable-damage)
                   (p-mod cl-mpm/particle::mp-p-modulus-0)
                   (e cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu))
      mp
    (declare (double-float damage))
    (when (and
           (> damage 0.0d0))
      (let ((p (/ (cl-mpm/constitutive::voight-trace stress) 3d0))
            (s (cl-mpm/constitutive::deviatoric-voigt stress)))
        (setf stress
              (cl-mpm/fastmaths:fast-.+
               (cl-mpm/constitutive::voight-eye p)
               (cl-mpm/fastmaths:fast-scale! s (- 1d0 damage))
               stress))
        (let* ((K (/ e (* 3 (- 1d0 (* 2 nu)))))
               (G (/ e (* 2 (+ 1d0 nu))))
               (P-0 (+ K (* G (/ 4 3))))
               (P (+ K (* (- 1d0 damage) G (/ 4 3)))))
          (setf p-mod (* P-0 (max 1d-9 (/ P P-0)))))))))
(defun apply-vol-tensile-degredation (mp)
  (with-accessors ((damage        cl-mpm/particle::mp-damage)
                   (stress        cl-mpm/particle::mp-stress)
                   (enable-damage cl-mpm/particle::mp-enable-damage)
                   (p-mod cl-mpm/particle::mp-p-modulus-0)
                   (e cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu)
                   )
      mp
    (declare (double-float damage))
    (when (and
           ;; enable-damage
           (> damage 0.0d0))
      (let* (
             (p (/ (cl-mpm/constitutive::voight-trace stress) 3d0))
             (pind p)
             ;; (pind p)
             (s (cl-mpm/constitutive::deviatoric-voigt stress)))
        (setf p
              (if (> pind 0d0)
                  (* (- 1d0 damage) p)
                  p))
        (setf stress
              (cl-mpm/fastmaths:fast-.+
               (cl-mpm/constitutive::voight-eye p)
               (cl-mpm/fastmaths:fast-scale! s (- 1d0 damage))
               stress))
        (let* ((K (/ e (* 3 (- 1d0 (* 2 nu)))))
               (G (/ e (* 2 (+ 1d0 nu))))
               (P-0 (+ K (* 4/3 G))))
          (setf K
                (if (> pind 0d0)
                    (* (- 1d0 damage) K)
                    K))
          (setf G (* G (- 1d0 damage)))

          (when (> (cl-mpm/particle::mp-yield-func mp) 0d0)
            ;; (setf G 0d0)
            (setf K (* K (cos (cl-mpm/particle::mp-phi mp))))
            (setf G (* G (sin (cl-mpm/particle::mp-phi mp))))
            )
          ;; (setf p-mod (max (* P-0 1d-9) (+ K (* 4/3 G))))
          )
        )
      )))

(defun apply-eigen-degredation (mp)
  
  )

(defun apply-vol-pressure-degredation (mp dt pressure)
  (with-accessors ((damage        cl-mpm/particle::mp-damage)
                   (damage-t      cl-mpm/particle::mp-damage-tension)
                   (damage-c      cl-mpm/particle::mp-damage-compression)
                   (damage-s      cl-mpm/particle::mp-damage-shear)
                   (stress        cl-mpm/particle::mp-stress)
                   (p-mod         cl-mpm/particle::mp-p-modulus-0)
                   (E cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu)
                   (def cl-mpm/particle::mp-deformation-gradient)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (enable-damage cl-mpm/particle::mp-enable-damage))
      mp
    (declare (double-float damage damage-t damage-c damage-s))
    (when (and
           ;; enable-damage
           (> damage 0.0d0))
      (let* ((exponent 1)
            (p (/ (cl-mpm/constitutive::voight-trace stress) 3d0))
            (pind (- p pressure))
            ;; (pind p)
            (s (cl-mpm/constitutive::deviatoric-voigt stress)))
        (declare (double-float damage-t damage-c damage-s))
        (setf p
              (if (> pind 0d0)
                  (* (- 1d0 (expt damage-t exponent)) p)
                  (* (- 1d0 (expt damage-c exponent)) p)))
        ;; (pprint pressure)
        ;; (break)
        (setf stress
              (cl-mpm/fastmaths:fast-.+
               (cl-mpm/constitutive::voight-eye (- p pressure))
               (cl-mpm/fastmaths:fast-scale! s (- 1d0 (expt damage-s exponent)))
               stress))
        (let* ((K (/ e (* 3 (- 1d0 (* 2 nu)))))
               (G (/ e (* 2 (+ 1d0 nu))))
               (P-0 (+ K (* 4/3 G))))
          (setf K
                (if (> pind 0d0)
                    (* (- 1d0 (expt damage-t exponent)) K)
                    (* (- 1d0 (expt damage-c exponent)) K)))
          (setf G (* G (- 1d0 (expt damage-s exponent))))

          (when (> (cl-mpm/particle::mp-yield-func mp) 0d0)
            ;; (setf G 0d0)
            (setf K (* K (cos (cl-mpm/particle::mp-phi mp))))
            (setf G (* G (sin (cl-mpm/particle::mp-phi mp))))
            )
          (setf p-mod (max (* P-0 1d-9) (+ K (* 4/3 G))))
          )
        ))))

(defun apply-tcs-degredation (mp)
  (with-accessors ((damage        cl-mpm/particle::mp-damage)
                   (damage-t      cl-mpm/particle::mp-damage-tension)
                   (damage-c      cl-mpm/particle::mp-damage-compression)
                   (damage-s      cl-mpm/particle::mp-damage-shear)
                   (stress-u      cl-mpm/particle::mp-undamaged-stress)
                   (stress        cl-mpm/particle::mp-stress)
                   (p-mod         cl-mpm/particle::mp-p-modulus-0)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (E cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu)
                   (enable-damage cl-mpm/particle::mp-enable-damage))
      mp
    (declare (double-float damage damage-t damage-c damage-s))
    (when (and
           t
           ;; enable-damage
           ;; (> damage 0.0d0)
           )
      (let* ((exponent 1)
             (stress-uc (cl-mpm/fastmaths:fast-scale-voigt stress-u (/ 1d0 j)))
             (p (/ (cl-mpm/constitutive::voight-trace stress-uc) 3d0))
             (pind p)
             (p-degredation 0d0)
             (s (cl-mpm/constitutive::deviatoric-voigt stress-uc)))
        (declare (double-float damage-t damage-c damage-s))

        (setf p-degredation
              (if (> pind 0d0)
                  (- 1d0 (expt damage-t exponent))
                  (- 1d0 (expt damage-c exponent))))
        (setf stress
              (cl-mpm/fastmaths:fast-.+
               (cl-mpm/constitutive::voight-eye (* p-degredation p))
               (cl-mpm/fastmaths:fast-scale! s (- 1d0 (expt damage-s exponent)))
               stress))
        (let* ((K (cl-mpm/utils::calculate-bulk-modulus e nu))
               (G (cl-mpm/utils::calculate-shear-modulus e nu))
               (P-0 (+ K (* 4/3 G))))
          (setf K
                (if (> pind 0d0)
                    (* (- 1d0 (expt damage-t exponent)) K)
                    (* (- 1d0 (expt damage-c exponent)) K)))
          (setf G (* G (- 1d0 (expt damage-s exponent))))
          (setf p-mod (max (* P-0 1d-9)
                           (* p-mod
                              (/ (+ K (* 4/3 G))
                                 P-0)))))))))

(let* ((a (/ 2d0 3d0))
       (b (/ -1d0 3d0))
       (c (/ 1d0 3d0))
       (dev
         (cl-mpm/utils::tensor-voigt-4th-from-list
          (list a b b 0d0 0d0 0d0
                b a b 0d0 0d0 0d0
                b b a 0d0 0d0 0d0
                0d0 0d0 0d0 1d0 0d0 0d0
                0d0 0d0 0d0 0d0 1d0 0d0
                0d0 0d0 0d0 0d0 0d0 1d0)))
       (vol
         (cl-mpm/utils::tensor-voigt-4th-from-list
          (list c c c  0d0 0d0 0d0
                c c c 0d0 0d0 0d0
                c c c 0d0 0d0 0d0
                0d0 0d0 0d0 0d0 0d0 0d0
                0d0 0d0 0d0 0d0 0d0 0d0
                0d0 0d0 0d0 0d0 0d0 0d0))))
  (cl-mpm/utils::with-arb-pool
      (defun apply-tcs-elastoplastic-degredation (mp)
        (with-accessors ((damage        cl-mpm/particle::mp-damage)
                         (damage-t      cl-mpm/particle::mp-damage-tension)
                         (damage-c      cl-mpm/particle::mp-damage-compression)
                         (damage-s      cl-mpm/particle::mp-damage-shear)
                         (stress-u      cl-mpm/particle::mp-undamaged-stress)
                         (stress        cl-mpm/particle::mp-stress)
                         (p-mod         cl-mpm/particle::mp-p-modulus-0)
                         (j cl-mpm/particle::mp-deformation-jacobian-strain)
                         (E cl-mpm/particle::mp-e)
                         (nu cl-mpm/particle::mp-nu)
                         (enable-damage cl-mpm/particle::mp-enable-damage))
            mp
          (declare (double-float damage damage-t damage-c damage-s))
          (when (and t)

            (let* ((undamaged-stress (cl-mpm/fastmaths:fast-scale
                                      stress-u
                                      (/ 1d0 j)
                                      (cl-mpm/utils::resize-vector (grab-new) 6)))
                   (pundamaged (/ (cl-mpm/utils::trace-voigt undamaged-stress) 3d0))
                   (p pundamaged)
                   (p-deg 0d0)
                   (s (cl-mpm/constitutive::deviatoric-voigt undamaged-stress (cl-mpm/utils::resize-vector (grab-new) 6))))
              (declare (double-float damage-t damage-c damage-s p-deg))
              (setf
               p-deg
               (if (> p 0d0)
                   (- 1d0 damage-t)
                   (- 1d0 damage-c)))
              (setf p (* p p-deg))

              (setf stress
                    (cl-mpm/fastmaths:fast-.+
                     (cl-mpm/constitutive::voigt-eye p (cl-mpm/utils::resize-vector (grab-new) 6))
                     (cl-mpm/fastmaths:fast-scale! s (- 1d0 damage-s))
                     stress))

              (if (or (> damage 0d0))
                  (progn
                    (let* ((de-u (cl-mpm/particle::mp-undamaged-tangent-stiffness mp))
                           (de (cl-mpm/particle::mp-tangent-stiffness mp)))
                      (let ()
                        (cl-mpm/fastmaths::fast-.+
                         (cl-mpm/fastmaths::fast-scale!
                          (cl-mpm/fastmaths::fast-@-arb-arb
                           vol
                           de-u
                           :res (cl-mpm/utils::resize-matrix (grab-new) 6 6)
                           ) p-deg)
                         (cl-mpm/fastmaths::fast-scale!
                          (cl-mpm/fastmaths::fast-@-arb-arb
                           dev
                           de-u
                           :res (cl-mpm/utils::resize-matrix (grab-new) 6 6))
                          (- 1d0 damage-s))
                         de))))
                  (progn
                    ;;Happy path
                    (cl-mpm/utils::copy-into
                     (cl-mpm/particle::mp-undamaged-tangent-stiffness mp)
                     (cl-mpm/particle::mp-tangent-stiffness mp))))
              (setf p-mod (* 1d0 (cl-mpm/particle::p-wave-from-tangent mp (cl-mpm/particle::mp-tangent-stiffness mp) :min-inelastic-ratio 1d-3))))
            )))))

(defun apply-tcs-strain-degredation (mp)
  (with-accessors ((damage        cl-mpm/particle::mp-damage)
                   (damage-t      cl-mpm/particle::mp-damage-tension)
                   (damage-c      cl-mpm/particle::mp-damage-compression)
                   (damage-s      cl-mpm/particle::mp-damage-shear)
                   (stress-u      cl-mpm/particle::mp-undamaged-stress)
                   (stress        cl-mpm/particle::mp-stress)
                   (strain        cl-mpm/particle::mp-strain)
                   (p-mod         cl-mpm/particle::mp-p-modulus-0)
                   (def cl-mpm/particle::mp-deformation-gradient)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (E cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu)
                   (de cl-mpm/particle::mp-elastic-matrix)
                   (enable-damage cl-mpm/particle::mp-enable-damage))
      mp
    (declare (double-float damage damage-t damage-c damage-s))
    (when (and
           ;; enable-damage
           (> damage 0.0d0))
      (let* ((ep (/ (cl-mpm/constitutive::voight-trace strain) 3d0))
             (pind ep)
             (es (cl-mpm/constitutive::deviatoric-voigt strain)))
        (declare (double-float damage-t damage-c damage-s))
        (setf ep
              (if (> pind 0d0)
                  (* (- 1d0 damage-t) ep)
                  (* (- 1d0 damage-c) ep)))
        (setf stress
              (cl-mpm/constitutive::linear-elastic-mat
               (cl-mpm/fastmaths:fast-.+
                (cl-mpm/constitutive::voight-eye ep)
                (cl-mpm/fastmaths:fast-scale! es (- 1d0 damage-s)))
               de
               stress))
        (let* ((K (/ e (* 3 (- 1d0 (* 2 nu)))))
               (G (/ e (* 2 (+ 1d0 nu))))
               (P-0 (+ K (* 4/3 G))))
          (setf K
                (if (> pind 0d0)
                    (* (- 1d0 damage-t) K)
                    (* (- 1d0 damage-c) K)))
          (setf G (* G (- 1d0 damage-s)))
          (setf p-mod (max (* P-0 1d-9) (+ K (* 4/3 G)))))))))

(defun est-shear-from-angle (angle angle-r rc)
  ;; (assert (< angle (/ pi 2)))
  ;; (assert (< angle-r (/ pi 2)))
  (let* ((angle-plastic (cl-mpm/utils:deg-to-rad angle))
         (angle-plastic-residual (cl-mpm/utils:deg-to-rad angle-r)))
    (let ((rs (- 1d0
                 (* (- 1d0 rc)
                    (/ (tan angle-plastic-residual)
                       (tan angle-plastic))))))
      ;;Special case to avoid issues with fp tan
      (when (= angle-r 0d0)
        (setf rs 1d0))
      rs)))


(defun apply-isotropic-porodamage-degredation (mp pressure)
  (with-accessors ((damage        cl-mpm/particle::mp-damage)
                   (undamaged-stress        cl-mpm/particle::mp-undamaged-stress)
                   (def cl-mpm/particle::mp-deformation-gradient)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (stress        cl-mpm/particle::mp-stress)
                   (enable-damage cl-mpm/particle::mp-enable-damage)
                   (p-mod cl-mpm/particle::mp-p-modulus-0)
                   (e cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu))
      mp
    (declare (double-float damage))
    (when (and
           ;; enable-damage
           (> damage 0.0d0))
      (cl-mpm/utils:voigt-copy-into undamaged-stress stress)
      (cl-mpm/fastmaths:fast-scale! stress (/ (- 1d0 damage) j))
      (cl-mpm/fastmaths::fast-.-
       stress
       (cl-mpm/constitutive::voight-eye pressure)
       stress)
      (setf (cl-mpm/particle::mp-p-modulus mp)
            (*
             (- 1d0 damage)
             (cl-mpm/particle::compute-p-modulus mp)))))
  )

(defun apply-isotropic-1d (mp)
  (with-accessors ((damage        cl-mpm/particle::mp-damage)
                   (undamaged-stress        cl-mpm/particle::mp-undamaged-stress)
                   (def cl-mpm/particle::mp-deformation-gradient)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (stress        cl-mpm/particle::mp-stress)
                   (enable-damage cl-mpm/particle::mp-enable-damage)
                   (p-mod cl-mpm/particle::mp-p-modulus-0)
                   (e cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu))
      mp
    (declare (double-float damage))
    (when (and
           ;; enable-damage
           (> damage 0.0d0))
      (cl-mpm/utils:voigt-copy-into undamaged-stress stress)
      (setf (cl-mpm/utils:varef stress 0)
            (* (cl-mpm/utils:varef undamaged-stress 0)
               (/ (- 1d0 damage) j)))
      (setf (cl-mpm/particle::mp-p-modulus-0 mp)
            (*
             (- 1d0 damage)
             (cl-mpm/particle::compute-p-modulus mp))))))


(defun apply-tcs-1d (mp)
  (with-accessors ((damage        cl-mpm/particle::mp-damage)
                   (damage-t      cl-mpm/particle::mp-damage-tension)
                   (damage-c      cl-mpm/particle::mp-damage-compression)
                   (undamaged-stress        cl-mpm/particle::mp-undamaged-stress)
                   (def cl-mpm/particle::mp-deformation-gradient)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (stress        cl-mpm/particle::mp-stress)
                   (enable-damage cl-mpm/particle::mp-enable-damage)
                   (p-mod cl-mpm/particle::mp-p-modulus-0)
                   (e cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu))
      mp
    (declare (double-float damage))
    (when (and
           ;; enable-damage
           (> damage 0.0d0))
      (let ((stress-x (/ (cl-mpm/utils:varef undamaged-stress 0) j))
            (deg 0d0)
            )
        (setf
         deg
         (- 1d0
            (if (> stress-x 0d0)
                damage-t
                damage-c)))
        (setf (cl-mpm/utils:varef stress 0)
              (* stress-x
                 deg
                 ))
        (setf (cl-mpm/particle::mp-p-modulus-0 mp)
              (*
               deg
               (cl-mpm/particle::compute-p-modulus mp)))))))

(defun apply-spectral-1d (mp)
  (with-accessors ((damage        cl-mpm/particle::mp-damage)
                   (undamaged-stress        cl-mpm/particle::mp-undamaged-stress)
                   (def cl-mpm/particle::mp-deformation-gradient)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (stress        cl-mpm/particle::mp-stress)
                   (enable-damage cl-mpm/particle::mp-enable-damage)
                   (p-mod cl-mpm/particle::mp-p-modulus-0)
                   (e cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu))
      mp
    (declare (double-float damage))
    (when (and
           ;; enable-damage
           (> damage 0.0d0))
      (cl-mpm/utils:voigt-copy-into undamaged-stress stress)
      (let ((stress-x (/ (cl-mpm/utils:varef undamaged-stress 0) j))
            (deg 0d0)
            )
        (setf deg
              (- 1d0
                 (if (> stress-x 0d0)
                     damage
                     0d0)))
        (setf (cl-mpm/utils:varef stress 0)
              (* stress-x
                 deg))
        (setf (cl-mpm/particle::mp-p-modulus-0 mp)
              (*
               deg
               (cl-mpm/particle::compute-p-modulus mp)))))))


(defun get-gill-chi (mp)
  (with-accessors ((angle cl-mpm/particle::mp-friction-angle)
                   (strain cl-mpm/particle::mp-strain)
                   (e cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu)
                   (damage cl-mpm/particle::mp-damage-tension)
                   (stress-u cl-mpm/particle::mp-undamaged-stress)
                   (stress cl-mpm/particle::mp-stress)
                   (stretch cl-mpm/particle::mp-stretch-tensor)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain))
      mp
    (multiple-value-bind (ls vs) (cl-mpm/utils:eig (cl-mpm/utils::voight-to-matrix stress-u))
      (multiple-value-bind (l v) (cl-mpm/utils:eig (cl-mpm/utils::voigt-to-matrix strain))
        (let* ((skew (cl-mpm/utils::stretch-to-skew
                      stretch
                      (cl-mpm/utils:voigt-zeros)))
               (chi
                 ;; -1d0
                 (* 1d0
                    (if (> (cl-mpm/fastmaths::dot
                            (cl-mpm/utils::matrix-column vs 1)
                            (cl-mpm/utils::vector-from-list (list (* -2d0 (varef skew 3))
                                                                  (* 2d0 (varef skew 4))
                                                                  (* -2d0 (varef skew 5)))))
                           0d0)
                        1d0
                        -1d0))
                 )
               )
          (* chi 1d3))))))


(defun damage-gill-n (mp)
  (with-accessors ((angle cl-mpm/particle::mp-friction-angle)
                   (strain cl-mpm/particle::mp-strain)
                   (e cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu)
                   (damage cl-mpm/particle::mp-damage-tension)
                   (stress-u cl-mpm/particle::mp-undamaged-stress)
                   (stress cl-mpm/particle::mp-stress)
                   (stretch cl-mpm/particle::mp-stretch-tensor)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain))
      mp
    (when (> damage 0d0)
      (let ((G (cl-mpm/utils::calculate-shear-modulus e nu)))
        (multiple-value-bind (ls vs) (cl-mpm/utils:eig (cl-mpm/utils::voight-to-matrix stress-u))
          (multiple-value-bind (l v) (cl-mpm/utils:eig (cl-mpm/utils::voigt-to-matrix strain))
            (let* ((skew (cl-mpm/utils::stretch-to-skew
                          stretch
                          (cl-mpm/utils:voigt-zeros)))
                   (chi
                     (* -1d0
                        (if (> (cl-mpm/fastmaths::dot
                                (cl-mpm/utils::matrix-column vs 1)
                                (cl-mpm/utils::vector-from-list (list (* -2d0 (varef skew 3))
                                                                      (* 2d0 (varef skew 4))
                                                                      (* -2d0 (varef skew 5)))))
                               0d0)
                            1d0
                            -1d0)))
                   (mult chi)
                   )
              (let ((n (cl-mpm/fastmaths:fast-.+
                        (cl-mpm/fastmaths::fast-scale (cl-mpm/utils::matrix-column v 0) (* -1d0 mult (sin angle)))
                        (cl-mpm/fastmaths::fast-scale (cl-mpm/utils::matrix-column v 2) (cos angle)))))
                n))))))))

(defun damage-gill-m (mp)
  (with-accessors ((angle cl-mpm/particle::mp-friction-angle)
                   (strain cl-mpm/particle::mp-strain)
                   (e cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu)
                   (damage cl-mpm/particle::mp-damage-tension)
                   (stress-u cl-mpm/particle::mp-undamaged-stress)
                   (stress cl-mpm/particle::mp-stress)
                   (stretch cl-mpm/particle::mp-stretch-tensor)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain))
      mp
    (when (> damage 0d0)
      (let ((G (cl-mpm/utils::calculate-shear-modulus e nu)))
        (multiple-value-bind (ls vs) (cl-mpm/utils:eig (cl-mpm/utils::voight-to-matrix stress-u))
          (multiple-value-bind (l v) (cl-mpm/utils:eig (cl-mpm/utils::voigt-to-matrix strain))
            (let* ((skew (cl-mpm/utils::stretch-to-skew
                          stretch
                          (cl-mpm/utils:voigt-zeros)))
                   (chi
                     (* -1d0
                        (if (> (cl-mpm/fastmaths::dot
                                (cl-mpm/utils::matrix-column vs 1)
                                (cl-mpm/utils::vector-from-list (list (* -2d0 (varef skew 3))
                                                                      (* 2d0 (varef skew 4))
                                                                      (* -2d0 (varef skew 5)))))
                               0d0)
                            1d0
                            -1d0)))
                   (mult chi)
                   )
              (let ((m (cl-mpm/fastmaths:fast-.+
                        (cl-mpm/fastmaths::fast-scale (cl-mpm/utils::matrix-column v 0) (cos angle))
                        (cl-mpm/fastmaths::fast-scale (cl-mpm/utils::matrix-column v 2) (* mult (sin angle))))))
                m))))))))

(defun apply-gill-damage (mp)
  (with-accessors ((angle cl-mpm/particle::mp-friction-angle)
                   (strain cl-mpm/particle::mp-strain)
                   (e cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu)
                   (damage cl-mpm/particle::mp-damage-tension)
                   (stress-u cl-mpm/particle::mp-undamaged-stress)
                   (stress cl-mpm/particle::mp-stress)
                   (stretch cl-mpm/particle::mp-stretch-tensor)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain))
      mp
    (when (> damage 0d0)
      (let ((G (cl-mpm/utils::calculate-shear-modulus e nu)))
        (multiple-value-bind (ls vs) (cl-mpm/utils:eig (cl-mpm/utils::voight-to-matrix stress-u))
          (multiple-value-bind (l v) (cl-mpm/utils:eig (cl-mpm/utils::voigt-to-matrix strain))
            (let* ((skew (cl-mpm/utils::stretch-to-skew
                          stretch
                          (cl-mpm/utils:voigt-zeros)))
                   (chi
                     ;; -1d0
                     ;; -1d0
                     (*
                      1d0
                      (if (>
                           (-
                            (mtref stretch 0 1)
                            (mtref stretch 1 0))
                           0d0)
                          1d0
                          -1d0)
                        ;; (if (> (cl-mpm/fastmaths::dot
                        ;;         (cl-mpm/utils::matrix-column vs 1)
                        ;;         (cl-mpm/utils::vector-from-list (list (* -2d0 (varef skew 3))
                        ;;                                               (* 2d0 (varef skew 4))
                        ;;                                               (* -2d0 (varef skew 5)))))
                        ;;        0d0)
                        ;;     1d0
                        ;;     -1d0)
                        )
                     )
                   (mult chi)
                   ;; (mult (if (> chi 0.5d0) 1d0 -1d0))
                   )
              ;; (pprint chi)
              (let* ((theta (- (deg-to-rad 45d0) (/ angle 2d0)))
                     ;; (e0 (cl-mpm/utils::matrix-column v 0))
                     ;; (e1 (cl-mpm/utils::matrix-column v 1))
                     ;; (e2 (cl-mpm/utils::matrix-column v 2))
                     ;; (n (cl-mpm/fastmaths::fast-.+ (fast-scale e0 (sin theta))
                     ;;                               (fast-scale (cl-mpm/fastmaths::cross-product e0 e1) (cos theta))))
                     ;; (m (cl-mpm/fastmaths::cross-product e1 n))
                    (m (cl-mpm/fastmaths:fast-.+
                        (cl-mpm/fastmaths::fast-scale (cl-mpm/utils::matrix-column v 0) (cos theta))
                        (cl-mpm/fastmaths::fast-scale (cl-mpm/utils::matrix-column v 2) (* mult (sin theta)))))
                    (n (cl-mpm/fastmaths:fast-.+
                        (cl-mpm/fastmaths::fast-scale (cl-mpm/utils::matrix-column v 0) (* -1d0 mult (sin theta)))
                        (cl-mpm/fastmaths::fast-scale (cl-mpm/utils::matrix-column v 2) (cos theta)))))
                (let* ((nn (cl-mpm/utils:matrix-to-voight (cl-mpm/fastmaths::fast-@-arb-arb n (cl-mpm/utils:transpose m))))
                       (eps-n (cl-mpm/fastmaths:dot strain nn)))
                  (when (typep mp 'cl-mpm/particle::particle-fpd-gill)
                    (setf
                     (cl-mpm/particle::mp-gill-m mp) m
                     (cl-mpm/particle::mp-gill-n mp) n
                     (cl-mpm/particle::mp-gill-chi mp) chi
                     (cl-mpm/particle::mp-gill-epsn mp) eps-n))
                  (if (< eps-n 0d0)
                      (let* (;; (damage 1d0)
                             (a
                               (cl-mpm/utils:matrix-to-voight
                                (cl-mpm/fastmaths:fast-.+
                                 (cl-mpm/fastmaths::fast-@-arb-arb n (cl-mpm/utils:transpose m))
                                 (cl-mpm/fastmaths::fast-@-arb-arb m (cl-mpm/utils:transpose n)))))
                             (de-t (cl-mpm/fastmaths::fast-scale!
                                    (cl-mpm/fastmaths::fast-@-arb-arb
                                     a
                                     (cl-mpm/utils:transpose a)
                                     )
                                    G)))
                        ;; (pprint stress-u)
                        ;; (pprint (cl-mpm/fastmaths::fast-@-tensor-voigt de-t strain))
                        (cl-mpm/fastmaths::fast-.-
                         stress-u
                         (cl-mpm/fastmaths::fast-scale!
                          (cl-mpm/fastmaths::fast-@-tensor-voigt
                           de-t
                           strain)
                          damage)
                         stress))
                      (progn
                        (cl-mpm/utils:voigt-copy-into stress-u stress)
                        (cl-mpm/fastmaths::fast-scale! stress (- 1d0 damage)))))
                (cl-mpm/fastmaths::fast-scale! stress (/ 1d0 j))
                ))))))))
