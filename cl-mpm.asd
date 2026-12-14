(in-package :asdf-user)

(when (find-system :asdf-system-connections)
  (asdf:oos 'asdf:load-op :asdf-system-connections))

;; (defsystem "symbolic-derivation"
;;   :description "Symbolic derivation library from #TODO"
;;   :author "Aleksander Ksiazek"
;;   :serial t
;;   :components ((:file "src/core/symbolic-derivation")))

(defsystem "cl-mpm/settings"
  :components ((:file "src/settings"))
  :description "Dummy package that can be used to define settings")

(defsystem "cl-mpm/errors"
  :components ((:file "src/errors"))
  :description "Package that contains the different kinds of error that are signaled")



(defsystem "cl-mpm/magicl"
  :depends-on ("magicl"
               "magicl/ext-expokit")
  :description "Dummy package that can be used to prune magicl dependancies, i.e. lisp only implementation")

(defsystem "cl-mpm/utils"
  :depends-on ("cl-mpm/magicl"
               "asdf-system-connections"
               "cl-mpm/errors"
               "cl-mpm/settings"
               "lparallel"
               "trivial-backtrace"
               "sb-concurrency"
               "array-operations")
  :description "MPM utility functions definitions"
  :serial t
  :components ((:file "src/utils")))

(defsystem "cl-mpm/fastmaths"
  :depends-on ("cl-mpm/magicl"
               "cl-mpm/utils"
               :sb-simd)
  :description "MPM fast maths operations definitions"
  :serial t
  :components ((:file "src/fastmaths")))

(defsystem "cl-mpm/linear-solver"
  :depends-on ("cl-mpm/magicl"
               "cl-mpm/utils"
               "cl-mpm/fastmaths")
  :description "Iterative matrix-free linear solvers"
  :serial t
  :components ((:file "src/core/linear-solver")))

(defsystem "cl-mpm/mesh"
  :depends-on ("cl-mpm/magicl"
               "cl-mpm/utils"
               "cl-mpm/fastmaths"
               "cl-mpm/shape-function")
  :description "MPM boundary conditions"
  :serial t
  :components ((:file "src/core/mesh")))

(defsystem "cl-mpm/forces"
  :depends-on ("cl-mpm/magicl"
               "cl-mpm/utils"
               "cl-mpm/particle"
               "cl-mpm/mesh")
  :description "MPM forces calculations"
  :serial t
  :components ((:file "src/core/forces")))

(defsystem "cl-mpm/bc"
  :depends-on ("cl-mpm/magicl"
               "cl-mpm/mesh"
               )
  :description "MPM boundary conditions"
  :serial t
  :components ((:file "src/bc/bc")))

(defsystem "cl-mpm/setup"
  :depends-on ("cl-mpm"
               "cl-mpm/mesh"
               "cl-mpm/bc")
  :description "MPM setup system"
  :serial t
  :components ((:file "src/setup")))


(defsystem "cl-mpm/constitutive"
  :depends-on ("cl-mpm/magicl"
               "cl-mpm/utils"
               "cl-mpm/fastmaths")
  :description "Various constitutive models"
  :serial t
  :components ((:file "src/constitutive")))

(defsystem "cl-mpm/particle"
  :depends-on ("cl-mpm/magicl"
               "cl-mpm/constitutive"
               "cl-mpm/ext"
               ;; "cl-mpm/damage"
               "cl-mpm/mesh")
  :description "MPM particle definitions"
  :serial t
  :components ((:module "src"
                :serial t
                :components
                ((:file "particle")
                 (:module "models"
                  :serial t
                  :components
                  (;(:file "damage")
                   (:file "plastic")
                   ;; (:file "concrete")
                   ;; (:file "limestone")
                   ;; (:file "ice")
                   ;(:file "chalk")
                   ))))))

(defsystem "cl-mpm/damage"
  :depends-on ("cl-mpm/magicl"
               "cl-mpm/utils"
               "cl-mpm/constitutive"
               "cl-mpm/output"
               "cl-mpm/ghost"
               "cl-mpm/aggregate"
               "cl-mpm/particle")
  :description "MPM damage mechanics"
  :serial t
  :components ((:module "src"
                :serial t
                :components
                ((:module "damage"
                  :serial t
                  :components ((:file "package")
                               (:file "softening")
                               (:file "criteria")
                               (:file "ekl")
                               (:file "damage")
                               (:file "delay-damage")
                               (:file "degredation")
                               (:file "output")
                               (:file "solver")))
                 (:file "models/damage")
                 (:file "models/concrete")
                 (:file "models/damage-frictional")))))
(defsystem "cl-mpm/eigenerosion"
  :depends-on ("cl-mpm/magicl"
               "cl-mpm"
               "cl-mpm/utils"
               "cl-mpm/particle")
  :description "MPM eigenerosion damage mechanics"
  :serial t
  :components ((:file "src/eigenerosion")))

(defsystem "cl-mpm/output"
  :depends-on ("cl-mpm/magicl"
               "jonathan"
               "cl-intbytes"
               "ieee-floats"
               "cl-mpm"
               "str")
  :description "MPM output helper functions"
  :serial t
  :components ((:file "src/output")))

(defsystem "cl-mpm/shape-function"
  :depends-on ("cl-mpm/magicl"
               ;; "symbolic-derivation"
               )
  :description "MPM shape function definitions"
  :serial t
  :components ((:file "src/core/shape-function")))

(defsystem "cl-mpm/dynamic-relaxation/core"
  :depends-on ("cl-mpm"
               "cl-mpm/penalty"
               "cl-mpm/setup"
               "cl-mpm/mpi"
               "cl-mpm/damage"
               "cl-mpm/aggregate"
               "swank.live"
               "vgplot"
               "cl-mpm/utils")
  :description "MPM dynamic relaxation helpers - allows for modelling quasi-static problems"
  :serial t
  :components
  ((:module "src"
    :serial t
    :components
    ((:module "dynamic-relaxation"
      :serial t
      :components
      ((:file "package")
       (:file "criteria")
       (:file "dynamic-relaxation")))))))



(defsystem "cl-mpm/dynamic-relaxation"
  :depends-on ("cl-mpm/dynamic-relaxation/core"
               "swank.live"
               "cl-mpm/implicit"
               "vgplot")
  :description "MPM dynamic relaxation helpers - allows for modelling quasi-static problems"
  :serial t
  :components
  ((:module "src"
    :serial t
    :components
    ((:module "dynamic-relaxation"
      :serial t
      :components
      ((:file "solvers/quasi-static")
       (:file "solvers/dynamic")
       (:file "solvers/multigrid")
       ;; (:file "algorithms")
       (:module "algorithms"
        :serial t
        :components
        ((:file "common")
         (:file "elastic")
         (:file "load-control")
         (:file "quasi-time")
         (:file "real-time")
         (:file "multi-stage")
         ))))))))


#+asdf-system-connections
(defsystem-connection "cl-mpm/dynamic-relaxation-mpi"
  :requires ("cl-mpm/dynamic-relaxation" "cl-mpm/mpi")
  :depends-on ("cl-mpm/dynamic-relaxation"
               "cl-mpm/mpi")
  :description "MPM implicit with MPI"
  :serial t
  :components
  ((:module "src"
    :serial t
    :components
    ((:module "dynamic-relaxation/mpi"
      :serial t
      :components
      ((:file "package")
       (:file "dr")
       (:file "criteria")
       (:module "solvers"
        :serial t
        :components
        ((:file "quasi-static")
         (:file "dynamic")))))))))



(defsystem "cl-mpm/ext"
  :depends-on ("cl-mpm/magicl"
               "cffi"
               "cl-mpm/utils"
               "cl-mpm/constitutive"
               "array-operations")
  :description "External libraries"
  :serial t
  :components ((:file "src/cpp"))
  )
(defsystem "cl-mpm/core"
  :depends-on ("cl-mpm/magicl"
               "cl-mpm/fastmaths"
               "cl-mpm/ext"
               "cl-mpm/utils"
               "cl-mpm/forces"
               "cl-mpm/linear-solver"
               "alexandria"
               "serapeum"
               "local-time"
               "array-operations"
               "lparallel"
               "cl-mpm/constitutive"
               "cl-mpm/particle"
               "cl-mpm/shape-function"
               "cl-mpm/bc"
               "cl-mpm/mesh"
               "cl-mpm/ext"
               )
  :description "An explicit Material Point Method implementation"
  :in-order-to ((test-op (load-op "test/all")))
  :perform (test-op (o c) (symbol-call :test/all :test-suite))
  :serial t
  :components ((:file "src/cl-mpm")
               (:file "src/core/iterate")
               (:file "src/core/domain-update")
               (:file "src/core/stress-update")
               (:file "src/core/splitting")
               (:file "src/core/p2g")
               (:file "src/core/g2p")
               (:file "src/core")
               ))
(defsystem "cl-mpm"
  ;; :class :package-inferred-system
  :depends-on ("cl-mpm/core"
               "cl-mpm/ghost")
  :description "An explicit Material Point Method implementation"
  :in-order-to ((test-op (load-op "test/all")))
  :perform (test-op (o c) (symbol-call :test/all :test-suite))
  :serial t
  :components ((:file "src/solvers/usf")
               (:file "src/solvers/usl")
               (:file "src/solvers/musl")))
(defsystem "cl-mpm/mpi"
  :depends-on ("cl-mpm"
               ;; "lfarm-client"
               ;; "lfarm-server"
               ;; "lfarm-admin"
               "flexi-streams"
               "cl-store"
               ;; "cl-binary-store"
               "cl-mpm/fastmaths"
               "cl-mpm/utils"
               "alexandria"
               "array-operations"
               "lparallel"
               "cl-intbytes"
               "ieee-floats"
               "cl-mpm/constitutive"
               "cl-mpm/particle"
               "cl-mpm/shape-function"
               "cl-mpm/bc"
               "cl-mpm/mesh"
               "cl-mpm/damage"
               "cl-mpm/setup"
               "cl-mpi"
               "cl-mpi-extensions"
               "cl-mpm/aggregate"
               "trivial-with-current-source-form")
  :description ""
  :components ((:module "src"
                :components
                ((:module "mpi"
                  :serial t
                  :components
                  ((:file "package")
                   (:file "serialise")
                   (:file "domain")
                   (:file "sync")
                   (:file "mpi")
                   (:file "damage")
                   (:file "damage/solvers")
                   (:file "solver")
                   (:file "output")
                   (:file "agg")))))))

(defsystem "cl-mpm/buoyancy"
  :depends-on ("cl-mpm"
               "cl-mpm/bc"
               "cl-mpm/mpi"
               )
  :description ""
  :components ((:file "src/bc/buoyancy")))

(defsystem "cl-mpm/erosion"
  :depends-on ("cl-mpm"
               "cl-mpm/bc"
               "cl-mpm/buoyancy"
               "cl-mpm/damage")
  :description "Erosion specific BCs"
  :components ((:file "src/bc/erosion")))

(defsystem "cl-mpm/penalty"
  :depends-on ("cl-mpm"
               "cl-mpm/bc"
               "cl-mpm/particle"
               "jonathan"
               "str")
  :description ""
  :components ((:file "src/bc/penalty")))

(defsystem "cl-mpm/ghost"
  :depends-on ("cl-mpm/core"
               "cl-mpm/bc")
  :description ""
  :components ((:file "src/ghost")))

(defsystem "cl-mpm/aggregate"
  :depends-on ("cl-mpm"
               "cl-mpm/bc")
  :description ""
  :components ((:file "src/aggregate")))


(defsystem "cl-mpm/test"
  :depends-on ("cl-mpm"))

(defsystem "cl-mpm/example"
  :depends-on ("cl-mpm/all"
               "vgplot"
               "swank.live"
               "parse-float"
               "lisp-stat")
  :serial t
  :components ((:file "examples/core")))

(defsystem "cl-mpm/examples/bounce"
  :depends-on ("cl-mpm/all"
               "cl-mpm/example")
  :serial t
  :components ((:file "examples/bounce")))

(defsystem "cl-mpm/examples/column"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/ample/column")))

(defsystem "cl-mpm/examples/column-virtual-stress"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/virtual_stress/column-virtual-stress")))

(defsystem "cl-mpm/examples/buoyancy-virtual-stress"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/virtual_stress/buoyancy-virtual-stress")))

(defsystem "cl-mpm/examples/virtual-stress/float"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/virtual_stress/float-virtual-stress")))


(defsystem "cl-mpm/examples/virtual-stress/thick-cylinder"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/virtual_stress/thick-cylinder")))

(defsystem "cl-mpm/examples/virtual-stress/damping"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/virtual_stress/damping")))



(defsystem "cl-mpm/plotter"
  :depends-on ("cl-mpm"
               "cl-mpm/particle"
               "vgplot")
  :serial t
  :components ((:file "src/plotter")))

(defsystem "cl-mpm/examples/fracture"
  :depends-on ("cl-mpm"
               "cl-mpm/setup"
               "cl-mpm/particle"
               "cl-mpm/output"
               "cl-mpm/eigenerosion"
               "vgplot"
               "swank.live"
               "cl-mpm/magicl")
  :serial t
  :components ((:file "examples/damage/fracture")))

(defsystem "cl-mpm/examples/plate-with-hole"
  :depends-on ("cl-mpm"
               "cl-mpm/setup"
               "cl-mpm/particle"
               "cl-mpm/output"
               "cl-mpm/eigenerosion"
               "vgplot"
               "swank.live"
               "cl-mpm/magicl")
  :serial t
  :components ((:file "examples/damage/plate-with-hole")))

(defsystem "cl-mpm/examples/slump"
  :depends-on ("cl-mpm"
               "cl-mpm/setup"
               "cl-mpm/particle"
               "cl-mpm/output"
               "cl-mpm/buoyancy"
               "cl-mpm/penalty"
               "cl-mpm/eigenerosion"
               "cl-mpm/damage"
               "cl-mpm/mpi"
               "cl-mpm/dynamic-relaxation"
               "cl-mpm/plotter"
               "cl-mpm/models/ice"
               "lfarm-client"
               "vgplot"
               "swank.live"
               "lisp-stat"
               "cl-mpm/magicl")
  :serial t
  :components ((:file "examples/ice/slump")))
(defsystem "cl-mpm/examples/float"
  :depends-on ("cl-mpm"
               "cl-mpm/setup"
               "cl-mpm/particle"
               "cl-mpm/output"
               "cl-mpm/buoyancy"
               "cl-mpm/plotter"
               "cl-mpm/models/ice"
               "vgplot"
               "swank.live"
               "cl-mpm/magicl")
  :serial t
  :components ((:file "examples/ice/float")))
(defsystem "cl-mpm/examples/flow"
  :depends-on ("cl-mpm"
               "cl-mpm/setup"
               "cl-mpm/particle"
               "cl-mpm/output"
               "cl-mpm/eigenerosion"
               "vgplot"
               "swank.live"
               "cl-mpm/magicl")
  :serial t
  :components ((:file "examples/ice/flow")))

(defsystem "cl-mpm/examples/beam"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/ample/beam")))

(defsystem "cl-mpm/examples/shear"
  :depends-on ("cl-mpm"
               "cl-mpm/setup"
               "cl-mpm/particle"
               "cl-mpm/output"
               "vgplot"
               "swank.live"
               "cl-mpm/magicl")
  :serial t
  :components ((:file "examples/shear")))


(defsystem "cl-mpm/examples/damage/creep"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/damage/creep")))

(defsystem "cl-mpm/examples/penalty/sliding"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/penalty/sliding")))

(defsystem "cl-mpm/examples/penalty/sitting"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/penalty/sitting")))



(defsystem "cl-mpm/examples/collapse"
  :depends-on ("cl-mpm"
               "cl-mpm/all"
               "vgplot"
               "cl-mpm/models/visco"
               "cl-mpm/models/chalk"
               "cl-mpm/implicit"
               "lisp-stat"
               "swank.live")
  :serial t
  :components ((:file "examples/ample/collapse")))

(defsystem "cl-mpm/examples/rotate"
  :depends-on ("cl-mpm/all"
               "vgplot"
               "swank.live")
  :serial t
  :components ((:file "examples/rotate")))



(defsystem "cl-mpm/examples/penalty-friction"
  :depends-on ("cl-mpm"
               "cl-mpm/setup"
               "cl-mpm/particle"
               "cl-mpm/output"
               "cl-mpm/buoyancy"
               "cl-mpm/penalty"
               "cl-mpm/damage"
               "cl-mpm/plotter"
               "vgplot"
               "swank.live")
  :serial t
  :components ((:file "examples/penalty/penalty-friction")))





(defsystem "cl-mpm/examples/chalk"
  :depends-on ("cl-mpm"
               "cl-mpm/setup"
               "cl-mpm/particle"
               "cl-mpm/output"
               "cl-mpm/buoyancy"
               "cl-mpm/penalty"
               "cl-mpm/damage"
               "cl-mpm/plotter"
               "cl-mpm/mpi"
               "parse-float"
               "vgplot"
               "swank.live")
  :serial t
  :components ((:file "examples/chalk/chalk")))

(defsystem "cl-mpm/examples/joss"
  :depends-on ("cl-mpm"
               "cl-mpm/setup"
               "cl-mpm/particle"
               "cl-mpm/output"
               "cl-mpm/buoyancy"
               "cl-mpm/erosion"
               "cl-mpm/penalty"
               "cl-mpm/damage"
               "cl-mpm/plotter"
               "cl-mpm/mpi"
               "cl-mpm/models/chalk"
               "cl-mpm/dynamic-relaxation"
               "cl-mpm/examples/chalk")
  :serial t
  :components ((:file "examples/chalk/joss")))


(defsystem "cl-mpm/examples/tpb"
  :depends-on ("cl-mpm"
               "cl-mpm/magicl"
               "lisp-stat"
               "cl-mpm/setup"
               "cl-mpm/particle"
               "cl-mpm/output"
               "cl-mpm/buoyancy"
               "cl-mpm/penalty"
               "cl-mpm/damage"
               "cl-mpm/plotter"
               "cl-mpm/dynamic-relaxation"
               "cl-mpm/models/limestone"
               "vgplot"
               "swank.live")
  :serial t
  :components ((:module "examples"
                :components
                ((:module "damage"
                  :components
                  ((:file "tpb")))))))

(defsystem "cl-mpm/examples/lbar"
  :depends-on ("cl-mpm"
               "cl-mpm/magicl"
               "lisp-stat"
               "cl-mpm/setup"
               "cl-mpm/particle"
               "cl-mpm/output"
               "cl-mpm/buoyancy"
               "cl-mpm/penalty"
               "cl-mpm/damage"
               "cl-mpm/plotter"
               "cl-mpm/dynamic-relaxation"
               "cl-mpm/models/limestone"
               "parse-float"
               ;; "cl-mpm/models/limestone"
               "vgplot"
               "swank.live")
  :serial t
  :components ((:file "examples/damage/lbar")))
(defsystem "cl-mpm/all"
  :depends-on ("cl-mpm"
               "cl-mpm/forces"
               "cl-mpm/fastmaths"
               "cl-mpm/setup"
               "cl-mpm/bc"
               "cl-mpm/constitutive"
               "cl-mpm/particle"
               "cl-mpm/output"
               "cl-mpm/buoyancy"
               "cl-mpm/penalty"
               "cl-mpm/damage"
               "cl-mpm/plotter"
               "cl-mpm/mpi"
               "cl-mpm/dynamic-relaxation"
               "cl-mpm/ghost"))


(defsystem "cl-mpm/examples/damage/uniaxial"
  :depends-on ("cl-mpm/models/chalk"
               "cl-mpm/example")
  :serial t
  :components ((:file "examples/damage/uniaxial")))

(defsystem "cl-mpm/examples/brazilian"
  :depends-on ("cl-mpm/examples/tpb")
  :serial t
  :components ((:file "examples/damage/brazilian")))

(defsystem "cl-mpm/examples/shear-box"
  :depends-on ("cl-mpm/all"
               "parse-float"
               "lisp-stat"
               "cl-mpm/models/chalk"
               "vgplot"
               "swank.live")
  :serial t
  :components ((:file "examples/chalk/shear-box")))

(defsystem "cl-mpm/examples/erode"
  :depends-on ("cl-mpm/example"
               "cl-mpm/erosion")
  :components ((:file "examples/erode")))


(defsystem "cl-mpm/examples/ice-buoyancy"
  :depends-on ("cl-mpm/example"
               "cl-mpm/erosion"
               "cl-mpm/models/chalk"
               "cl-mpm/models/visco"
               "cl-mpm/models/ice"
               )
  :components ((:file "examples/ice/ice-buoyancy")))


(defsystem "cl-mpm/examples/ice/elastic-stress"
  :depends-on ("cl-mpm/example"
               "cl-mpm/erosion"
               "cl-mpm/models/chalk"
               "cl-mpm/models/visco"
               "cl-mpm/models/ice")
  :components ((:file "examples/ice/elastic-stress")))

;;; SOLVERS


;;; MODELS

(defsystem "cl-mpm/models/chalk"
  :depends-on ("cl-mpm/particle"
               ;; "cl-mpm/models/plastic"
               ;; "cl-mpm/models/damage"
               "cl-mpm/damage"
               )
  :description "MPM chalk particle definitions"
  :serial t
  :components ((:file "src/models/chalk")))


(defsystem "cl-mpm/models/ice"
  :depends-on ("cl-mpm/particle"
               "cl-mpm/models/chalk"
               "cl-mpm/models/visco"
               "cl-mpm/damage")
  :description "MPM ice particle definitions"
  :serial t
  :components ((:file "src/models/ice")))

(defsystem "cl-mpm/models/limestone"
  :depends-on ("cl-mpm/particle"
               "cl-mpm/damage")
  :description "MPM limestone definitions"
  :serial t
  :components ((:file "src/models/limestone")))


(defsystem "cl-mpm/models/visco"
  :depends-on ("cl-mpm"
               "cl-mpm/particle"
               "cl-mpm/ext")
  :description "MPM limestone definitions"
  :serial t
  :components ((:file "src/models/visco")))

(defsystem "cl-mpm/examples/ice-visco"
  :depends-on ("cl-mpm/example"
               "cl-mpm/erosion"
               "cl-mpm/models/chalk"
               "cl-mpm/models/visco"
               )
  :components ((:file "examples/ice/ice-visco")))


(defsystem "cl-mpm/examples/aggregate-condition"
  :depends-on ("cl-mpm/example"
               "cl-mpm/aggregate")
  :components ((:file "examples/aggregate/aggregate-condition")))


(defsystem "cl-mpm/iter-test"
  :depends-on ("coalton"
              "cl-mpm")
  :components((:file "src/core/iterate-test"))
  )

(defsystem "cl-mpm/ssa"
  :depends-on ("cl-mpm")
  :serial t
  :components ((:file "src/ssa/package")
               (:file "src/ssa/mesh")
               (:file "src/ssa/particles")
               (:file "src/ssa/p2g")
               (:file "src/ssa/solvers")))

(defsystem "cl-mpm/examples/ssa/box"
  :depends-on ("cl-mpm/example"
               "cl-mpm/ssa")
  :components ((:file "examples/ssa/box")))



(defsystem "cl-mpm/examples/penalty/billet"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/penalty/billet")))

(defsystem "cl-mpm/examples/domain/polar"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/domain/polar")))

(defsystem "cl-mpm/examples/cpt"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/cpt/cpt")))



;; #+asdf-system-connections
;; (defsystem-connection "cl-mpm/dynamic-relaxation-mpi"
;;   :requires ("cl-mpm/dynamic-relaxation" "cl-mpm/mpi")
;;   :components ((:file "src/dynamic-relaxation/mpi/solvers")))


#+asdf-system-connections
(defsystem-connection "cl-mpm/dynamic-relaxation-erosion"
  :requires ("cl-mpm/dynamic-relaxation"
               "cl-mpm/erosion")
  :description "MPM DR erosions specific criteria"
  :serial t
  :components ((:file "src/dynamic-relaxation/misc/erosion")))



;; #+asdf-system-connections
;; (defsystem-connection "cl-mpm/damage-mpi"
;;   :requires ("cl-mpm/dynamic-relaxation" "cl-mpm/mpi")
;;   :components ((:file "src/dynamic-relaxation/mpi")))


(defsystem "cl-mpm/implicit"
  :depends-on ("cl-mpm"
               "cl-mpm/ghost"
               "cl-mpm/aggregate"
               "cl-mpm/linear-solver"
               "cl-mpm/dynamic-relaxation/core"
               "cl-mpm/utils")
  :description "Implicit mpm test file"
  :serial t
  :components
  ((:module "src"
    :serial t
    :components
    ((:file "implicit")))))


;;Ice stuff

(defsystem "cl-mpm/examples/ice/cliff-stability"
  :depends-on ("cl-mpm/example"
               "cl-mpm/models/chalk"
               "cl-mpm/models/visco"
               "cl-mpm/models/ice")
  :description "MPM fast maths operations definitions"
  :serial t
  :components ((:file "examples/ice/ice-cliff-stability")))

(defsystem "cl-mpm/examples/ice/cliff-stress"
  :depends-on ("cl-mpm/example"
               "cl-mpm/models/chalk"
               "cl-mpm/models/visco"
               "cl-mpm/models/ice")
  :description "MPM fast maths operations definitions"
  :serial t
  :components ((:file "examples/ice/cliff-stress")))



(defsystem "cl-mpm/examples/ice/creep"
  :depends-on ("cl-mpm/example"
               "cl-mpm/models/chalk"
               "cl-mpm/models/visco"
               "cl-mpm/models/ice")
  :description "Ice creeping flow test"
  :serial t
  :components ((:file "examples/ice/creep")))


;;Fbar tests
(defsystem "cl-mpm/examples/fbar/rigid-footing"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/fbar/rigid-footing")))

;; Slope stability
(defsystem "cl-mpm/examples/ice/slope-stability"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/ice/slope-stability")))


(defsystem "cl-mpm/examples/damage/biaxial"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:module "examples"
                :components
                ((:module "damage"
                  :components
                  ((:file "biaxial")))))))

(defsystem "cl-mpm/examples/damage/triaxial"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:module "examples"
                :components
                ((:module "damage"
                  :components
                  ((:file "triaxial")))))))

(defsystem "cl-mpm/examples/damage/fragmentation"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:module "examples"
                :components
                ((:module "damage"
                  :components
                  ((:file "fragmentation")))))))






(defsystem "cl-mpm/examples/octree/two-squares"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/octree/two-squares")))

(defsystem "cl-mpm/examples/octree/collapse"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/octree/collapse")))

(defsystem "cl-mpm/examples/octree/column"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/octree/column")))

(defsystem "cl-mpm/examples/octree/float"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/octree/float")))

(defsystem "cl-mpm/examples/octree/slope-stability"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/octree/slope-stability")))


#+asdf-system-connections
(defsystem-connection "cl-mpm/octree-penalty"
  :requires ("cl-mpm/dynamic-relaxation" "cl-mpm/penalty")
  :components ((:file "src/solvers/octree/penalty")))

#+asdf-system-connections
(defsystem-connection "cl-mpm/octree-buoyancy"
  :requires ("cl-mpm/dynamic-relaxation" "cl-mpm/buoyancy")
  ;; :perform (load-op :after (op c)
  ;;                   ;; (use-package (find-package :metabang-bind)
  ;;                   ;;              (find-package :metatilities)))
  ;;                   (compile-op "src/solvers/octree/buoyancy")
  ;;                   )

  ;; :serial t
  :components ((:file "src/solvers/octree/buoyancy"))
  )


(defsystem "cl-mpm/examples/dr/collapse-mass-matrix"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/dr/collapse-mass-matrix")))


(defsystem "cl-mpm/examples/dr/quasi-time"
  :depends-on ("cl-mpm/example")
  :serial t
  :components ((:file "examples/dr/quasi-time")))


;; #+asdf-system-connections
;; (defsystem-connection "cl-mpm/mpi-agg"
;;   :requires ("cl-mpm/dynamic-relaxation" "cl-mpm/penalty")
;;   :components ((:file "src/solvers/octree/penalty")))
