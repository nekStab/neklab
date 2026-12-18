"""Unit tests of the 2Dh package on the torus (axisymmetric 2Dh, no torsion).

   torus_axisym/    on BF.fld          real and complex propagators, alpha = 0
                                       cross-check, steady system + Jacobian,
                                       option recompute_dt
   torus_orbit/     on the old orbit   pulsatile system + Jacobian (adjoint),
                                       Floquet operator, orbit files, Fourier
                                       storage of the orbit
   torus_restart/   on BF.fld          restart fields of the propagators

All in one lpert = 2 build: the real operator and the alpha = 0 Jacobians
run slot 2 as a decoupled copy. The mesh, the fields and
neklab_test_helpers.f are symlinks to test/common/ (LINKS.txt), and
neklab.opts lists the 2Dh package.
"""
from lib.neklabUnit import UnitTest, linop

SIZE_2DH_COMPLEX = {"lpert": 2, "lpelt": "lelt"}


class Torus2DhUnitTest(UnitTest):
   """What the torus tests share (not a test itself: it has no folder)."""
   name = "torus2Dh"
   size = SIZE_2DH_COMPLEX
   par = {"GENERAL": {"endTime": 0.1}}        # T of the steady map


class TorusAxisym(Torus2DhUnitTest):
   """Axisymmetric propagators and the steady system, on the steady BF.fld."""
   folder = "torus_axisym"
   checks = [
      *linop("exptA_2Dh_axisym_linop_real.axioms"),
      *linop("exptA_2Dh_axisym_linop.axioms"),
      "exptA_2Dh_axisym.alpha0_vs_real",
      "nek_system_2Dh_axisym.linearization",
      *linop("nek_system_2Dh_axisym%jac.axioms"),
      "nek_system_2Dh_axisym[rdt].linearization",
   ]


class TorusOrbit(Torus2DhUnitTest):
   """Pulsatile system and Floquet operator, on the old orbit BF.fld.

   One residual evaluation or matvec is one forcing period: each check
   integrates several periods.
   """
   folder = "torus_orbit"
   checks = [
      "nek_system_upo_2Dh.linearization",
      *linop("nek_system_upo_2Dh%jacobian.axioms"),
      "upo_2Dh_jacobian.fourier_vs_snapshot",
      *linop("upo_2Dh_jacobian[fourier].axioms"),
      *linop("floquet_2Dh_axisym_linop.axioms"),
      "floquet_2Dh.sidecar_read_back",
      "floquet_2Dh.recorded_vs_files",
      "floquet_2Dh.fourier_vs_snapshot",
   ]


class TorusRestart(Torus2DhUnitTest):
   """Restart fields of the 2Dh propagators (as CylinderRestartStorage).

   n matvecs over T/n against one integration over T, at the same dt. dt0
   (setting) must meet the CFL target on BF.fld.
   """
   folder = "torus_restart"
   par = {
      "GENERAL":  {"endTime": 1.0},
      "PRESSURE": {"residualProj": "yes"},
      "VELOCITY": {"residualProj": "no"},
   }
   checks = [
      "restart_real.off_error_order_dt",
      "restart_real.on_independent_of_nsplit",
      "restart_complex.off_error_order_dt",
      "restart_complex.on_independent_of_nsplit",
   ]
