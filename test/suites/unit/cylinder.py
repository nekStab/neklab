"""Unit tests on the 2D cylinder: one case folder per test in test/unit/.

   cylinder_fixed_point/      on BF.fld        vectors, exptA, nek_system + Jacobian
   cylinder_resolvent/        on BF.fld        resolvent (skipped: not available yet)
   cylinder_periodic_orbit/   on snapshot.fld  extended vector, UPO system + Jacobian

Each folder has its own 1cyl.usr with the checks written in userchk; the
mesh, the fields and neklab_test_helpers.f are symlinks to test/common/.
"""
from lib.neklabUnit import UnitTest, linop


class CylinderUnitTest(UnitTest):
   """What the cylinder tests share (not a test itself: it has no folder)."""
   name = "1cyl"
   par = {
      "GENERAL":  {"endTime": 0.1},
      "PRESSURE": {"residualProj": "yes"},
      "VELOCITY": {"residualProj": "yes"},
   }


class CylinderFixedPoint(CylinderUnitTest):
   """Vectors, exptA, nek_system and its Jacobian, on the steady base flow BF.fld."""
   folder = "cylinder_fixed_point"
   checks = [
      "nek_dvector.axioms",
      "nek_zvector.axioms",
      *linop("exptA_linop.axioms"),
      "nek_system.linearization",
      *linop("nek_system%jacobian.axioms"),
   ]


class CylinderResolvent(CylinderUnitTest):
   """Resolvent operator, on BF.fld."""
   folder = "cylinder_resolvent"
   checks = [
      "nek_zvector.axioms",
      *linop("resolvent_linop.axioms"),
   ]
   skip = "resolvent not available yet: the .usr stops before its checks"


class CylinderPeriodicOrbit(CylinderUnitTest):
   """Extended vector, UPO system and its Jacobian, on the unsteady snapshot.fld.

   Linearity only: the adjoint of the period map needs the base flow
   backwards in time, which the simultaneous integration cannot provide.
   """
   folder = "cylinder_periodic_orbit"
   checks = [
      "nek_ext_dvector.axioms",
      "nek_upo_system.linearization",
      *linop("nek_upo_system%jacobian.axioms", adjoint=False),
   ]

class CylinderRestartStorage(CylinderUnitTest):
   """Restart fields of the time integrators, on exptA.

   n matvecs over T/n against one integration over T, at the same dt, for
   n = 2, 4, ..., 2**nlevels and dt = dt0, dt0/2, ... With restart storage
   every split gives the continuous result; without, the error decreases
   as dt^2.
   """
   folder = "cylinder_restart_storage"
   par = {
      "PRESSURE": {"residualProj": "yes"},
      "VELOCITY": {"residualProj": "no"},
   }
   checks = [
      "restart.off_error_order_dt",
      "restart.on_independent_of_nsplit",
   ]

class CylinderLNSexptA(CylinderUnitTest):
   """Assembled LNS operator A = P L P and its Krylov exponential, on BF.fld.
 
   Linop axioms of LNS_linop and LNS_exptA_linop, the adjoint identity, 
   then exp(tau A) x and exp(tau A+) x by kexpm against Nek's
   time-stepper (exptA_linop) for tau = 0.1 at dt and dt/2.
   """
   folder = "cylinder_LNSexptA"
   par = {
      "GENERAL":  {"endTime": 0.1},
   }
   checks = [
      *linop("LNS_linop.axioms"),
      *linop("LNS_exptA_linop.axioms"),
      "LNS_exptA.direct_order_dt",
      "LNS_exptA.matches_nek_direct",
      "LNS_exptA.matches_nek_adjoint",
   ]