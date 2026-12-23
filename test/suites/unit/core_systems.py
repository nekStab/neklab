"""Unit tests of the core systems and their Jacobians, with the vectors they act on.

   core_systems_fixed_point/        cylinder        nek_dvector, nek_system, nek_jacobian
   core_systems_fixed_point_temp/   heated cavity   the same with temperature
   core_systems_periodic_orbit/     cylinder        nek_ext_dvector, nek_upo_system,
                                                    nek_upo_jacobian

The restart fields of the fixed-point Jacobians are tested in core_restart.py;
those of nek_upo_jacobian are not tested.
"""
from lib.neklabUnit import linop
from suites.unit.core_common import CavityCase, CylinderCase


class Core_Systems_Fixed_Point(CylinderCase):
   """Real vectors, nek_system and its Jacobian. Cylinder, steady BF.fld."""
   folder = "core_systems_fixed_point"
   checks = [
      "nek_dvector.axioms",
      "nek_system.linearization",
      *linop("nek_system%jacobian.axioms"),
   ]


class Core_Systems_Fixed_Point_Temp(CavityCase):
   """The same with temperature. Heated cavity, steady BF.fld (regression reference)."""
   folder = "core_systems_fixed_point_temp"
   checks = [
      "nek_dvector_temp.axioms",
      "nek_temp_system.linearization",
      *linop("nek_temp_system%jacobian.axioms"),
   ]


class Core_Systems_Periodic_Orbit(CylinderCase):
   """Extended vectors, nek_upo_system and its Jacobian. Cylinder, unsteady snapshot.fld.

   The state is not on an orbit: the checks hold for any trajectory. The base
   flow of the Jacobian comes from snapshots, then from the Fourier series.
   """
   folder = "core_systems_periodic_orbit"
   checks = [
      "nek_ext_dvector.axioms",
      "nek_upo_system.linearization",
      *linop("nek_upo_system%jacobian.axioms"),
      "nek_upo_system%jacobian.border_adjoint",
      "nek_upo_system%jacobian.fourier_vs_snapshot",
   ]