"""Unit tests of the restart fields: two runs over tau = one run over 2 tau.

   core_restart/        cylinder        exptA_linop, nek_jacobian
   core_restart_temp/   heated cavity   exptA_temp_linop, nek_temp_jacobian

Direct and adjoint. Separate from the other tests because the comparison is
exact only with velocity residualProj = no: with projections, a solve depends
on the previous ones. nek_upo_jacobian has its own restart code, not tested.
"""
from lib.neklabUnit import merged
from suites.unit.core_common import CavityCase, ChannelCase, CylinderCase, restart


class Core_Restart(CylinderCase):
   """exptA_linop and nek_jacobian. Cylinder, steady BF.fld."""
   folder = "core_restart"
   par = merged(CylinderCase.par, {"VELOCITY": {"residualProj": "no"}})
   checks = [
      *restart("exptA_linop"),
      *restart("nek_system%jacobian"),
   ]


class Core_Restart_Temp(CavityCase):
   """exptA_temp_linop and nek_temp_jacobian. Heated cavity, model base flow."""
   folder = "core_restart_temp"
   checks = [
      *restart("exptA_temp_linop"),
      *restart("nek_temp_system%jacobian"),
   ]