"""Unit tests of the core linear operators, with the vectors they act on.

   core_linops_expta/        cylinder        nek_dvector, nek_zvector, exptA_linop
   core_linops_expta_temp/   heated cavity   nek_dvector with temperature, exptA_temp_linop
   core_linops_resolvent/    cylinder        resolvent_linop (skipped: not available yet)

Their restart fields are tested in core_restart.py. To add: LNS_linop.
"""
from lib.neklabUnit import linop
from suites.unit.core_common import CavityCase, CylinderCase


class Core_Linops_ExptA(CylinderCase):
   """Real and complex vectors, exptA_linop. Cylinder, steady BF.fld.

   The complex vectors move to CoreLinopsResolvent once that test runs.
   """
   folder = "core_linops_exptA"
   checks = [
      "nek_dvector.axioms",
      "nek_zvector.axioms",
      *linop("exptA_linop.axioms"),
   ]


class Core_Linops_ExptA_Temp(CavityCase):
   """Real vectors with temperature, exptA_temp_linop. Heated cavity, model base flow."""
   folder = "core_linops_exptA_temp"
   checks = [
      "nek_dvector_temp.axioms",
      *linop("exptA_temp_linop.axioms"),
   ]


class Core_Linops_Resolvent(CylinderCase):
   """Resolvent operator. Cylinder, steady BF.fld."""
   folder = "core_linops_resolvent"
   checks = [
      "nek_zvector.axioms",
      *linop("resolvent_linop.axioms"),
   ]
   skip = "resolvent not available yet: the .usr stops before its checks"
