"""What the core unit tests share: the cases and the restart check names.

Not a suite: the classes here have no folder, so they are not tests. The case
does not appear in the test names; each test names it in its docstring and in
the header of its .usr.
"""
import math

from lib.neklabUnit import UnitTest


def restart(name):
   """The check names that check_restart prints for one operator (matvec, rmatvec)."""
   return [f"{name}.restart", f"{name}.adj.restart"]


class CylinderCase(UnitTest):
   """2D cylinder, isothermal."""
   name = "1cyl"
   par = {
      "GENERAL":  {"endTime": 0.1},
      "PRESSURE": {"residualProj": "yes"},
      "VELOCITY": {"residualProj": "yes"},
   }


# Ra and Pr of the regression test heatedCavity_steady_newton, whose base flow
# core_systems_fixed_point_temp reads: change them together.
RA, PR = 1.0e5, 0.71


class CavityCase(UnitTest):
   """Differentially heated square cavity.

   dt is that of the .par: tau in the .usr must be a multiple of it.
   """
   name = "hcav"
   par = {
      "GENERAL":     {"dt": 4.0e-3, "variableDt": "no"},
      "VELOCITY":    {"viscosity": math.sqrt(PR / RA), "residualProj": "no"},
      "TEMPERATURE": {"conductivity": 1.0 / math.sqrt(RA * PR), "residualProj": "no"},
      "PRESSURE":    {"residualProj": "no"},
   }


class ChannelCase(UnitTest):
   """Pulsatile plane Poiseuille flow, analytical base flow.

   Re = 500 on the half-width and the centreline velocity: a short period,
   5.03 at Wo = 25. The Womersley number and the amplitude are settings of the
   .usr. The regression test core_channel_floquet runs at Re = 7500.
   """
   name = "channel"
   par = {
      "GENERAL":  {"stopAt": "endTime", "endTime": 1.0, "variableDt": "no"},
      "VELOCITY": {"viscosity": -500.0, "residualProj": "no"},
      "PRESSURE": {"residualProj": "no"},
   }


class RayBenCase(UnitTest):
   """Rayleigh-Benard, modulated wall temperatures, analytical conduction state.

   Ra and the modulation are settings of the .usr, which also sets dt. The
   regression test core_rayBen_floquet runs the same flow.
   """
   name = "rayBen"
   par = {
      "GENERAL":     {"stopAt": "endTime", "endTime": 0.1, "variableDt": "no"},
      "VELOCITY":    {"viscosity": 0.73, "residualProj": "no"},
      "TEMPERATURE": {"conductivity": 1.0, "residualProj": "no"},
      "PRESSURE":    {"residualProj": "no"},
   }
