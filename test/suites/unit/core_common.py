"""What the core unit tests share: the two cases and the restart check names.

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