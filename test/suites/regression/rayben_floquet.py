"""Regression: Rayleigh-Benard with modulated wall temperatures (fast and full).

   test/regression/core_rayBen_floquet/     direct + adjoint multipliers of the
                                            conduction state (floquet_temp_linop)

Stress-free walls, symmetry sides: the leading multiplier is real and simple.

MU: 1D Floquet problem in y (rayben_floquet.py in the project), checked with a
second method to 8 digits. The same solver gives the onset of Singh & Bajaj
(ANZIAM J. 50 (2008) 231, table 1): Ra = 305.5036, k = 3.472 (305.5038, 3.47).

The base flow has no velocity: these tests do not see the base-flow advection
(suites/regression/channel.py does).
"""
import math

from lib.neklabRegression import Analysis, Case, make_tests

PR = 0.73
SQRT2 = math.sqrt(2.0)
MU = {                          # (Ra, k): leading multiplier
   (400.0, "pi"): 5.185158,         # same period as the walls
   (250.0, "pi/sqrt2"): -1.862396,  # period doubling
}
MU_RTOL = 5.0e-3                # space and time discretisation


def case(lx):
   """Box of width lx (0: the mesh, a unit square)."""
   return Case(
      folder="regression/core_rayBen_floquet",
      name="rayBen",
      par={
         "GENERAL":     {"stopAt": "numSteps", "numSteps": 0, "dt": 5.0e-4, "variableDt": "no",
                         "userParam01": lx},
         "VELOCITY":    {"viscosity": PR, "residualProj": "no"},
         "TEMPERATURE": {"conductivity": 1.0, "residualProj": "no"},
         "PRESSURE":    {"residualProj": "no"},
      },
   )


def floquet(name, the_case, ra, k, bf_mode):
   mu = MU[ra, k]
   band = tuple(sorted((mu*(1 - MU_RTOL), mu*(1 + MU_RTOL))))
   sides = ("dir", "adj")
   run = dict(settings={"ra_num": ra, "bf_mode": bf_mode})
   return Analysis(
      case=the_case,
      name=f"Floquet_{name}",
      reference=f"rayben/floquet_{name.lower()}",
      checks=["floquet_rayben.leading_real", "floquet_rayben.adjoint_matches_direct"],
      compare={f"{m}_mu_1_re": 1e-6 for m in sides},
      bounds={
         **{f"{m}_mu_1_re": band for m in sides},
         **({"bf_closure": (0.0, 1e-4)} if bf_mode < 2 else {}),
      },
      # nothing to start closer from: fast = full with a looser tolerance
      fast=run, full=run,
   )


UNIT = case(0.0)
WIDE = case(SQRT2)

globals().update(make_tests(
   floquet("Snapshot", UNIT, 400.0, "pi", 0),
   floquet("Fourier", UNIT, 400.0, "pi", 1),
   floquet("Analytical", UNIT, 400.0, "pi", 2),
   floquet("Subharmonic", WIDE, 250.0, "pi/sqrt2", 0),
   module=__name__, prefix="Core_RayBen"))
