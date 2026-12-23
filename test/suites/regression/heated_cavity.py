"""Regression analyses of the differentially heated square cavity (fast and full levels).

   test/regression/heatedCavity_steady_newton/   NewtonFp   Newton for the steady flow
                                                            (nek_temp_system)

De Vahl Davis benchmark, Ra = 1e5, Pr = 0.71, free-fall units. Checked without
a reference: Newton converged, and Nu = 4.519 +- 1 %.

The reference BF_ref.fld is also the base flow of the unit test
core_systems_fixed_point_temp (same RA, PR as in suites/unit/core_common.py).

Each Analysis below becomes HeatedCavity<name>Fast and ...Full.
"""
import math

from lib.neklabRegression import Analysis, Case, make_tests

NEWTON_FP_REF = "heated_cavity/newton_fp"

RA, PR = 1.0e5, 0.71

CAVITY_STEADY = Case(
   folder="regression/heatedCavity_steady_newton",
   name="hcav",
   par={
      # endTime: integration time of the map
      "GENERAL":     {"stopAt": "endTime", "endTime": 1.0, "dt": 4.0e-3, "variableDt": "no"},
      "VELOCITY":    {"viscosity": math.sqrt(PR / RA), "residualProj": "no"},
      "TEMPERATURE": {"conductivity": 1.0 / math.sqrt(RA * PR), "residualProj": "no"},
      "PRESSURE":    {"residualProj": "no"},
   },
)

# Evaluations of the map before Newton in the full test, which starts from the
# conduction state. Raise it if Newton does not converge.
N_WARMUP = 10

NEWTON_FP = Analysis(
   case=CAVITY_STEADY,
   name="Core_HeatedCavity_Newton_FP",
   reference=NEWTON_FP_REF,
   reference_fields={"ref_BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
   saves_fields={"BF_hcav0.f00001": "BF_ref.fld"},
   checks=["newton_fp.started_off_fixed_point", "newton_fp.converged",
           "heated_cavity.nusselt_benchmark"],
   # Nu is more sensitive than the norm: u T is divided by kappa = 3.8e-3
   compare={"bf_norm": 1e-6, "nusselt": 1e-5},
   field_errors={"bf_error": 1e-4},
   fast=dict(
      # the defaults of the .usr: BF.fld + noise, Newton
      inputs={"BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
   ),
   full=dict(
      settings={"if_load_BF": False, "noise_level": 0.0, "n_warmup": N_WARMUP},
   ),
)

globals().update(make_tests(NEWTON_FP, module=__name__, prefix="HeatedCavity"))
