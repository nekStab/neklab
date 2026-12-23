"""Regression analyses of Rayleigh-Benard convection (fast and full levels).

   test/regression/rayBen_steady_stability/   Eigs   direct + adjoint eigenpairs of the
                                                     conduction state (exptA_temp_linop)

Unit square, no slip and fixed T at the bottom and top, symmetry and insulated
at the sides: the modes are cos(m pi x) rolls, real and simple. The base flow
is built in the .usr.

The leading growth rates are checked against the exact ones (LAMBDA), without
a reference; the regression tolerances against values.json are much tighter.

Each Analysis below becomes RayleighBenard<name>Fast and ...Full.
"""
import math

from lib.neklabRegression import Analysis, Case, make_tests

EIGS_REF = "rayben/eigs"
MODES = ("dir", "adj")
NEV = 2                    # full: modes computed and checked (fast: 1)

RA, PR = 5000.0, 1.0       # LAMBDA holds for these values only

# Exact growth rates (free-fall units) of the rolls m = 1 and m = 2: 1D
# eigenvalue problem in y for the wavenumber m pi, Chebyshev collocation,
# converged to 8 digits. The same solver gives 0 at the onset (Ra = 1707.762,
# k = 3.117).
LAMBDA = {1: 0.26962947, 2: 0.11381303}
LAMBDA_TOL = 5.0e-4        # time stepping at dt = 1e-2: about 2e-5 expected

RAYBEN = Case(
   folder="regression/rayBen_steady_stability",
   name="Core_Cylinder_RayBen",
   par={
      "GENERAL":     {"stopAt": "endTime", "endTime": 1.0, "dt": 1.0e-2, "variableDt": "no"},
      "VELOCITY":    {"viscosity": math.sqrt(PR / RA), "residualProj": "no"},
      "TEMPERATURE": {"conductivity": 1.0 / math.sqrt(RA * PR), "residualProj": "no"},
      "PRESSURE":    {"residualProj": "no"},
   },
)


def eigenvalues(nev, tol):
   """{result: tol}: the (real) lambda 1..nev, both sides, against values.json."""
   return {f"{m}_lambda_{i}_re": tol for m in MODES for i in range(1, nev + 1)}


def exact(nev):
   """{result: (low, high)}: lambda 1..nev, both sides, against the exact values."""
   return {f"{m}_lambda_{i}_re": (LAMBDA[i] - LAMBDA_TOL, LAMBDA[i] + LAMBDA_TOL)
           for m in MODES for i in range(1, nev + 1)}


EIGS = Analysis(
   case=RAYBEN,
   name="Core_Cylinder_Eigs",
   reference=EIGS_REF,
   # mode 1 of each side: <mode>rayBen0.f00001 (outpost_nek)
   saves_fields={f"{m}rayBen0.f00001": f"{m}1.fld" for m in MODES},
   reference_fields={f"ref_{m}1.fld": f"{EIGS_REF}/{m}1.fld" for m in MODES},
   checks=["eigs_rayben.leading_unstable", "eigs_rayben.leading_real",
           "eigs_rayben.adjoint_matches_direct", "eigs_rayben.self_adjoint_mode"],
   field_errors={f"{m}_mode_err": 1e-6 for m in MODES},
   full=dict(
      settings={"load_x0": False, "nev": NEV},
      compare={"bf_norm": 1e-12, **eigenvalues(NEV, tol=1e-7)},
      bounds=exact(NEV),
   ),
   fast=dict(
      settings={"load_x0": True, "nev": 1},
      inputs={"x0.fld": f"{EIGS_REF}/dir1.fld", "y0.fld": f"{EIGS_REF}/adj1.fld"},
      compare={"bf_norm": 1e-12, **eigenvalues(1, tol=1e-6)},     # x tol_factor (10)
      bounds=exact(1),
   ),
)

globals().update(make_tests(EIGS, module=__name__, prefix="RayleighBenard"))
