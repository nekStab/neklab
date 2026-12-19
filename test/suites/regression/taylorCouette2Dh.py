"""Regression analyses of Taylor-Couette flow, axisymmetric 2Dh (fast and full).

The clean 2Dh axisymmetric case: circular Couette flow between two
cylinders (eta = 11.5/12.5, inner cylinder rotating, outer at rest), with the
swirl in the temperature and the curvature terms from the 2Dh package. The
steady flow is known analytically, so both tests check it without a
reference.

   test/regression/taylor_couette_newton/     NewtonFp   steady Couette flow
      full   DNS from rest: n_warmup evaluations of the 2Dh map;
             writes the reference base flow
      fast   Newton (nek_system_2Dh_axisym) from the reference + noise
   test/regression/taylor_couette_stability/  Eigs       direct + adjoint eigenpairs
                                                         of it at alpha = 15
      full   Krylov from noise, NEV modes
      fast   from the reference leading modes, 1 mode

Each Analysis below becomes TaylorCouette2Dh<name>Fast and ...Full.
"""
from lib.neklabRegression import Analysis, Case, make_tests
from suites.regression.twoDh_common import (SIZE_REAL, SIZE_COMPLEX, eigenvalues,
                                            mode1_files, mode1_inputs,
                                            mode1_reference_fields)

NEWTON_FP_REF = "taylor_couette2Dh/newton_fp"
EIGS_REF      = "taylor_couette2Dh/eigs"

# endTime = T of the 2Dh map: the DNS runs n_dns * T time units, the Newton
# looks for phi_T(X) = X. The slowest viscous mode decays like
# exp(-pi^2 t / Re) (~0.04 per time unit at Re = 240): 60 x 10 time units
# bring the DNS from rest to the Couette flow to ~1e-10.
CASE = Case(folder="regression/2Dh_taylor_couette_newton", name="tc",
            par={"GENERAL": {"stopAt": "endTime", "endTime": 10.0}})

NEWTON_FP = Analysis(
   case=CASE,
   name="NewtonFp",
   reference=NEWTON_FP_REF,
   reference_fields={"ref_BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
   saves_fields={"BF_tc0.f00001": "BF_ref.fld"},
   checks=["taylor_couette.couette_profile"],
   compare={"bf_norm": 1e-8, "couette_error": 1e-9},
   field_errors={"bf_error": 1e-8},
   fast=dict(
      size=SIZE_REAL,
      # the defaults of the .usr: BF.fld + noise 1e-3, Newton
      inputs={"BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
      checks=["taylor_couette.couette_profile", "newton_2Dh.started_off_fixed_point"],
      field_errors={"bf_error": 1e-7},
   ),
   full=dict(
      size=SIZE_REAL,
      settings={"if_load_BF": False, "noise_level": 0.0, "n_warmup": 60},
   ),
)


# --- eigenpairs of the Couette flow (direct and adjoint, one run) ------------------
NEV = 2                    # modes computed by the full test

EIGS = Analysis(
   case=Case(folder="regression/2Dh_taylor_couette_stability", name="tc"),
   name="Eigs",
   reference=EIGS_REF,
   needs=(NEWTON_FP,),
   inputs={"BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
   saves_fields=mode1_files("tc"),
   reference_fields=mode1_reference_fields(EIGS_REF),
   checks=["eigs_2Dh.adjoint_conjugate"],
   compare=eigenvalues(NEV, tol=1e-7),
   field_errors={"dir_mode_amp_err": 1e-6, "adj_mode_amp_err": 1e-6},
   full=dict(
      size=SIZE_COMPLEX,
      settings={"nev": NEV, "use_IG": False},
   ),
   fast=dict(
      size=SIZE_COMPLEX,
      settings={"nev": 1, "use_IG": True},
      inputs=mode1_inputs(EIGS_REF),
      compare=eigenvalues(1, tol=1e-6),          # x tol_factor (10)
   ),
)

globals().update(make_tests(NEWTON_FP, EIGS, module=__name__, prefix="TaylorCouette2Dh"))