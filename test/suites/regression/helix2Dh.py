"""Regression analyses of the helix, axisymmetric 2Dh with torsion (fast and full).

   test/regression/helix_steady_newton/     NewtonFp   Newton for the steady flow
   test/regression/helix_steady_stability/  Eigs       direct + adjoint eigenpairs of it

Unsteady helix analyses: not yet (forcing parameters of a helix orbit needed).

Each Analysis below becomes Helix2Dh<name>Fast and Helix2Dh<name>Full.
"""
from lib.neklabRegression import Analysis, Case, make_tests
from suites.regression.twoDh_common import (SIZE_REAL, SIZE_COMPLEX, eigenvalues,
                                            mode1_files, mode1_inputs,
                                            mode1_reference_fields)

NEWTON_FP_REF = "helix2Dh/newton_fp"
EIGS_REF      = "helix2Dh/eigs"

NEWTON_FP = Analysis(
   case=Case(folder="regression/helix_steady_newton", name="helix2Dh"),
   name="NewtonFp",
   reference=NEWTON_FP_REF,
   reference_fields={"ref_BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
   saves_fields={"BFQhelix2Dh0.f00001": "BF_ref.fld"},     # steady_flowrate_newton
   checks=["newton_2Dh.flowrate_reached"],
   compare={"dpds": 1e-8, "flow_rate": 1e-8, "bf_norm": 1e-6},
   field_errors={"bf_error": 1e-6},
   fast=dict(
      size=SIZE_REAL,
      inputs={"BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
      field_errors={"bf_error": 1e-5},
   ),
   full=dict(
      size=SIZE_REAL,
      settings={"if_load_BF": False, "eps_norm": 0.0},      # useric
   ),
)

NEV = 4                    # modes computed by the full test (the example)

EIGS = Analysis(
   case=Case(folder="regression/helix_steady_stability", name="helix2Dh"),
   name="Eigs",
   reference=EIGS_REF,
   needs=(NEWTON_FP,),
   inputs={"BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
   saves_fields=mode1_files("helix2Dh"),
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

globals().update(make_tests(NEWTON_FP, EIGS, module=__name__, prefix="Helix2Dh"))
