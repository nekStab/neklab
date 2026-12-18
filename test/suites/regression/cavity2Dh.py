"""Regression analyses of the lid-driven cavity, planar 2Dh (fast and full).

   test/regression/cavity_steady_stability/   Eigs   direct + adjoint eigenpairs
                                                     of the steady base flow BF.fld

Each Analysis below becomes Cavity2Dh<name>Fast and Cavity2Dh<name>Full.
"""
from lib.neklabRegression import Analysis, Case, make_tests
from suites.regression.twoDh_common import (SIZE_COMPLEX, eigenvalues, mode1_files,
                                            mode1_inputs, mode1_reference_fields)

EIGS_REF = "cavity2Dh/eigs"
NEV = 2                    # modes computed by the full test

EIGS = Analysis(
   case=Case(folder="regression/cavity_steady_stability", name="cav2Dh"),
   name="Eigs",
   reference=EIGS_REF,
   # BF.fld: the base flow of the case folder (no Newton test for it)
   saves_fields=mode1_files("cav2Dh"),
   reference_fields=mode1_reference_fields(EIGS_REF),
   checks=["eigs_2Dh.adjoint_conjugate"],
   compare=eigenvalues(NEV, tol=1e-7),
   field_errors={"dir_mode_amp_err": 1e-6, "adj_mode_amp_err": 1e-6},
   full=dict(
      size=SIZE_COMPLEX,
      settings={"nev": NEV, "load_x0": False},
   ),
   fast=dict(
      size=SIZE_COMPLEX,
      settings={"nev": 1, "load_x0": True},
      inputs=mode1_inputs(EIGS_REF),
      compare=eigenvalues(1, tol=1e-6),          # x tol_factor (10)
   ),
)

globals().update(make_tests(EIGS, module=__name__, prefix="Cavity2Dh"))
