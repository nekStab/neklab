"""Regression analyses of the torus, axisymmetric 2Dh (fast and full).

One case folder per analysis, each with its own torus2Dh.usr:

   test/regression/2Dh_torus_steady_newton/     NewtonFp    Newton for the steady flow
   test/regression/2Dh_torus_steady_stability/  Eigs        direct + adjoint eigenpairs of it
                                                            ('ON ' on the symmetry plane)
   test/regression/2Dh_torus_periodic_newton/   NewtonUpo   Newton for the pulsatile orbit,
                                                            then tfft_f2d
                                                NewtonUpoFourier  the same, Fourier storage
   test/regression/2Dh_torus_floquet/           Floquet     Floquet modes of the orbit
                                                            (orbit files of NewtonUpo)

Each Analysis below becomes Torus2Dh<name>Fast and Torus2Dh<name>Full.
"""
from lib.neklabRegression import Analysis, Case, make_tests
from lib.neklabUnit import merged
from suites.regression.twoDh_common import (SIZE_REAL, SIZE_COMPLEX, eigenvalues,
                                            mode1_files, mode1_inputs,
                                            mode1_reference_fields)

NEWTON_FP_REF  = "torus2Dh/newton_fp"
EIGS_REF       = "torus2Dh/eigs"
NEWTON_UPO_REF = "torus2Dh/newton_upo"
FLOQUET_REF    = "torus2Dh/floquet"

# Orbit files written by unsteady_flowrate_newton: n2dtorus2Dh001.fld, ...
# (1000 steps per chunk), the time steps n2dtorus2Dh.dt and the sidecar
# n2dtorus2Dh.t2Dh. Saved as nref*: the Floquet test attaches base 'ref',
# the fast Newton reads its start forcing from nref.t2Dh.
# ADAPT: one more chunk per 1000 steps per period (orbit_nsteps in the log).
ORBIT_CHUNKS = 1


def orbit_files(chunks=ORBIT_CHUNKS):
   """{file written by the Newton run: name in references/}."""
   files = {f"n2dtorus2Dh{c:03d}.fld": f"nref{c:03d}.fld" for c in range(1, chunks + 1)}
   files.update({"n2dtorus2Dh.dt": "nref.dt", "n2dtorus2Dh.t2Dh": "nref.t2Dh"})
   return files


def orbit_inputs(names):
   """{name in scratch: path under references/} for saved orbit files."""
   return {n: f"{NEWTON_UPO_REF}/{n}" for n in names}


# --- steady flow ------------------------------------------------------------------
NEWTON_FP = Analysis(
   case=Case(folder="regression/2Dh_torus_steady_newton", name="torus2Dh"),
   name="NewtonFp",
   reference=NEWTON_FP_REF,
   reference_fields={"ref_BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
   saves_fields={"BFQtorus2Dh0.f00001": "BF_ref.fld"},     # steady_flowrate_newton
   checks=["newton_2Dh.flowrate_reached"],
   compare={"dpds": 1e-8, "flow_rate": 1e-8, "bf_norm": 1e-6},
   field_errors={"bf_error": 1e-6},
   fast=dict(
      size=SIZE_REAL,
      # the defaults of the .usr: BF.fld + noise, one evaluation (the example)
      inputs={"BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
      field_errors={"bf_error": 1e-5},
   ),
   full=dict(
      size=SIZE_REAL,
      settings={"if_load_BF": False, "if_fshift": True, "noise_level": 0.0, "n_warm": 600},   # useric
   ),
)


# --- eigenpairs of the steady flow (direct and adjoint, one run) ------------------
NEV = 2                    # modes computed by the full test

EIGS = Analysis(
   case=Case(folder="regression/2Dh_torus_steady_stability", name="torus2Dh"),
   name="Eigs",
   reference=EIGS_REF,
   needs=(NEWTON_FP,),
   inputs={"BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
   saves_fields=mode1_files("torus2Dh"),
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


# --- pulsatile periodic orbit -----------------------------------------------------
UPO_COMPARE = {
   "dpds_0": 1e-8, "dpds_1c": 1e-8, "dpds_1s": 1e-8,
   "flow_rate_0": 1e-8, "flow_rate_ratio_1": 1e-8,
   "upo_norm": 1e-6,
   "f2d_uphi_amp_m0": 1e-6, "f2d_uphi_amp_m1": 1e-6, "f2d_uphi_amp_m2": 1e-6,
}
UPO_CHECKS = ["newton_upo_2Dh.flowrate_reached", "tfft_f2d.spectrum_file"]
UPO_FULL_START = {"start_fld": "BF.fld", "start_base": "",          # old orbit (the example)
                  "noise_level": 1.0e-12, "n_warm": 1}
UPO_FAST_INPUTS = {"UPO.fld": f"{NEWTON_UPO_REF}/UPO_ref.fld",
                   **orbit_inputs(["nref.t2Dh"])}

NEWTON_UPO = Analysis(
   case=Case(folder="regression/2Dh_torus_periodic_newton", name="torus2Dh"),
   name="NewtonUpo",
   reference=NEWTON_UPO_REF,
   saves_fields={"BFPtorus2Dh0.f00001": "UPO_ref.fld", **orbit_files()},
   reference_fields={"ref_UPO.fld": f"{NEWTON_UPO_REF}/UPO_ref.fld"},
   checks=UPO_CHECKS,
   compare=UPO_COMPARE,
   field_errors={"upo_error": 1e-5},
   fast=dict(
      size=SIZE_REAL,
      # the defaults of the .usr: reference orbit + noise, its forcing
      inputs=UPO_FAST_INPUTS,
      checks=UPO_CHECKS + ["newton_upo_2Dh.read_start_forcing"],
      field_errors={"upo_error": 1e-4},
   ),
   full=dict(
      size=SIZE_REAL,
      settings=UPO_FULL_START,
   ),
)

# Same case and .usr with the Fourier storage of the orbit (bf_mode = 1). It
# must converge to the orbit of NewtonUpo: those reference fields are its
# field_errors reference (the gauge fixes the time origin).
NEWTON_UPO_FOURIER = Analysis(
   case=Case(folder="regression/2Dh_torus_periodic_newton", name="torus2Dh"),
   name="NewtonUpoFourier",
   reference="torus2Dh/newton_upo_fourier",
   needs=(NEWTON_UPO,),
   reference_fields={"ref_UPO.fld": f"{NEWTON_UPO_REF}/UPO_ref.fld"},
   checks=UPO_CHECKS,
   compare=UPO_COMPARE,                          # its own values.json
   field_errors={"upo_error": 1e-5},
   bounds={"upo_fourier_err": (0.0, 1e-8)},
   fast=dict(
      size=SIZE_REAL,
      settings={"bf_mode": 1},
      inputs=UPO_FAST_INPUTS,
      checks=UPO_CHECKS + ["newton_upo_2Dh.read_start_forcing"],
      field_errors={"upo_error": 1e-4},
   ),
   full=dict(
      size=SIZE_REAL,
      settings=merged(UPO_FULL_START, {"bf_mode": 1}),
   ),
)


# --- Floquet modes of the orbit ----------------------------------------------------
NEV_F = 2                  # modes computed by the full test


def multipliers(nev, tol):
   return {f"dir_mu_{i}_{part}": tol for i in range(1, nev + 1) for part in ("abs", "arg")}


FLOQUET = Analysis(
   case=Case(folder="regression/2Dh_torus_floquet", name="torus2Dh"),
   name="Floquet",
   reference=FLOQUET_REF,
   needs=(NEWTON_UPO,),
   inputs=orbit_inputs(orbit_files().values()),
   saves_fields=mode1_files("torus2Dh", modes=("dir",)),
   reference_fields=mode1_reference_fields(FLOQUET_REF, modes=("dir",)),
   checks=["floquet_2Dh.orbit_forcing"],
   compare=merged(multipliers(NEV_F, 1e-7), eigenvalues(NEV_F, 1e-7, modes=("dir",))),
   field_errors={"dir_mode_amp_err": 1e-6},
   full=dict(
      size=SIZE_COMPLEX,
      settings={"nev": NEV_F, "load_x0": False},
   ),
   fast=dict(
      size=SIZE_COMPLEX,
      settings={"nev": 1, "load_x0": True},
      inputs=mode1_inputs(FLOQUET_REF, modes=("dir",)),
      compare=merged(multipliers(1, 1e-6), eigenvalues(1, 1e-6, modes=("dir",))),
   ),
)

globals().update(make_tests(NEWTON_FP, EIGS, NEWTON_UPO, NEWTON_UPO_FOURIER, FLOQUET,
                            module=__name__, prefix="Torus2Dh"))
