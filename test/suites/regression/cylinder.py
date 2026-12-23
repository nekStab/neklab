"""Regression analyses of the 2D cylinder (fast and full levels).

One case folder per analysis, each with its own .usr:

   test/regression/cylinder_steady_newton/     NewtonFp   Newton for the steady base flow
   test/regression/cylinder_steady_stability/  Eigs       direct + adjoint eigenpairs of it
   test/regression/cylinder_periodic_orbit_newton/
                                               NewtonUpo         Newton for the periodic orbit
                                               NewtonUpoFourier  the same, Fourier base flow

Each Analysis below becomes Cylinder<name>Fast and Cylinder<name>Full.
"""
from lib.neklabRegression import Analysis, Case, make_tests
from lib.neklabUnit import merged

# --- test cases ---------------------------------------------
NEWTON_FP_REF  = "cylinder/newton_fp"
NEWTON_UPO_REF = "cylinder/newton_upo"

CYLINDER_STEADY = Case(
   folder="regression/cylinder_steady_newton",
   name="1cyl",
)

CYLINDER_PERIODIC = Case(
   folder="regression/cylinder_periodic_orbit_newton",
   name="1cyl",
)

CYLINDER_EIGS = Case(
   folder="regression/cylinder_steady_stability", 
   name="1cyl"
)


# --- analyses -----------------------------------------------
NEWTON_FP = Analysis(
   case=CYLINDER_STEADY,
   name="Core_Cylinder_Newton_FP",
   reference=NEWTON_FP_REF,
   # the .usr compares the converged base flow with ref_BF.fld when it is there
   # and reports bf_error (not on the first --update-references: no reference yet)
   reference_fields={"ref_BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
   saves_fields={"BF_1cyl0.f00001": "BF_ref.fld"},
   checks=["newton_fp.started_off_fixed_point"],
   compare={"bf_norm": 1e-6},
   field_errors={"bf_error": 1e-6},
   fast=dict(
      inputs={"BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
   ),
   full=dict(
      settings={"if_load_BF": False, "noise_level": 0.0, "n_warmup": 40},     # start from useric
   ),
)


# --- Eigenpairs of the base flow (direct and adjoint, one run) -------------------
# The sign of Im(lambda) in a pair is a convention of LightKrylov: |Im| is compared.
EIGS_REF = "cylinder/eigs"
NEV = 2                    # eigenvalues checked by the full test: one complex pair
NMODES = NEV // 2          # complex modes
MODES = ("dir", "adj")

def eigenvalues(nev, tol):
   """{result: tol}: Re and |Im| of lambda for eigs vectors 1..nev, both sides."""
   return {f"{mode}_lambda_{i}_{part}": tol
           for mode in MODES for i in range(1, nev + 1) for part in ("re", "abs_im")}

def amplitude_errors(high):
   """{result: high}: amplitude error of the leading mode against the reference."""
   return {f"{mode}_mode_amp_err": high for mode in MODES}

def mode_files(mode, nmodes):
   """{file the run writes: name in references/}: <mode>1cyl0.f00001 = Re(mode 1),
   f00002 = Im(mode 1), f00003 = Re(mode 2), ...  (eigvecs(1:2*nmodes) in order)"""
   files = {}
   for i in range(1, nmodes + 1):
      files[f"{mode}1cyl0.f{2 * i - 1:05d}"] = f"{mode}{i}_re.fld"
      files[f"{mode}1cyl0.f{2 * i:05d}"] = f"{mode}{i}_im.fld"
   return files

MODE_FILES = merged(mode_files("dir", NMODES), mode_files("adj", NMODES))

EIGS = Analysis(
   case=CYLINDER_EIGS,
   name="Core_Cylinder_Eigs",
   reference=EIGS_REF,
   needs=(NEWTON_FP,),
   inputs={"BF.fld": f"{NEWTON_FP_REF}/BF_ref.fld"},
   saves_fields=MODE_FILES,
   # the .usr reports <mode>_mode_amp_err when ref_<mode>1_re/_im.fld exist
   reference_fields={f"ref_{name}": f"{EIGS_REF}/{name}" for name in MODE_FILES.values()},
   checks=["eigs.adjoint_matches_direct"],
   compare=eigenvalues(NEV, tol=1e-7),
   field_errors=amplitude_errors(high=1e-6),
   full=dict(
      settings={"nev": NEV, "kdim": 128, "load_x0": False},
   ),
   fast=dict(
      # start from Re of the reference leading mode, converge only that pair
      settings={"nev": 2, "kdim": 128, "load_x0": True},
      inputs={"x0.fld": f"{EIGS_REF}/dir1_re.fld",
              "y0.fld": f"{EIGS_REF}/adj1_re.fld"},
      compare=eigenvalues(1, tol=1e-6),          # x tol_factor (10)
   ),
)


NEWTON_UPO = Analysis(
   case=CYLINDER_PERIODIC,
   name="Core_Cylinder_Newton_Periodic_Orbit",
   reference="cylinder/newton_upo",
   # the period is not in the field file: the .usr writes it to UPO_period.txt
   saves_fields={
      "UPO1cyl0.f00001": "UPO_ref.fld",          # outpost_nek(bf, "UPO")
      "UPO_period.txt":  "UPO_period_ref.txt",
   },
   # optional: copied when they exist; the .usr then reports the errors
   reference_fields={
      "ref_UPO.fld":        "cylinder/newton_upo/UPO_ref.fld",
      "ref_UPO_period.txt": "cylinder/newton_upo/UPO_period_ref.txt",
   },
   checks=["newton_upo.started_off_periodic_orbit", "newton_upo.baseflow_mode"],
   compare={"upo_period": 1e-6, "upo_norm": 1e-6},          # fast: x10
   field_errors={"upo_period_error": 1e-6, "upo_error": 1e-5},
   fast=dict(
      # the defaults of the .usr: start from the converged orbit + noise,
      # period shifted by period_shift
      settings={"bf_mode": 0},
      inputs={
         "UPO.fld":        "cylinder/newton_upo/UPO_ref.fld",
         "UPO_period.txt": "cylinder/newton_upo/UPO_period_ref.txt",
      },
      # the converged point may drift along the orbit by O(noise)
      field_errors={"upo_period_error": 1e-5, "upo_error": 1e-4},
   ),
   full=dict(
      # the example: BF_1cyl.fld + guessed period, no noise
      settings={"bf_mode": 0, "if_load_BF": False, "period_file": "",
                "noise_level": 0.0, "period_shift": 0.0, "n_warmup": 20},
   ),
)

# --- Periodic orbit, Jacobian with the Fourier base flow --------------------------
# Same case and .usr as NewtonUpo (bf_mode = 1). It must converge to the orbit of
# NewtonUpo: those reference fields are its field_errors reference. The phase
# condition pins the converged point to the section through the start, whatever
# the Jacobian, so upo_error stays small although the Newton path differs.
NEWTON_UPO_FOURIER = Analysis(
   case=CYLINDER_PERIODIC,
   name="Core_Cylinder_Newton_Periodic_Orbit_Fourier",
   reference="cylinder/newton_upo_fourier",
   needs=(NEWTON_UPO,),
   reference_fields={
      "ref_UPO.fld":        f"{NEWTON_UPO_REF}/UPO_ref.fld",
      "ref_UPO_period.txt": f"{NEWTON_UPO_REF}/UPO_period_ref.txt",
   },
   checks=["newton_upo.started_off_periodic_orbit", "newton_upo.baseflow_mode",
           "newton_upo.fourier_modes_ready"],
   compare={"upo_period": 1e-6, "upo_norm": 1e-6},          # its own values.json
   field_errors={"upo_period_error": 1e-6, "upo_error": 1e-5},
   bounds={"upo_fourier_err": (0.0, 1e-8)},
   fast=dict(
      settings={"bf_mode": 1},
      inputs={
         "UPO.fld":        f"{NEWTON_UPO_REF}/UPO_ref.fld",
         "UPO_period.txt": f"{NEWTON_UPO_REF}/UPO_period_ref.txt",
      },
      field_errors={"upo_period_error": 1e-5, "upo_error": 1e-4},
   ),
   full=dict(
      settings={"bf_mode": 1, "if_load_BF": False, "period_file": "",
                "noise_level": 0.0, "period_shift": 0.0, "n_warmup": 20},
   ),
)

globals().update(make_tests(NEWTON_FP, EIGS, NEWTON_UPO, NEWTON_UPO_FOURIER,
                            module=__name__, prefix="Cylinder"))
