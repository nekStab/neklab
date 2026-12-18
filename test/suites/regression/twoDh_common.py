"""Helpers shared by the 2Dh regression suites (cavity2Dh, torus2Dh, helix2Dh).

Not a suite itself: it defines no test.
"""

SIZE_REAL = {"lpert": 1, "lpelt": "lelt"}       # Newton (alpha = 0, real)
SIZE_COMPLEX = {"lpert": 2, "lpelt": "lelt"}    # stability (complex operators)


def eigenvalues(nev, tol, modes=("dir", "adj")):
   """{result: tol}: Re and Im of lambda_1..nev (continuous time), per side."""
   return {f"{m}_lambda_{i}_{part}": tol
           for m in modes for i in range(1, nev + 1) for part in ("re", "im")}


def mode1_files(case, modes=("dir", "adj")):
   """{file the run writes: name in references/} for the leading complex mode.

   outpost_nek of a nek_zvector with prefix 'dir' writes the real part with
   prefix 'dir' and the imaginary part with 'dii' ('adj': 'adr' / 'adi');
   mode j is file number j.
   """
   files = {}
   for m in modes:
      files[f"{m[:2]}r{case}0.f00001"] = f"{m}1_re.fld"
      files[f"{m[:2]}i{case}0.f00001"] = f"{m}1_im.fld"
   return files


def mode1_inputs(ref, modes=("dir", "adj")):
   """Fast start of the stability runs: x0r/x0i (direct), y0r/y0i (adjoint)."""
   names = {"dir": "x0", "adj": "y0"}
   inputs = {}
   for m in modes:
      inputs[f"{names[m]}r.fld"] = f"{ref}/{m}1_re.fld"
      inputs[f"{names[m]}i.fld"] = f"{ref}/{m}1_im.fld"
   return inputs


def mode1_reference_fields(ref, modes=("dir", "adj")):
   """ref_<m>1_re/_im.fld: the .usr reports <m>_mode_amp_err when they exist."""
   return {f"ref_{m}1_{p}.fld": f"{ref}/{m}1_{p}.fld" for m in modes for p in ("re", "im")}
