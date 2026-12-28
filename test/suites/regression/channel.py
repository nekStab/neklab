"""Regression analyses of pulsatile plane Poiseuille flow (fast and full levels).

   test/regression/core_channel_floquet/   Floquet   direct + adjoint multipliers of the
                                                     analytical orbit (floquet_linop)

2D, alpha = 1, Re = 7500 on the half-width and the centreline velocity. The
growth rate is checked against Pier & Schmid (J. Fluid Mech. 815 (2017) 435,
data file of the authors: Re = 10000, alpha1 = 2; Q-tilde = 2 Q1).

The same case runs with the three base flows of floquet_linop:
   Snapshot, Fourier   one nonlinear period, recorded
   Analytical          its Fourier coefficients, no nonlinear run
If all three are off, the linear operator is wrong; if only the first two are,
the recording or the replay; if only Fourier is, the reconstruction.
"""
from lib.neklabRegression import Analysis, Case, make_tests

RE = 7500.0
# (Wo, Q-tilde): omega_i of Pier & Schmid, 5 decimals. Steady flow: 0.00670.
WO, Q = 25.0, 0.05
OMEGA_I = 0.00322
OMEGA_TOL = 3.0e-5         # their rounding (5e-6) + space and time discretisation

CHANNEL = Case(
   folder="regression/core_channel_floquet",
   name="channel",
   par={
      "GENERAL":  {"stopAt": "endTime", "endTime": 1.0, "variableDt": "no"},
      "VELOCITY": {"viscosity": -RE, "residualProj": "no"},
      "PRESSURE": {"residualProj": "no"},
   },
   settings={"womersley": WO, "q_osc": Q},
)


def floquet(name, bf_mode):
   """The analysis with one of the base flows (bf_mode of the .usr)."""
   compare = {f"{m}_lambda_1_re": 1e-7 for m in ("dir", "adj")}
   return Analysis(
      case=CHANNEL,
      name=f"Floquet_{name}",
      reference=f"channel/floquet_{name.lower()}",
      checks=["floquet_channel.leading_pair", "floquet_channel.adjoint_matches_direct"],
      compare=compare,
      bounds={
         **{f"{m}_omega_i_PS": (OMEGA_I - OMEGA_TOL, OMEGA_I + OMEGA_TOL) for m in ("dir", "adj")},
         **({"bf_closure": (0.0, 1e-5)} if bf_mode < 2 else {}),
      },
      fast=dict(settings={"bf_mode": bf_mode, "start_wave": True}),
      full=dict(settings={"bf_mode": bf_mode, "start_wave": False}),
   )


globals().update(make_tests(floquet("Snapshot", 0), floquet("Fourier", 1), floquet("Analytical", 2),
                            module=__name__, prefix="Core_Channel"))
