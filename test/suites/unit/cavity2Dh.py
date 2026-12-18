"""Unit tests of the 2Dh package on the lid-driven cavity (planar 2Dh).

   cavity_planar/   on BF.fld   exptA_2Dh_planar_linop (beta /= 0): linearity, adjoint

Each folder has its own cav2Dh.usr with the checks written in userchk; the
mesh, the fields and neklab_test_helpers.f are symlinks to test/common/
(LINKS.txt), and neklab.opts lists the 2Dh package.
"""
from lib.neklabUnit import UnitTest, linop

SIZE_2DH_COMPLEX = {"lpert": 2, "lpelt": "lelt"}


class Cavity2DhUnitTest(UnitTest):
   """What the cavity tests share (not a test itself: it has no folder)."""
   name = "cav2Dh"
   size = SIZE_2DH_COMPLEX


class CavityPlanar(Cavity2DhUnitTest):
   """Planar 2Dh propagator (complex, betaz = -6.96, W advection), on BF.fld."""
   folder = "cavity_planar"
   checks = [
      *linop("exptA_2Dh_planar_linop.axioms"),
   ]
