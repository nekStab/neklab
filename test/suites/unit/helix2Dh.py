"""Unit tests of the 2Dh package on the helix (axisymmetric 2Dh with torsion).

   helix_torsion/   on BF.fld   complex propagator with torsion, steady
                                system + Jacobian with torsion

The mesh, the fields and neklab_test_helpers.f are symlinks to test/common/
(LINKS.txt), and neklab.opts lists the 2Dh package.
"""
from lib.neklabUnit import UnitTest, linop

SIZE_2DH_COMPLEX = {"lpert": 2, "lpelt": "lelt"}


class Helix2DhUnitTest(UnitTest):
   """What the helix tests share (not a test itself: it has no folder)."""
   name = "helix2Dh"
   size = SIZE_2DH_COMPLEX
   par = {"GENERAL": {"endTime": 0.1}}        # T of the steady map


class HelixTorsion(Helix2DhUnitTest):
   """Propagator (alpha = 25) and steady system with torsion (lambda = 1)."""
   folder = "helix_torsion"
   checks = [
      *linop("exptA_2Dh_axisym[torsion].axioms"),
      "nek_system_2Dh_axisym[torsion].linearization",
      *linop("sys_2Dh_axisym[torsion]%jac.axioms"),
   ]
