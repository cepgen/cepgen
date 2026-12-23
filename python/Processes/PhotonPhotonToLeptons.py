##
# \file
# \ingroup Processes
#
# Example of a Python-defined parton-factorised process: on-shell pptoff

import math
import pycepgen


class PhotonPhotonToLeptons(pycepgen.FactorisedProcess):
    """gamma gamma -> l+ l- (on-shell) process implementation."""

    def __init__(self, params):
        """Retrieve all parameters, book all members."""
        pair = params.get('pair', 13)  # either a PDG id, or a set of particle properties
        pdgid = abs(int(pair['pdgid'] if isinstance(pair, dict) else pair))
        super().__init__(params, [pdgid, -pdgid])
        self._m2 = pycepgen.PDG.mass(pdgid)**2
        self._q2 = pycepgen.PDG.charge(pdgid)**2

    def computeFactorisedMatrixElement(self) -> float:
        """Matrix element for the current phase space point."""
        s_hat, t_hat, u_hat = self.shat(), self.that(), self.uhat()
        if t_hat == self._m2 or u_hat == self._m2:
            return 0.
        q = math.sqrt(abs(t_hat))  # scale for the running coupling
        g2 = 4. * math.pi * self._q2 * self.alphaEM(q)  # one gamma-l-l vertex coupling
        m4 = self._m2 * self._m2
        out = (6. * m4 * m4
               - 3. * m4 * t_hat * t_hat
               - 14. * m4 * t_hat * u_hat
               - 3. * m4 * u_hat * u_hat
               + self._m2 * t_hat**3
               + 7. * self._m2 * t_hat * t_hat * u_hat
               + 7. * self._m2 * t_hat * u_hat * u_hat
               + self._m2 * u_hat**3
               - t_hat**3 * u_hat - t_hat * u_hat**3)
        return -2. * g2 * g2 * out / ((self._m2 - t_hat) * (self._m2 - u_hat) * s_hat)**2
