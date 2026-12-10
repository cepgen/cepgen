import Config.Core as cepgen
import Config.collinearProcess_cfi as coll
from Config.PDG_cfi import PDG, registerParticle
from Config.generator_cfi import generator
from OutputModules.text_cfi import text as _text_output  # ASCII histograms

#--- two-photon production of a spin-1/2 magnetic monopole pair (velocity-dependent coupling model)
# Neutral spin-1/2 particle of PDG id 4110000 (Dirac monopole in the PDG numbering scheme); its magnetic charge is
# steered by the process parameter 'diracMultiple'.
registerParticle(4110000, 'monopole', mass=3000., charge=0., colour=0, spin=0.5)

process = coll.process.clone('pptomm',
    processParameters = cepgen.Parameters(
        mode = cepgen.ProcessMode.ElasticElastic,  # total photon fusion = elastic + semi-elastic + inelastic modes
        pair = PDG.monopole,
        diracMultiple = 1,           # g = n * g_D
        velocityDependent = True,    # alpha_m = n^2 beta^2/(4 alpha); False: constant Dirac coupling
        method = 0,                  # 0: on-shell matrix element; 2: helicity amplitudes (collinear only)
    ),
    inKinematics = cepgen.Parameters(
        pdgIds = (PDG.proton, PDG.proton),
        sqrtS = 14.e3,
        # Drees-Zeppenfeld elastic photon flux, as in the reference
        partonFluxes = (coll.ProtonFlux.PhotonElasticDZ, coll.ProtonFlux.PhotonElasticDZ),
    ),
    outKinematics = coll.process.outKinematics.clone(
        pt = (0.,),
        rapidity = (-10., 10.),
    ),
)

generator.numEvents = 10000
text = _text_output.clone(
    histVariables={
        'm(4)': cepgen.Parameters(xrange=(6000., 9000.), nbins=30),  # pair invariant mass ('m(4)' = the central pair)
        'pt(7):pt(8)': cepgen.Parameters(xrange=(0., 500.), yrange=(0., 500.), log=True),
    }
)
output = cepgen.Sequence(text)
