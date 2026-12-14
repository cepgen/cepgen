import Config.Core as cepgen
import Config.ktProcess_cfi as kt
from Config.PDG_cfi import PDG
from Config.generator_cfi import generator
from OutputModules.text_cfi import text as _text_output  # ASCII histograms

#--- two-photon production of a single Higgs boson, pp -> p H p
process = kt.process.clone('pptos',
    processParameters = cepgen.Parameters(
        mode = cepgen.ProcessMode.ElasticElastic,
        resonance = PDG.higgs,
        partialWidth = 9.28e-6,  # Gamma(H -> gamma gamma), in GeV (SM, mH = 125.09 GeV)
        #cpOdd = True,           # pseudoscalar (sin^2 instead of cos^2 photons azimuthal correlation)
        #method = 0,             # unpolarised (on-shell) matrix element
        # optional: sample the resonance lineshape instead of a fixed mass
        #centralPhaseSpace = cepgen.Parameters(
        #    resonanceModel = cepgen.Module('breitWigner'),  # width from the PDG library
        #    numWidths = 25.,
        #),
    ),
    inKinematics = cepgen.Parameters(
        pdgIds = (PDG.proton, PDG.proton),
        sqrtS = 14.e3,
    ),
    outKinematics = kt.process.outKinematics.clone(
        qt = (0., 50.),  # transverse momentum of each incoming photon
    ),
)

#--- events generation
generator.numEvents = 10000
text = _text_output.clone(
    histVariables={
        'y(4)': cepgen.Parameters(xrange=(-5., 5.), nbins=20),
        'pt(4)': cepgen.Parameters(xrange=(0., 2.), nbins=20),
    }
)
output = cepgen.Sequence(text)
