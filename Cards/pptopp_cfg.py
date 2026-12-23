import Config.Core as cepgen
import Config.ktProcess_cfi as kt
from Config.PDG_cfi import PDG
from Config.generator_cfi import generator
from OutputModules.text_cfi import text as _text_output # ASCII histograms

process = kt.process.clone('pptopp',
    processParameters = cepgen.Parameters(
        mode = cepgen.ProcessMode.ElasticElastic,
    ),
    inKinematics = cepgen.Parameters(
        pdgIds = (PDG.proton, PDG.proton),
        pz = (6800., 6800.),
    ),
    outKinematics = kt.process.outKinematics.clone(
        qt = (0., 2.),
        pt = (20.,),
        rapidity = (-10., 10.),
        invmass = (100., 2000.),
        ptdiff = (0., 2000.), # the (0., 500.) default would only allow pt(photon) < 250 GeV
    ),
)

#--- events generation
generator.numEvents = 10000
text = _text_output.clone(
    histVariables = {
        'm(4)': cepgen.Parameters(xrange=(100., 1100.), nbins=20, log=True),
        'y(4)': cepgen.Parameters(xrange=(-5., 5.), nbins=20),
        'pt(4)': cepgen.Parameters(xrange=(0., 2.), nbins=20, log=True),
        'pt(7)': cepgen.Parameters(xrange=(0., 250.), nbins=25, log=True),
        'eta(7)': cepgen.Parameters(xrange=(-5., 5.), nbins=20),
    }
)
output = cepgen.Sequence(text)
