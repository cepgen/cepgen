import Config.Core as cepgen
import Config.collinearProcess_cfi as coll
from Config.generator_cfi import generator as _gen
from Config.PDG_cfi import PDG


process = coll.process.clone('pptoff',
    processParameters = cepgen.Parameters(
        pair = PDG.muon,
        method = 0,
    ),
    inKinematics = cepgen.Parameters(
        pdgIds = (PDG.proton, PDG.proton),
        sqrtS = 14.e3,
        partonFluxes = (coll.ProtonFlux.LHAPDF(pdfset='LUXqed17_plus_PDF4LHC15_nnlo_100', extrapolatePDF=False),
                        coll.ProtonFlux.LHAPDF(pdfset='LUXqed17_plus_PDF4LHC15_nnlo_100', extrapolatePDF=False)),
    ),
    outKinematics = coll.process.outKinematics.clone(
        pt = (25.,),
        energy = (0.,),
        eta = (-2.5, 2.5),
        mx = (1.07, 1000.),
    ),
)

generator = _gen.clone(
    numEvents = 10000
)
