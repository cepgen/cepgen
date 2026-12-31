import Config.Core as cepgen
import Config.ktProcess_cfi as kt
from Config.PDG_cfi import PDG, registerParticle
from Config.generator_cfi import generator
from OutputModules.text_cfi import text as _text_output

#--- 1^1S_0 (mu+mu-) state: M = 2 m_mu - alpha^2 m_mu/4. The PDG id follows the MadGraph sm_onia model (n=1 only).
m_mu, alpha = 0.1056583755, 1./137.035999
registerParticle(99033001, 'para_true_muonium', mass=2.*m_mu - alpha**2*m_mu/4., charge=0., colour=1, spin=0.)

ionFF = cepgen.Module('HeavyIonDipole', pdgId=10082208)  # without this, a proton dipole is used

# standard EPA flux; 'ElasticHeavyIon' has an extra kT^2/Q^2 factor and gives ~10% less
ionFlux = cepgen.Module('BudnevElasticHeavyIon', formFactors=ionFF)

process = kt.process.clone('pptotm',
    processParameters = cepgen.Parameters(
        mode = cepgen.ProcessMode.ElasticElastic,
        state = PDG.para_true_muonium,
        n = 1,
    ),
    inKinematics = cepgen.Parameters(
        heavyIon1 = (208, 82),
        heavyIon2 = (208, 82),
        pz = (2510., 2510.),  # GeV per nucleon
        formFactors = [ionFF, ionFF],
        partonFluxes = [ionFlux, ionFlux],
    ),
    outKinematics = kt.process.outKinematics.clone(
        qt = (1.e-6, 1.),
        rapidity = (-12., 12.),
    ),
)

generator.numEvents = 10000
text = _text_output.clone(
    histVariables={
        'y(4)': cepgen.Parameters(xrange=(-10., 10.), nbins=20),
        'pt(4)': cepgen.Parameters(xrange=(0., 0.5), nbins=20),
    }
)
output = cepgen.Sequence(text)
