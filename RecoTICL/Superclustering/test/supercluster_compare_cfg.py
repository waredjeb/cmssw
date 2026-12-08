# Needs reco_base_cfg.py in the working directory (the D121 RECO configuration):
#   cmsDriver.py step3 -s RAW2DIGI,RECO --conditions auto:phase2_realistic --geometry ExtendedRun4D121 \
#     --era Phase2C22I13M9 --eventcontent RECOSIM --datatier GEN-SIM-RECO --filein file:dummy.root -n 10 \
#     --no_exec --python_filename reco_base_cfg.py
# Superclustering on RelValZEE_14 D121 GEN-SIM-RECO, twice in one job:
#   fixedPath: the cff configuration (onnxModelPath supercls_v3.onnx, working point 0.57247, inputs v3)
#   registry:  the model from the ML model registry (condition database tag + record)
#   cmsRun supercluster_compare_cfg.py [dbTag=... database=sqlite_file:mlmodels.db maxEvents=50]
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing("analysis")
options.register("dbTag", "MLModel_ticl_superclustering", VarParsing.multiplicity.singleton, VarParsing.varType.string, "")
options.register("database", "sqlite_file:mlmodels.db", VarParsing.multiplicity.singleton, VarParsing.varType.string, "")
options.setDefault("maxEvents", 50)
options.setDefault("outputFile", "superclusters.root")
options.setDefault("inputFiles", "/store/relval/CMSSW_20_1_0_pre5/RelValZEE_14/GEN-SIM-RECO/200X_mcRun4_realistic_v1_Run4_D121_pp_noPU_STD_Reference_20261031_202411_RV37-v1/2830000/098523e3-5abb-4099-bbc4-f6c1f0978c86.root")
options.parseArguments()

import sys
sys.argv = sys.argv[:1]
from reco_base_cfg import process
process.setName_("SUPERCLUSTERING")
process.source.fileNames = cms.untracked.vstring(
    *[f if f.startswith(("file:", "root:")) else "root://eoscms.cern.ch/" + f for f in options.inputFiles])
process.source.inputCommands = cms.untracked.vstring("keep *")
process.maxEvents.input = options.maxEvents

process.fixedPath = process.ticlTracksterLinksSuperclusteringDNN.clone()
process.registry = process.ticlTracksterLinksSuperclusteringDNN.clone()
process.registry.linkingPSet.onnxModelPath = ""
process.registry.linkingPSet.mlModel = cms.string("ticl_superclustering")
del process.registry.linkingPSet.nnWorkingPoint
from CondTools.MLObjects.mlModels import useMLModel
useMLModel(process, "ticl_superclustering", tag=options.dbTag, connect=options.database)

process.out = cms.OutputModule("PoolOutputModule", fileName=cms.untracked.string(options.outputFile),
    outputCommands=cms.untracked.vstring("drop *",
        "keep uintss_ticlTracksterLinksSuperclusteringDNN__RECO",
        "keep uintss_fixedPath__SUPERCLUSTERING", "keep uintss_registry__SUPERCLUSTERING"))
# the TICL geometry EventSetup modules are only instantiated in a scheduled Task
process.ticlGeomTask = cms.Task(process.ticlGeomESProducer)
process.p = cms.Path(process.fixedPath + process.registry, process.ticlGeomTask)
process.e = cms.EndPath(process.out)
process.schedule = cms.Schedule(process.p, process.e)
process.options.numberOfThreads = 4
process.MessageLogger.cerr.FwkReport.reportEvery = 10
