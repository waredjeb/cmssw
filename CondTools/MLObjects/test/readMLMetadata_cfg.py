# Read a model through the condition database and the registry, and print it:
#   cmsRun readMLMetadata_cfg.py label=ticl_superclustering tag=MLModel_ticl_superclustering \
#          database=sqlite_file:mlmodels.db [runs=1,400000] [inputFile=features.csv outputFile=scores.csv]
# One run per value of runs: a model whose IOVs change between them is reloaded.
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing()
options.register("label", "", VarParsing.multiplicity.singleton, VarParsing.varType.string, "label of the model")
options.register("tag", "", VarParsing.multiplicity.singleton, VarParsing.varType.string, "condDB tag of the model")
options.register("database", "sqlite_file:mlmodels.db", VarParsing.multiplicity.singleton,
                 VarParsing.varType.string, "database with the tag")
options.register("runs", "", VarParsing.multiplicity.list, VarParsing.varType.int, "runs to process (default 1)")
options.register("inputFile", "", VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "CSV of feature rows to run the model on")
options.register("outputFile", "scores_v{version}.csv", VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "first output of every row")
options.parseArguments()
runs = list(options.runs) or [1]

process = cms.Process("MLMetadataReader")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.MessageLogger.cerr.MLMetadata = cms.untracked.PSet()   # LogInfo of the ESProducer
process.MessageLogger.cerr.threshold = "INFO"
process.MessageLogger.cerr.INFO = cms.untracked.PSet(limit=cms.untracked.int32(0))
process.MessageLogger.cerr.MLMetadata = cms.untracked.PSet(limit=cms.untracked.int32(-1))

# one event per run, in the runs given (lumi i+1 of run runs[i])
process.source = cms.Source("EmptySource", firstRun=cms.untracked.uint32(runs[0]),
                            numberEventsInLuminosityBlock=cms.untracked.uint32(1),
                            firstLuminosityBlockForEachRun=cms.untracked.VLuminosityBlockID(
                                *[cms.LuminosityBlockID(run, i + 1) for i, run in enumerate(runs)]))
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(len(runs)))

from CondTools.MLObjects.mlModels import useMLModel
useMLModel(process, options.label, tag=options.tag, connect=options.database)

process.reader = cms.EDAnalyzer("MLMetadataTestAnalyzer", label=cms.string(options.label),
                                inputFile=cms.string(options.inputFile), outputFile=cms.string(options.outputFile))
process.p = cms.Path(process.reader)
