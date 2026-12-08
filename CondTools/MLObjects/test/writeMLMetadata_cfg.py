# Write the MLMetadata payload of one model version into a database (one tag per model):
#   cmsRun writeMLMetadata_cfg.py modelName=ticl/superclustering version=3 hash=<sha256 of the record> \
#          since=1 tag=MLModel_ticl_superclustering database=sqlite_file:mlmodels.db
# python -m ticlflow.deploy prints this command for the record it writes.
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing()
options.register("modelName", "", VarParsing.multiplicity.singleton, VarParsing.varType.string, "e.g. ticl/superclustering")
options.register("version", 0, VarParsing.multiplicity.singleton, VarParsing.varType.int, "version of the record")
options.register("hash", "", VarParsing.multiplicity.singleton, VarParsing.varType.string, "sha256 of the record")
options.register("since", 1, VarParsing.multiplicity.singleton, VarParsing.varType.int, "first run of the IOV")
options.register("tag", "", VarParsing.multiplicity.singleton, VarParsing.varType.string, "condDB tag of the model")
options.register("database", "sqlite_file:mlmodels.db", VarParsing.multiplicity.singleton,
                 VarParsing.varType.string, "output database")
options.parseArguments()
for name in ("modelName", "hash", "tag"):
    if not getattr(options, name):
        raise SystemExit(f"writeMLMetadata_cfg.py: {name}= is required")

process = cms.Process("MLMetadataWriter")
process.source = cms.Source("EmptyIOVSource", timetype=cms.string("runnumber"),
                            firstValue=cms.uint64(options.since), lastValue=cms.uint64(options.since),
                            interval=cms.uint64(1))
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(1))

from CondCore.CondDB.CondDB_cfi import CondDB
process.PoolDBOutputService = cms.Service("PoolDBOutputService",
    CondDB.clone(connect=options.database),
    timetype=cms.untracked.string("runnumber"),
    toPut=cms.VPSet(cms.PSet(record=cms.string("MLMetadataRcd"), tag=cms.string(options.tag))))

process.writer = cms.EDAnalyzer("MLMetadataWriter",
    model=cms.PSet(model_name=cms.string(options.modelName), version=cms.int32(options.version),
                   hash=cms.string(options.hash)),
    since=cms.uint64(options.since))
process.p = cms.Path(process.writer)
