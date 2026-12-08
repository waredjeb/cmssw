"""Add an ML model of the registry to a process.

    from CondTools.MLObjects.mlModels import useMLModel
    useMLModel(process, "ticl_superclustering")                       # from the GlobalTag
    useMLModel(process, "ticl_superclustering",
               tag="MLModel_ticl_superclustering", connect="sqlite_file:mlmodels.db")

Adds the MLMetadataWrapperESProducer of the label; with ``tag``, also the
model's MLMetadata payload from that tag (GlobalTag.toGet when the process has
a GlobalTag, else a PoolDBESSource), and the ONNXService that ONNXRuntime
sessions need (since CMSSW_20_1_0_pre6) if the process has none. Producers then read the model as
``MLMetadataWrapper`` from ``MLMetadataWrapperRcd`` with the same label.
"""

import FWCore.ParameterSet.Config as cms


def useMLModel(process, label, tag=None, connect=None, registryPath="MLModels/Registry"):
    from CondTools.MLObjects.mlMetadataWrapperESProducer_cfi import mlMetadataWrapperESProducer

    if not hasattr(process, "ONNXService"):
        process.load("PhysicsTools.ONNXRuntime.ONNXService_cfi")
    setattr(process, f"mlModel_{label}",
            mlMetadataWrapperESProducer.clone(label=label, registryPath=registryPath))
    if tag is None:
        return process
    entry = cms.PSet(record=cms.string("MLMetadataRcd"), tag=cms.string(tag), label=cms.untracked.string(label))
    if connect:
        entry.connect = cms.string(connect)
    if hasattr(process, "GlobalTag"):
        process.GlobalTag.toGet.append(entry)
    else:
        from CondCore.CondDB.CondDB_cfi import CondDB

        source = cms.ESSource("PoolDBESSource", CondDB.clone(connect=connect or CondDB.connect),
                              toGet=cms.VPSet(entry))
        setattr(process, f"mlModelSource_{label}", source)
    return process
