"""Superclustering DNN from the ML model registry instead of a fixed ONNX path.

Every TracksterLinksProducer with the SuperClusteringDNN plugin takes its model
(session, working point, inputs version) from the registry, as the model
labelled ``label`` (MLMetadataWrapperRcd):

    from RecoTICL.Superclustering.customiseSuperclusteringFromRegistry import customiseSuperclusteringFromRegistry
    customiseSuperclusteringFromRegistry(process)                                  # payload from the GlobalTag
    customiseSuperclusteringFromRegistry(process, tag="MLModel_ticl_superclustering",
                                         connect="sqlite_file:mlmodels.db")       # or from a database file

or ``cmsDriver.py ... --customise RecoTICL/Superclustering/customiseSuperclusteringFromRegistry.customiseSuperclusteringFromRegistry``
(the payload then comes from the GlobalTag).
"""

import FWCore.ParameterSet.Config as cms


def customiseSuperclusteringFromRegistry(process, tag=None, connect=None, label="ticl_superclustering"):
    from CondTools.MLObjects.mlModels import useMLModel

    changed = []
    for name, module in process.producers_().items():
        if module.type_() != "TracksterLinksProducer" or not hasattr(module, "linkingPSet"):
            continue
        pset = module.linkingPSet
        if pset.type.value() != "SuperClusteringDNN":
            continue
        pset.onnxModelPath = ""
        pset.mlModel = cms.string(label)
        for fixed in ("nnWorkingPoint", "dnnInputsVersion"):   # from the model's record now
            if hasattr(pset, fixed):
                delattr(pset, fixed)
        changed.append(name)
    if not changed:
        raise RuntimeError("customiseSuperclusteringFromRegistry: no TracksterLinksProducer with SuperClusteringDNN")
    useMLModel(process, label, tag=tag, connect=connect)
    return process
