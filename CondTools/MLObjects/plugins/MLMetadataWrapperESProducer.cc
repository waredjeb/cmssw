// -*- C++ -*-
//
// Package:     CondTools/MLObjects
// Class  :     MLMetadataWrapperESProducer
//
/**
  Builds an MLMetadataWrapper, a model ready to use, from the MLMetadata payload of
  the condition database (model name, version, hash) and the model's record in the
  registry: <registryPath>/<model_name>/v<version>.json, found with FileInPath.

  Checks, each one a cms::Exception at the first event setup of the model:
  - the sha256 of the record is the hash of the payload;
  - the record has the schema cms-ml-model/1 and the payload's name and version;
  - the sha256 of the weights is the one of the record;
  - the outputs of the record are outputs of the ONNX model.

  One ESProducer per model, with the label of the model's MLMetadata in the
  condition database (PoolDBESSource / GlobalTag toGet label); the wrapper has
  the same label.
*/

#include <fstream>
#include <iomanip>
#include <iterator>
#include <memory>
#include <sstream>
#include <string>

#include <nlohmann/json.hpp>
#include <openssl/evp.h>

#include "CondFormats/DataRecord/interface/MLMetadataRcd.h"
#include "CondFormats/DataRecord/interface/MLMetadataWrapperRcd.h"
#include "CondFormats/MLObjects/interface/MLMetadata.h"
#include "CondFormats/MLObjects/interface/MLMetadataWrapper.h"
#include "FWCore/Framework/interface/ESProducer.h"
#include "FWCore/Framework/interface/ModuleFactory.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/ESGetToken.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "PhysicsTools/ONNXRuntime/interface/ONNXRuntime.h"

namespace {
  constexpr const char* kSchema = "cms-ml-model/1";

  std::string readFile(const std::string& path) {
    std::ifstream file(path, std::ios::binary);
    if (!file)
      throw cms::Exception("MLMetadata") << "Cannot read " << path;
    return std::string(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
  }

  std::string sha256(const std::string& data) {
    unsigned char digest[EVP_MAX_MD_SIZE];
    unsigned int length = 0;
    if (EVP_Digest(data.data(), data.size(), digest, &length, EVP_sha256(), nullptr) != 1)
      throw cms::Exception("MLMetadata") << "sha256 failed";
    std::ostringstream hex;
    for (unsigned int i = 0; i < length; ++i)
      hex << std::hex << std::setw(2) << std::setfill('0') << static_cast<int>(digest[i]);
    return hex.str();
  }

  // the full path of a FileInPath path, with the record named in the error
  std::string fullPath(const std::string& path, const std::string& what) {
    try {
      return edm::FileInPath(path).fullPath();
    } catch (cms::Exception& error) {
      error.addContext("Looking for " + what);
      throw;
    }
  }

  std::vector<MLMetadataWrapper::Tensor> tensors(const nlohmann::json& list) {
    std::vector<MLMetadataWrapper::Tensor> result;
    for (auto const& item : list) {
      MLMetadataWrapper::Tensor tensor;
      tensor.name = item.at("name").get<std::string>();
      tensor.dtype = item.at("dtype").get<std::string>();
      tensor.shape = item.at("shape").get<std::vector<int64_t>>();
      tensor.features = item.value("features", std::vector<std::string>{});
      tensor.computedBy = item.value("computed_by", std::string{});
      tensor.meaning = item.value("meaning", std::string{});
      result.push_back(std::move(tensor));
    }
    return result;
  }
}  // namespace

class MLMetadataWrapperESProducer : public edm::ESProducer {
public:
  explicit MLMetadataWrapperESProducer(const edm::ParameterSet&);
  static void fillDescriptions(edm::ConfigurationDescriptions&);
  std::unique_ptr<MLMetadataWrapper> produce(const MLMetadataWrapperRcd&);

private:
  edm::ESGetToken<MLMetadata, MLMetadataRcd> metadataToken_;
  const std::string label_;
  const std::string registryPath_;
};

MLMetadataWrapperESProducer::MLMetadataWrapperESProducer(const edm::ParameterSet& config)
    : label_(config.getParameter<std::string>("label")),
      registryPath_(config.getParameter<std::string>("registryPath")) {
  auto cc = setWhatProduced(this, label_);
  metadataToken_ = cc.consumes(edm::ESInputTag("", label_));
}

std::unique_ptr<MLMetadataWrapper> MLMetadataWrapperESProducer::produce(const MLMetadataWrapperRcd& record) {
  auto const metadataRecord = record.getRecord<MLMetadataRcd>();
  auto const& metadata = metadataRecord.get(metadataToken_);
  const std::string name = metadata.model_name();
  const int version = metadata.version();
  const std::string context = "ML model '" + label_ + "' (" + name + " v" + std::to_string(version) + ")";

  // 1. the record, pinned by the hash of the condition database
  const std::string recordPath =
      fullPath(registryPath_ + "/" + name + "/v" + std::to_string(version) + ".json", "the record of " + context);
  const std::string bytes = readFile(recordPath);
  const std::string recordHash = sha256(bytes);
  if (recordHash != metadata.hash()) {
    throw cms::Exception("MLMetadata") << context << ": the record " << recordPath << " has sha256 " << recordHash
                                       << ", the condition database expects " << metadata.hash()
                                       << ". A record is never changed: write a new version.";
  }

  nlohmann::json json;
  try {
    json = nlohmann::json::parse(bytes);
  } catch (nlohmann::json::exception const& error) {
    throw cms::Exception("MLMetadata") << context << ": " << recordPath << " is not valid JSON: " << error.what();
  }

  try {
    if (json.value("schema", std::string{}) != kSchema)
      throw cms::Exception("MLMetadata") << "schema is not " << kSchema;
    if (json.at("model_name").get<std::string>() != name || json.at("version").get<int>() != version)
      throw cms::Exception("MLMetadata") << "the record is model " << json.at("model_name") << " version "
                                         << json.at("version");

    auto const& runtime = json.at("runtime");
    auto const& weights = runtime.at("weights");
    if (weights.at("format").get<std::string>() != "onnx" || weights.at("engine").get<std::string>() != "onnxruntime")
      throw cms::Exception("MLMetadata") << "only ONNX weights run with onnxruntime are supported";

    // 2. the weights, pinned by the record
    const std::string modelPath = fullPath(weights.at("file").get<std::string>(), "the weights of " + context);
    const std::string weightsHash = sha256(readFile(modelPath));
    if (weightsHash != weights.at("sha256").get<std::string>())
      throw cms::Exception("MLMetadata") << "the weights " << modelPath << " have sha256 " << weightsHash
                                         << ", the record expects " << weights.at("sha256").get<std::string>();

    std::map<std::string, double> parameters;
    if (runtime.contains("parameters"))
      for (auto const& [key, value] : runtime.at("parameters").items())
        parameters[key] = value.get<double>();

    // 3. the session; the outputs of the record must exist
    auto options = cms::Ort::ONNXRuntime::defaultSessionOptions();
    options.SetIntraOpNumThreads(1);
    options.SetInterOpNumThreads(1);
    auto session = std::make_shared<cms::Ort::ONNXRuntime>(modelPath, options);
    auto outputs = tensors(runtime.at("outputs"));
    auto const& onnxOutputs = session->getOutputNames();
    for (auto const& output : outputs)
      if (std::find(onnxOutputs.begin(), onnxOutputs.end(), output.name) == onnxOutputs.end())
        throw cms::Exception("MLMetadata") << "the ONNX model has no output '" << output.name << "'";

    auto wrapper = std::make_unique<MLMetadataWrapper>(name,
                                                       version,
                                                       recordHash,
                                                       modelPath,
                                                       recordPath,
                                                       tensors(runtime.at("inputs")),
                                                       std::move(outputs),
                                                       std::move(parameters),
                                                       std::move(session));
    edm::LogInfo("MLMetadata") << context << ": record " << recordPath << ", weights " << modelPath;
    return wrapper;
  } catch (nlohmann::json::exception const& error) {
    throw cms::Exception("MLMetadata") << context << ": the record " << recordPath << " is incomplete: " << error.what();
  } catch (cms::Exception& error) {
    error.addContext(context + ", record " + recordPath);
    throw;
  }
}

void MLMetadataWrapperESProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<std::string>("label")->setComment(
      "label of the model's MLMetadata in the condition database (toGet label); the wrapper gets the same label");
  desc.add<std::string>("registryPath", "MLModels/Registry")
      ->setComment("FileInPath directory of the records: <registryPath>/<model_name>/v<version>.json");
  descriptions.add("mlMetadataWrapperESProducer", desc);
}

DEFINE_FWK_EVENTSETUP_MODULE(MLMetadataWrapperESProducer);
