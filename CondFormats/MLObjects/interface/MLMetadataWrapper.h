#ifndef CondFormats_MLObjects_MLMetadataWrapper_h
#define CondFormats_MLObjects_MLMetadataWrapper_h

// -*- C++ -*-
//
// Package:     CondFormats/MLObjects
// Class  :     MLMetadataWrapper
//
/**
  \class MLMetadataWrapper MLMetadataWrapper.h "CondFormats/MLObjects/interface/MLMetadataWrapper.h"

  Description: an ML model ready to use, as a producer gets it from the EventSetup
               (MLMetadataWrapperRcd). Built by MLMetadataWrapperESProducer from the
               MLMetadata payload of the condition database (name, version, hash) and
               the model's record, a JSON file of the registry whose sha256 is that hash
               (schema "cms-ml-model/1"): the weights, their input and output tensors,
               the producer's parameters (e.g. a working point), and the ONNX Runtime
               session. Not stored in the database.

  Author:      H. Kwon
  Created:     Fri, 27 Feb 2026 12:34:38 CET
*/

#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "PhysicsTools/ONNXRuntime/interface/ONNXRuntime.h"

class MLMetadataWrapper {
public:
  // one input or output tensor of the model
  struct Tensor {
    std::string name;
    std::string dtype;
    std::vector<int64_t> shape;         // -1 for a free dimension (e.g. the batch)
    std::vector<std::string> features;  // the meaning of the last dimension, in order (inputs)
    std::string computedBy;             // the class that computes the features (inputs)
    std::string meaning;                // what the values are (outputs)
  };

  MLMetadataWrapper() = default;
  MLMetadataWrapper(std::string model_name,
                    int version,
                    std::string hash,
                    std::string model_path,
                    std::string record_path,
                    std::vector<Tensor> inputs,
                    std::vector<Tensor> outputs,
                    std::map<std::string, double> parameters,
                    std::shared_ptr<cms::Ort::ONNXRuntime> runtime)
      : model_name_(std::move(model_name)),
        version_(version),
        hash_(std::move(hash)),
        model_path_(std::move(model_path)),
        record_path_(std::move(record_path)),
        inputs_(std::move(inputs)),
        outputs_(std::move(outputs)),
        parameters_(std::move(parameters)),
        runtime_(std::move(runtime)) {}

  const std::string& model_name() const { return model_name_; }
  int version() const { return version_; }
  // sha256 of the record, as in the condition database
  const std::string& hash() const { return hash_; }
  // full path of the weights
  const std::string& model_path() const { return model_path_; }
  // full path of the record (JSON)
  const std::string& record_path() const { return record_path_; }

  const std::vector<Tensor>& inputs() const { return inputs_; }
  const std::vector<Tensor>& outputs() const { return outputs_; }
  // the features of the first input
  const std::vector<std::string>& input_features() const;
  std::vector<std::string> input_names() const;
  std::vector<std::string> output_names() const;

  const std::map<std::string, double>& parameters() const { return parameters_; }
  bool hasParameter(const std::string& name) const { return parameters_.count(name) > 0; }
  // throws cms::Exception if the record has no such parameter
  double parameter(const std::string& name) const;

  // "ticl/superclustering v3"
  std::string description() const;

  cms::Ort::ONNXRuntime const& onnxRuntime() const { return *runtime_; }

private:
  std::string model_name_;
  int version_ = 0;
  std::string hash_;
  std::string model_path_;
  std::string record_path_;
  std::vector<Tensor> inputs_;
  std::vector<Tensor> outputs_;
  std::map<std::string, double> parameters_;
  std::shared_ptr<cms::Ort::ONNXRuntime> runtime_;
};

#endif
