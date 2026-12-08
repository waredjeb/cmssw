#include "CondFormats/MLObjects/interface/MLMetadataWrapper.h"
#include "FWCore/Utilities/interface/Exception.h"

const std::vector<std::string>& MLMetadataWrapper::input_features() const {
  static const std::vector<std::string> none;
  return inputs_.empty() ? none : inputs_.front().features;
}

std::vector<std::string> MLMetadataWrapper::input_names() const {
  std::vector<std::string> names;
  for (auto const& tensor : inputs_)
    names.push_back(tensor.name);
  return names;
}

std::vector<std::string> MLMetadataWrapper::output_names() const {
  std::vector<std::string> names;
  for (auto const& tensor : outputs_)
    names.push_back(tensor.name);
  return names;
}

double MLMetadataWrapper::parameter(const std::string& name) const {
  auto const it = parameters_.find(name);
  if (it == parameters_.end()) {
    cms::Exception error("MLMetadata");
    error << "Model " << description() << " has no parameter '" << name << "' in its record " << record_path_
          << "; parameters:";
    for (auto const& [key, value] : parameters_)
      error << " " << key << "=" << value;
    throw error;
  }
  return it->second;
}

std::string MLMetadataWrapper::description() const { return model_name_ + " v" + std::to_string(version_); }
