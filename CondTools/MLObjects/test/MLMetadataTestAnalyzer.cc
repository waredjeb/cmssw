// Test of MLMetadataWrapperESProducer: prints the model of a label and, with
// inputFile, runs it on rows of features (CSV with a header of feature names,
// which must be the record's features in order) and writes the first output
// of every row to outputFile (one score per line; {version} is replaced by the model's version).

#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "CondFormats/DataRecord/interface/MLMetadataWrapperRcd.h"
#include "CondFormats/MLObjects/interface/MLMetadataWrapper.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"

class MLMetadataTestAnalyzer : public edm::one::EDAnalyzer<edm::one::WatchRuns> {
public:
  explicit MLMetadataTestAnalyzer(const edm::ParameterSet&);
  static void fillDescriptions(edm::ConfigurationDescriptions&);

private:
  void beginRun(edm::Run const&, edm::EventSetup const&) override;
  void endRun(edm::Run const&, edm::EventSetup const&) override {}
  void analyze(edm::Event const&, edm::EventSetup const&) override {}
  void runOnFile(MLMetadataWrapper const&) const;

  const edm::ESGetToken<MLMetadataWrapper, MLMetadataWrapperRcd> token_;
  const std::string inputFile_;
  const std::string outputFile_;
  const unsigned int batchSize_;
};

MLMetadataTestAnalyzer::MLMetadataTestAnalyzer(const edm::ParameterSet& config)
    : token_(esConsumes<edm::Transition::BeginRun>(edm::ESInputTag("", config.getParameter<std::string>("label")))),
      inputFile_(config.getParameter<std::string>("inputFile")),
      outputFile_(config.getParameter<std::string>("outputFile")),
      batchSize_(config.getParameter<unsigned int>("batchSize")) {}

void MLMetadataTestAnalyzer::beginRun(edm::Run const& run, edm::EventSetup const& setup) {
  auto const& model = setup.getData(token_);
  std::ostringstream text;
  text << "run " << run.run() << ": " << model.description() << "\n  hash    " << model.hash() << "\n  record  "
       << model.record_path() << "\n  weights " << model.model_path();
  for (auto const& tensor : model.inputs()) {
    text << "\n  input   " << tensor.name << " " << tensor.dtype << " [";
    for (auto d : tensor.shape)
      text << " " << d;
    text << " ] " << tensor.features.size() << " features, computed by " << tensor.computedBy;
  }
  for (auto const& tensor : model.outputs())
    text << "\n  output  " << tensor.name << ": " << tensor.meaning;
  for (auto const& [name, value] : model.parameters())
    text << "\n  param   " << name << " = " << value;
  edm::LogPrint("MLMetadataTestAnalyzer") << text.str();
  if (!inputFile_.empty())
    runOnFile(model);
}

void MLMetadataTestAnalyzer::runOnFile(MLMetadataWrapper const& model) const {
  std::ifstream in(inputFile_);
  if (!in)
    throw cms::Exception("MLMetadataTestAnalyzer") << "cannot read " << inputFile_;
  auto split = [](std::string const& line) {
    std::vector<std::string> cells;
    std::stringstream stream(line);
    for (std::string cell; std::getline(stream, cell, ',');)
      cells.push_back(cell);
    return cells;
  };
  std::string line;
  std::getline(in, line);
  if (split(line) != model.input_features())
    throw cms::Exception("MLMetadataTestAnalyzer")
        << inputFile_ << ": the header is not the features of " << model.description() << " in order";
  const auto nFeatures = model.input_features().size();

  std::vector<float> values;
  while (std::getline(in, line))
    for (auto const& cell : split(line))
      values.push_back(std::stof(cell));
  const auto nRows = values.size() / nFeatures;

  // outputFile with {version} replaced by the model's version
  std::string outputPath = outputFile_;
  if (auto at = outputPath.find("{version}"); at != std::string::npos)
    outputPath.replace(at, 9, std::to_string(model.version()));
  std::ofstream out(outputPath);
  out.precision(9);
  const std::vector<std::string> inputNames = model.input_names();
  for (size_t start = 0; start < nRows; start += batchSize_) {
    const auto n = std::min<size_t>(batchSize_, nRows - start);
    cms::Ort::FloatArrays inputs(1);
    inputs[0].assign(values.begin() + start * nFeatures, values.begin() + (start + n) * nFeatures);
    auto outputs = model.onnxRuntime().run(
        inputNames, inputs, {{static_cast<int64_t>(n), static_cast<int64_t>(nFeatures)}}, {}, n);
    const auto perRow = outputs[0].size() / n;
    for (size_t i = 0; i < n; ++i)
      out << outputs[0][i * perRow] << "\n";
  }
  edm::LogPrint("MLMetadataTestAnalyzer") << "  " << nRows << " rows of " << inputFile_ << " -> " << outputPath;
}

void MLMetadataTestAnalyzer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<std::string>("label");
  desc.add<std::string>("inputFile", "");
  desc.add<std::string>("outputFile", "scores_v{version}.csv")->setComment("{version}: the model version");
  desc.add<unsigned int>("batchSize", 1024);
  descriptions.add("mlMetadataTestAnalyzer", desc);
}

DEFINE_FWK_MODULE(MLMetadataTestAnalyzer);
