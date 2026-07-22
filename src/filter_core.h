#pragma once

#include <cstdint>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace interferometer {

struct ZygoGrid {
    std::vector<std::string> header;
    int x0 = 0;
    int y0 = 0;
    int width = 0;
    int height = 0;
    double pixelPitch = 1.0;
    std::vector<double> z;
    std::vector<std::uint8_t> valid;
};

struct Metrics {
    double rms = 0.0;
    double pv = 0.0;
    std::size_t validPoints = 0;
};

struct DataSetResult {
    std::string name;
    ZygoGrid grid;
    std::vector<double> originalFull;
    std::vector<double> filteredFull;
    std::vector<double> residualBefore;
    std::vector<double> residualAfter;
    std::vector<double> removed;
    std::vector<double> removedGlobalRing;
    std::vector<double> removedLocalPeriodic;
    Metrics before;
    Metrics after;
    std::vector<std::pair<double, double>> centerProfileBefore;
    std::vector<std::pair<double, double>> centerProfileAfter;
    std::vector<std::pair<double, double>> radialPsdBefore;
    std::vector<std::pair<double, double>> radialPsdAfter;
};

struct ProcessingParameters {
    int referencePatch = 128;
    int referenceStride = 32;
    double referenceFrequencyMin = 20.0;
    double referenceFrequencyMax = 180.0;
    double referenceQuantile = 0.95;

    int stftPatch = 256;
    int stftStride = 64;
    std::vector<std::pair<double, double>> localPeriodicBands;
    // Legacy name used by the v1 batch API.
    std::vector<std::pair<double, double>> bands1003{{60.0, 85.0}, {112.0, 140.0}};
    double thresholdOffsetDb = -1.0;
    double maxAttenuationDb = 48.0;
    double selfDetectionFrequencyMin = 40.0;
    int localPasses = 3;
    bool multiScaleLocal = true;
    double localAttenuationScale = 1.60;
    double localPeakDilationSigma = 1.5;
    double secondPassThresholdDeltaDb = -0.6;
    // Expand reliable narrow peaks into adjacent broad coherent plateaus. This
    // is important for curved/locally chirped fringes whose energy is spread
    // over a wider frequency interval than a pure sinusoid.
    bool expandBroadSelfDetectedBands = true;
    // Deep coherent suppression adds a patch-wise attenuation floor across a
    // detected band when its angular spectrum is strongly concentrated.
    bool deepCoherentSuppression = true;
    // In deep mode, add a low-frequency local shoulder beside a detected
    // global ring band and fill small spectral gaps between reliable local
    // bands. This catches residual local arcs and inter-band shoulders.
    bool completeResidualBands = true;
    double coherentFloorMaxDb = 18.0;
    double coherentFloorScale = 3.0;
    double coherentAngularThresholdDb = 2.0;

    std::vector<std::pair<double, double>> globalRingBands;
    // Legacy MyData range used by the v1 batch API.
    double myDataFrequencyMin = 8.0;
    double myDataFrequencyMax = 22.0;
    double myDataStrength = 1.10;
    double globalRingStrength = 1.12;
    double ringAxisymmetricRatioThreshold = 0.22;
    bool optimizeRingCenter = true;
    double ringCenterSearchFraction = 0.015;
    int ringPasses = 3;
    double ringResidualPassStrength = 0.75;

    bool preserveLowOrderFigure = true;
    int radialPsdSize = 512;
};

struct BandDetectionResult {
    std::vector<std::pair<double, double>> bands;
    std::vector<double> peakExcessDb;
    double strongestExcessDb = 0.0;
    double frequencyMin = 0.0;
    double frequencyMax = 0.0;
    double binWidth = 2.0;
};

struct ArtifactAnalysisResult {
    std::vector<std::pair<double, double>> localPeriodicBands;
    std::vector<std::pair<double, double>> globalRingBands;
    double localConfidenceDb = 0.0;
    double axisymmetricRatio = 0.0;
    double referenceAxisymmetricRatio = 0.0;
    double ringCenterX = 0.0;
    double ringCenterY = 0.0;
    double ringCenterOffsetPixels = 0.0;
    bool usedReference = false;
    std::string summary;
};

struct ProcessingRequest {
    std::string referencePath; // Optional. Empty means self-referenced analysis.
    std::string targetPath;
    std::string outputPath;
    ProcessingParameters parameters;
    bool enableLocalPeriodicFilter = true;
    bool enableGlobalRingFilter = true;
    bool autoDetectMissingBands = true;
};

struct ProcessingResult {
    double narrowBandThresholdDb = 0.0;
    bool thresholdFromReference = false;
    ArtifactAnalysisResult analysis;
    DataSetResult data;
};

// Legacy batch structures are retained so older command-line integrations keep compiling.
struct BatchRequest {
    std::string referencePath;
    std::string data1003Path;
    std::string myDataPath;
    std::string output1003Path;
    std::string outputMyDataPath;
    ProcessingParameters parameters;
};

struct BatchResult {
    double referenceThresholdDb = 0.0;
    DataSetResult data1003;
    DataSetResult myData;
};

using ProgressCallback = std::function<void(int, const std::string&)>;
using LogCallback = std::function<void(const std::string&)>;
using CancelCallback = std::function<bool()>;

class CancelledError final : public std::runtime_error {
public:
    CancelledError() : std::runtime_error("processing cancelled") {}
};

ZygoGrid readZygoXYZ(const std::string& fileName);

DataSetResult buildPreviewDataSet(
    const std::string& targetPath,
    int radialPsdSize = 512,
    ProgressCallback progress = {},
    LogCallback log = {},
    CancelCallback cancelled = {});

void writeZygoXYZ(const std::string& fileName,
                  const ZygoGrid& grid,
                  const std::vector<double>& z);

BandDetectionResult detect1003FrequencyBands(
    const std::string& referencePath,
    const std::string& targetPath,
    const ProcessingParameters& parameters,
    ProgressCallback progress = {},
    LogCallback log = {},
    CancelCallback cancelled = {});

ArtifactAnalysisResult analyzeArtifacts(
    const std::string& referencePath,
    const std::string& targetPath,
    const ProcessingParameters& parameters,
    ProgressCallback progress = {},
    LogCallback log = {},
    CancelCallback cancelled = {});

ProcessingResult processSingle(
    const ProcessingRequest& request,
    ProgressCallback progress = {},
    LogCallback log = {},
    CancelCallback cancelled = {});

BatchResult processBatch(const BatchRequest& request,
                         ProgressCallback progress = {},
                         LogCallback log = {},
                         CancelCallback cancelled = {});

} // namespace interferometer
