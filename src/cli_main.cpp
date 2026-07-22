#include "filter_core.h"

#include <iostream>
#include <string>

namespace {

std::string optionalReference(const char* text) {
    const std::string value(text ? text : "");
    return value == "-" ? std::string() : value;
}

void printBands(const char* label,
                const std::vector<std::pair<double, double>>& bands) {
    std::cout << label;
    if (bands.empty()) {
        std::cout << " none\n";
        return;
    }
    for (std::size_t i = 0; i < bands.size(); ++i) {
        if (i) std::cout << "; ";
        std::cout << bands[i].first << '-' << bands[i].second;
    }
    std::cout << " cycles/aperture\n";
}

} // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 4 && std::string(argv[1]) == "--analyze") {
            interferometer::ProcessingParameters parameters;
            const auto result = interferometer::analyzeArtifacts(
                optionalReference(argv[2]),
                argv[3],
                parameters,
                [](int value, const std::string& text) {
                    std::cout << '[' << value << "%] " << text << '\n';
                },
                [](const std::string& text) {
                    std::cout << text << '\n';
                });
            printBands("Local periodic/local-ring bands: ", result.localPeriodicBands);
            printBands("Global concentric-ring bands: ", result.globalRingBands);
            std::cout << "Axisymmetric ratio: " << result.axisymmetricRatio << '\n';
            std::cout << result.summary << '\n';
            return 0;
        }

        if (argc == 5 && std::string(argv[1]) == "--process") {
            interferometer::ProcessingRequest request;
            request.referencePath = optionalReference(argv[2]);
            request.targetPath = argv[3];
            request.outputPath = argv[4];
            const auto result = interferometer::processSingle(
                request,
                [](int value, const std::string& text) {
                    std::cout << '[' << value << "%] " << text << '\n';
                },
                [](const std::string& text) {
                    std::cout << text << '\n';
                });
            printBands("Local periodic/local-ring bands: ", result.analysis.localPeriodicBands);
            printBands("Global concentric-ring bands: ", result.analysis.globalRingBands);
            std::cout << "Narrow-band threshold: " << result.narrowBandThresholdDb << " dB\n";
            return 0;
        }

        std::cerr
            << "Usage:\n"
            << "  " << argv[0] << " --analyze reference.xyz target.xyz\n"
            << "  " << argv[0] << " --analyze - target.xyz\n"
            << "  " << argv[0] << " --process reference.xyz target.xyz output.xyz\n"
            << "  " << argv[0] << " --process - target.xyz output.xyz\n";
        return 2;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}
