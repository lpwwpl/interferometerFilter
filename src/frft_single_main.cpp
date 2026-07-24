#include "filter_core.h"
#include <chrono>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: " << argv[0] << " on|off target.xyz output.xyz\n";
        return 2;
    }
    try {
        const bool enabled = std::string(argv[1]) == "on";
        interferometer::ProcessingParameters parameters;
        parameters.enableLocalFrftAssist = enabled;
        parameters.enableLocalSpotRepair = false;
        auto analysis = interferometer::analyzeArtifacts({}, argv[2], parameters, {},
            [](const std::string& text) { std::cout << text << '\n'; });
        parameters.localPeriodicBands = analysis.localPeriodicBands;
        parameters.globalRingBands = analysis.globalRingBands;
        interferometer::ProcessingRequest request;
        request.targetPath = argv[2];
        request.outputPath = argv[3];
        request.parameters = parameters;
        request.enableLocalPeriodicFilter = true;
        request.enableGlobalRingFilter = true;
        request.autoDetectMissingBands = false;
        auto begin = std::chrono::steady_clock::now();
        auto result = interferometer::processSingle(request, {},
            [](const std::string& text) { std::cout << text << '\n'; });
        auto end = std::chrono::steady_clock::now();
        std::cout << "BEFORE_RMS=" << result.data.before.rms << '\n';
        std::cout << "BEFORE_PV=" << result.data.before.pv << '\n';
        std::cout << "AFTER_RMS=" << result.data.after.rms << '\n';
        std::cout << "AFTER_PV=" << result.data.after.pv << '\n';
        std::cout << "ELAPSED=" << std::chrono::duration<double>(end-begin).count() << '\n';
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
