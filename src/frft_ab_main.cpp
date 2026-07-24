#include "filter_core.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

struct DifferenceMetrics {
    double rms = 0.0;
    double pv = 0.0;
    double maxAbs = 0.0;
    std::size_t count = 0;
    std::size_t above1e5 = 0;
    std::size_t above5e5 = 0;
    std::size_t above1e4 = 0;
};

DifferenceMetrics differenceMetrics(const interferometer::ZygoGrid& grid,
                                    const std::vector<double>& a,
                                    const std::vector<double>& b) {
    DifferenceMetrics metrics;
    double sum2 = 0.0;
    double minimum = 0.0;
    double maximum = 0.0;
    bool initialized = false;
    const std::size_t n = std::min({grid.valid.size(), a.size(), b.size()});
    for (std::size_t i = 0; i < n; ++i) {
        if (!grid.valid[i] || !std::isfinite(a[i]) || !std::isfinite(b[i])) continue;
        const double value = a[i] - b[i];
        if (!initialized) {
            minimum = maximum = value;
            initialized = true;
        } else {
            minimum = std::min(minimum, value);
            maximum = std::max(maximum, value);
        }
        const double absolute = std::abs(value);
        metrics.maxAbs = std::max(metrics.maxAbs, absolute);
        sum2 += value * value;
        ++metrics.count;
        if (absolute > 1.0e-5) ++metrics.above1e5;
        if (absolute > 5.0e-5) ++metrics.above5e5;
        if (absolute > 1.0e-4) ++metrics.above1e4;
    }
    if (metrics.count > 0) {
        metrics.rms = std::sqrt(sum2 / static_cast<double>(metrics.count));
        metrics.pv = maximum - minimum;
    }
    return metrics;
}

std::string bandText(const std::vector<std::pair<double, double>>& bands) {
    if (bands.empty()) return "none";
    std::ostringstream stream;
    for (std::size_t i = 0; i < bands.size(); ++i) {
        if (i) stream << "; ";
        stream << bands[i].first << '-' << bands[i].second;
    }
    return stream.str();
}

void writeProfileCsv(const std::filesystem::path& path,
                     const interferometer::DataSetResult& off,
                     const interferometer::DataSetResult& on) {
    std::ofstream output(path);
    output << "x,before,frft_off,frft_on\n";
    const std::size_t n = std::min({off.centerProfileBefore.size(),
                                    off.centerProfileAfter.size(),
                                    on.centerProfileAfter.size()});
    output << std::setprecision(15);
    for (std::size_t i = 0; i < n; ++i) {
        output << off.centerProfileBefore[i].first << ','
               << off.centerProfileBefore[i].second << ','
               << off.centerProfileAfter[i].second << ','
               << on.centerProfileAfter[i].second << '\n';
    }
}

void writePsdCsv(const std::filesystem::path& path,
                 const interferometer::DataSetResult& off,
                 const interferometer::DataSetResult& on) {
    std::ofstream output(path);
    output << "frequency,before,frft_off,frft_on\n";
    const std::size_t n = std::min({off.radialPsdBefore.size(),
                                    off.radialPsdAfter.size(),
                                    on.radialPsdAfter.size()});
    output << std::setprecision(15);
    for (std::size_t i = 0; i < n; ++i) {
        output << off.radialPsdBefore[i].first << ','
               << off.radialPsdBefore[i].second << ','
               << off.radialPsdAfter[i].second << ','
               << on.radialPsdAfter[i].second << '\n';
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " target.xyz output_directory\n";
        return 2;
    }

    try {
        const std::string target = argv[1];
        const std::filesystem::path directory = argv[2];
        std::filesystem::create_directories(directory);

        interferometer::ProcessingParameters parameters;
        parameters.enableLocalSpotRepair = false;

        std::cout << "Analyzing common bands...\n";
        const auto analysis = interferometer::analyzeArtifacts(
            std::string(), target, parameters, {},
            [](const std::string& text) { std::cout << text << '\n'; });
        parameters.localPeriodicBands = analysis.localPeriodicBands;
        parameters.globalRingBands = analysis.globalRingBands;

        auto run = [&](bool enableFrft, const std::string& suffix,
                       std::vector<std::string>& logs, double& seconds) {
            interferometer::ProcessingRequest request;
            request.targetPath = target;
            request.outputPath = (directory / ("1002_" + suffix + ".xyz")).string();
            request.parameters = parameters;
            request.parameters.enableLocalFrftAssist = enableFrft;
            request.parameters.enableLocalSpotRepair = false;
            request.enableLocalPeriodicFilter = true;
            request.enableGlobalRingFilter = true;
            request.autoDetectMissingBands = false;

            const auto begin = std::chrono::steady_clock::now();
            auto result = interferometer::processSingle(
                request, {},
                [&](const std::string& text) {
                    logs.push_back(text);
                    std::cout << '[' << suffix << "] " << text << '\n';
                });
            const auto end = std::chrono::steady_clock::now();
            seconds = std::chrono::duration<double>(end - begin).count();
            return result;
        };

        std::vector<std::string> offLogs;
        std::vector<std::string> onLogs;
        double offSeconds = 0.0;
        double onSeconds = 0.0;
        auto off = run(false, "frft_off", offLogs, offSeconds);
        auto on = run(true, "frft_on", onLogs, onSeconds);

        const auto resultDifference = differenceMetrics(
            off.data.grid, off.data.residualAfter, on.data.residualAfter);
        const auto localDifference = differenceMetrics(
            off.data.grid, off.data.removedLocalPeriodic, on.data.removedLocalPeriodic);

        const double rmsImprovement = off.data.after.rms - on.data.after.rms;
        const double rmsImprovementPercent = off.data.after.rms > 0.0
            ? 100.0 * rmsImprovement / off.data.after.rms : 0.0;
        const double pvImprovement = off.data.after.pv - on.data.after.pv;
        const double pvImprovementPercent = off.data.after.pv > 0.0
            ? 100.0 * pvImprovement / off.data.after.pv : 0.0;
        const double runtimeIncreasePercent = offSeconds > 0.0
            ? 100.0 * (onSeconds - offSeconds) / offSeconds : 0.0;

        const auto summaryPath = directory / "frft_ab_summary.txt";
        std::ofstream summary(summaryPath);
        auto emit = [&](const std::string& text) {
            std::cout << text << '\n';
            summary << text << '\n';
        };
        summary << std::setprecision(12);
        std::cout << std::setprecision(12);

        emit("FrFT A/B comparison on identical 1002 bands and parameters");
        emit("Local bands: " + bandText(analysis.localPeriodicBands));
        emit("Global ring bands: " + bandText(analysis.globalRingBands));
        emit("Axisymmetric ratio: " + std::to_string(analysis.axisymmetricRatio));
        emit("");

        auto metricLine = [&](const char* label, double offValue, double onValue) {
            std::ostringstream stream;
            stream << std::setprecision(12) << label << ": off=" << offValue
                   << ", on=" << onValue << ", delta=" << (onValue - offValue);
            emit(stream.str());
        };
        metricLine("Residual RMS", off.data.after.rms, on.data.after.rms);
        metricLine("Residual PV", off.data.after.pv, on.data.after.pv);
        metricLine("Local removed RMS", off.data.before.rms == 0.0 ? 0.0 :
                   differenceMetrics(off.data.grid,
                                     std::vector<double>(off.data.removedLocalPeriodic.size(), 0.0),
                                     off.data.removedLocalPeriodic).rms,
                   differenceMetrics(on.data.grid,
                                     std::vector<double>(on.data.removedLocalPeriodic.size(), 0.0),
                                     on.data.removedLocalPeriodic).rms);

        {
            std::ostringstream stream;
            stream << std::setprecision(8)
                   << "FrFT incremental RMS reduction: " << rmsImprovement
                   << " (" << rmsImprovementPercent << "%)";
            emit(stream.str());
        }
        {
            std::ostringstream stream;
            stream << std::setprecision(8)
                   << "FrFT incremental PV reduction: " << pvImprovement
                   << " (" << pvImprovementPercent << "%)";
            emit(stream.str());
        }
        {
            std::ostringstream stream;
            stream << std::setprecision(8)
                   << "Output difference RMS/PV/maxAbs: "
                   << resultDifference.rms << " / " << resultDifference.pv
                   << " / " << resultDifference.maxAbs;
            emit(stream.str());
        }
        {
            std::ostringstream stream;
            stream << "Pixels changed above 1e-5 / 5e-5 / 1e-4: "
                   << resultDifference.above1e5 << " / "
                   << resultDifference.above5e5 << " / "
                   << resultDifference.above1e4 << " of "
                   << resultDifference.count;
            emit(stream.str());
        }
        {
            std::ostringstream stream;
            stream << std::setprecision(8)
                   << "Local removed-component difference RMS/PV: "
                   << localDifference.rms << " / " << localDifference.pv;
            emit(stream.str());
        }
        {
            std::ostringstream stream;
            stream << std::setprecision(6)
                   << "Runtime seconds off/on/increase: " << offSeconds << " / "
                   << onSeconds << " / " << runtimeIncreasePercent << "%";
            emit(stream.str());
        }

        summary << "\nFrFT-on log lines:\n";
        for (const auto& line : onLogs) summary << line << '\n';

        writeProfileCsv(directory / "frft_ab_center_profile.csv", off.data, on.data);
        writePsdCsv(directory / "frft_ab_radial_psd.csv", off.data, on.data);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}
