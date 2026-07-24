#include "filter_core.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <numeric>
#include <queue>
#include <sstream>

namespace interferometer {
namespace {

using Complex = std::complex<double>;
constexpr double PI = 3.1415926535897932384626433832795;

struct Detrended {
    std::vector<double> residual;
    std::vector<double> trend;
};

inline int indexOf(int x, int y, int width) { return y * width + x; }

void checkCancelled(const CancelCallback& cancelled) {
    if (cancelled && cancelled()) throw CancelledError();
}

void emitProgress(const ProgressCallback& progress, int value, const std::string& text) {
    if (progress) progress(value, text);
}

void emitLog(const LogCallback& log, const std::string& text) {
    if (log) log(text);
}

std::vector<std::string> split(const std::string& text) {
    std::istringstream stream(text);
    std::vector<std::string> values;
    std::string token;
    while (stream >> token) values.push_back(token);
    return values;
}


// Convert a plausible Zygo lateral sample spacing to millimetres/pixel.
// Common Format-1 exports store this value in metres (for example 0.000151916),
// while some third-party exporters store millimetres directly. Large integer-like
// values are usually timestamps or serial numbers and must never be used as pitch.
bool pitchToMillimetres(double rawPitch, double& millimetres) {
    if (!std::isfinite(rawPitch) || rawPitch <= 0.0) return false;

    // Metres/pixel: 0.1 micrometre through 10 millimetres.
    if (rawPitch >= 1e-7 && rawPitch < 1e-2) {
        millimetres = rawPitch * 1000.0;
        return std::isfinite(millimetres) && millimetres > 0.0;
    }

    // Millimetres/pixel: accept a deliberately broad but physically plausible range.
    if (rawPitch >= 1e-2 && rawPitch <= 100.0) {
        millimetres = rawPitch;
        return true;
    }

    return false;
}

double median(std::vector<double> values) {
    if (values.empty()) return 0.0;
    const std::size_t mid = values.size() / 2;
    std::nth_element(values.begin(), values.begin() + static_cast<std::ptrdiff_t>(mid), values.end());
    double result = values[mid];
    if (values.size() % 2 == 0) {
        std::nth_element(values.begin(), values.begin() + static_cast<std::ptrdiff_t>(mid - 1), values.end());
        result = 0.5 * (result + values[mid - 1]);
    }
    return result;
}

std::array<double, 6> solve6(double matrix[6][6], double rhs[6]) {
    for (int column = 0; column < 6; ++column) {
        int pivot = column;
        for (int row = column + 1; row < 6; ++row) {
            if (std::abs(matrix[row][column]) > std::abs(matrix[pivot][column])) pivot = row;
        }
        if (std::abs(matrix[pivot][column]) < 1e-30) {
            throw std::runtime_error("quadratic fit is singular");
        }
        if (pivot != column) {
            for (int c = column; c < 6; ++c) std::swap(matrix[column][c], matrix[pivot][c]);
            std::swap(rhs[column], rhs[pivot]);
        }
        const double divisor = matrix[column][column];
        for (int c = column; c < 6; ++c) matrix[column][c] /= divisor;
        rhs[column] /= divisor;
        for (int row = 0; row < 6; ++row) {
            if (row == column) continue;
            const double factor = matrix[row][column];
            for (int c = column; c < 6; ++c) matrix[row][c] -= factor * matrix[column][c];
            rhs[row] -= factor * rhs[column];
        }
    }
    std::array<double, 6> solution{};
    for (int i = 0; i < 6; ++i) solution[i] = rhs[i];
    return solution;
}

Detrended removeQuadratic(const ZygoGrid& grid, const CancelCallback& cancelled) {
    const std::size_t count = grid.z.size();
    std::vector<double> weights(count, 0.0);
    std::vector<double> residual(count, 0.0);
    std::vector<double> trend(count, 0.0);
    for (std::size_t k = 0; k < count; ++k) {
        if (grid.valid[k]) weights[k] = 1.0;
    }

    std::array<double, 6> coefficients{};
    for (int iteration = 0; iteration < 3; ++iteration) {
        checkCancelled(cancelled);
        double matrix[6][6]{};
        double rhs[6]{};
        for (int y = 0; y < grid.height; ++y) {
            const double yn = 2.0 * y / std::max(1, grid.height - 1) - 1.0;
            for (int x = 0; x < grid.width; ++x) {
                const int k = indexOf(x, y, grid.width);
                if (!grid.valid[k]) continue;
                const double xn = 2.0 * x / std::max(1, grid.width - 1) - 1.0;
                const double basis[6] = {1.0, xn, yn, xn * xn, xn * yn, yn * yn};
                const double weight = weights[k];
                for (int i = 0; i < 6; ++i) {
                    rhs[i] += weight * basis[i] * grid.z[k];
                    for (int j = 0; j < 6; ++j) matrix[i][j] += weight * basis[i] * basis[j];
                }
            }
        }
        coefficients = solve6(matrix, rhs);

        std::vector<double> absoluteResidual;
        absoluteResidual.reserve(count);
        for (int y = 0; y < grid.height; ++y) {
            const double yn = 2.0 * y / std::max(1, grid.height - 1) - 1.0;
            for (int x = 0; x < grid.width; ++x) {
                const int k = indexOf(x, y, grid.width);
                if (!grid.valid[k]) continue;
                const double xn = 2.0 * x / std::max(1, grid.width - 1) - 1.0;
                const double basis[6] = {1.0, xn, yn, xn * xn, xn * yn, yn * yn};
                double fitted = 0.0;
                for (int i = 0; i < 6; ++i) fitted += coefficients[i] * basis[i];
                residual[k] = grid.z[k] - fitted;
                absoluteResidual.push_back(std::abs(residual[k]));
            }
        }
        const double robustSigma = 1.4826 * median(std::move(absoluteResidual)) + 1e-30;
        const double huberLimit = 3.0 * robustSigma;
        for (std::size_t k = 0; k < count; ++k) {
            if (!grid.valid[k]) continue;
            weights[k] = std::abs(residual[k]) <= huberLimit
                ? 1.0
                : huberLimit / std::abs(residual[k]);
        }
    }

    for (int y = 0; y < grid.height; ++y) {
        const double yn = 2.0 * y / std::max(1, grid.height - 1) - 1.0;
        for (int x = 0; x < grid.width; ++x) {
            const int k = indexOf(x, y, grid.width);
            const double xn = 2.0 * x / std::max(1, grid.width - 1) - 1.0;
            const double basis[6] = {1.0, xn, yn, xn * xn, xn * yn, yn * yn};
            double fitted = 0.0;
            for (int i = 0; i < 6; ++i) fitted += coefficients[i] * basis[i];
            trend[k] = fitted;
            residual[k] = grid.valid[k] ? grid.z[k] - fitted : 0.0;
        }
    }
    return {std::move(residual), std::move(trend)};
}

std::vector<double> nearestFill(const std::vector<double>& input,
                                const std::vector<std::uint8_t>& valid,
                                int width,
                                int height) {
    std::vector<double> output = input;
    std::vector<std::uint8_t> seen = valid;
    std::queue<int> queue;
    for (int k = 0; k < width * height; ++k) {
        if (seen[k]) queue.push(k);
    }
    const int dx[4] = {1, -1, 0, 0};
    const int dy[4] = {0, 0, 1, -1};
    while (!queue.empty()) {
        const int k = queue.front();
        queue.pop();
        const int x = k % width;
        const int y = k / width;
        for (int direction = 0; direction < 4; ++direction) {
            const int xx = x + dx[direction];
            const int yy = y + dy[direction];
            if (xx < 0 || xx >= width || yy < 0 || yy >= height) continue;
            const int next = indexOf(xx, yy, width);
            if (seen[next]) continue;
            seen[next] = 1;
            output[next] = output[k];
            queue.push(next);
        }
    }
    return output;
}

void fft1(std::vector<Complex>& values, bool inverse) {
    const int n = static_cast<int>(values.size());
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(values[i], values[j]);
    }
    for (int length = 2; length <= n; length <<= 1) {
        const double angle = 2.0 * PI / length * (inverse ? 1.0 : -1.0);
        const Complex step(std::cos(angle), std::sin(angle));
        for (int start = 0; start < n; start += length) {
            Complex factor(1.0, 0.0);
            for (int offset = 0; offset < length / 2; ++offset) {
                const Complex a = values[start + offset];
                const Complex b = values[start + offset + length / 2] * factor;
                values[start + offset] = a + b;
                values[start + offset + length / 2] = a - b;
                factor *= step;
            }
        }
    }
    if (inverse) {
        for (Complex& value : values) value /= n;
    }
}

void fft2(std::vector<Complex>& values, int size, bool inverse) {
    std::vector<Complex> temporary(size);
    for (int y = 0; y < size; ++y) {
        for (int x = 0; x < size; ++x) temporary[x] = values[indexOf(x, y, size)];
        fft1(temporary, inverse);
        for (int x = 0; x < size; ++x) values[indexOf(x, y, size)] = temporary[x];
    }
    for (int x = 0; x < size; ++x) {
        for (int y = 0; y < size; ++y) temporary[y] = values[indexOf(x, y, size)];
        fft1(temporary, inverse);
        for (int y = 0; y < size; ++y) values[indexOf(x, y, size)] = temporary[y];
    }
}

int wrap(int value, int size) {
    value %= size;
    if (value < 0) value += size;
    return value;
}

std::vector<double> gaussianKernel(double sigma) {
    const int radius = std::max(1, static_cast<int>(std::ceil(3.0 * sigma)));
    std::vector<double> kernel(2 * radius + 1);
    double sum = 0.0;
    for (int i = -radius; i <= radius; ++i) {
        kernel[i + radius] = std::exp(-0.5 * i * i / (sigma * sigma));
        sum += kernel[i + radius];
    }
    for (double& value : kernel) value /= sum;
    return kernel;
}

std::vector<double> gaussianBlurPeriodic(const std::vector<double>& input,
                                         int size,
                                         double sigma) {
    const std::vector<double> kernel = gaussianKernel(sigma);
    const int radius = static_cast<int>(kernel.size() / 2);
    std::vector<double> temporary(input.size(), 0.0);
    std::vector<double> output(input.size(), 0.0);
    for (int y = 0; y < size; ++y) {
        for (int x = 0; x < size; ++x) {
            for (int offset = -radius; offset <= radius; ++offset) {
                temporary[indexOf(x, y, size)] +=
                    kernel[offset + radius] * input[indexOf(wrap(x + offset, size), y, size)];
            }
        }
    }
    for (int y = 0; y < size; ++y) {
        for (int x = 0; x < size; ++x) {
            for (int offset = -radius; offset <= radius; ++offset) {
                output[indexOf(x, y, size)] +=
                    kernel[offset + radius] * temporary[indexOf(x, wrap(y + offset, size), size)];
            }
        }
    }
    return output;
}

double smoothstep(double value) {
    value = std::clamp(value, 0.0, 1.0);
    return value * value * (3.0 - 2.0 * value);
}

double bandWeight(double frequency,
                  const std::vector<std::pair<double, double>>& bands,
                  double transition = 4.0) {
    double weight = 0.0;
    for (const auto& band : bands) {
        const double low = smoothstep((frequency - (band.first - transition)) / transition);
        const double high = smoothstep(((band.second + transition) - frequency) / transition);
        weight = std::max(weight, low * high);
    }
    return weight;
}

void localPlane(const std::vector<double>& patch,
                const std::vector<std::uint8_t>& mask,
                int size,
                double& offset,
                double& slopeX,
                double& slopeY) {
    double matrix[3][3]{};
    double rhs[3]{};
    for (int y = 0; y < size; ++y) {
        for (int x = 0; x < size; ++x) {
            const int k = indexOf(x, y, size);
            if (!mask[k]) continue;
            const double basis[3] = {1.0, static_cast<double>(x), static_cast<double>(y)};
            for (int i = 0; i < 3; ++i) {
                rhs[i] += basis[i] * patch[k];
                for (int j = 0; j < 3; ++j) matrix[i][j] += basis[i] * basis[j];
            }
        }
    }
    for (int column = 0; column < 3; ++column) {
        int pivot = column;
        for (int row = column + 1; row < 3; ++row) {
            if (std::abs(matrix[row][column]) > std::abs(matrix[pivot][column])) pivot = row;
        }
        if (pivot != column) {
            for (int c = column; c < 3; ++c) std::swap(matrix[column][c], matrix[pivot][c]);
            std::swap(rhs[column], rhs[pivot]);
        }
        const double divisor = matrix[column][column] + 1e-30;
        for (int c = column; c < 3; ++c) matrix[column][c] /= divisor;
        rhs[column] /= divisor;
        for (int row = 0; row < 3; ++row) {
            if (row == column) continue;
            const double factor = matrix[row][column];
            for (int c = column; c < 3; ++c) matrix[row][c] -= factor * matrix[column][c];
            rhs[row] -= factor * rhs[column];
        }
    }
    offset = rhs[0];
    slopeX = rhs[1];
    slopeY = rhs[2];
}

std::vector<double> collectReferencePeakScores(const ZygoGrid& grid,
                                               const std::vector<double>& residual,
                                               int patchSize,
                                               int stride,
                                               double frequencyMin,
                                               double frequencyMax,
                                               const std::vector<std::pair<double, double>>& excludedBands,
                                               const CancelCallback& cancelled) {
    const std::vector<double> filled = nearestFill(residual, grid.valid, grid.width, grid.height);
    std::vector<double> window(patchSize);
    for (int i = 0; i < patchSize; ++i) {
        window[i] = 0.5 - 0.5 * std::cos(2.0 * PI * i / (patchSize - 1));
    }
    std::vector<double> scores;
    int patchCounter = 0;
    for (int y0 = 0; y0 + patchSize <= grid.height; y0 += stride) {
        for (int x0 = 0; x0 + patchSize <= grid.width; x0 += stride) {
            if ((patchCounter++ & 7) == 0) checkCancelled(cancelled);
            std::vector<double> local(static_cast<std::size_t>(patchSize) * patchSize);
            std::vector<std::uint8_t> mask(local.size());
            int validCount = 0;
            for (int y = 0; y < patchSize; ++y) {
                for (int x = 0; x < patchSize; ++x) {
                    const int k = indexOf(x, y, patchSize);
                    local[k] = filled[indexOf(x0 + x, y0 + y, grid.width)];
                    mask[k] = grid.valid[indexOf(x0 + x, y0 + y, grid.width)];
                    validCount += mask[k];
                }
            }
            if (validCount < static_cast<int>(0.55 * local.size())) continue;

            double offset = 0.0;
            double slopeX = 0.0;
            double slopeY = 0.0;
            localPlane(local, mask, patchSize, offset, slopeX, slopeY);
            std::vector<Complex> spectrum(local.size());
            for (int y = 0; y < patchSize; ++y) {
                for (int x = 0; x < patchSize; ++x) {
                    spectrum[indexOf(x, y, patchSize)] =
                        (local[indexOf(x, y, patchSize)] - (offset + slopeX * x + slopeY * y))
                        * window[x] * window[y];
                }
            }
            fft2(spectrum, patchSize, false);
            std::vector<double> power(spectrum.size());
            for (std::size_t k = 0; k < spectrum.size(); ++k) power[k] = std::norm(spectrum[k]) + 1e-300;
            const std::vector<double> peak = gaussianBlurPeriodic(power, patchSize, 1.0);
            const std::vector<double> background = gaussianBlurPeriodic(power, patchSize, 4.0);
            const double apertureSamples = std::min(grid.width, grid.height);
            for (int y = 0; y < patchSize; ++y) {
                for (int x = 0; x < patchSize; ++x) {
                    const int kx = x <= patchSize / 2 ? x : x - patchSize;
                    const int ky = y <= patchSize / 2 ? y : y - patchSize;
                    const double frequency = std::hypot(static_cast<double>(kx), static_cast<double>(ky))
                        * apertureSamples / patchSize;
                    if (frequency >= frequencyMin && frequency <= frequencyMax
                        && bandWeight(frequency, excludedBands, 3.0) <= 0.0) {
                        scores.push_back(10.0 * std::log10(
                            peak[indexOf(x, y, patchSize)] /
                            (background[indexOf(x, y, patchSize)] + 1e-300)));
                    }
                }
            }
        }
    }
    return scores;
}

std::vector<std::vector<double>> collectBandPatchMaxima(
    const ZygoGrid& grid,
    const std::vector<double>& residual,
    int patchSize,
    int stride,
    double frequencyMin,
    double frequencyMax,
    double binWidth,
    int progressBegin,
    int progressEnd,
    const std::string& progressText,
    const ProgressCallback& progress,
    const CancelCallback& cancelled) {
    if (patchSize <= 0 || (patchSize & (patchSize - 1)) != 0) {
        throw std::runtime_error("band-detection patch size must be a positive power of two");
    }
    if (stride <= 0 || stride > patchSize) {
        throw std::runtime_error("band-detection stride must be in the range 1..patch size");
    }
    if (!(frequencyMax > frequencyMin && binWidth > 0.0)) {
        throw std::runtime_error("band-detection frequency range is invalid");
    }

    const int binCount = std::max(1, static_cast<int>(std::ceil(
        (frequencyMax - frequencyMin) / binWidth)));
    std::vector<std::vector<double>> values(static_cast<std::size_t>(binCount));
    const std::vector<double> filled = nearestFill(residual, grid.valid, grid.width, grid.height);
    std::vector<double> window(patchSize);
    for (int i = 0; i < patchSize; ++i) {
        window[i] = 0.5 - 0.5 * std::cos(2.0 * PI * i / (patchSize - 1));
    }

    const int countX = grid.width >= patchSize
        ? 1 + (grid.width - patchSize) / stride
        : 0;
    const int countY = grid.height >= patchSize
        ? 1 + (grid.height - patchSize) / stride
        : 0;
    const int totalPatches = std::max(1, countX * countY);
    int completed = 0;
    int accepted = 0;
    const double apertureSamples = std::min(grid.width, grid.height);

    for (int y0 = 0; y0 + patchSize <= grid.height; y0 += stride) {
        for (int x0 = 0; x0 + patchSize <= grid.width; x0 += stride) {
            checkCancelled(cancelled);
            ++completed;
            std::vector<double> local(static_cast<std::size_t>(patchSize) * patchSize);
            std::vector<std::uint8_t> mask(local.size());
            int validCount = 0;
            for (int y = 0; y < patchSize; ++y) {
                for (int x = 0; x < patchSize; ++x) {
                    const int localIndex = indexOf(x, y, patchSize);
                    const int sourceIndex = indexOf(x0 + x, y0 + y, grid.width);
                    local[localIndex] = filled[sourceIndex];
                    mask[localIndex] = grid.valid[sourceIndex];
                    validCount += mask[localIndex];
                }
            }
            if (validCount >= static_cast<int>(0.55 * local.size())) {
                ++accepted;
                double offset = 0.0;
                double slopeX = 0.0;
                double slopeY = 0.0;
                localPlane(local, mask, patchSize, offset, slopeX, slopeY);
                std::vector<Complex> spectrum(local.size());
                for (int y = 0; y < patchSize; ++y) {
                    for (int x = 0; x < patchSize; ++x) {
                        spectrum[indexOf(x, y, patchSize)] =
                            (local[indexOf(x, y, patchSize)] - (offset + slopeX * x + slopeY * y))
                            * window[x] * window[y];
                    }
                }
                fft2(spectrum, patchSize, false);
                std::vector<double> power(spectrum.size());
                for (std::size_t k = 0; k < spectrum.size(); ++k) {
                    power[k] = std::norm(spectrum[k]) + 1e-300;
                }
                const std::vector<double> peak = gaussianBlurPeriodic(power, patchSize, 1.0);
                const std::vector<double> background = gaussianBlurPeriodic(power, patchSize, 4.0);
                std::vector<double> patchMaximum(static_cast<std::size_t>(binCount),
                                                  -std::numeric_limits<double>::infinity());
                for (int y = 0; y < patchSize; ++y) {
                    for (int x = 0; x < patchSize; ++x) {
                        const int kx = x <= patchSize / 2 ? x : x - patchSize;
                        const int ky = y <= patchSize / 2 ? y : y - patchSize;
                        const double frequency = std::hypot(static_cast<double>(kx),
                                                            static_cast<double>(ky))
                            * apertureSamples / patchSize;
                        if (frequency < frequencyMin || frequency >= frequencyMax) continue;
                        const int bin = static_cast<int>((frequency - frequencyMin) / binWidth);
                        if (bin < 0 || bin >= binCount) continue;
                        const int k = indexOf(x, y, patchSize);
                        const double score = 10.0 * std::log10(
                            peak[k] / (background[k] + 1e-300));
                        patchMaximum[static_cast<std::size_t>(bin)] = std::max(
                            patchMaximum[static_cast<std::size_t>(bin)], score);
                    }
                }
                for (int bin = 0; bin < binCount; ++bin) {
                    const double value = patchMaximum[static_cast<std::size_t>(bin)];
                    if (std::isfinite(value)) values[static_cast<std::size_t>(bin)].push_back(value);
                }
            }

            if ((completed & 3) == 0 || completed == totalPatches) {
                const int value = progressBegin + static_cast<int>(
                    (progressEnd - progressBegin) * completed / static_cast<double>(totalPatches));
                emitProgress(progress, value, progressText);
            }
        }
    }
    if (accepted == 0) throw std::runtime_error("no valid patches were found for automatic band detection");
    return values;
}

double quantileValue(std::vector<double> values, double quantile) {
    if (values.empty()) return std::numeric_limits<double>::quiet_NaN();
    const double q = std::clamp(quantile, 0.0, 1.0);
    const std::size_t index = static_cast<std::size_t>(q * (values.size() - 1));
    std::nth_element(values.begin(),
                     values.begin() + static_cast<std::ptrdiff_t>(index),
                     values.end());
    return values[index];
}

std::vector<double> makeQuantileCurve(const std::vector<std::vector<double>>& values,
                                      double quantile) {
    std::vector<double> curve(values.size(), std::numeric_limits<double>::quiet_NaN());
    for (std::size_t i = 0; i < values.size(); ++i) {
        curve[i] = quantileValue(values[i], quantile);
    }

    // FFT frequency samples do not land in every narrow radial bin. Fill such
    // gaps by linear interpolation so reference and target curves are comparable.
    int first = -1;
    for (int i = 0; i < static_cast<int>(curve.size()); ++i) {
        if (std::isfinite(curve[static_cast<std::size_t>(i)])) {
            first = i;
            break;
        }
    }
    if (first < 0) return curve;
    for (int i = 0; i < first; ++i) curve[static_cast<std::size_t>(i)] = curve[static_cast<std::size_t>(first)];
    int previous = first;
    for (int i = first + 1; i < static_cast<int>(curve.size()); ++i) {
        if (!std::isfinite(curve[static_cast<std::size_t>(i)])) continue;
        const double left = curve[static_cast<std::size_t>(previous)];
        const double right = curve[static_cast<std::size_t>(i)];
        for (int j = previous + 1; j < i; ++j) {
            const double t = (j - previous) / static_cast<double>(i - previous);
            curve[static_cast<std::size_t>(j)] = left * (1.0 - t) + right * t;
        }
        previous = i;
    }
    for (int i = previous + 1; i < static_cast<int>(curve.size()); ++i) {
        curve[static_cast<std::size_t>(i)] = curve[static_cast<std::size_t>(previous)];
    }
    return curve;
}

std::vector<double> smoothCurve(const std::vector<double>& input) {
    if (input.empty()) return {};
    static const double kernel[] = {0.06136, 0.24477, 0.38774, 0.24477, 0.06136};
    std::vector<double> output(input.size(), 0.0);
    for (int i = 0; i < static_cast<int>(input.size()); ++i) {
        double sum = 0.0;
        double weight = 0.0;
        for (int offset = -2; offset <= 2; ++offset) {
            const int source = std::clamp(i + offset, 0, static_cast<int>(input.size()) - 1);
            const double value = input[static_cast<std::size_t>(source)];
            if (!std::isfinite(value)) continue;
            const double w = kernel[offset + 2];
            sum += w * value;
            weight += w;
        }
        output[static_cast<std::size_t>(i)] = weight > 0.0
            ? sum / weight
            : std::numeric_limits<double>::quiet_NaN();
    }
    return output;
}

int reflectIndex(int value, int size) {
    if (size <= 1) return 0;
    while (value < 0 || value >= size) {
        if (value < 0) value = -value - 1;
        if (value >= size) value = 2 * size - value - 1;
    }
    return value;
}

struct FrftAssistResult {
    bool detected = false;
    double bestAlpha = 1.0;
    double concentrationGainDb = 0.0;
    double frequencyLow = 0.0;
    double frequencyHigh = 0.0;
};

double bilinearPatchSample(const std::vector<double>& values,
                           int size,
                           double x,
                           double y) {
    x = std::clamp(x, 0.0, static_cast<double>(size - 1));
    y = std::clamp(y, 0.0, static_cast<double>(size - 1));
    const int x0 = static_cast<int>(std::floor(x));
    const int y0 = static_cast<int>(std::floor(y));
    const int x1 = std::min(x0 + 1, size - 1);
    const int y1 = std::min(y0 + 1, size - 1);
    const double tx = x - x0;
    const double ty = y - y0;
    const double a = values[indexOf(x0, y0, size)] * (1.0 - tx)
        + values[indexOf(x1, y0, size)] * tx;
    const double b = values[indexOf(x0, y1, size)] * (1.0 - tx)
        + values[indexOf(x1, y1, size)] * tx;
    return a * (1.0 - ty) + b * ty;
}

std::vector<double> directionalProfile(const std::vector<double>& detrendedPatch,
                                       int patchSize,
                                       double phaseDirection,
                                       int sampleCount,
                                       double& spanPixels) {
    sampleCount = std::clamp(sampleCount, 32, 128);
    // FrFT detection is intentionally inexpensive.  The profile covers most of
    // the patch while averaging several parallel lines along the fringe tangent.
    const double center = 0.5 * (patchSize - 1);
    const double halfSpan = 0.43 * (patchSize - 1);
    const double crossHalfSpan = 0.14 * patchSize;
    constexpr int crossSamples = 7;
    spanPixels = 2.0 * halfSpan;
    const double dx = std::cos(phaseDirection);
    const double dy = std::sin(phaseDirection);
    const double tx = -dy;
    const double ty = dx;

    std::vector<double> profile(static_cast<std::size_t>(sampleCount), 0.0);
    for (int i = 0; i < sampleCount; ++i) {
        const double unit = sampleCount > 1
            ? -1.0 + 2.0 * i / static_cast<double>(sampleCount - 1)
            : 0.0;
        const double along = unit * halfSpan;
        double sum = 0.0;
        for (int j = 0; j < crossSamples; ++j) {
            const double crossUnit = crossSamples > 1
                ? -1.0 + 2.0 * j / static_cast<double>(crossSamples - 1)
                : 0.0;
            const double across = crossUnit * crossHalfSpan;
            const double x = center + along * dx + across * tx;
            const double y = center + along * dy + across * ty;
            sum += bilinearPatchSample(detrendedPatch, patchSize, x, y);
        }
        profile[static_cast<std::size_t>(i)] = sum / crossSamples;
    }

    // Remove a residual line and apply a Hann window.  Unit RMS normalization
    // makes concentration values comparable between windows and FrFT orders.
    double sumX = 0.0;
    double sumY = 0.0;
    double sumXX = 0.0;
    double sumXY = 0.0;
    for (int i = 0; i < sampleCount; ++i) {
        const double x = i - 0.5 * (sampleCount - 1);
        sumX += x;
        sumY += profile[static_cast<std::size_t>(i)];
        sumXX += x * x;
        sumXY += x * profile[static_cast<std::size_t>(i)];
    }
    const double denominator = sampleCount * sumXX - sumX * sumX;
    const double slope = std::abs(denominator) > 1e-30
        ? (sampleCount * sumXY - sumX * sumY) / denominator
        : 0.0;
    const double intercept = (sumY - slope * sumX) / sampleCount;
    double energy = 0.0;
    for (int i = 0; i < sampleCount; ++i) {
        const double x = i - 0.5 * (sampleCount - 1);
        const double w = 0.5 - 0.5 * std::cos(2.0 * PI * i / (sampleCount - 1));
        double value = (profile[static_cast<std::size_t>(i)] - (intercept + slope * x)) * w;
        profile[static_cast<std::size_t>(i)] = value;
        energy += value * value;
    }
    const double scale = energy > 1e-30 ? std::sqrt(sampleCount / energy) : 0.0;
    for (double& value : profile) value *= scale;
    return profile;
}

std::vector<double> fractionalFourierPower(const std::vector<double>& profile,
                                           double alpha) {
    const int size = static_cast<int>(profile.size());
    std::vector<double> power(static_cast<std::size_t>(size), 0.0);
    const double phi = alpha * PI / 2.0;
    const double sine = std::sin(phi);
    if (std::abs(sine) < 1e-6) return power;
    const double cotangent = std::cos(phi) / sine;
    const double cosecant = 1.0 / sine;
    const double center = 0.5 * (size - 1);
    const double coordinateScale = std::sqrt(static_cast<double>(size));

    for (int k = 0; k < size; ++k) {
        const double u = (k - center) / coordinateScale;
        Complex sum(0.0, 0.0);
        for (int j = 0; j < size; ++j) {
            const double t = (j - center) / coordinateScale;
            const double phase = PI * ((t * t + u * u) * cotangent
                                        - 2.0 * t * u * cosecant);
            sum += profile[static_cast<std::size_t>(j)]
                * Complex(std::cos(phase), std::sin(phase));
        }
        power[static_cast<std::size_t>(k)] = std::norm(sum);
    }
    return power;
}

double fractionalConcentration(const std::vector<double>& power) {
    if (power.empty()) return 0.0;
    double total = std::accumulate(power.begin(), power.end(), 0.0) + 1e-300;
    std::array<double, 4> largest{};
    for (double value : power) {
        if (value <= largest[3]) continue;
        largest[3] = value;
        for (int i = 3; i > 0 && largest[i] > largest[i - 1]; --i) {
            std::swap(largest[i], largest[i - 1]);
        }
    }
    return std::accumulate(largest.begin(), largest.end(), 0.0) / total;
}

FrftAssistResult analyzeDirectionalChirp(
    const std::vector<double>& detrendedPatch,
    int patchSize,
    double phaseDirection,
    double apertureSamples,
    const std::pair<double, double>& band,
    int profileSamples,
    double alphaMin,
    double alphaMax,
    double alphaStep,
    double minimumGainDb,
    double maximumBandExpansion) {
    FrftAssistResult result;
    if (alphaStep <= 0.0 || alphaMax < alphaMin || maximumBandExpansion <= 0.0) {
        return result;
    }
    double spanPixels = 0.0;
    const std::vector<double> profile = directionalProfile(
        detrendedPatch, patchSize, phaseDirection, profileSamples, spanPixels);
    double profileEnergy = 0.0;
    for (double value : profile) profileEnergy += value * value;
    if (profileEnergy < 1e-8 || spanPixels <= 1.0) return result;

    const double fftConcentration = fractionalConcentration(
        fractionalFourierPower(profile, 1.0));
    double bestConcentration = fftConcentration;
    double bestAlpha = 1.0;
    for (double alpha = alphaMin; alpha <= alphaMax + 0.5 * alphaStep; alpha += alphaStep) {
        if (std::abs(alpha - 1.0) < 0.5 * alphaStep) continue;
        const double concentration = fractionalConcentration(
            fractionalFourierPower(profile, alpha));
        if (concentration > bestConcentration) {
            bestConcentration = concentration;
            bestAlpha = alpha;
        }
    }
    result.bestAlpha = bestAlpha;
    result.concentrationGainDb = 10.0 * std::log10(
        (bestConcentration + 1e-30) / (fftConcentration + 1e-30));
    if (std::abs(bestAlpha - 1.0) < std::max(0.03, 0.5 * alphaStep)
        || result.concentrationGainDb < minimumGainDb) {
        return result;
    }

    // FrFT decides whether this is a chirp.  The ordinary directional FFT then
    // provides a physically interpretable local support in cycles/aperture.
    std::vector<Complex> spectrum(profile.size());
    for (std::size_t i = 0; i < profile.size(); ++i) spectrum[i] = profile[i];
    fft1(spectrum, false);
    std::vector<double> inRangePower;
    double maximumPower = 0.0;
    const double allowedLow = std::max(0.0, band.first - maximumBandExpansion);
    const double allowedHigh = band.second + maximumBandExpansion;
    for (int k = 1; k <= static_cast<int>(profile.size()) / 2; ++k) {
        const double frequency = k * apertureSamples / spanPixels;
        if (frequency < allowedLow || frequency > allowedHigh) continue;
        const double value = std::norm(spectrum[static_cast<std::size_t>(k)]);
        inRangePower.push_back(value);
        maximumPower = std::max(maximumPower, value);
    }
    const double noiseFloor = median(inRangePower) + 1e-30;
    const double supportThreshold = std::max(4.0 * noiseFloor, 0.035 * maximumPower);
    double low = band.first;
    double high = band.second;
    for (int k = 1; k <= static_cast<int>(profile.size()) / 2; ++k) {
        const double frequency = k * apertureSamples / spanPixels;
        if (frequency < allowedLow || frequency > allowedHigh) continue;
        if (std::norm(spectrum[static_cast<std::size_t>(k)]) < supportThreshold) continue;
        low = std::min(low, frequency);
        high = std::max(high, frequency);
    }
    result.frequencyLow = std::max(allowedLow, low);
    result.frequencyHigh = std::min(allowedHigh, high);
    result.detected = result.frequencyHigh > result.frequencyLow;
    return result;
}

std::vector<double> stftAdaptiveNotch(const ZygoGrid& grid,
                                      const std::vector<double>& residual,
                                      int patchSize,
                                      int stride,
                                      const std::vector<std::pair<double, double>>& bands,
                                      double thresholdDb,
                                      double maximumAttenuationDb,
                                      double attenuationScale,
                                      double peakDilationSigma,
                                      bool deepCoherentSuppression,
                                      double coherentFloorMaxDb,
                                      double coherentFloorScale,
                                      double coherentAngularThresholdDb,
                                      bool enableLocalFrftAssist,
                                      int frftProfileSamples,
                                      double frftAlphaMin,
                                      double frftAlphaMax,
                                      double frftAlphaStep,
                                      double frftMinimumConcentrationGainDb,
                                      double frftMaximumBandExpansion,
                                      double frftDirectionHalfWidthDegrees,
                                      double frftFloorMaxDb,
                                      double frftFloorScale,
                                      int progressBegin,
                                      int progressEnd,
                                      const std::string& progressText,
                                      const ProgressCallback& progress,
                                      const LogCallback& log,
                                      const CancelCallback& cancelled) {
    if (patchSize <= 0 || (patchSize & (patchSize - 1)) != 0) {
        throw std::runtime_error("STFT patch size must be a positive power of two");
    }
    if (stride <= 0 || stride > patchSize) {
        throw std::runtime_error("STFT stride must be in the range 1..patch size");
    }

    const std::vector<double> filled = nearestFill(residual, grid.valid, grid.width, grid.height);
    const int padding = patchSize / 2;
    const int paddedHeight = grid.height + 2 * padding;
    const int paddedWidth = grid.width + 2 * padding;
    std::vector<double> padded(static_cast<std::size_t>(paddedWidth) * paddedHeight);
    std::vector<std::uint8_t> paddedMask(padded.size());
    for (int y = 0; y < paddedHeight; ++y) {
        for (int x = 0; x < paddedWidth; ++x) {
            const int xx = reflectIndex(x - padding, grid.width);
            const int yy = reflectIndex(y - padding, grid.height);
            padded[indexOf(x, y, paddedWidth)] = filled[indexOf(xx, yy, grid.width)];
            paddedMask[indexOf(x, y, paddedWidth)] = grid.valid[indexOf(xx, yy, grid.width)];
        }
    }

    std::vector<double> accumulated(padded.size(), 0.0);
    std::vector<double> normalization(padded.size(), 0.0);
    std::vector<double> window(patchSize);
    for (int i = 0; i < patchSize; ++i) {
        window[i] = 0.5 - 0.5 * std::cos(2.0 * PI * i / (patchSize - 1));
    }
    const double apertureSamples = std::min(grid.width, grid.height);
    constexpr int angularBinCount = 36;
    std::vector<double> frequencyMap(static_cast<std::size_t>(patchSize) * patchSize, 0.0);
    std::vector<int> angularBinMap(frequencyMap.size(), 0);
    for (int y = 0; y < patchSize; ++y) {
        for (int x = 0; x < patchSize; ++x) {
            const int kx = x <= patchSize / 2 ? x : x - patchSize;
            const int ky = y <= patchSize / 2 ? y : y - patchSize;
            const int k = indexOf(x, y, patchSize);
            frequencyMap[static_cast<std::size_t>(k)] =
                std::hypot(static_cast<double>(kx), static_cast<double>(ky))
                * apertureSamples / patchSize;
            double angle = std::atan2(static_cast<double>(ky), static_cast<double>(kx));
            if (angle < 0.0) angle += PI;
            if (angle >= PI) angle -= PI;
            angularBinMap[static_cast<std::size_t>(k)] = std::clamp(
                static_cast<int>(std::floor(angle * angularBinCount / PI)),
                0,
                angularBinCount - 1);
        }
    }
    const int countX = 1 + (paddedWidth - patchSize) / stride;
    const int countY = 1 + (paddedHeight - patchSize) / stride;
    const int totalPatches = std::max(1, countX * countY);
    int completedPatches = 0;
    int frftEvaluatedBands = 0;
    int frftDetectedBands = 0;

    for (int y0 = 0; y0 + patchSize <= paddedHeight; y0 += stride) {
        for (int x0 = 0; x0 + patchSize <= paddedWidth; x0 += stride) {
            checkCancelled(cancelled);
            std::vector<double> local(static_cast<std::size_t>(patchSize) * patchSize);
            std::vector<std::uint8_t> mask(local.size());
            for (int y = 0; y < patchSize; ++y) {
                for (int x = 0; x < patchSize; ++x) {
                    local[indexOf(x, y, patchSize)] = padded[indexOf(x0 + x, y0 + y, paddedWidth)];
                    mask[indexOf(x, y, patchSize)] = paddedMask[indexOf(x0 + x, y0 + y, paddedWidth)];
                }
            }

            double offset = 0.0;
            double slopeX = 0.0;
            double slopeY = 0.0;
            localPlane(local, mask, patchSize, offset, slopeX, slopeY);
            std::vector<Complex> spectrum(local.size());
            std::vector<double> detrendedPatch(local.size(), 0.0);
            for (int y = 0; y < patchSize; ++y) {
                for (int x = 0; x < patchSize; ++x) {
                    const int k = indexOf(x, y, patchSize);
                    const double analysisWindow = window[x] * window[y];
                    detrendedPatch[static_cast<std::size_t>(k)] =
                        local[static_cast<std::size_t>(k)] - (offset + slopeX * x + slopeY * y);
                    spectrum[static_cast<std::size_t>(k)] =
                        detrendedPatch[static_cast<std::size_t>(k)] * analysisWindow;
                }
            }
            fft2(spectrum, patchSize, false);

            std::vector<double> power(spectrum.size());
            for (std::size_t k = 0; k < spectrum.size(); ++k) power[k] = std::norm(spectrum[k]) + 1e-300;
            const std::vector<double> peak = gaussianBlurPeriodic(power, patchSize, 1.0);
            const std::vector<double> background = gaussianBlurPeriodic(power, patchSize, 4.0);
            std::vector<double> gain(spectrum.size(), 1.0);
            std::vector<double> positiveExcess(spectrum.size(), 0.0);
            for (int y = 0; y < patchSize; ++y) {
                for (int x = 0; x < patchSize; ++x) {
                    const int k = indexOf(x, y, patchSize);
                    const double frequency = frequencyMap[static_cast<std::size_t>(k)];
                    if (bandWeight(frequency, bands, 4.0) <= 0.0) continue;
                    positiveExcess[k] = std::max(0.0,
                        10.0 * std::log10(peak[k] / (background[k] + 1e-300)) - thresholdDb);
                }
            }
            const std::vector<double> broadenedExcess = peakDilationSigma > 0.0
                ? gaussianBlurPeriodic(positiveExcess, patchSize, peakDilationSigma)
                : positiveExcess;

            // A curved or locally chirped fringe does not form one isolated FFT
            // pixel.  Deep coherent suppression handles broad directional
            // energy inside the requested bands.  Optional local FrFT analysis
            // goes one step further: it extracts a profile in the phase-gradient
            // direction, searches a small set of fractional orders, and—only
            // when chirp concentration improves—extends a directional FFT mask.
            // No sample is deleted directly in a fractional domain.
            std::vector<double> coherentFloorDb(spectrum.size(), 0.0);
            std::vector<double> frftFloorDb(spectrum.size(), 0.0);
            if ((deepCoherentSuppression && coherentFloorMaxDb > 0.0)
                || (enableLocalFrftAssist && frftFloorMaxDb > 0.0)) {
                for (const auto& band : bands) {
                    std::vector<double> histogram(angularBinCount, 0.0);
                    double maximumScoreDb = -std::numeric_limits<double>::infinity();
                    for (std::size_t k = 0; k < spectrum.size(); ++k) {
                        const double frequency = frequencyMap[k];
                        if (frequency < band.first || frequency > band.second) continue;
                        const double scoreDb = 10.0 * std::log10(
                            peak[k] / (background[k] + 1e-300));
                        maximumScoreDb = std::max(maximumScoreDb, scoreDb);
                        const double whitenedDb = std::max(0.0, 10.0 * std::log10(
                            power[k] / (background[k] + 1e-300)));
                        histogram[static_cast<std::size_t>(angularBinMap[k])] +=
                            whitenedDb * whitenedDb;
                    }
                    // Circular smoothing keeps 0 and pi as the same orientation.
                    for (int smoothingPass = 0; smoothingPass < 2; ++smoothingPass) {
                        std::vector<double> smoothed(histogram.size(), 0.0);
                        for (int i = 0; i < angularBinCount; ++i) {
                            smoothed[static_cast<std::size_t>(i)] =
                                0.25 * histogram[static_cast<std::size_t>((i - 1 + angularBinCount) % angularBinCount)]
                                + 0.50 * histogram[static_cast<std::size_t>(i)]
                                + 0.25 * histogram[static_cast<std::size_t>((i + 1) % angularBinCount)];
                        }
                        histogram.swap(smoothed);
                    }
                    const double histogramMedian = median(histogram) + 1e-30;
                    const auto maximumIt = std::max_element(histogram.begin(), histogram.end());
                    const double histogramMaximum = maximumIt != histogram.end() ? *maximumIt : 0.0;
                    const int maximumAngleBin = maximumIt != histogram.end()
                        ? static_cast<int>(std::distance(histogram.begin(), maximumIt))
                        : 0;
                    const double angularExcessDb = 10.0 * std::log10(
                        (histogramMaximum + 1e-30) / histogramMedian);
                    const double peakConfidence = smoothstep(
                        (maximumScoreDb - (thresholdDb + 0.5)) / 2.0);

                    if (deepCoherentSuppression && coherentFloorMaxDb > 0.0) {
                        const double floorDb = peakConfidence * std::clamp(
                            coherentFloorScale * (angularExcessDb - coherentAngularThresholdDb),
                            0.0,
                            coherentFloorMaxDb);
                        if (floorDb > 0.0) {
                            for (std::size_t k = 0; k < spectrum.size(); ++k) {
                                const double weight = bandWeight(frequencyMap[k], {band}, 4.0);
                                coherentFloorDb[k] = std::max(coherentFloorDb[k], floorDb * weight);
                            }
                        }
                    }

                    // Only scan FrFT orders for patches that already show a
                    // reliable directional spectrum.  This avoids fitting chirps
                    // to isotropic roughness or weak/noisy windows.
                    if (enableLocalFrftAssist
                        && peakConfidence > 0.20
                        && angularExcessDb > coherentAngularThresholdDb + 0.5) {
                        ++frftEvaluatedBands;
                        const double centralDirection =
                            (maximumAngleBin + 0.5) * PI / angularBinCount;
                        FrftAssistResult frft;
                        double phaseDirection = centralDirection;
                        // The angular histogram is deliberately coarse.  Test
                        // the central direction and its two neighbouring bins
                        // so slightly curved fringes are not missed because of
                        // a five-degree quantization error.
                        for (int directionOffset = -1; directionOffset <= 1; ++directionOffset) {
                            double candidateDirection = centralDirection
                                + directionOffset * PI / angularBinCount;
                            while (candidateDirection < 0.0) candidateDirection += PI;
                            while (candidateDirection >= PI) candidateDirection -= PI;
                            const FrftAssistResult candidate = analyzeDirectionalChirp(
                                detrendedPatch,
                                patchSize,
                                candidateDirection,
                                apertureSamples,
                                band,
                                frftProfileSamples,
                                frftAlphaMin,
                                frftAlphaMax,
                                frftAlphaStep,
                                frftMinimumConcentrationGainDb,
                                frftMaximumBandExpansion);
                            if (candidate.concentrationGainDb > frft.concentrationGainDb) {
                                frft = candidate;
                                phaseDirection = candidateDirection;
                            }
                        }
                        if (frft.detected) {
                            ++frftDetectedBands;
                            const double floorDb = peakConfidence * std::clamp(
                                2.5 + frftFloorScale *
                                    (frft.concentrationGainDb - frftMinimumConcentrationGainDb),
                                0.0,
                                frftFloorMaxDb);
                            const double halfWidth = std::max(
                                1.0, frftDirectionHalfWidthDegrees) * PI / 180.0;
                            const std::pair<double, double> localSupport{
                                frft.frequencyLow, frft.frequencyHigh};
                            for (std::size_t k = 0; k < spectrum.size(); ++k) {
                                const double radialWeight = bandWeight(
                                    frequencyMap[k], {localSupport}, 3.0);
                                if (radialWeight <= 0.0) continue;
                                const double binAngle =
                                    (angularBinMap[k] + 0.5) * PI / angularBinCount;
                                double distance = std::abs(binAngle - phaseDirection);
                                distance = std::min(distance, PI - distance);
                                double directionWeight = 0.0;
                                if (distance <= halfWidth) {
                                    directionWeight = 1.0;
                                } else if (distance < 2.0 * halfWidth) {
                                    directionWeight = smoothstep(
                                        (2.0 * halfWidth - distance) / halfWidth);
                                }
                                frftFloorDb[k] = std::max(
                                    frftFloorDb[k], floorDb * radialWeight * directionWeight);
                            }
                        }
                    }
                }
            }

            for (int y = 0; y < patchSize; ++y) {
                for (int x = 0; x < patchSize; ++x) {
                    const int k = indexOf(x, y, patchSize);
                    const double frequency = frequencyMap[static_cast<std::size_t>(k)];
                    const double weight = bandWeight(frequency, bands, 4.0);
                    double combinedGain = 1.0;
                    if (weight > 0.0) {
                        const double effectiveExcess = std::max(
                            positiveExcess[k], broadenedExcess[k]);
                        const double peakAttenuation = std::clamp(
                            attenuationScale * effectiveExcess, 0.0, maximumAttenuationDb);
                        const double attenuation = std::max(
                            peakAttenuation, coherentFloorDb[static_cast<std::size_t>(k)]);
                        const double attenuatedGain = std::pow(10.0, -attenuation / 20.0);
                        combinedGain = 1.0 - weight * (1.0 - attenuatedGain);
                    }
                    if (frftFloorDb[static_cast<std::size_t>(k)] > 0.0) {
                        combinedGain = std::min(combinedGain, std::pow(
                            10.0, -frftFloorDb[static_cast<std::size_t>(k)] / 20.0));
                    }
                    gain[k] = combinedGain;
                }
            }

            for (int y = 0; y < patchSize; ++y) {
                for (int x = 0; x < patchSize; ++x) {
                    const int yy = (patchSize - y) % patchSize;
                    const int xx = (patchSize - x) % patchSize;
                    const double symmetricGain = 0.5 * (
                        gain[indexOf(x, y, patchSize)] + gain[indexOf(xx, yy, patchSize)]);
                    gain[indexOf(x, y, patchSize)] = symmetricGain;
                    gain[indexOf(xx, yy, patchSize)] = symmetricGain;
                }
            }

            for (std::size_t k = 0; k < spectrum.size(); ++k) spectrum[k] *= gain[k];
            fft2(spectrum, patchSize, true);
            for (int y = 0; y < patchSize; ++y) {
                for (int x = 0; x < patchSize; ++x) {
                    const double analysisWindow = window[x] * window[y];
                    const double patchValue = spectrum[indexOf(x, y, patchSize)].real()
                        + (offset + slopeX * x + slopeY * y) * analysisWindow;
                    accumulated[indexOf(x0 + x, y0 + y, paddedWidth)] += patchValue * analysisWindow;
                    normalization[indexOf(x0 + x, y0 + y, paddedWidth)] += analysisWindow * analysisWindow;
                }
            }

            ++completedPatches;
            if ((completedPatches & 3) == 0 || completedPatches == totalPatches) {
                const int value = progressBegin + static_cast<int>(
                    (progressEnd - progressBegin) * completedPatches
                    / static_cast<double>(totalPatches));
                emitProgress(progress, value, progressText);
            }
        }
    }

    if (enableLocalFrftAssist) {
        emitLog(log, progressText + ": local FrFT evaluated "
                     + std::to_string(frftEvaluatedBands) + " directional band-windows; "
                     + std::to_string(frftDetectedBands) + " passed chirp confidence.");
    }

    std::vector<double> result(static_cast<std::size_t>(grid.width) * grid.height, 0.0);
    for (int y = 0; y < grid.height; ++y) {
        for (int x = 0; x < grid.width; ++x) {
            const int paddedIndex = indexOf(x + padding, y + padding, paddedWidth);
            result[indexOf(x, y, grid.width)] =
                accumulated[paddedIndex] / (normalization[paddedIndex] + 1e-30);
        }
    }
    return result;
}

std::vector<Complex> directDFT(const std::vector<double>& input) {
    const int size = static_cast<int>(input.size());
    std::vector<Complex> spectrum(size);
    for (int k = 0; k < size; ++k) {
        Complex sum(0.0, 0.0);
        for (int j = 0; j < size; ++j) {
            const double angle = -2.0 * PI * k * j / size;
            sum += input[j] * Complex(std::cos(angle), std::sin(angle));
        }
        spectrum[k] = sum;
    }
    return spectrum;
}

std::vector<double> inverseDirectDFT(const std::vector<Complex>& spectrum) {
    const int size = static_cast<int>(spectrum.size());
    std::vector<double> output(size);
    for (int j = 0; j < size; ++j) {
        Complex sum(0.0, 0.0);
        for (int k = 0; k < size; ++k) {
            const double angle = 2.0 * PI * k * j / size;
            sum += spectrum[k] * Complex(std::cos(angle), std::sin(angle));
        }
        output[j] = sum.real() / size;
    }
    return output;
}

std::vector<double> polarRingFilter(const ZygoGrid& grid,
                                    const std::vector<double>& residual,
                                    double frequencyMin,
                                    double frequencyMax,
                                    double strength,
                                    const CancelCallback& cancelled) {
    checkCancelled(cancelled);
    double sumX = 0.0;
    double sumY = 0.0;
    double count = 0.0;
    for (int y = 0; y < grid.height; ++y) {
        for (int x = 0; x < grid.width; ++x) {
            if (grid.valid[indexOf(x, y, grid.width)]) {
                sumX += x;
                sumY += y;
                count += 1.0;
            }
        }
    }
    if (count <= 0.0) throw std::runtime_error("target data has no valid points");
    const double centerX = sumX / count;
    const double centerY = sumY / count;
    const int radiusCount = static_cast<int>(0.5 * std::min(grid.width, grid.height)) - 2;
    if (radiusCount < 8) throw std::runtime_error("target aperture is too small for polar filtering");

    std::vector<double> sum(radiusCount, 0.0);
    std::vector<double> sumSquares(radiusCount, 0.0);
    std::vector<double> binCount(radiusCount, 0.0);
    for (int y = 0; y < grid.height; ++y) {
        for (int x = 0; x < grid.width; ++x) {
            const int k = indexOf(x, y, grid.width);
            if (!grid.valid[k]) continue;
            const int radius = static_cast<int>(std::lround(std::hypot(x - centerX, y - centerY)));
            if (radius >= 0 && radius < radiusCount) {
                sum[radius] += residual[k];
                sumSquares[radius] += residual[k] * residual[k];
                binCount[radius] += 1.0;
            }
        }
    }

    std::vector<double> mean(radiusCount, 0.0);
    std::vector<double> standardDeviation(radiusCount, 0.0);
    for (int radius = 0; radius < radiusCount; ++radius) {
        if (binCount[radius] <= 0.0) continue;
        mean[radius] = sum[radius] / binCount[radius];
        standardDeviation[radius] = std::sqrt(std::max(
            0.0,
            sumSquares[radius] / binCount[radius] - mean[radius] * mean[radius]));
    }

    std::fill(sum.begin(), sum.end(), 0.0);
    std::fill(binCount.begin(), binCount.end(), 0.0);
    for (int y = 0; y < grid.height; ++y) {
        if ((y & 63) == 0) checkCancelled(cancelled);
        for (int x = 0; x < grid.width; ++x) {
            const int k = indexOf(x, y, grid.width);
            if (!grid.valid[k]) continue;
            const int radius = static_cast<int>(std::lround(std::hypot(x - centerX, y - centerY)));
            if (radius >= 0 && radius < radiusCount &&
                (standardDeviation[radius] <= 0.0 ||
                 std::abs(residual[k] - mean[radius]) < 3.0 * standardDeviation[radius])) {
                sum[radius] += residual[k];
                binCount[radius] += 1.0;
            }
        }
    }
    for (int radius = 0; radius < radiusCount; ++radius) {
        if (binCount[radius] > 0.0) mean[radius] = sum[radius] / binCount[radius];
    }
    for (int radius = 1; radius < radiusCount; ++radius) {
        if (binCount[radius] == 0.0) mean[radius] = mean[radius - 1];
    }

    std::vector<Complex> spectrum = directDFT(mean);
    const double apertureSamples = std::min(grid.width, grid.height);
    for (int k = 0; k < radiusCount; ++k) {
        const int symmetricK = std::min(k, radiusCount - k);
        const double frequency = static_cast<double>(symmetricK) * apertureSamples / radiusCount;
        const double weight = bandWeight(frequency, {{frequencyMin, frequencyMax}}, 2.0);
        spectrum[k] *= weight;
    }
    const std::vector<double> artifact = inverseDirectDFT(spectrum);

    std::vector<double> output = residual;
    for (int y = 0; y < grid.height; ++y) {
        if ((y & 63) == 0) checkCancelled(cancelled);
        for (int x = 0; x < grid.width; ++x) {
            const int k = indexOf(x, y, grid.width);
            if (!grid.valid[k]) continue;
            const double radius = std::hypot(x - centerX, y - centerY);
            const int r0 = std::clamp(static_cast<int>(std::floor(radius)), 0, radiusCount - 1);
            const int r1 = std::min(r0 + 1, radiusCount - 1);
            const double fraction = radius - r0;
            const double value = (1.0 - fraction) * artifact[r0] + fraction * artifact[r1];
            output[k] -= strength * value;
        }
    }
    return output;
}

std::vector<double> addTrend(const Detrended& detrended,
                             const std::vector<double>& filtered,
                             const ZygoGrid& grid) {
    std::vector<double> output(filtered.size());
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t k = 0; k < output.size(); ++k) {
        output[k] = grid.valid[k] ? filtered[k] + detrended.trend[k] : nan;
    }
    return output;
}

Metrics calculateMetrics(const std::vector<double>& values,
                         const std::vector<std::uint8_t>& valid) {
    double sumSquares = 0.0;
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();
    std::size_t count = 0;
    for (std::size_t k = 0; k < values.size(); ++k) {
        if (!valid[k] || !std::isfinite(values[k])) continue;
        sumSquares += values[k] * values[k];
        minimum = std::min(minimum, values[k]);
        maximum = std::max(maximum, values[k]);
        ++count;
    }
    Metrics metrics;
    metrics.validPoints = count;
    if (count > 0) {
        metrics.rms = std::sqrt(sumSquares / static_cast<double>(count));
        metrics.pv = maximum - minimum;
    }
    return metrics;
}

std::pair<double, double> validCentroid(const ZygoGrid& grid) {
    double sumX = 0.0;
    double sumY = 0.0;
    double count = 0.0;
    for (int y = 0; y < grid.height; ++y) {
        for (int x = 0; x < grid.width; ++x) {
            if (!grid.valid[indexOf(x, y, grid.width)]) continue;
            sumX += x;
            sumY += y;
            count += 1.0;
        }
    }
    if (count == 0.0) return {0.5 * (grid.width - 1), 0.5 * (grid.height - 1)};
    return {sumX / count, sumY / count};
}

std::vector<std::pair<double, double>> centerProfile(const ZygoGrid& grid,
                                                     const std::vector<double>& values) {
    const auto [centerX, centerY] = validCentroid(grid);
    const int y = std::clamp(static_cast<int>(std::lround(centerY)), 0, grid.height - 1);

    double pitchMillimetres = 0.0;
    const bool useMillimetres = grid.pixelPitchValid
        && pitchToMillimetres(grid.pixelPitch, pitchMillimetres);

    std::vector<std::pair<double, double>> profile;
    profile.reserve(grid.width);
    for (int x = 0; x < grid.width; ++x) {
        const int k = indexOf(x, y, grid.width);
        if (!grid.valid[k] || !std::isfinite(values[k])) continue;
        const double horizontal = useMillimetres
            ? (x - centerX) * pitchMillimetres
            : (x - centerX);
        profile.emplace_back(horizontal, values[k]);
    }
    return profile;
}

int nearestPowerOfTwoAtMost(int value) {
    int result = 1;
    while (result <= value / 2) result <<= 1;
    return result;
}

double bilinear(const std::vector<double>& values,
                int width,
                int height,
                double x,
                double y) {
    x = std::clamp(x, 0.0, static_cast<double>(width - 1));
    y = std::clamp(y, 0.0, static_cast<double>(height - 1));
    const int x0 = static_cast<int>(std::floor(x));
    const int y0 = static_cast<int>(std::floor(y));
    const int x1 = std::min(x0 + 1, width - 1);
    const int y1 = std::min(y0 + 1, height - 1);
    const double tx = x - x0;
    const double ty = y - y0;
    const double a = values[indexOf(x0, y0, width)] * (1.0 - tx)
        + values[indexOf(x1, y0, width)] * tx;
    const double b = values[indexOf(x0, y1, width)] * (1.0 - tx)
        + values[indexOf(x1, y1, width)] * tx;
    return a * (1.0 - ty) + b * ty;
}

std::vector<std::pair<double, double>> radialPsd(const ZygoGrid& grid,
                                                const std::vector<double>& residual,
                                                int requestedSize,
                                                const CancelCallback& cancelled) {
    checkCancelled(cancelled);
    const int maximumSize = std::min({requestedSize, grid.width, grid.height});
    int size = nearestPowerOfTwoAtMost(maximumSize);
    size = std::max(32, size);
    if (size > grid.width || size > grid.height) size = nearestPowerOfTwoAtMost(std::min(grid.width, grid.height));
    if (size < 16) return {};

    const std::vector<double> filled = nearestFill(residual, grid.valid, grid.width, grid.height);
    const int aperture = std::min(grid.width, grid.height);
    const double left = 0.5 * (grid.width - aperture);
    const double top = 0.5 * (grid.height - aperture);
    std::vector<Complex> spectrum(static_cast<std::size_t>(size) * size);
    double mean = 0.0;
    for (int y = 0; y < size; ++y) {
        for (int x = 0; x < size; ++x) {
            const double sourceX = left + (x + 0.5) * aperture / size - 0.5;
            const double sourceY = top + (y + 0.5) * aperture / size - 0.5;
            const double value = bilinear(filled, grid.width, grid.height, sourceX, sourceY);
            spectrum[indexOf(x, y, size)] = value;
            mean += value;
        }
    }
    mean /= static_cast<double>(size) * size;
    for (int y = 0; y < size; ++y) {
        const double wy = 0.5 - 0.5 * std::cos(2.0 * PI * y / (size - 1));
        for (int x = 0; x < size; ++x) {
            const double wx = 0.5 - 0.5 * std::cos(2.0 * PI * x / (size - 1));
            spectrum[indexOf(x, y, size)] = (spectrum[indexOf(x, y, size)].real() - mean) * wx * wy;
        }
    }
    fft2(spectrum, size, false);

    const int binCount = size / 2 + 1;
    std::vector<double> sum(binCount, 0.0);
    std::vector<int> count(binCount, 0);
    for (int y = 0; y < size; ++y) {
        const int ky = y <= size / 2 ? y : y - size;
        for (int x = 0; x < size; ++x) {
            const int kx = x <= size / 2 ? x : x - size;
            const int radius = static_cast<int>(std::lround(std::hypot(
                static_cast<double>(kx), static_cast<double>(ky))));
            if (radius <= size / 2) {
                sum[radius] += std::norm(spectrum[indexOf(x, y, size)]);
                count[radius] += 1;
            }
        }
    }

    std::vector<std::pair<double, double>> result;
    result.reserve(binCount - 1);
    for (int i = 1; i < binCount; ++i) {
        if (count[i] <= 0) continue;
        const double db = 10.0 * std::log10(sum[i] / count[i] + 1e-300);
        result.emplace_back(static_cast<double>(i), db);
    }
    return result;
}

DataSetResult makeResult(std::string name,
                         ZygoGrid grid,
                         const Detrended& detrended,
                         std::vector<double> filteredResidual,
                         int radialPsdSize,
                         const CancelCallback& cancelled) {
    DataSetResult result;
    result.name = std::move(name);
    result.originalFull = grid.z;
    result.residualBefore = detrended.residual;
    result.residualAfter = std::move(filteredResidual);
    result.filteredFull = addTrend(detrended, result.residualAfter, grid);
    result.removed.resize(result.residualBefore.size(), 0.0);
    for (std::size_t k = 0; k < result.removed.size(); ++k) {
        if (grid.valid[k]) result.removed[k] = result.residualBefore[k] - result.residualAfter[k];
    }
    result.before = calculateMetrics(result.residualBefore, grid.valid);
    result.after = calculateMetrics(result.residualAfter, grid.valid);
    double pitchMillimetres = 0.0;
    result.centerProfileInMillimetres = grid.pixelPitchValid
        && pitchToMillimetres(grid.pixelPitch, pitchMillimetres);
    result.lateralSampleMillimetres = result.centerProfileInMillimetres
        ? pitchMillimetres
        : 0.0;
    result.centerProfileBefore = centerProfile(grid, result.residualBefore);
    result.centerProfileAfter = centerProfile(grid, result.residualAfter);
    result.radialPsdBefore = radialPsd(grid, result.residualBefore, radialPsdSize, cancelled);
    result.radialPsdAfter = radialPsd(grid, result.residualAfter, radialPsdSize, cancelled);
    double referenceDb = -std::numeric_limits<double>::infinity();
    for (const auto& point : result.radialPsdBefore) referenceDb = std::max(referenceDb, point.second);
    if (!std::isfinite(referenceDb)) referenceDb = 0.0;
    for (auto& point : result.radialPsdBefore) point.second -= referenceDb;
    for (auto& point : result.radialPsdAfter) point.second -= referenceDb;
    result.grid = std::move(grid);
    return result;
}

std::string metricsText(const std::string& name, const Metrics& before, const Metrics& after) {
    std::ostringstream stream;
    stream << std::setprecision(8)
           << name << " residual RMS: " << before.rms << " -> " << after.rms
           << ", PV: " << before.pv << " -> " << after.pv;
    return stream.str();
}

void validateRequest(const BatchRequest& request) {
    if (request.referencePath.empty() || request.data1003Path.empty() || request.myDataPath.empty()) {
        throw std::runtime_error("all three input XYZ paths are required");
    }
    if (request.output1003Path.empty() || request.outputMyDataPath.empty()) {
        throw std::runtime_error("both output XYZ paths are required");
    }
    const ProcessingParameters& p = request.parameters;
    if (p.referencePatch <= 0 || (p.referencePatch & (p.referencePatch - 1)) != 0) {
        throw std::runtime_error("reference patch size must be a power of two");
    }
    if (p.referenceStride <= 0 || p.referenceStride > p.referencePatch) {
        throw std::runtime_error("reference stride is invalid");
    }
    if (p.bands1003.empty()) throw std::runtime_error("at least one 1003 frequency band is required");
    for (const auto& band : p.bands1003) {
        if (!(band.first >= 0.0 && band.second > band.first)) {
            throw std::runtime_error("1003 frequency band is invalid");
        }
    }
    if (!(p.myDataFrequencyMin >= 0.0 && p.myDataFrequencyMax > p.myDataFrequencyMin)) {
        throw std::runtime_error("MyData frequency range is invalid");
    }
    if (p.myDataStrength < 0.0) throw std::runtime_error("MyData strength cannot be negative");
}

} // namespace

ZygoGrid readZygoXYZ(const std::string& fileName) {
    std::ifstream input(std::filesystem::u8path(fileName));
    if (!input) throw std::runtime_error("cannot open: " + fileName);

    ZygoGrid grid;
    std::string line;
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        grid.header.push_back(line);
        if (line == "#") break;
    }
    if (grid.header.size() < 9 || grid.header.back() != "#") {
        throw std::runtime_error("invalid Zygo XYZ header: " + fileName);
    }

    {
        const std::vector<std::string> tokens = split(grid.header.at(3));
        if (tokens.size() < 4) throw std::runtime_error("invalid ROI header in: " + fileName);
        grid.x0 = std::stoi(tokens[0]);
        grid.y0 = std::stoi(tokens[1]);
        grid.width = std::stoi(tokens[2]);
        grid.height = std::stoi(tokens[3]);
    }
    {
        const std::vector<std::string> tokens = split(grid.header.at(7));
        // In the Zygo Format-1 files used by this project, lateral resolution is
        // normally field 7 in one-based notation (tokens[6]); tokens[7] is often
        // a timestamp/serial number such as 1779779726. Some third-party exports
        // shift the field by one, so accept tokens[7] only as a validated fallback.
        const int candidateIndices[] = {6, 7};
        for (int candidateIndex : candidateIndices) {
            if (candidateIndex >= static_cast<int>(tokens.size())) continue;
            try {
                const double candidate = std::stod(tokens[static_cast<std::size_t>(candidateIndex)]);
                double pitchMillimetres = 0.0;
                if (pitchToMillimetres(candidate, pitchMillimetres)) {
                    grid.pixelPitch = candidate;
                    grid.pixelPitchValid = true;
                    break;
                }
            } catch (const std::exception&) {
                // Try the next known field position.
            }
        }
    }
    if (grid.width <= 0 || grid.height <= 0) {
        throw std::runtime_error("invalid grid dimensions in: " + fileName);
    }

    const double nan = std::numeric_limits<double>::quiet_NaN();
    grid.z.assign(static_cast<std::size_t>(grid.width) * grid.height, nan);
    grid.valid.assign(static_cast<std::size_t>(grid.width) * grid.height, 0);

    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line == "#") continue;
        const std::vector<std::string> tokens = split(line);
        if (tokens.size() < 3) continue;
        const int x = std::stoi(tokens[0]);
        const int y = std::stoi(tokens[1]);
        const int localX = x - grid.x0;
        const int localY = y - grid.y0;
        if (localX < 0 || localX >= grid.width || localY < 0 || localY >= grid.height) continue;
        const int k = indexOf(localX, localY, grid.width);
        if (tokens[2] == "No") continue;
        grid.z[k] = std::stod(tokens[2]);
        grid.valid[k] = 1;
    }
    return grid;
}

void writeZygoXYZ(const std::string& fileName,
                  const ZygoGrid& grid,
                  const std::vector<double>& z) {
    if (z.size() != grid.z.size()) throw std::runtime_error("output size does not match XYZ grid");
    std::ofstream output(std::filesystem::u8path(fileName));
    if (!output) throw std::runtime_error("cannot write: " + fileName);
    for (const std::string& line : grid.header) output << line << '\n';
    output << std::setprecision(12);
    for (int y = 0; y < grid.height; ++y) {
        for (int x = 0; x < grid.width; ++x) {
            const int k = indexOf(x, y, grid.width);
            output << x + grid.x0 << ' ' << y + grid.y0 << ' ';
            if (!grid.valid[k] || !std::isfinite(z[k])) output << "No Data\n";
            else output << z[k] << '\n';
        }
    }
    output << "#\n";
}

BandDetectionResult detect1003FrequencyBands(
    const std::string& referencePath,
    const std::string& targetPath,
    const ProcessingParameters& parameters,
    ProgressCallback progress,
    LogCallback log,
    CancelCallback cancelled) {
    if (referencePath.empty() || targetPath.empty()) {
        throw std::runtime_error("reference and target XYZ paths are required for automatic band detection");
    }
    if (parameters.stftPatch <= 0
        || (parameters.stftPatch & (parameters.stftPatch - 1)) != 0) {
        throw std::runtime_error("target patch size must be a power of two");
    }
    if (parameters.stftStride <= 0 || parameters.stftStride > parameters.stftPatch) {
        throw std::runtime_error("target stride is invalid");
    }

    const double frequencyMin = std::max(4.0, parameters.referenceFrequencyMin);
    const double frequencyMax = parameters.referenceFrequencyMax;
    if (!(frequencyMax > frequencyMin + 4.0)) {
        throw std::runtime_error("automatic band-detection frequency range is too narrow");
    }
    constexpr double binWidth = 2.0;
    constexpr double patchQuantile = 0.90;
    constexpr double minimumRelativeExcessDb = 0.90;
    constexpr double minimumTargetScoreDb = 4.80;
    constexpr int minimumBins = 2;
    constexpr int maximumBands = 4;

    emitProgress(progress, 2, "reading reference XYZ for automatic band detection");
    ZygoGrid reference = readZygoXYZ(referencePath);
    checkCancelled(cancelled);
    emitProgress(progress, 8, "reading target XYZ for automatic band detection");
    ZygoGrid target = readZygoXYZ(targetPath);
    checkCancelled(cancelled);

    const int referenceAperture = std::min(reference.width, reference.height);
    const int targetAperture = std::min(target.width, target.height);
    const double strideFraction = parameters.stftStride / static_cast<double>(parameters.stftPatch);
    const int targetPatch = std::max(16, std::min(
        parameters.stftPatch, nearestPowerOfTwoAtMost(targetAperture)));
    const int targetStride = std::clamp(
        static_cast<int>(std::lround(targetPatch * strideFraction)), 1, targetPatch);
    const double idealReferencePatch = targetPatch
        * referenceAperture / static_cast<double>(std::max(1, targetAperture));
    int referencePatch = nearestPowerOfTwoAtMost(
        std::max(16, static_cast<int>(std::floor(idealReferencePatch))));
    const int upperPatch = referencePatch * 2;
    if (upperPatch <= referenceAperture
        && std::abs(upperPatch - idealReferencePatch) < std::abs(referencePatch - idealReferencePatch)) {
        referencePatch = upperPatch;
    }
    referencePatch = std::max(16, std::min(referencePatch, nearestPowerOfTwoAtMost(referenceAperture)));
    const int referenceStride = std::clamp(
        static_cast<int>(std::lround(referencePatch * strideFraction)), 1, referencePatch);

    emitLog(log, "Automatic band detection: reference "
                 + std::to_string(reference.width) + " x " + std::to_string(reference.height));
    emitLog(log, "Automatic band detection: target "
                 + std::to_string(target.width) + " x " + std::to_string(target.height));
    emitLog(log, "Automatic band detection windows: reference "
                 + std::to_string(referencePatch) + "/" + std::to_string(referenceStride)
                 + ", target " + std::to_string(targetPatch)
                 + "/" + std::to_string(targetStride));

    emitProgress(progress, 14, "removing low-order figure for automatic band detection");
    const Detrended referenceDetrended = removeQuadratic(reference, cancelled);
    const Detrended targetDetrended = removeQuadratic(target, cancelled);

    const auto referenceValues = collectBandPatchMaxima(
        reference,
        referenceDetrended.residual,
        referencePatch,
        referenceStride,
        frequencyMin,
        frequencyMax,
        binWidth,
        22,
        48,
        "analyzing reference local spectra",
        progress,
        cancelled);
    const auto targetValues = collectBandPatchMaxima(
        target,
        targetDetrended.residual,
        targetPatch,
        targetStride,
        frequencyMin,
        frequencyMax,
        binWidth,
        49,
        82,
        "analyzing target local spectra",
        progress,
        cancelled);

    std::vector<double> referenceCurve = smoothCurve(makeQuantileCurve(referenceValues, patchQuantile));
    std::vector<double> targetCurve = smoothCurve(makeQuantileCurve(targetValues, patchQuantile));
    if (referenceCurve.size() != targetCurve.size() || referenceCurve.empty()) {
        throw std::runtime_error("automatic band-detection curves are invalid");
    }

    BandDetectionResult result;
    result.frequencyMin = frequencyMin;
    result.frequencyMax = frequencyMax;
    result.binWidth = binWidth;
    result.peakExcessDb.resize(referenceCurve.size(), 0.0);
    std::vector<std::uint8_t> candidate(referenceCurve.size(), 0);
    for (std::size_t i = 0; i < referenceCurve.size(); ++i) {
        const double difference = targetCurve[i] - referenceCurve[i];
        result.peakExcessDb[i] = difference;
        result.strongestExcessDb = std::max(result.strongestExcessDb, difference);
        if (std::isfinite(difference)
            && difference >= minimumRelativeExcessDb
            && targetCurve[i] >= minimumTargetScoreDb) {
            candidate[i] = 1;
        }
    }

    // Close a single empty radial bin between two candidates. The physical FFT
    // sample spacing can otherwise split one broad defect band into fragments.
    if (candidate.size() >= 3) {
        std::vector<std::uint8_t> closed = candidate;
        for (std::size_t i = 1; i + 1 < candidate.size(); ++i) {
            if (!candidate[i] && candidate[i - 1] && candidate[i + 1]) closed[i] = 1;
        }
        candidate.swap(closed);
    }

    struct CandidateBand {
        double low = 0.0;
        double high = 0.0;
        double score = 0.0;
    };
    std::vector<CandidateBand> detected;
    int start = -1;
    for (int i = 0; i <= static_cast<int>(candidate.size()); ++i) {
        const bool active = i < static_cast<int>(candidate.size()) && candidate[static_cast<std::size_t>(i)];
        if (active && start < 0) start = i;
        if ((!active || i == static_cast<int>(candidate.size())) && start >= 0) {
            const int end = i - 1;
            if (end - start + 1 >= minimumBins) {
                double score = 0.0;
                for (int j = start; j <= end; ++j) {
                    score = std::max(score, result.peakExcessDb[static_cast<std::size_t>(j)]);
                }
                const double targetResolution = static_cast<double>(targetAperture)
                    / targetPatch;
                const double expansion = std::max(5.0, 1.5 * targetResolution);
                const double low = std::max(frequencyMin,
                    frequencyMin + start * binWidth - expansion);
                const double high = std::min(frequencyMax,
                    frequencyMin + (end + 1) * binWidth + expansion);
                detected.push_back({low, high, score});
            }
            start = -1;
        }
    }

    std::sort(detected.begin(), detected.end(), [](const CandidateBand& a, const CandidateBand& b) {
        return a.score > b.score;
    });
    if (static_cast<int>(detected.size()) > maximumBands) detected.resize(maximumBands);
    std::sort(detected.begin(), detected.end(), [](const CandidateBand& a, const CandidateBand& b) {
        return a.low < b.low;
    });

    // Merge bands that overlap after resolution-dependent expansion.
    for (const CandidateBand& band : detected) {
        const double roundedLow = std::floor(band.low + 0.5);
        const double roundedHigh = std::ceil(band.high - 0.5);
        if (!result.bands.empty() && roundedLow <= result.bands.back().second + 2.0) {
            result.bands.back().second = std::max(result.bands.back().second, roundedHigh);
        } else {
            result.bands.emplace_back(roundedLow, roundedHigh);
        }
    }

    std::ostringstream summary;
    if (result.bands.empty()) {
        summary << "Automatic band detection found no reliable abnormal band. Strongest excess: "
                << std::fixed << std::setprecision(2) << result.strongestExcessDb << " dB";
    } else {
        summary << "Automatic band detection suggested ";
        for (std::size_t i = 0; i < result.bands.size(); ++i) {
            if (i) summary << "; ";
            summary << result.bands[i].first << '-' << result.bands[i].second;
        }
        summary << " cycles/aperture; strongest excess "
                << std::fixed << std::setprecision(2) << result.strongestExcessDb << " dB";
    }
    emitLog(log, summary.str());
    emitProgress(progress, 100, "automatic band detection completed");
    return result;
}

namespace {

std::string bandsToText(const std::vector<std::pair<double, double>>& bands) {
    std::ostringstream stream;
    for (std::size_t i = 0; i < bands.size(); ++i) {
        if (i) stream << "; ";
        stream << std::fixed << std::setprecision(0)
               << bands[i].first << '-' << bands[i].second;
    }
    return stream.str();
}

int adjustedPowerOfTwoPatch(int requested, int aperture) {
    if (aperture < 16) throw std::runtime_error("aperture is too small for frequency analysis");
    return std::max(16, std::min(requested, nearestPowerOfTwoAtMost(aperture)));
}

std::vector<double> movingMedianCurve(const std::vector<double>& values, int window) {
    if (values.empty()) return {};
    window = std::max(3, window | 1);
    const int radius = window / 2;
    std::vector<double> output(values.size(), 0.0);
    for (int i = 0; i < static_cast<int>(values.size()); ++i) {
        std::vector<double> local;
        local.reserve(static_cast<std::size_t>(window));
        for (int offset = -radius; offset <= radius; ++offset) {
            const int k = std::clamp(i + offset, 0, static_cast<int>(values.size()) - 1);
            if (std::isfinite(values[static_cast<std::size_t>(k)])) {
                local.push_back(values[static_cast<std::size_t>(k)]);
            }
        }
        output[static_cast<std::size_t>(i)] = median(std::move(local));
    }
    return output;
}

std::vector<std::pair<double, double>> candidateBands(
    const std::vector<std::uint8_t>& candidate,
    const std::vector<double>& score,
    double frequencyMin,
    double frequencyMax,
    double binWidth,
    double resolution,
    int minimumBins,
    int maximumBands) {
    struct CandidateBand {
        double low = 0.0;
        double high = 0.0;
        double score = 0.0;
    };
    std::vector<CandidateBand> detected;
    int start = -1;
    for (int i = 0; i <= static_cast<int>(candidate.size()); ++i) {
        const bool active = i < static_cast<int>(candidate.size())
            && candidate[static_cast<std::size_t>(i)] != 0;
        if (active && start < 0) start = i;
        if ((!active || i == static_cast<int>(candidate.size())) && start >= 0) {
            const int end = i - 1;
            if (end - start + 1 >= minimumBins) {
                double bandScore = 0.0;
                for (int j = start; j <= end; ++j) {
                    bandScore = std::max(bandScore, score[static_cast<std::size_t>(j)]);
                }
                const double expansion = std::max(5.0, 1.5 * resolution);
                detected.push_back({
                    std::max(frequencyMin, frequencyMin + start * binWidth - expansion),
                    std::min(frequencyMax, frequencyMin + (end + 1) * binWidth + expansion),
                    bandScore
                });
            }
            start = -1;
        }
    }

    std::sort(detected.begin(), detected.end(), [](const CandidateBand& a, const CandidateBand& b) {
        return a.score > b.score;
    });
    if (static_cast<int>(detected.size()) > maximumBands) detected.resize(maximumBands);
    std::sort(detected.begin(), detected.end(), [](const CandidateBand& a, const CandidateBand& b) {
        return a.low < b.low;
    });

    std::vector<std::pair<double, double>> bands;
    for (const CandidateBand& band : detected) {
        const double low = std::floor(band.low + 0.5);
        const double high = std::ceil(band.high - 0.5);
        if (!bands.empty() && low <= bands.back().second + 2.0) {
            bands.back().second = std::max(bands.back().second, high);
        } else {
            bands.emplace_back(low, high);
        }
    }
    return bands;
}

BandDetectionResult detectSelfReferencedLocalBands(
    const ZygoGrid& target,
    const Detrended& targetDetrended,
    const ProcessingParameters& parameters,
    ProgressCallback progress,
    LogCallback log,
    CancelCallback cancelled) {
    constexpr double binWidth = 2.0;
    constexpr double patchQuantile = 0.90;
    constexpr double minimumPeakScoreDb = 5.0;
    constexpr double minimumExcessDb = 0.90;
    constexpr double minimumPatchSupport = 0.18;

    const int aperture = std::min(target.width, target.height);
    const int patch = adjustedPowerOfTwoPatch(parameters.stftPatch, aperture);
    const double strideFraction = parameters.stftStride
        / static_cast<double>(std::max(1, parameters.stftPatch));
    const int stride = std::clamp(
        static_cast<int>(std::lround(patch * strideFraction)), 1, patch);
    const double frequencyMin = std::max(
        parameters.referenceFrequencyMin, parameters.selfDetectionFrequencyMin);
    const double frequencyMax = parameters.referenceFrequencyMax;
    if (!(frequencyMax > frequencyMin + 4.0)) {
        throw std::runtime_error("self-referenced detection frequency range is too narrow");
    }

    const auto values = collectBandPatchMaxima(
        target,
        targetDetrended.residual,
        patch,
        stride,
        frequencyMin,
        frequencyMax,
        binWidth,
        10,
        78,
        "analyzing target local spectra without a reference",
        progress,
        cancelled);
    const std::vector<double> curve = smoothCurve(makeQuantileCurve(values, patchQuantile));
    const std::vector<double> baseline = movingMedianCurve(curve, 17);

    BandDetectionResult result;
    result.frequencyMin = frequencyMin;
    result.frequencyMax = frequencyMax;
    result.binWidth = binWidth;
    result.peakExcessDb.resize(curve.size(), 0.0);
    std::vector<double> patchSupport(curve.size(), 0.0);
    std::vector<std::uint8_t> candidate(curve.size(), 0);
    for (std::size_t i = 0; i < curve.size(); ++i) {
        const double excess = curve[i] - baseline[i];
        result.peakExcessDb[i] = excess;
        result.strongestExcessDb = std::max(result.strongestExcessDb, excess);
        const auto& binValues = values[i];
        double support = 0.0;
        if (!binValues.empty()) {
            const std::size_t count = static_cast<std::size_t>(std::count_if(
                binValues.begin(), binValues.end(), [](double value) {
                    return value >= 4.8;
                }));
            support = count / static_cast<double>(binValues.size());
        }
        patchSupport[i] = support;
        if (std::isfinite(curve[i])
            && curve[i] >= minimumPeakScoreDb
            && excess >= minimumExcessDb
            && support >= minimumPatchSupport) {
            candidate[i] = 1;
        }
    }

    if (candidate.size() >= 3) {
        std::vector<std::uint8_t> closed = candidate;
        for (std::size_t i = 1; i + 1 < candidate.size(); ++i) {
            if (!candidate[i] && candidate[i - 1] && candidate[i + 1]) closed[i] = 1;
        }
        candidate.swap(closed);
    }

    if (parameters.expandBroadSelfDetectedBands
        && std::any_of(candidate.begin(), candidate.end(), [](std::uint8_t value) { return value != 0; })) {
        // First locate a very reliable narrow peak, then grow it through an
        // adjacent broad plateau.  This prevents a wide chirped/curved fringe
        // from being reduced to only its strongest central bins.  A plateau by
        // itself cannot start a band, so good data are not force-filtered.
        std::vector<std::uint8_t> broadSupport(curve.size(), 0);
        for (std::size_t i = 0; i < curve.size(); ++i) {
            if (std::isfinite(curve[i])
                && curve[i] >= 4.90
                && patchSupport[i] >= 0.12) {
                broadSupport[i] = 1;
            }
        }
        if (broadSupport.size() >= 3) {
            std::vector<std::uint8_t> closed = broadSupport;
            for (std::size_t i = 1; i + 1 < broadSupport.size(); ++i) {
                if (!broadSupport[i] && broadSupport[i - 1] && broadSupport[i + 1]) {
                    closed[i] = 1;
                }
            }
            broadSupport.swap(closed);
        }
        bool changed = true;
        while (changed) {
            changed = false;
            std::vector<std::uint8_t> grown = candidate;
            for (std::size_t i = 0; i < candidate.size(); ++i) {
                if (candidate[i] || !broadSupport[i]) continue;
                const bool adjacent = (i > 0 && candidate[i - 1])
                    || (i + 1 < candidate.size() && candidate[i + 1]);
                if (adjacent) {
                    grown[i] = 1;
                    changed = true;
                }
            }
            candidate.swap(grown);
        }
    }
    result.bands = candidateBands(
        candidate,
        result.peakExcessDb,
        frequencyMin,
        frequencyMax,
        binWidth,
        aperture / static_cast<double>(patch),
        2,
        6);
    if (parameters.expandBroadSelfDetectedBands
        && !result.bands.empty()
        && result.bands.front().first <= frequencyMin + 1.0) {
        // When a broad plateau reaches the conservative self-detection lower
        // bound, expose a small shoulder below that bound. The band is still
        // anchored by a reliable higher-frequency seed, so this does not create
        // a new band on otherwise good data.
        result.bands.front().first = std::max(
            parameters.referenceFrequencyMin,
            result.bands.front().first - 5.0);
    }

    if (result.bands.empty()) {
        emitLog(log, "Self-referenced local analysis found no reliable periodic band. Strongest excess: "
                     + std::to_string(result.strongestExcessDb) + " dB");
    } else {
        emitLog(log, "Self-referenced local periodic bands: " + bandsToText(result.bands)
                     + " cycles/aperture. These are conservative candidates because no good reference was supplied.");
    }
    emitProgress(progress, 80, "self-referenced local analysis completed");
    return result;
}

struct RadialAnalysisData {
    double centerX = 0.0;
    double centerY = 0.0;
    int radiusCount = 0;
    std::vector<double> radialMean;
    std::vector<double> highPassedMean;
    double axisymmetricRatio = 0.0;
};

std::vector<double> gaussianBlur1DReflect(const std::vector<double>& input, double sigma) {
    if (input.empty()) return {};
    const std::vector<double> kernel = gaussianKernel(std::max(0.5, sigma));
    const int radius = static_cast<int>(kernel.size() / 2);
    std::vector<double> output(input.size(), 0.0);
    for (int i = 0; i < static_cast<int>(input.size()); ++i) {
        for (int offset = -radius; offset <= radius; ++offset) {
            const int source = reflectIndex(i + offset, static_cast<int>(input.size()));
            output[static_cast<std::size_t>(i)] += kernel[static_cast<std::size_t>(offset + radius)]
                * input[static_cast<std::size_t>(source)];
        }
    }
    return output;
}

std::vector<double> fillRadialGaps(std::vector<double> values,
                                   const std::vector<double>& counts) {
    int first = -1;
    for (int i = 0; i < static_cast<int>(values.size()); ++i) {
        if (counts[static_cast<std::size_t>(i)] > 0.0) {
            first = i;
            break;
        }
    }
    if (first < 0) return values;
    for (int i = 0; i < first; ++i) values[static_cast<std::size_t>(i)] = values[static_cast<std::size_t>(first)];
    int previous = first;
    for (int i = first + 1; i < static_cast<int>(values.size()); ++i) {
        if (counts[static_cast<std::size_t>(i)] <= 0.0) continue;
        if (i > previous + 1) {
            const double a = values[static_cast<std::size_t>(previous)];
            const double b = values[static_cast<std::size_t>(i)];
            for (int j = previous + 1; j < i; ++j) {
                const double t = (j - previous) / static_cast<double>(i - previous);
                values[static_cast<std::size_t>(j)] = (1.0 - t) * a + t * b;
            }
        }
        previous = i;
    }
    for (int i = previous + 1; i < static_cast<int>(values.size()); ++i) {
        values[static_cast<std::size_t>(i)] = values[static_cast<std::size_t>(previous)];
    }
    return values;
}

double radialCenterScore(const ZygoGrid& grid,
                         const std::vector<double>& residual,
                         double centerX,
                         double centerY,
                         int sampleStep) {
    const int radiusCount = static_cast<int>(0.5 * std::min(grid.width, grid.height)) - 2;
    if (radiusCount < 16) return -std::numeric_limits<double>::infinity();
    std::vector<double> sums(static_cast<std::size_t>(radiusCount), 0.0);
    std::vector<double> counts(static_cast<std::size_t>(radiusCount), 0.0);
    for (int y = 0; y < grid.height; y += sampleStep) {
        for (int x = 0; x < grid.width; x += sampleStep) {
            const int k = indexOf(x, y, grid.width);
            if (!grid.valid[k]) continue;
            const int radius = static_cast<int>(std::lround(std::hypot(x - centerX, y - centerY)));
            if (radius < 0 || radius >= radiusCount) continue;
            sums[static_cast<std::size_t>(radius)] += residual[static_cast<std::size_t>(k)];
            counts[static_cast<std::size_t>(radius)] += 1.0;
        }
    }
    std::vector<double> mean(static_cast<std::size_t>(radiusCount), 0.0);
    int populated = 0;
    for (int r = 0; r < radiusCount; ++r) {
        if (counts[static_cast<std::size_t>(r)] > 0.0) {
            mean[static_cast<std::size_t>(r)] = sums[static_cast<std::size_t>(r)]
                / counts[static_cast<std::size_t>(r)];
            ++populated;
        }
    }
    if (populated < radiusCount / 3) return -std::numeric_limits<double>::infinity();
    mean = fillRadialGaps(std::move(mean), counts);
    const std::vector<double> smooth = gaussianBlur1DReflect(
        mean, std::max(6.0, radiusCount / 34.0));
    const int begin = std::max(3, radiusCount / 40);
    const int finish = std::max(begin + 1, radiusCount - std::max(6, radiusCount / 12));
    double highPassedSquares = 0.0;
    double meanSquares = 0.0;
    for (int r = begin; r < finish; ++r) {
        const double hp = mean[static_cast<std::size_t>(r)] - smooth[static_cast<std::size_t>(r)];
        highPassedSquares += hp * hp;
        meanSquares += mean[static_cast<std::size_t>(r)] * mean[static_cast<std::size_t>(r)];
    }
    const double coverage = populated / static_cast<double>(radiusCount);
    return coverage * highPassedSquares / (meanSquares + 1e-30);
}

std::pair<double, double> estimateRingCenter(const ZygoGrid& grid,
                                             const std::vector<double>& residual,
                                             double searchFraction,
                                             const CancelCallback& cancelled) {
    const auto centroid = validCentroid(grid);
    const double aperture = std::min(grid.width, grid.height);
    const int range = std::clamp(
        static_cast<int>(std::lround(aperture * std::max(0.0, searchFraction))), 0, 48);
    if (range <= 1) return centroid;

    double bestX = centroid.first;
    double bestY = centroid.second;
    double bestScore = radialCenterScore(grid, residual, bestX, bestY, 4);
    const int coarseStep = std::max(2, range / 5);
    int counter = 0;
    for (int dy = -range; dy <= range; dy += coarseStep) {
        for (int dx = -range; dx <= range; dx += coarseStep) {
            if ((counter++ & 7) == 0) checkCancelled(cancelled);
            const double cx = centroid.first + dx;
            const double cy = centroid.second + dy;
            if (cx < 1.0 || cx >= grid.width - 1.0 || cy < 1.0 || cy >= grid.height - 1.0) continue;
            const double score = radialCenterScore(grid, residual, cx, cy, 4);
            if (score > bestScore) {
                bestScore = score;
                bestX = cx;
                bestY = cy;
            }
        }
    }

    const int fineRange = std::max(2, coarseStep);
    const int fineStep = std::max(1, coarseStep / 3);
    const double coarseX = bestX;
    const double coarseY = bestY;
    for (int dy = -fineRange; dy <= fineRange; dy += fineStep) {
        for (int dx = -fineRange; dx <= fineRange; dx += fineStep) {
            if ((counter++ & 7) == 0) checkCancelled(cancelled);
            const double cx = coarseX + dx;
            const double cy = coarseY + dy;
            if (cx < 1.0 || cx >= grid.width - 1.0 || cy < 1.0 || cy >= grid.height - 1.0) continue;
            const double score = radialCenterScore(grid, residual, cx, cy, 2);
            if (score > bestScore) {
                bestScore = score;
                bestX = cx;
                bestY = cy;
            }
        }
    }
    return {bestX, bestY};
}

RadialAnalysisData buildRadialAnalysisAtCenter(const ZygoGrid& grid,
                                               const std::vector<double>& residual,
                                               double centerX,
                                               double centerY,
                                               const CancelCallback& cancelled) {
    RadialAnalysisData data;
    data.centerX = centerX;
    data.centerY = centerY;
    data.radiusCount = static_cast<int>(0.5 * std::min(grid.width, grid.height)) - 2;
    if (data.radiusCount < 16) throw std::runtime_error("aperture is too small for radial analysis");

    std::vector<double> sum(static_cast<std::size_t>(data.radiusCount), 0.0);
    std::vector<double> sumSquares(static_cast<std::size_t>(data.radiusCount), 0.0);
    std::vector<double> binCount(static_cast<std::size_t>(data.radiusCount), 0.0);
    for (int y = 0; y < grid.height; ++y) {
        if ((y & 63) == 0) checkCancelled(cancelled);
        for (int x = 0; x < grid.width; ++x) {
            const int k = indexOf(x, y, grid.width);
            if (!grid.valid[k]) continue;
            const int radius = static_cast<int>(std::lround(std::hypot(x - centerX, y - centerY)));
            if (radius < 0 || radius >= data.radiusCount) continue;
            sum[static_cast<std::size_t>(radius)] += residual[static_cast<std::size_t>(k)];
            sumSquares[static_cast<std::size_t>(radius)] += residual[static_cast<std::size_t>(k)]
                * residual[static_cast<std::size_t>(k)];
            binCount[static_cast<std::size_t>(radius)] += 1.0;
        }
    }

    data.radialMean.assign(static_cast<std::size_t>(data.radiusCount), 0.0);
    std::vector<double> sigma(static_cast<std::size_t>(data.radiusCount), 0.0);
    for (int radius = 0; radius < data.radiusCount; ++radius) {
        if (binCount[static_cast<std::size_t>(radius)] <= 0.0) continue;
        const double mean = sum[static_cast<std::size_t>(radius)]
            / binCount[static_cast<std::size_t>(radius)];
        data.radialMean[static_cast<std::size_t>(radius)] = mean;
        sigma[static_cast<std::size_t>(radius)] = std::sqrt(std::max(
            0.0,
            sumSquares[static_cast<std::size_t>(radius)]
                / binCount[static_cast<std::size_t>(radius)] - mean * mean));
    }
    data.radialMean = fillRadialGaps(std::move(data.radialMean), binCount);

    std::fill(sum.begin(), sum.end(), 0.0);
    std::fill(binCount.begin(), binCount.end(), 0.0);
    for (int y = 0; y < grid.height; ++y) {
        for (int x = 0; x < grid.width; ++x) {
            const int k = indexOf(x, y, grid.width);
            if (!grid.valid[k]) continue;
            const int radius = static_cast<int>(std::lround(std::hypot(x - centerX, y - centerY)));
            if (radius < 0 || radius >= data.radiusCount) continue;
            const double standardDeviation = sigma[static_cast<std::size_t>(radius)];
            const double mean = data.radialMean[static_cast<std::size_t>(radius)];
            if (standardDeviation <= 0.0
                || std::abs(residual[static_cast<std::size_t>(k)] - mean) < 3.0 * standardDeviation) {
                sum[static_cast<std::size_t>(radius)] += residual[static_cast<std::size_t>(k)];
                binCount[static_cast<std::size_t>(radius)] += 1.0;
            }
        }
    }
    for (int radius = 0; radius < data.radiusCount; ++radius) {
        if (binCount[static_cast<std::size_t>(radius)] > 0.0) {
            data.radialMean[static_cast<std::size_t>(radius)] = sum[static_cast<std::size_t>(radius)]
                / binCount[static_cast<std::size_t>(radius)];
        }
    }
    data.radialMean = fillRadialGaps(std::move(data.radialMean), binCount);

    double residualSquares = 0.0;
    double componentSquares = 0.0;
    double validCount = 0.0;
    for (int y = 0; y < grid.height; ++y) {
        for (int x = 0; x < grid.width; ++x) {
            const int k = indexOf(x, y, grid.width);
            if (!grid.valid[k]) continue;
            const double radius = std::hypot(x - centerX, y - centerY);
            const int r0 = std::clamp(static_cast<int>(std::floor(radius)), 0, data.radiusCount - 1);
            const int r1 = std::min(r0 + 1, data.radiusCount - 1);
            const double fraction = radius - r0;
            const double component = (1.0 - fraction) * data.radialMean[static_cast<std::size_t>(r0)]
                + fraction * data.radialMean[static_cast<std::size_t>(r1)];
            residualSquares += residual[static_cast<std::size_t>(k)] * residual[static_cast<std::size_t>(k)];
            componentSquares += component * component;
            validCount += 1.0;
        }
    }
    if (validCount > 0.0 && residualSquares > 0.0) {
        data.axisymmetricRatio = std::sqrt(componentSquares / residualSquares);
    }

    const double smoothSigma = std::max(8.0, data.radiusCount / 30.0);
    const std::vector<double> smooth = gaussianBlur1DReflect(data.radialMean, smoothSigma);
    data.highPassedMean.resize(data.radialMean.size());
    for (std::size_t i = 0; i < data.radialMean.size(); ++i) {
        data.highPassedMean[i] = data.radialMean[i] - smooth[i];
    }
    return data;
}

RadialAnalysisData buildRadialAnalysis(const ZygoGrid& grid,
                                       const std::vector<double>& residual,
                                       const CancelCallback& cancelled) {
    const auto center = validCentroid(grid);
    return buildRadialAnalysisAtCenter(grid, residual, center.first, center.second, cancelled);
}

RadialAnalysisData buildOptimizedRadialAnalysis(const ZygoGrid& grid,
                                                const std::vector<double>& residual,
                                                const ProcessingParameters& parameters,
                                                const CancelCallback& cancelled) {
    const auto center = parameters.optimizeRingCenter
        ? estimateRingCenter(grid, residual, parameters.ringCenterSearchFraction, cancelled)
        : validCentroid(grid);
    return buildRadialAnalysisAtCenter(grid, residual, center.first, center.second, cancelled);
}

std::vector<double> radialEvenExtension(const std::vector<double>& input) {
    if (input.empty()) return {};
    if (input.size() == 1) return std::vector<double>(1, input.front());
    const int n = static_cast<int>(input.size());
    const int extendedSize = 2 * (n - 1);
    std::vector<double> output(static_cast<std::size_t>(extendedSize), 0.0);
    for (int i = 0; i < n; ++i) output[static_cast<std::size_t>(i)] = input[static_cast<std::size_t>(i)];
    for (int i = n; i < extendedSize; ++i) {
        output[static_cast<std::size_t>(i)] = input[static_cast<std::size_t>(extendedSize - i)];
    }
    return output;
}

std::vector<double> radialBandArtifact(const RadialAnalysisData& radial,
                                       double aperture,
                                       const std::vector<std::pair<double, double>>& bands) {
    const std::vector<double> extended = radialEvenExtension(radial.highPassedMean);
    std::vector<Complex> spectrum = directDFT(extended);
    const int size = static_cast<int>(spectrum.size());
    for (int k = 0; k < size; ++k) {
        const int symmetricK = std::min(k, size - k);
        const double frequency = symmetricK * aperture / size;
        spectrum[static_cast<std::size_t>(k)] *= bandWeight(frequency, bands, 1.5);
    }
    const std::vector<double> extendedArtifact = inverseDirectDFT(spectrum);
    return std::vector<double>(extendedArtifact.begin(),
                               extendedArtifact.begin() + radial.radiusCount);
}

std::vector<std::pair<double, double>> detectGlobalRingBands(
    const ZygoGrid& target,
    const Detrended& targetDetrended,
    const ProcessingParameters& parameters,
    double referenceRatio,
    double& targetRatio,
    double& centerX,
    double& centerY,
    const CancelCallback& cancelled) {
    const RadialAnalysisData radial = buildOptimizedRadialAnalysis(
        target, targetDetrended.residual, parameters, cancelled);
    targetRatio = radial.axisymmetricRatio;
    centerX = radial.centerX;
    centerY = radial.centerY;
    const double threshold = std::max(
        parameters.ringAxisymmetricRatioThreshold,
        referenceRatio > 0.0 ? referenceRatio + 0.06 : 0.0);
    if (targetRatio < threshold) return {};

    const std::vector<double> extended = radialEvenExtension(radial.highPassedMean);
    const std::vector<Complex> spectrum = directDFT(extended);
    const double aperture = std::min(target.width, target.height);
    const double frequencyStep = aperture / spectrum.size();
    int best = -1;
    double bestPower = -1.0;
    const int half = static_cast<int>(spectrum.size() / 2);
    std::vector<double> power(static_cast<std::size_t>(half + 1), 0.0);
    for (int k = 1; k <= half; ++k) {
        const double frequency = k * frequencyStep;
        power[static_cast<std::size_t>(k)] = std::norm(spectrum[static_cast<std::size_t>(k)]);
        if (frequency >= 4.0 && frequency <= 80.0
            && power[static_cast<std::size_t>(k)] > bestPower) {
            bestPower = power[static_cast<std::size_t>(k)];
            best = k;
        }
    }
    if (best < 0 || bestPower <= 0.0) return {};

    const double cutoff = bestPower * std::pow(10.0, -10.0 / 10.0);
    int left = best;
    int right = best;
    while (left > 1 && power[static_cast<std::size_t>(left - 1)] >= cutoff) --left;
    while (right + 1 <= half && power[static_cast<std::size_t>(right + 1)] >= cutoff) ++right;
    // Ring spectra are often split into several neighboring lobes by the finite
    // aperture and by overlap with directional texture.  Use asymmetric padding
    // around the strongest lobe so residual side-lobes are not left behind.
    const double bestFrequency = best * frequencyStep;
    const double low = std::max(4.0, std::max(
        (left - 6) * frequencyStep, bestFrequency - 10.0));
    const double high = std::min(90.0, std::min(
        (right + 12) * frequencyStep, bestFrequency + 22.0));
    if (!(high > low + 2.0)) return {};
    return {{std::floor(low + 0.5), std::ceil(high - 0.5)}};
}

std::vector<double> polarRingFilterMulti(const ZygoGrid& grid,
                                         const std::vector<double>& residual,
                                         const std::vector<std::pair<double, double>>& bands,
                                         const ProcessingParameters& parameters,
                                         const CancelCallback& cancelled) {
    if (bands.empty() || parameters.globalRingStrength <= 0.0) return residual;
    std::vector<double> output = residual;
    const int passes = std::clamp(parameters.ringPasses, 1, 3);
    RadialAnalysisData radial = buildOptimizedRadialAnalysis(grid, output, parameters, cancelled);
    const double centerX = radial.centerX;
    const double centerY = radial.centerY;
    const double aperture = std::min(grid.width, grid.height);

    for (int pass = 0; pass < passes; ++pass) {
        if (pass > 0) {
            radial = buildRadialAnalysisAtCenter(grid, output, centerX, centerY, cancelled);
        }
        const std::vector<double> artifact = radialBandArtifact(radial, aperture, bands);
        const double strength = parameters.globalRingStrength
            * (pass == 0 ? 1.0 : parameters.ringResidualPassStrength);
        for (int y = 0; y < grid.height; ++y) {
            if ((y & 63) == 0) checkCancelled(cancelled);
            for (int x = 0; x < grid.width; ++x) {
                const int k = indexOf(x, y, grid.width);
                if (!grid.valid[k]) continue;
                const double radius = std::hypot(x - centerX, y - centerY);
                const int r0 = std::clamp(static_cast<int>(std::floor(radius)), 0, radial.radiusCount - 1);
                const int r1 = std::min(r0 + 1, radial.radiusCount - 1);
                const double fraction = radius - r0;
                const double value = (1.0 - fraction) * artifact[static_cast<std::size_t>(r0)]
                    + fraction * artifact[static_cast<std::size_t>(r1)];
                output[static_cast<std::size_t>(k)] -= strength * value;
            }
        }
    }
    return output;
}



int applyCircularSpotMask(ZygoGrid& grid,
                          const std::vector<SpotRegion>& regions,
                          const CancelCallback& cancelled) {
    int maskedPoints = 0;
    for (const SpotRegion& region : regions) {
        checkCancelled(cancelled);
        const double centerX = region.x - grid.x0;
        const double centerY = region.y - grid.y0;
        const double radius = std::clamp(region.radius, 2.0, 120.0);
        const int x0 = std::max(0, static_cast<int>(std::floor(centerX - radius)));
        const int x1 = std::min(grid.width - 1, static_cast<int>(std::ceil(centerX + radius)));
        const int y0 = std::max(0, static_cast<int>(std::floor(centerY - radius)));
        const int y1 = std::min(grid.height - 1, static_cast<int>(std::ceil(centerY + radius)));
        for (int y = y0; y <= y1; ++y) {
            for (int x = x0; x <= x1; ++x) {
                if (std::hypot(x - centerX, y - centerY) > radius) continue;
                const int k = indexOf(x, y, grid.width);
                if (grid.valid[k]) {
                    grid.valid[k] = 0;
                    grid.z[k] = std::numeric_limits<double>::quiet_NaN();
                    ++maskedPoints;
                }
            }
        }
    }
    return maskedPoints;
}

struct SpotRepairOutput {
    std::vector<double> values;
    int repaired = 0;
    int skipped = 0;
};

bool fitSpotAnnularBackground(const ZygoGrid& grid,
                              const std::vector<double>& input,
                              double centerX,
                              double centerY,
                              double radius,
                              double blendWidth,
                              std::array<double, 6>& coefficients,
                              const CancelCallback& cancelled) {
    const double annulusInner = radius + std::max(2.0, 0.5 * blendWidth);
    const double annulusOuter = radius + std::max(8.0, 0.85 * radius);
    const int x0 = std::max(0, static_cast<int>(std::floor(centerX - annulusOuter)));
    const int x1 = std::min(grid.width - 1, static_cast<int>(std::ceil(centerX + annulusOuter)));
    const int y0 = std::max(0, static_cast<int>(std::floor(centerY - annulusOuter)));
    const int y1 = std::min(grid.height - 1, static_cast<int>(std::ceil(centerY + annulusOuter)));

    struct Sample {
        std::array<double, 6> basis{};
        double value = 0.0;
        double weight = 1.0;
    };
    std::vector<Sample> samples;
    samples.reserve(static_cast<std::size_t>((x1 - x0 + 1) * (y1 - y0 + 1)));
    const double coordinateScale = std::max(1.0, annulusOuter);
    for (int y = y0; y <= y1; ++y) {
        for (int x = x0; x <= x1; ++x) {
            const int k = indexOf(x, y, grid.width);
            if (!grid.valid[k] || !std::isfinite(input[static_cast<std::size_t>(k)])) continue;
            const double dx = x - centerX;
            const double dy = y - centerY;
            const double distance = std::hypot(dx, dy);
            if (distance < annulusInner || distance > annulusOuter) continue;
            const double xn = dx / coordinateScale;
            const double yn = dy / coordinateScale;
            Sample sample;
            sample.basis = {1.0, xn, yn, xn * xn, xn * yn, yn * yn};
            sample.value = input[static_cast<std::size_t>(k)];
            samples.push_back(sample);
        }
    }
    if (samples.size() < 48U) return false;

    for (int iteration = 0; iteration < 3; ++iteration) {
        checkCancelled(cancelled);
        double matrix[6][6]{};
        double rhs[6]{};
        for (const Sample& sample : samples) {
            for (int i = 0; i < 6; ++i) {
                rhs[i] += sample.weight * sample.basis[i] * sample.value;
                for (int j = 0; j < 6; ++j) {
                    matrix[i][j] += sample.weight * sample.basis[i] * sample.basis[j];
                }
            }
        }
        try {
            coefficients = solve6(matrix, rhs);
        } catch (const std::exception&) {
            return false;
        }

        std::vector<double> absoluteResidual;
        absoluteResidual.reserve(samples.size());
        for (const Sample& sample : samples) {
            double fitted = 0.0;
            for (int i = 0; i < 6; ++i) fitted += coefficients[i] * sample.basis[i];
            absoluteResidual.push_back(std::abs(sample.value - fitted));
        }
        const double robustSigma = 1.4826 * median(std::move(absoluteResidual)) + 1e-30;
        const double huberLimit = 2.8 * robustSigma;
        for (Sample& sample : samples) {
            double fitted = 0.0;
            for (int i = 0; i < 6; ++i) fitted += coefficients[i] * sample.basis[i];
            const double residual = std::abs(sample.value - fitted);
            sample.weight = residual <= huberLimit ? 1.0 : huberLimit / residual;
        }
    }
    return true;
}

double evaluateSpotBackground(const std::array<double, 6>& coefficients,
                              double dx,
                              double dy,
                              double scale) {
    const double xn = dx / std::max(1.0, scale);
    const double yn = dy / std::max(1.0, scale);
    return coefficients[0]
        + coefficients[1] * xn
        + coefficients[2] * yn
        + coefficients[3] * xn * xn
        + coefficients[4] * xn * yn
        + coefficients[5] * yn * yn;
}

SpotRepairOutput repairLocalCircularSpots(const ZygoGrid& grid,
                                          const std::vector<double>& input,
                                          const ProcessingParameters& parameters,
                                          const CancelCallback& cancelled) {
    SpotRepairOutput result;
    result.values = input;
    if (!parameters.enableLocalSpotRepair || parameters.localSpotRegions.empty()) return result;

    const double strength = std::clamp(parameters.spotRepairStrength, 0.0, 1.0);
    const int iterations = std::clamp(parameters.spotHarmonicIterations, 20, 2000);
    for (const SpotRegion& region : parameters.localSpotRegions) {
        checkCancelled(cancelled);
        const double centerX = region.x - grid.x0;
        const double centerY = region.y - grid.y0;
        const double radius = std::clamp(region.radius, 2.0, 120.0);
        if (centerX + radius < 0.0 || centerX - radius >= grid.width
            || centerY + radius < 0.0 || centerY - radius >= grid.height) {
            ++result.skipped;
            continue;
        }

        std::array<double, 6> coefficients{};
        if (!fitSpotAnnularBackground(
                grid, result.values, centerX, centerY, radius,
                parameters.spotBlendWidthPixels, coefficients, cancelled)) {
            ++result.skipped;
            continue;
        }

        const double outer = radius + 2.0;
        const int x0 = std::max(0, static_cast<int>(std::floor(centerX - outer)));
        const int x1 = std::min(grid.width - 1, static_cast<int>(std::ceil(centerX + outer)));
        const int y0 = std::max(0, static_cast<int>(std::floor(centerY - outer)));
        const int y1 = std::min(grid.height - 1, static_cast<int>(std::ceil(centerY + outer)));
        const int boxWidth = x1 - x0 + 1;
        const int boxHeight = y1 - y0 + 1;
        if (boxWidth < 3 || boxHeight < 3) {
            ++result.skipped;
            continue;
        }

        std::vector<double> localResidual(static_cast<std::size_t>(boxWidth * boxHeight), 0.0);
        std::vector<std::uint8_t> hole(static_cast<std::size_t>(boxWidth * boxHeight), 0);
        std::vector<std::uint8_t> usable(static_cast<std::size_t>(boxWidth * boxHeight), 0);
        const double fitScale = radius + std::max(8.0, 0.85 * radius);
        int holePoints = 0;
        for (int yy = 0; yy < boxHeight; ++yy) {
            const int y = y0 + yy;
            for (int xx = 0; xx < boxWidth; ++xx) {
                const int x = x0 + xx;
                const int global = indexOf(x, y, grid.width);
                const int local = indexOf(xx, yy, boxWidth);
                if (!grid.valid[global] || !std::isfinite(result.values[static_cast<std::size_t>(global)])) continue;
                usable[static_cast<std::size_t>(local)] = 1;
                const double dx = x - centerX;
                const double dy = y - centerY;
                const double background = evaluateSpotBackground(coefficients, dx, dy, fitScale);
                localResidual[static_cast<std::size_t>(local)] =
                    result.values[static_cast<std::size_t>(global)] - background;
                if (std::hypot(dx, dy) <= radius) {
                    hole[static_cast<std::size_t>(local)] = 1;
                    localResidual[static_cast<std::size_t>(local)] = 0.0;
                    ++holePoints;
                }
            }
        }
        if (holePoints < 8) {
            ++result.skipped;
            continue;
        }

        // Harmonic interpolation of the residual relative to the robust local
        // quadratic background. Boundary samples stay fixed; only the marked
        // circular interior is relaxed. Red-black Gauss-Seidel converges fast
        // for these small regions and avoids introducing a flat disk.
        for (int iteration = 0; iteration < iterations; ++iteration) {
            if ((iteration & 31) == 0) checkCancelled(cancelled);
            double maximumChange = 0.0;
            for (int parity = 0; parity < 2; ++parity) {
                for (int yy = 1; yy + 1 < boxHeight; ++yy) {
                    for (int xx = 1; xx + 1 < boxWidth; ++xx) {
                        if (((xx + yy) & 1) != parity) continue;
                        const int local = indexOf(xx, yy, boxWidth);
                        if (!hole[static_cast<std::size_t>(local)]
                            || !usable[static_cast<std::size_t>(local)]) continue;
                        double sum = 0.0;
                        int count = 0;
                        const int neighbors[4] = {
                            indexOf(xx - 1, yy, boxWidth),
                            indexOf(xx + 1, yy, boxWidth),
                            indexOf(xx, yy - 1, boxWidth),
                            indexOf(xx, yy + 1, boxWidth)};
                        for (const int neighbor : neighbors) {
                            if (!usable[static_cast<std::size_t>(neighbor)]) continue;
                            sum += localResidual[static_cast<std::size_t>(neighbor)];
                            ++count;
                        }
                        if (count == 0) continue;
                        const double updated = sum / count;
                        maximumChange = std::max(maximumChange,
                            std::abs(updated - localResidual[static_cast<std::size_t>(local)]));
                        localResidual[static_cast<std::size_t>(local)] = updated;
                    }
                }
            }
            if (maximumChange < 1e-12) break;
        }

        const double blendWidth = std::clamp(
            parameters.spotBlendWidthPixels, 0.0, std::max(0.0, radius - 0.5));
        const double fullRepairRadius = std::max(0.0, radius - blendWidth);
        for (int yy = 0; yy < boxHeight; ++yy) {
            const int y = y0 + yy;
            for (int xx = 0; xx < boxWidth; ++xx) {
                const int x = x0 + xx;
                const int global = indexOf(x, y, grid.width);
                const int local = indexOf(xx, yy, boxWidth);
                if (!hole[static_cast<std::size_t>(local)]
                    || !usable[static_cast<std::size_t>(local)]) continue;
                const double dx = x - centerX;
                const double dy = y - centerY;
                const double distance = std::hypot(dx, dy);
                double blend = strength;
                if (blendWidth > 0.0 && distance > fullRepairRadius) {
                    blend *= smoothstep((radius - distance) / blendWidth);
                }
                const double background = evaluateSpotBackground(coefficients, dx, dy, fitScale);
                const double repaired = background + localResidual[static_cast<std::size_t>(local)];
                result.values[static_cast<std::size_t>(global)] =
                    (1.0 - blend) * result.values[static_cast<std::size_t>(global)]
                    + blend * repaired;
            }
        }
        ++result.repaired;
    }
    return result;
}

std::vector<double> preserveLowOrderRemoval(const ZygoGrid& grid,
                                            const std::vector<double>& originalResidual,
                                            const std::vector<double>& filteredResidual,
                                            const CancelCallback& cancelled) {
    if (originalResidual.size() != filteredResidual.size()) return filteredResidual;
    ZygoGrid componentGrid = grid;
    componentGrid.z.assign(originalResidual.size(), 0.0);
    for (std::size_t k = 0; k < originalResidual.size(); ++k) {
        if (grid.valid[k]) componentGrid.z[k] = originalResidual[k] - filteredResidual[k];
    }
    const Detrended component = removeQuadratic(componentGrid, cancelled);
    std::vector<double> output = originalResidual;
    for (std::size_t k = 0; k < output.size(); ++k) {
        if (grid.valid[k]) output[k] -= component.residual[k];
    }
    return output;
}

std::vector<std::pair<double, double>> completeDeepResidualBands(
    std::vector<std::pair<double, double>> localBands,
    const std::vector<std::pair<double, double>>& globalRingBands,
    const ProcessingParameters& parameters,
    std::vector<std::pair<double, double>>* addedBands = nullptr) {
    if (!parameters.deepCoherentSuppression
        || !parameters.completeResidualBands
        || localBands.empty()) {
        return localBands;
    }
    std::sort(localBands.begin(), localBands.end());
    std::vector<std::pair<double, double>> additions;

    // The polar stage removes only the globally axisymmetric m=0 component.
    // Mixed data can still contain local arcs in the same low-frequency
    // region. Add an overlapping local shoulder between the ring band and the
    // first reliable local band.
    if (!globalRingBands.empty()) {
        double ringLow = globalRingBands.front().first;
        double ringHigh = globalRingBands.front().second;
        for (const auto& band : globalRingBands) {
            ringLow = std::min(ringLow, band.first);
            ringHigh = std::max(ringHigh, band.second);
        }
        const double shoulderLow = std::max(8.0, ringLow + 6.0);
        const double shoulderHigh = std::min(localBands.front().first - 1.0, ringHigh + 6.0);
        if (shoulderHigh >= shoulderLow + 4.0) {
            additions.emplace_back(std::floor(shoulderLow + 0.5),
                                   std::ceil(shoulderHigh - 0.5));
        }
    }

    // A chirped or curved fringe often appears as two strong lobes separated
    // by a modest valley. Keep the lobes separate for angular statistics, but
    // add a dedicated gap band so the residual shoulder is also processed.
    const std::vector<std::pair<double, double>> original = localBands;
    for (std::size_t i = 0; i + 1 < original.size(); ++i) {
        const double gap = original[i + 1].first - original[i].second;
        if (gap >= 6.0 && gap <= 28.0) {
            const double low = original[i].second + 2.0;
            const double high = original[i + 1].first - 2.0;
            if (high >= low + 4.0) additions.emplace_back(low, high);
        }
    }

    for (const auto& addition : additions) {
        bool overlaps = false;
        for (const auto& band : localBands) {
            if (addition.second >= band.first && addition.first <= band.second) {
                overlaps = true;
                break;
            }
        }
        if (!overlaps) localBands.push_back(addition);
    }
    std::sort(localBands.begin(), localBands.end());
    if (addedBands) *addedBands = additions;
    return localBands;
}

double calibrateNarrowBandThreshold(const ZygoGrid& source,
                                    const Detrended& detrended,
                                    const ProcessingParameters& parameters,
                                    const std::vector<std::pair<double, double>>& excludedBands,
                                    const CancelCallback& cancelled) {
    const int aperture = std::min(source.width, source.height);
    const int patch = adjustedPowerOfTwoPatch(parameters.referencePatch, aperture);
    const double strideFraction = parameters.referenceStride
        / static_cast<double>(std::max(1, parameters.referencePatch));
    const int stride = std::clamp(
        static_cast<int>(std::lround(patch * strideFraction)), 1, patch);
    std::vector<double> scores = collectReferencePeakScores(
        source,
        detrended.residual,
        patch,
        stride,
        parameters.referenceFrequencyMin,
        parameters.referenceFrequencyMax,
        excludedBands,
        cancelled);
    if (scores.empty()) throw std::runtime_error("no valid patches were found for threshold calibration");
    const double q = std::clamp(parameters.referenceQuantile, 0.0, 1.0);
    const std::size_t index = static_cast<std::size_t>(q * (scores.size() - 1));
    std::nth_element(scores.begin(), scores.begin() + static_cast<std::ptrdiff_t>(index), scores.end());
    return std::clamp(scores[index], 1.0, 6.0);
}

struct SpotIntegralImage {
    int stride = 0;
    std::vector<double> sum;
    std::vector<double> weight;
};

SpotIntegralImage makeSpotIntegralImage(const ZygoGrid& grid,
                                        const std::vector<double>& input,
                                        const CancelCallback& cancelled) {
    SpotIntegralImage integral;
    integral.stride = grid.width + 1;
    const std::size_t size = static_cast<std::size_t>(grid.width + 1) * (grid.height + 1);
    integral.sum.assign(size, 0.0);
    integral.weight.assign(size, 0.0);
    for (int y = 0; y < grid.height; ++y) {
        if ((y & 127) == 0) checkCancelled(cancelled);
        double rowSum = 0.0;
        double rowWeight = 0.0;
        for (int x = 0; x < grid.width; ++x) {
            const int k = indexOf(x, y, grid.width);
            if (grid.valid[static_cast<std::size_t>(k)]
                && std::isfinite(input[static_cast<std::size_t>(k)])) {
                rowSum += input[static_cast<std::size_t>(k)];
                rowWeight += 1.0;
            }
            const std::size_t q = static_cast<std::size_t>(y + 1) * integral.stride + (x + 1);
            const std::size_t above = static_cast<std::size_t>(y) * integral.stride + (x + 1);
            integral.sum[q] = integral.sum[above] + rowSum;
            integral.weight[q] = integral.weight[above] + rowWeight;
        }
    }
    return integral;
}

double integralRectangle(const std::vector<double>& integral,
                         int stride,
                         int x0,
                         int y0,
                         int x1,
                         int y1) {
    const std::size_t a = static_cast<std::size_t>(y0) * stride + x0;
    const std::size_t b = static_cast<std::size_t>(y0) * stride + x1;
    const std::size_t c = static_cast<std::size_t>(y1) * stride + x0;
    const std::size_t d = static_cast<std::size_t>(y1) * stride + x1;
    return integral[d] - integral[b] - integral[c] + integral[a];
}

std::vector<double> maskedBoxMean(const ZygoGrid& grid,
                                  const SpotIntegralImage& integral,
                                  int radius,
                                  const CancelCallback& cancelled) {
    const std::size_t count = static_cast<std::size_t>(grid.width) * grid.height;
    std::vector<double> output(count, std::numeric_limits<double>::quiet_NaN());
    radius = std::max(1, radius);
    for (int y = 0; y < grid.height; ++y) {
        if ((y & 127) == 0) checkCancelled(cancelled);
        const int y0 = std::max(0, y - radius);
        const int y1 = std::min(grid.height, y + radius + 1);
        for (int x = 0; x < grid.width; ++x) {
            const int k = indexOf(x, y, grid.width);
            if (!grid.valid[static_cast<std::size_t>(k)]) continue;
            const int x0 = std::max(0, x - radius);
            const int x1 = std::min(grid.width, x + radius + 1);
            const double weight = integralRectangle(
                integral.weight, integral.stride, x0, y0, x1, y1);
            const double area = static_cast<double>((x1 - x0) * (y1 - y0));
            if (weight < 0.55 * area) continue;
            const double sum = integralRectangle(
                integral.sum, integral.stride, x0, y0, x1, y1);
            output[static_cast<std::size_t>(k)] = sum / std::max(1.0, weight);
        }
    }
    return output;
}

double spotRadialSymmetryScore(const ZygoGrid& grid,
                               const std::vector<double>& input,
                               double centerX,
                               double centerY,
                               double candidateRadius) {
    const int radius = std::clamp(
        static_cast<int>(std::ceil(std::max(7.0, 1.8 * candidateRadius))), 7, 90);
    const int x0 = std::max(0, static_cast<int>(std::floor(centerX - radius)));
    const int x1 = std::min(grid.width - 1, static_cast<int>(std::ceil(centerX + radius)));
    const int y0 = std::max(0, static_cast<int>(std::floor(centerY - radius)));
    const int y1 = std::min(grid.height - 1, static_cast<int>(std::ceil(centerY + radius)));
    std::vector<double> outer;
    int validInside = 0;
    int totalInside = 0;
    for (int y = y0; y <= y1; ++y) {
        for (int x = x0; x <= x1; ++x) {
            const double distance = std::hypot(x - centerX, y - centerY);
            if (distance > radius) continue;
            ++totalInside;
            const int k = indexOf(x, y, grid.width);
            if (!grid.valid[static_cast<std::size_t>(k)]
                || !std::isfinite(input[static_cast<std::size_t>(k)])) continue;
            ++validInside;
            if (distance >= 0.72 * radius) outer.push_back(input[static_cast<std::size_t>(k)]);
        }
    }
    if (totalInside <= 0 || validInside < 0.68 * totalInside || outer.size() < 16U) return 0.0;
    const double baseline = median(std::move(outer));
    std::vector<double> radialSum(static_cast<std::size_t>(radius + 1), 0.0);
    std::vector<int> radialCount(static_cast<std::size_t>(radius + 1), 0);
    double totalEnergy = 0.0;
    for (int y = y0; y <= y1; ++y) {
        for (int x = x0; x <= x1; ++x) {
            const double distance = std::hypot(x - centerX, y - centerY);
            if (distance > radius) continue;
            const int k = indexOf(x, y, grid.width);
            if (!grid.valid[static_cast<std::size_t>(k)]
                || !std::isfinite(input[static_cast<std::size_t>(k)])) continue;
            const int bin = std::clamp(static_cast<int>(std::floor(distance)), 0, radius);
            const double value = input[static_cast<std::size_t>(k)] - baseline;
            radialSum[static_cast<std::size_t>(bin)] += value;
            ++radialCount[static_cast<std::size_t>(bin)];
            totalEnergy += value * value;
        }
    }
    if (totalEnergy <= 1e-30) return 0.0;
    double radialEnergy = 0.0;
    for (int r = 0; r <= radius; ++r) {
        const int count = radialCount[static_cast<std::size_t>(r)];
        if (count <= 0) continue;
        const double mean = radialSum[static_cast<std::size_t>(r)] / count;
        radialEnergy += count * mean * mean;
    }
    return std::clamp(radialEnergy / totalEnergy, 0.0, 1.0);
}

struct AutomaticSpotCandidate {
    double x = 0.0;
    double y = 0.0;
    double radius = 0.0;
    double score = 0.0;
};

std::vector<SpotRegion> detectCircularSpotsInternal(
    const ZygoGrid& grid,
    const std::vector<double>& input,
    const SpotDetectionParameters& parameters,
    const ProgressCallback& progress,
    const LogCallback& log,
    const CancelCallback& cancelled) {
    if (input.size() != grid.z.size()) {
        throw std::runtime_error("spot detection input size does not match grid");
    }
    const int minimumRadius = std::clamp(parameters.minimumRadiusPixels, 2, 80);
    const int maximumRadius = std::clamp(parameters.maximumRadiusPixels, minimumRadius, 120);
    const double thresholdSigma = std::clamp(parameters.thresholdSigma, 1.5, 12.0);
    const double minimumSymmetry = std::clamp(parameters.minimumRadialSymmetry, 0.0, 0.95);
    const int maximumCount = std::clamp(parameters.maximumCount, 1, 2000);
    const double padding = std::clamp(parameters.radiusPaddingPixels, 0.0, 24.0);

    emitProgress(progress, 3, "building spot detector");
    const SpotIntegralImage integral = makeSpotIntegralImage(grid, input, cancelled);
    constexpr int scaleCount = 6;
    const double scaleMinimum = std::max(1.0, minimumRadius / 2.2);
    const double scaleMaximum = std::max(scaleMinimum, maximumRadius / 2.2);
    std::vector<AutomaticSpotCandidate> candidates;

    for (int scaleIndex = 0; scaleIndex < scaleCount; ++scaleIndex) {
        checkCancelled(cancelled);
        const double t = scaleCount > 1
            ? scaleIndex / static_cast<double>(scaleCount - 1) : 0.0;
        const double scale = scaleMinimum * std::pow(scaleMaximum / scaleMinimum, t);
        const int narrowRadius = std::max(1, static_cast<int>(std::lround(1.15 * scale)));
        const int broadRadius = std::max(narrowRadius + 1,
            static_cast<int>(std::lround(2.25 * scale)));
        const std::vector<double> narrow = maskedBoxMean(grid, integral, narrowRadius, cancelled);
        const std::vector<double> broad = maskedBoxMean(grid, integral, broadRadius, cancelled);
        std::vector<double> dog(input.size(), std::numeric_limits<double>::quiet_NaN());
        std::vector<double> finite;
        finite.reserve(input.size() / 2);
        for (std::size_t k = 0; k < input.size(); ++k) {
            if (grid.valid[k] && std::isfinite(narrow[k]) && std::isfinite(broad[k])) {
                dog[k] = narrow[k] - broad[k];
                finite.push_back(dog[k]);
            }
        }
        if (finite.size() < 64U) continue;
        const double center = median(finite);
        for (double& value : finite) value = std::abs(value - center);
        const double sigma = 1.4826 * median(std::move(finite)) + 1e-30;
        const double candidateRadius = std::clamp(2.2 * scale + padding,
            static_cast<double>(minimumRadius), static_cast<double>(maximumRadius));

        for (int y = 1; y + 1 < grid.height; ++y) {
            if ((y & 127) == 0) checkCancelled(cancelled);
            for (int x = 1; x + 1 < grid.width; ++x) {
                const int k = indexOf(x, y, grid.width);
                if (!grid.valid[static_cast<std::size_t>(k)]
                    || !std::isfinite(dog[static_cast<std::size_t>(k)])) continue;
                const double normalized = std::abs(dog[static_cast<std::size_t>(k)] - center) / sigma;
                if (normalized < thresholdSigma) continue;
                bool localMaximum = true;
                for (int dy = -1; dy <= 1 && localMaximum; ++dy) {
                    for (int dx = -1; dx <= 1; ++dx) {
                        if (dx == 0 && dy == 0) continue;
                        const int q = indexOf(x + dx, y + dy, grid.width);
                        if (!std::isfinite(dog[static_cast<std::size_t>(q)])) continue;
                        const double other = std::abs(dog[static_cast<std::size_t>(q)] - center) / sigma;
                        if (other > normalized) {
                            localMaximum = false;
                            break;
                        }
                    }
                }
                if (!localMaximum) continue;
                const double symmetry = spotRadialSymmetryScore(
                    grid, input, x, y, candidateRadius);
                if (symmetry < minimumSymmetry) continue;
                candidates.push_back({static_cast<double>(x), static_cast<double>(y),
                    candidateRadius, normalized * (0.5 + symmetry)});
            }
        }
        emitProgress(progress, 10 + 13 * (scaleIndex + 1), "detecting circular spots");
    }

    std::sort(candidates.begin(), candidates.end(),
              [](const AutomaticSpotCandidate& a, const AutomaticSpotCandidate& b) {
                  return a.score > b.score;
              });
    std::vector<SpotRegion> detected;
    for (const AutomaticSpotCandidate& candidate : candidates) {
        bool merged = false;
        for (SpotRegion& region : detected) {
            const double distance = std::hypot(
                candidate.x - (region.x - grid.x0),
                candidate.y - (region.y - grid.y0));
            if (distance <= 0.62 * (candidate.radius + region.radius)) {
                region.radius = std::min<double>(maximumRadius,
                    std::max(region.radius, distance + candidate.radius));
                merged = true;
                break;
            }
        }
        if (!merged) {
            detected.push_back({candidate.x + grid.x0,
                                candidate.y + grid.y0,
                                candidate.radius});
            if (static_cast<int>(detected.size()) >= maximumCount) break;
        }
    }
    emitProgress(progress, 100, "circular-spot detection completed");
    emitLog(log, "Automatic circular-spot candidates: " + std::to_string(detected.size()));
    return detected;
}

} // namespace

DataSetResult buildPreviewDataSet(
    const std::string& targetPath,
    int radialPsdSize,
    ProgressCallback progress,
    LogCallback log,
    CancelCallback cancelled) {
    if (targetPath.empty()) throw std::runtime_error("target XYZ path is required");
    emitProgress(progress, 5, "reading target XYZ for preview");
    ZygoGrid target = readZygoXYZ(targetPath);
    emitLog(log, "Preview target: " + std::to_string(target.width) + " x "
                 + std::to_string(target.height));
    emitProgress(progress, 35, "removing quadratic figure for preview");
    const Detrended detrended = removeQuadratic(target, cancelled);
    emitProgress(progress, 60, "calculating preview metrics and spectrum");
    std::vector<double> unchanged = detrended.residual;
    DataSetResult result = makeResult(
        std::filesystem::u8path(targetPath).stem().u8string(),
        std::move(target),
        detrended,
        std::move(unchanged),
        radialPsdSize,
        cancelled);
    emitProgress(progress, 100, "preview loaded");
    return result;
}

std::vector<SpotRegion> detectCircularSpots(
    const ZygoGrid& grid,
    const std::vector<double>& residual,
    const SpotDetectionParameters& parameters,
    ProgressCallback progress,
    LogCallback log,
    CancelCallback cancelled) {
    return detectCircularSpotsInternal(
        grid, residual, parameters, progress, log, cancelled);
}

ArtifactAnalysisResult analyzeArtifacts(
    const std::string& referencePath,
    const std::string& targetPath,
    const ProcessingParameters& parameters,
    ProgressCallback progress,
    LogCallback log,
    CancelCallback cancelled) {
    if (targetPath.empty()) throw std::runtime_error("target XYZ path is required");
    emitProgress(progress, 2, "reading target XYZ for artifact analysis");
    const ZygoGrid target = readZygoXYZ(targetPath);
    const Detrended targetDetrended = removeQuadratic(target, cancelled);

    ArtifactAnalysisResult result;
    result.usedReference = !referencePath.empty();
    if (!referencePath.empty()) {
        const BandDetectionResult local = detect1003FrequencyBands(
            referencePath,
            targetPath,
            parameters,
            [progress](int value, const std::string& text) {
                emitProgress(progress, 5 + static_cast<int>(0.65 * value), text);
            },
            log,
            cancelled);
        result.localPeriodicBands = local.bands;
        result.localConfidenceDb = local.strongestExcessDb;
    } else {
        const BandDetectionResult local = detectSelfReferencedLocalBands(
            target, targetDetrended, parameters, progress, log, cancelled);
        result.localPeriodicBands = local.bands;
        result.localConfidenceDb = local.strongestExcessDb;
    }

    double referenceRatio = 0.0;
    if (!referencePath.empty()) {
        emitProgress(progress, 82, "analyzing optional reference radial symmetry");
        const ZygoGrid reference = readZygoXYZ(referencePath);
        const Detrended referenceDetrended = removeQuadratic(reference, cancelled);
        referenceRatio = buildRadialAnalysis(reference, referenceDetrended.residual, cancelled)
                             .axisymmetricRatio;
    }
    result.referenceAxisymmetricRatio = referenceRatio;
    emitProgress(progress, 88, "detecting global concentric-ring component");
    result.globalRingBands = detectGlobalRingBands(
        target,
        targetDetrended,
        parameters,
        referenceRatio,
        result.axisymmetricRatio,
        result.ringCenterX,
        result.ringCenterY,
        cancelled);
    std::vector<std::pair<double, double>> completedBands;
    result.localPeriodicBands = completeDeepResidualBands(
        result.localPeriodicBands,
        result.globalRingBands,
        parameters,
        &completedBands);
    if (!completedBands.empty()) {
        emitLog(log, "Deep residual-band completion added: "
                     + bandsToText(completedBands) + " cycles/aperture");
    }
    const auto apertureCenter = validCentroid(target);
    result.ringCenterOffsetPixels = std::hypot(
        result.ringCenterX - apertureCenter.first,
        result.ringCenterY - apertureCenter.second);

    std::ostringstream summary;
    if (!result.localPeriodicBands.empty() && !result.globalRingBands.empty()) {
        summary << "Mixed artifacts detected: local periodic/ring texture "
                << bandsToText(result.localPeriodicBands)
                << " and global concentric-ring component "
                << bandsToText(result.globalRingBands) << " cycles/aperture.";
    } else if (!result.localPeriodicBands.empty()) {
        summary << "Local periodic or local-ring texture detected: "
                << bandsToText(result.localPeriodicBands) << " cycles/aperture.";
    } else if (!result.globalRingBands.empty()) {
        summary << "Global concentric-ring component detected: "
                << bandsToText(result.globalRingBands) << " cycles/aperture.";
    } else {
        summary << "No sufficiently reliable periodic artifact band was detected.";
    }
    summary << " Axisymmetric RMS ratio: " << std::fixed << std::setprecision(3)
            << result.axisymmetricRatio;
    if (!result.globalRingBands.empty()) {
        summary << ". Estimated ring center offset: " << std::setprecision(1)
                << result.ringCenterOffsetPixels << " pixels";
    }
    if (!referencePath.empty()) {
        summary << " (reference " << result.referenceAxisymmetricRatio << ").";
    } else {
        summary << ". No reference was supplied; local bands are conservative self-referenced candidates.";
    }
    result.summary = summary.str();
    emitLog(log, result.summary);
    emitProgress(progress, 100, "artifact analysis completed");
    return result;
}

ProcessingResult processSingle(
    const ProcessingRequest& request,
    ProgressCallback progress,
    LogCallback log,
    CancelCallback cancelled) {
    if (request.targetPath.empty()) throw std::runtime_error("target XYZ path is required");
    if (request.outputPath.empty()) throw std::runtime_error("output XYZ path is required");
    if (request.parameters.stftPatch <= 0
        || (request.parameters.stftPatch & (request.parameters.stftPatch - 1)) != 0) {
        throw std::runtime_error("local FFT patch size must be a positive power of two");
    }
    if (request.parameters.stftStride <= 0
        || request.parameters.stftStride > request.parameters.stftPatch) {
        throw std::runtime_error("local FFT stride is invalid");
    }
    if (request.parameters.enableLocalFrftAssist) {
        if (request.parameters.frftProfileSamples < 32
            || request.parameters.frftProfileSamples > 128) {
            throw std::runtime_error("FrFT profile samples must be in the range 32..128");
        }
        if (request.parameters.frftAlphaStep <= 0.0
            || request.parameters.frftAlphaMax < request.parameters.frftAlphaMin) {
            throw std::runtime_error("FrFT alpha scan range is invalid");
        }
    }
    if (request.parameters.enableLocalSpotRepair) {
        if (request.parameters.spotBlendWidthPixels < 0.0
            || request.parameters.spotBlendWidthPixels > 40.0) {
            throw std::runtime_error("spot blend width must be in the range 0..40 pixels");
        }
        if (request.parameters.spotRepairStrength < 0.0
            || request.parameters.spotRepairStrength > 1.0) {
            throw std::runtime_error("spot repair strength must be in the range 0..1");
        }
        for (const SpotRegion& region : request.parameters.localSpotRegions) {
            if (!std::isfinite(region.x) || !std::isfinite(region.y)
                || !std::isfinite(region.radius)
                || region.radius < 2.0 || region.radius > 120.0) {
                throw std::runtime_error("spot region coordinates/radius are invalid");
            }
        }
    }

    emitProgress(progress, 2, "reading target XYZ");
    ZygoGrid originalTarget = readZygoXYZ(request.targetPath);
    ZygoGrid target = originalTarget;
    emitLog(log, "Target: " + std::to_string(target.width) + " x " + std::to_string(target.height));
    const bool temporarilyMaskSpots = request.parameters.enableLocalSpotRepair
        && request.parameters.spotMaskAsNoData
        && !request.parameters.localSpotRegions.empty();
    if (temporarilyMaskSpots) {
        const int masked = applyCircularSpotMask(
            target, request.parameters.localSpotRegions, cancelled);
        emitLog(log, "Local circular spots temporarily excluded from analysis: "
                     + std::to_string(masked)
                     + " pixels. They will be interpolated and restored before output.");
    }
    emitProgress(progress, 8, "removing quadratic figure");
    Detrended targetDetrended = removeQuadratic(target, cancelled);

    // Build the before/after display detrending from the clean trend estimated on
    // the analysis grid, but preserve the original spot samples in the before view.
    // This lets users see what was replaced while the final grid remains complete.
    Detrended displayDetrended = targetDetrended;
    for (std::size_t k = 0; k < displayDetrended.residual.size(); ++k) {
        if (originalTarget.valid[k] && std::isfinite(originalTarget.z[k])) {
            displayDetrended.residual[k] = originalTarget.z[k] - displayDetrended.trend[k];
        } else {
            displayDetrended.residual[k] = 0.0;
        }
    }

    ProcessingResult result;
    ProcessingParameters parameters = request.parameters;
    result.analysis.usedReference = !request.referencePath.empty();
    const bool needLocal = request.enableLocalPeriodicFilter
        && parameters.localPeriodicBands.empty();
    const bool needRing = request.enableGlobalRingFilter
        && parameters.globalRingBands.empty();
    if (request.autoDetectMissingBands && (needLocal || needRing)) {
        emitProgress(progress, 12, "automatically analyzing missing artifact bands");
        result.analysis = analyzeArtifacts(
            request.referencePath,
            request.targetPath,
            parameters,
            [progress](int value, const std::string& text) {
                emitProgress(progress, 12 + static_cast<int>(0.30 * value), text);
            },
            log,
            cancelled);
        if (needLocal) parameters.localPeriodicBands = result.analysis.localPeriodicBands;
        if (needRing) parameters.globalRingBands = result.analysis.globalRingBands;
    } else {
        result.analysis.localPeriodicBands = parameters.localPeriodicBands;
        result.analysis.globalRingBands = parameters.globalRingBands;
        result.analysis.summary = "Using manually supplied artifact bands.";
    }

    // Keep the analysis object synchronized with the actual bands used. Manual
    // entries take precedence; automatic analysis only fills missing bands.
    std::vector<std::pair<double, double>> completedBands;
    parameters.localPeriodicBands = completeDeepResidualBands(
        parameters.localPeriodicBands,
        parameters.globalRingBands,
        parameters,
        &completedBands);
    if (!completedBands.empty()) {
        emitLog(log, "Deep residual-band completion added: "
                     + bandsToText(completedBands) + " cycles/aperture");
    }
    result.analysis.localPeriodicBands = parameters.localPeriodicBands;
    result.analysis.globalRingBands = parameters.globalRingBands;

    std::vector<double> afterRing = targetDetrended.residual;
    if (request.enableGlobalRingFilter && !parameters.globalRingBands.empty()) {
        emitProgress(progress, 45, "filtering global concentric-ring component");
        emitLog(log, "Global ring bands: " + bandsToText(parameters.globalRingBands)
                     + " cycles/aperture");
        emitLog(log, std::string("Ring-center optimization: ")
                     + (parameters.optimizeRingCenter ? "enabled" : "disabled")
                     + ", passes: " + std::to_string(std::clamp(parameters.ringPasses, 1, 3)));
        afterRing = polarRingFilterMulti(
            target,
            targetDetrended.residual,
            parameters.globalRingBands,
            parameters,
            cancelled);
    } else {
        emitLog(log, "Global concentric-ring stage skipped.");
    }

    std::vector<double> finalResidual = afterRing;
    if (request.enableLocalPeriodicFilter && !parameters.localPeriodicBands.empty()) {
        emitProgress(progress, 52, "calibrating local narrow-band threshold");
        if (!request.referencePath.empty()) {
            const ZygoGrid reference = readZygoXYZ(request.referencePath);
            const Detrended referenceDetrended = removeQuadratic(reference, cancelled);
            result.narrowBandThresholdDb = calibrateNarrowBandThreshold(
                reference, referenceDetrended, parameters, {}, cancelled);
            result.thresholdFromReference = true;
        } else {
            // In self-referenced mode, exclude the detected artifact bands from
            // threshold calibration so the artifact does not raise its own threshold.
            result.narrowBandThresholdDb = calibrateNarrowBandThreshold(
                target, targetDetrended, parameters, parameters.localPeriodicBands, cancelled);
            result.thresholdFromReference = false;
        }
        emitLog(log, std::string(result.thresholdFromReference
                     ? "Reference-calibrated narrow-band threshold: "
                     : "Self-calibrated narrow-band threshold: ")
                     + std::to_string(result.narrowBandThresholdDb) + " dB");
        emitLog(log, "Local periodic bands: " + bandsToText(parameters.localPeriodicBands)
                     + " cycles/aperture");
        emitLog(log, std::string("Deep coherent band suppression: ")
                     + (parameters.deepCoherentSuppression ? "enabled" : "disabled")
                     + ", floor max " + std::to_string(parameters.coherentFloorMaxDb) + " dB");
        emitLog(log, std::string("Local FrFT chirp assistance: ")
                     + (parameters.enableLocalFrftAssist ? "enabled" : "disabled")
                     + ", alpha " + std::to_string(parameters.frftAlphaMin)
                     + ".." + std::to_string(parameters.frftAlphaMax)
                     + ", minimum concentration gain "
                     + std::to_string(parameters.frftMinimumConcentrationGainDb) + " dB");
        const int aperture = std::min(target.width, target.height);
        const int basePatch = adjustedPowerOfTwoPatch(parameters.stftPatch, aperture);
        const double strideFraction = parameters.stftStride
            / static_cast<double>(std::max(1, parameters.stftPatch));
        const int baseStride = std::clamp(
            static_cast<int>(std::lround(basePatch * strideFraction)), 1, basePatch);
        const double baseThreshold = result.narrowBandThresholdDb + parameters.thresholdOffsetDb;
        finalResidual = afterRing;

        std::vector<std::pair<double, double>> lowFrequencyBands;
        for (const auto& band : parameters.localPeriodicBands) {
            if (band.first < 100.0) lowFrequencyBands.push_back(band);
        }
        const int coarsePatch = adjustedPowerOfTwoPatch(
            std::max(parameters.stftPatch * 2, 512), aperture);
        if (parameters.multiScaleLocal && coarsePatch > basePatch && !lowFrequencyBands.empty()) {
            const int coarseStride = std::clamp(
                static_cast<int>(std::lround(coarsePatch * strideFraction)), 1, coarsePatch);
            emitLog(log, "Multi-scale coarse local pass: patch "
                         + std::to_string(coarsePatch) + ", bands "
                         + bandsToText(lowFrequencyBands));
            finalResidual = stftAdaptiveNotch(
                target, finalResidual, coarsePatch, coarseStride, lowFrequencyBands,
                baseThreshold + 0.2, parameters.maxAttenuationDb * 0.75,
                parameters.localAttenuationScale * 0.85,
                parameters.localPeakDilationSigma,
                parameters.deepCoherentSuppression,
                parameters.coherentFloorMaxDb * 0.85,
                parameters.coherentFloorScale,
                parameters.coherentAngularThresholdDb,
                parameters.enableLocalFrftAssist,
                parameters.frftProfileSamples,
                parameters.frftAlphaMin,
                parameters.frftAlphaMax,
                parameters.frftAlphaStep,
                parameters.frftMinimumConcentrationGainDb,
                parameters.frftMaximumBandExpansion,
                parameters.frftDirectionHalfWidthDegrees,
                parameters.frftFloorMaxDb * 0.85,
                parameters.frftFloorScale,
                54, 64, "coarse-scale local periodic/ring filtering",
                progress, log, cancelled);
        }

        const int passes = std::clamp(parameters.localPasses, 1, 3);
        for (int pass = 0; pass < passes; ++pass) {
            const double passThreshold = baseThreshold
                + pass * parameters.secondPassThresholdDeltaDb;
            const double passScale = parameters.localAttenuationScale
                * (pass == 0 ? 1.0 : 0.75);
            const int begin = 64 + static_cast<int>(12.0 * pass / passes);
            const int end = 64 + static_cast<int>(12.0 * (pass + 1) / passes);
            emitLog(log, "Local adaptive pass " + std::to_string(pass + 1)
                         + "/" + std::to_string(passes)
                         + ": threshold " + std::to_string(passThreshold)
                         + " dB, attenuation scale " + std::to_string(passScale));
            finalResidual = stftAdaptiveNotch(
                target, finalResidual, basePatch, baseStride,
                parameters.localPeriodicBands, passThreshold,
                parameters.maxAttenuationDb, passScale,
                parameters.localPeakDilationSigma,
                parameters.deepCoherentSuppression,
                parameters.coherentFloorMaxDb,
                parameters.coherentFloorScale,
                parameters.coherentAngularThresholdDb,
                parameters.enableLocalFrftAssist,
                parameters.frftProfileSamples,
                parameters.frftAlphaMin,
                parameters.frftAlphaMax,
                parameters.frftAlphaStep,
                parameters.frftMinimumConcentrationGainDb,
                parameters.frftMaximumBandExpansion,
                parameters.frftDirectionHalfWidthDegrees,
                parameters.frftFloorMaxDb,
                parameters.frftFloorScale,
                begin, end,
                "iterative local periodic/ring filtering", progress, log, cancelled);
        }
    } else {
        emitLog(log, "Local periodic/ring stage skipped.");
    }

    const std::vector<double> afterLocalPeriodic = finalResidual;

    // Preserve low-order figure on the analysis grid before filling the marked
    // circles. This prevents the synthetic interpolated samples from influencing
    // piston/tilt/power/astigmatism restoration.
    std::vector<double> afterLowOrder = afterLocalPeriodic;
    if (parameters.preserveLowOrderFigure) {
        emitProgress(progress, 77, "preserving low-order figure terms");
        afterLowOrder = preserveLowOrderRemoval(
            target, targetDetrended.residual, afterLowOrder, cancelled);
        emitLog(log, "Low-order preservation enabled: piston, tilt, power and astigmatism are restored.");
    }

    // User-marked circular spots are always interpolated before output. When
    // spotMaskAsNoData is true they were only masked temporarily during analysis;
    // originalTarget restores their valid-mask status for repair and export.
    std::vector<double> afterSpotRepair = afterLowOrder;
    if (parameters.enableLocalSpotRepair
        && !parameters.localSpotRegions.empty()) {
        emitProgress(progress, 78, "interpolating marked local circular spots");
        const SpotRepairOutput spotRepair = repairLocalCircularSpots(
            originalTarget, afterLowOrder, parameters, cancelled);
        afterSpotRepair = spotRepair.values;
        finalResidual = afterSpotRepair;
        emitLog(log, "Local circular-spot interpolation: "
                     + std::to_string(spotRepair.repaired) + " repaired, "
                     + std::to_string(spotRepair.skipped) + " skipped."
                     + (temporarilyMaskSpots
                        ? " Temporary analysis masks were restored."
                        : ""));
    } else {
        finalResidual = afterLowOrder;
        emitLog(log, "Local circular-spot interpolation stage skipped.");
    }

    emitProgress(progress, 80, "calculating metrics and spectra");
    result.data = makeResult(
        std::filesystem::u8path(request.targetPath).stem().u8string(),
        std::move(originalTarget),
        displayDetrended,
        std::move(finalResidual),
        parameters.radialPsdSize,
        cancelled);
    result.data.removedGlobalRing.assign(result.data.removed.size(), 0.0);
    result.data.removedLocalPeriodic.assign(result.data.removed.size(), 0.0);
    result.data.removedLocalSpots.assign(result.data.removed.size(), 0.0);
    for (std::size_t k = 0; k < result.data.removed.size(); ++k) {
        if (!result.data.grid.valid[k]) continue;
        result.data.removedGlobalRing[k] = targetDetrended.residual[k] - afterRing[k];
        result.data.removedLocalPeriodic[k] = afterRing[k] - afterLocalPeriodic[k];

        // Show the actual user-marked spot content replaced by interpolation.
        // Outside marked circles this component stays zero. In temporary-mask
        // mode we compare the original measured residual with the final fill,
        // rather than showing the artificial zero used during analysis.
        const int x = static_cast<int>(k % static_cast<std::size_t>(result.data.grid.width));
        const int y = static_cast<int>(k / static_cast<std::size_t>(result.data.grid.width));
        bool insideMarkedSpot = false;
        for (const SpotRegion& region : parameters.localSpotRegions) {
            const double cx = region.x - result.data.grid.x0;
            const double cy = region.y - result.data.grid.y0;
            if (std::hypot(x - cx, y - cy) <= region.radius) {
                insideMarkedSpot = true;
                break;
            }
        }
        if (insideMarkedSpot) {
            result.data.removedLocalSpots[k] =
                displayDetrended.residual[k] - afterSpotRepair[k];
        }
    }

    emitProgress(progress, 92, "writing filtered XYZ");
    writeZygoXYZ(request.outputPath, result.data.grid, result.data.filteredFull);
    emitLog(log, metricsText("Target", result.data.before, result.data.after));
    emitLog(log, "Written: " + request.outputPath);
    emitProgress(progress, 100, "completed");
    return result;
}


BatchResult processBatch(const BatchRequest& request,
                         ProgressCallback progress,
                         LogCallback log,
                         CancelCallback cancelled) {
    validateRequest(request);
    checkCancelled(cancelled);

    emitProgress(progress, 2, "reading reference data");
    ZygoGrid reference = readZygoXYZ(request.referencePath);
    emitLog(log, "Reference: " + std::to_string(reference.width) + " x " + std::to_string(reference.height));
    checkCancelled(cancelled);

    emitProgress(progress, 7, "reading 1003 data");
    ZygoGrid data1003 = readZygoXYZ(request.data1003Path);
    emitLog(log, "1003: " + std::to_string(data1003.width) + " x " + std::to_string(data1003.height));
    checkCancelled(cancelled);

    emitProgress(progress, 12, "reading MyData");
    ZygoGrid myData = readZygoXYZ(request.myDataPath);
    emitLog(log, "MyData: " + std::to_string(myData.width) + " x " + std::to_string(myData.height));
    checkCancelled(cancelled);

    emitProgress(progress, 18, "removing quadratic figure");
    Detrended referenceDetrended = removeQuadratic(reference, cancelled);
    Detrended data1003Detrended = removeQuadratic(data1003, cancelled);
    Detrended myDataDetrended = removeQuadratic(myData, cancelled);

    emitProgress(progress, 28, "calibrating reference spectrum");
    std::vector<double> scores = collectReferencePeakScores(
        reference,
        referenceDetrended.residual,
        request.parameters.referencePatch,
        request.parameters.referenceStride,
        request.parameters.referenceFrequencyMin,
        request.parameters.referenceFrequencyMax,
        {},
        cancelled);
    if (scores.empty()) throw std::runtime_error("no valid reference patches were found");
    const double q = std::clamp(request.parameters.referenceQuantile, 0.0, 1.0);
    const std::size_t quantileIndex = static_cast<std::size_t>(q * (scores.size() - 1));
    std::nth_element(scores.begin(), scores.begin() + static_cast<std::ptrdiff_t>(quantileIndex), scores.end());
    const double referenceThreshold = std::clamp(scores[quantileIndex], 1.0, 6.0);
    {
        std::ostringstream stream;
        stream << "Reference narrow-band threshold: " << std::fixed << std::setprecision(3)
               << referenceThreshold << " dB";
        emitLog(log, stream.str());
    }

    emitProgress(progress, 38, "filtering 1003");
    std::vector<double> filtered1003 = stftAdaptiveNotch(
        data1003,
        data1003Detrended.residual,
        request.parameters.stftPatch,
        request.parameters.stftStride,
        request.parameters.bands1003,
        referenceThreshold + request.parameters.thresholdOffsetDb,
        request.parameters.maxAttenuationDb,
        request.parameters.localAttenuationScale,
        request.parameters.localPeakDilationSigma,
        request.parameters.deepCoherentSuppression,
        request.parameters.coherentFloorMaxDb,
        request.parameters.coherentFloorScale,
        request.parameters.coherentAngularThresholdDb,
        request.parameters.enableLocalFrftAssist,
        request.parameters.frftProfileSamples,
        request.parameters.frftAlphaMin,
        request.parameters.frftAlphaMax,
        request.parameters.frftAlphaStep,
        request.parameters.frftMinimumConcentrationGainDb,
        request.parameters.frftMaximumBandExpansion,
        request.parameters.frftDirectionHalfWidthDegrees,
        request.parameters.frftFloorMaxDb,
        request.parameters.frftFloorScale,
        38, 65, "filtering 1003",
        progress,
        log,
        cancelled);

    emitProgress(progress, 68, "filtering MyData rings");
    std::vector<double> filteredMyData = polarRingFilter(
        myData,
        myDataDetrended.residual,
        request.parameters.myDataFrequencyMin,
        request.parameters.myDataFrequencyMax,
        request.parameters.myDataStrength,
        cancelled);

    emitProgress(progress, 78, "calculating metrics and spectra");
    BatchResult result;
    result.referenceThresholdDb = referenceThreshold;
    result.data1003 = makeResult(
        "1003", std::move(data1003), data1003Detrended, std::move(filtered1003),
        request.parameters.radialPsdSize, cancelled);
    emitProgress(progress, 86, "calculating MyData spectra");
    result.myData = makeResult(
        "MyData", std::move(myData), myDataDetrended, std::move(filteredMyData),
        request.parameters.radialPsdSize, cancelled);

    checkCancelled(cancelled);
    emitProgress(progress, 92, "writing filtered XYZ files");
    writeZygoXYZ(request.output1003Path, result.data1003.grid, result.data1003.filteredFull);
    writeZygoXYZ(request.outputMyDataPath, result.myData.grid, result.myData.filteredFull);
    emitLog(log, metricsText("1003", result.data1003.before, result.data1003.after));
    emitLog(log, metricsText("MyData", result.myData.before, result.myData.after));
    emitLog(log, "Written: " + request.output1003Path);
    emitLog(log, "Written: " + request.outputMyDataPath);
    emitProgress(progress, 100, "completed");
    return result;
}

} // namespace interferometer
