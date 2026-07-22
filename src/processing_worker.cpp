#include "processing_worker.h"

#include <QString>

ProcessingWorker::ProcessingWorker(interferometer::ProcessingRequest request,
                                   QObject* parent)
    : QObject(parent), request_(std::move(request)) {}

void ProcessingWorker::requestCancel() noexcept {
    cancelRequested_.store(true, std::memory_order_relaxed);
}

ProcessingResultPtr ProcessingWorker::result() const noexcept {
    return result_;
}

void ProcessingWorker::process() {
    try {
        result_ = std::make_shared<interferometer::ProcessingResult>(
            interferometer::processSingle(
                request_,
                [this](int value, const std::string& text) {
                    emit progressChanged(value, QString::fromStdString(text));
                },
                [this](const std::string& text) {
                    emit logMessage(QString::fromStdString(text));
                },
                [this]() {
                    return cancelRequested_.load(std::memory_order_relaxed);
                }));
        emit finished();
    } catch (const interferometer::CancelledError&) {
        emit cancelled();
    } catch (const std::exception& error) {
        emit failed(QString::fromUtf8(error.what()));
    }
}

ArtifactAnalysisWorker::ArtifactAnalysisWorker(
    std::string referencePath,
    std::string targetPath,
    interferometer::ProcessingParameters parameters,
    QObject* parent)
    : QObject(parent),
      referencePath_(std::move(referencePath)),
      targetPath_(std::move(targetPath)),
      parameters_(std::move(parameters)) {}

void ArtifactAnalysisWorker::requestCancel() noexcept {
    cancelRequested_.store(true, std::memory_order_relaxed);
}

AnalysisResultPtr ArtifactAnalysisWorker::result() const noexcept {
    return result_;
}

void ArtifactAnalysisWorker::process() {
    try {
        result_ = std::make_shared<interferometer::ArtifactAnalysisResult>(
            interferometer::analyzeArtifacts(
                referencePath_,
                targetPath_,
                parameters_,
                [this](int value, const std::string& text) {
                    emit progressChanged(value, QString::fromStdString(text));
                },
                [this](const std::string& text) {
                    emit logMessage(QString::fromStdString(text));
                },
                [this]() {
                    return cancelRequested_.load(std::memory_order_relaxed);
                }));
        emit finished();
    } catch (const interferometer::CancelledError&) {
        emit cancelled();
    } catch (const std::exception& error) {
        emit failed(QString::fromUtf8(error.what()));
    }
}
PreviewWorker::PreviewWorker(std::string targetPath, int radialPsdSize, QObject* parent)
    : QObject(parent), targetPath_(std::move(targetPath)), radialPsdSize_(radialPsdSize) {}

void PreviewWorker::requestCancel() noexcept {
    cancelRequested_.store(true, std::memory_order_relaxed);
}

PreviewResultPtr PreviewWorker::result() const noexcept {
    return result_;
}

void PreviewWorker::process() {
    try {
        result_ = std::make_shared<interferometer::DataSetResult>(
            interferometer::buildPreviewDataSet(
                targetPath_,
                radialPsdSize_,
                [this](int value, const std::string& text) {
                    emit progressChanged(value, QString::fromStdString(text));
                },
                [this](const std::string& text) {
                    emit logMessage(QString::fromStdString(text));
                },
                [this]() {
                    return cancelRequested_.load(std::memory_order_relaxed);
                }));
        emit finished();
    } catch (const interferometer::CancelledError&) {
        emit cancelled();
    } catch (const std::exception& error) {
        emit failed(QString::fromUtf8(error.what()));
    }
}

