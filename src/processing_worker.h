#pragma once

#include "filter_core.h"
#include "processing_types.h"

#include <QObject>
#include <atomic>

class ProcessingWorker final : public QObject {
    Q_OBJECT
public:
    explicit ProcessingWorker(interferometer::ProcessingRequest request,
                              QObject* parent = nullptr);
    void requestCancel() noexcept;
#ifndef Q_MOC_RUN
    ProcessingResultPtr result() const noexcept;
#endif

public slots:
    void process();

signals:
    void progressChanged(int value, const QString& message);
    void logMessage(const QString& message);
    void finished();
    void failed(const QString& message);
    void cancelled();

private:
#ifndef Q_MOC_RUN
    ProcessingResultPtr result_;
#endif
    interferometer::ProcessingRequest request_;
    std::atomic_bool cancelRequested_{false};
};

class ArtifactAnalysisWorker final : public QObject {
    Q_OBJECT
public:
    ArtifactAnalysisWorker(std::string referencePath,
                           std::string targetPath,
                           interferometer::ProcessingParameters parameters,
                           QObject* parent = nullptr);
    void requestCancel() noexcept;
#ifndef Q_MOC_RUN
    AnalysisResultPtr result() const noexcept;
#endif

public slots:
    void process();

signals:
    void progressChanged(int value, const QString& message);
    void logMessage(const QString& message);
    void finished();
    void failed(const QString& message);
    void cancelled();

private:
#ifndef Q_MOC_RUN
    AnalysisResultPtr result_;
#endif
    std::string referencePath_;
    std::string targetPath_;
    interferometer::ProcessingParameters parameters_;
    std::atomic_bool cancelRequested_{false};
};
class PreviewWorker final : public QObject {
    Q_OBJECT
public:
    PreviewWorker(std::string targetPath, int radialPsdSize, QObject* parent = nullptr);
    void requestCancel() noexcept;
#ifndef Q_MOC_RUN
    PreviewResultPtr result() const noexcept;
#endif

public slots:
    void process();

signals:
    void progressChanged(int value, const QString& message);
    void logMessage(const QString& message);
    void finished();
    void failed(const QString& message);
    void cancelled();

private:
#ifndef Q_MOC_RUN
    PreviewResultPtr result_;
#endif
    std::string targetPath_;
    int radialPsdSize_ = 512;
    std::atomic_bool cancelRequested_{false};
};

