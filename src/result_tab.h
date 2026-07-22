#pragma once

#include "processing_types.h"

#include <QWidget>

class QCheckBox;
class QComboBox;
class QLabel;
class PlotView;
class SurfaceView;

class ResultTab final : public QWidget {
    Q_OBJECT
public:
    explicit ResultTab(QWidget* parent = nullptr);

#ifndef Q_MOC_RUN
    void setResult(const ProcessingResultPtr& owner,
                   const interferometer::DataSetResult* result);
    void setPreview(const PreviewResultPtr& preview);
#endif
    void clearResult();
    bool saveSnapshot(const QString& fileName) const;
    bool hasResult() const noexcept;

signals:
    void statusMessage(const QString& message);

private slots:
    void refreshSurfaces();
    void resetViews();

private:
    void updateMetrics();
    void updatePlots();

#ifndef Q_MOC_RUN
    ProcessingResultPtr owner_;
    PreviewResultPtr previewOwner_;
    const interferometer::DataSetResult* result_ = nullptr;
#endif
    bool previewMode_ = false;
    QCheckBox* residualCheckBox_ = nullptr;
    QComboBox* removedModeCombo_ = nullptr;
    QLabel* metricsLabel_ = nullptr;
    SurfaceView* beforeView_ = nullptr;
    SurfaceView* afterView_ = nullptr;
    SurfaceView* removedView_ = nullptr;
    PlotView* profilePlot_ = nullptr;
    PlotView* psdPlot_ = nullptr;
};
