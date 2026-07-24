#pragma once

#include "processing_types.h"

#include <QWidget>

#include <functional>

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
    using SpotMarkerEditedCallback = std::function<void(int, double, double, double)>;
    using SpotMarkerRemovedCallback = std::function<void(int)>;
    void setSpotMarkers(const std::vector<interferometer::SpotRegion>& markers);
    void setSpotMarkerEditedCallback(SpotMarkerEditedCallback callback);
    void setSpotMarkerRemovedCallback(SpotMarkerRemovedCallback callback);
#endif
    void clearResult();
    bool saveSnapshot(const QString& fileName) const;
    bool hasResult() const noexcept;
    void setSpotSelectionEnabled(bool enabled);

signals:
    void statusMessage(const QString& message);
    void spotClicked(double x, double y, int mouseButton, int keyboardModifiers);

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
    SpotMarkerEditedCallback spotMarkerEditedCallback_;
    SpotMarkerRemovedCallback spotMarkerRemovedCallback_;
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
