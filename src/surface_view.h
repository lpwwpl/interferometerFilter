#pragma once

#include "filter_core.h"

#include <QGraphicsView>
#include <QPointF>
#include <QString>
#include <functional>
#include <limits>
#include <vector>

class QGraphicsPixmapItem;
class QGraphicsScene;

class SurfaceView final : public QGraphicsView {
    Q_OBJECT
public:
    explicit SurfaceView(QWidget* parent = nullptr);

    void setSurface(const interferometer::ZygoGrid* grid,
                    const std::vector<double>* values,
                    bool symmetricScale = false,
                    double forcedMinimum = std::numeric_limits<double>::quiet_NaN(),
                    double forcedMaximum = std::numeric_limits<double>::quiet_NaN());
    void clearSurface();
    void showPlaceholder(const QString& text);
    void resetView();
    void setSpotSelectionEnabled(bool enabled);
#ifndef Q_MOC_RUN
    using SpotMarkerEditedCallback = std::function<void(int, double, double, double)>;
    using SpotMarkerRemovedCallback = std::function<void(int)>;
    void setSpotMarkers(const std::vector<interferometer::SpotRegion>& markers);
    void setSpotMarkerEditedCallback(SpotMarkerEditedCallback callback);
    void setSpotMarkerRemovedCallback(SpotMarkerRemovedCallback callback);
#endif

signals:
    void cursorInfoChanged(const QString& text);
    void spotClicked(double x, double y, int mouseButton, int keyboardModifiers);

protected:
    void wheelEvent(QWheelEvent* event) override;
    void resizeEvent(QResizeEvent* event) override;
    void mouseMoveEvent(QMouseEvent* event) override;
    void mousePressEvent(QMouseEvent* event) override;
    void mouseReleaseEvent(QMouseEvent* event) override;
    void mouseDoubleClickEvent(QMouseEvent* event) override;
    void drawForeground(QPainter* painter, const QRectF& rect) override;

private:
    void rebuildImage(bool symmetricScale, double forcedMinimum, double forcedMaximum);
    void fitSurface();

    QGraphicsScene* scene_ = nullptr;
    QGraphicsPixmapItem* pixmapItem_ = nullptr;
    const interferometer::ZygoGrid* grid_ = nullptr;
    const std::vector<double>* values_ = nullptr;
    double minimum_ = 0.0;
    double maximum_ = 1.0;
    int markerAt(const QPointF& scenePoint, bool edgeOnly = false) const;
    void updateSpotCursor(const QPointF& scenePoint);

    bool userZoomed_ = false;
    bool spotSelectionEnabled_ = false;
    int selectedSpotIndex_ = -1;
    int draggedSpotIndex_ = -1;
    bool resizingSpot_ = false;
    QPointF dragOffset_;
#ifndef Q_MOC_RUN
    std::vector<interferometer::SpotRegion> spotMarkers_;
    SpotMarkerEditedCallback spotMarkerEditedCallback_;
    SpotMarkerRemovedCallback spotMarkerRemovedCallback_;
#endif
};
