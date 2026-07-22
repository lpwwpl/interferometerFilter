#pragma once

#include "filter_core.h"

#include <QGraphicsView>
#include <QString>
#include <limits>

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

signals:
    void cursorInfoChanged(const QString& text);

protected:
    void wheelEvent(QWheelEvent* event) override;
    void resizeEvent(QResizeEvent* event) override;
    void mouseMoveEvent(QMouseEvent* event) override;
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
    bool userZoomed_ = false;
};
