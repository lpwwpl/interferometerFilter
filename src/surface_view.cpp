#include "surface_view.h"

#include <QFont>
#include <QGraphicsPixmapItem>
#include <QGraphicsScene>
#include <QGraphicsTextItem>
#include <QImage>
#include <QLinearGradient>
#include <QMouseEvent>
#include <QPainter>
#include <QToolTip>
#include <QWheelEvent>

#include <algorithm>
#include <cmath>
#include <limits>
#include <iterator>
#include <utility>

namespace {

QRgb colorMap(double t) {
    t = std::clamp(t, 0.0, 1.0);
    struct Stop { double p; int r; int g; int b; };
    static constexpr Stop stops[] = {
        {0.00,  22,  31, 105},
        {0.25,  33, 145, 140},
        {0.50, 138, 213,  72},
        {0.75, 253, 188,  43},
        {1.00, 180,   4,  38}
    };
    for (std::size_t i = 1; i < std::size(stops); ++i) {
        if (t <= stops[i].p) {
            const Stop& a = stops[i - 1];
            const Stop& b = stops[i];
            const double u = (t - a.p) / (b.p - a.p);
            return qRgb(
                static_cast<int>(std::lround(a.r + u * (b.r - a.r))),
                static_cast<int>(std::lround(a.g + u * (b.g - a.g))),
                static_cast<int>(std::lround(a.b + u * (b.b - a.b))));
        }
    }
    return qRgb(stops[4].r, stops[4].g, stops[4].b);
}

double percentile(std::vector<double> values, double q) {
    if (values.empty()) return 0.0;
    const std::size_t index = static_cast<std::size_t>(
        std::clamp(q, 0.0, 1.0) * static_cast<double>(values.size() - 1));
    std::nth_element(values.begin(), values.begin() + static_cast<std::ptrdiff_t>(index), values.end());
    return values[index];
}

QString formatNumber(double value) {
    if (!std::isfinite(value)) return QStringLiteral("--");
    const double magnitude = std::abs(value);
    if ((magnitude > 0.0 && magnitude < 1e-3) || magnitude >= 1e4) {
        return QString::number(value, 'e', 3);
    }
    return QString::number(value, 'g', 6);
}

} // namespace

SurfaceView::SurfaceView(QWidget* parent)
    : QGraphicsView(parent), scene_(new QGraphicsScene(this)) {
    setScene(scene_);
    setBackgroundBrush(QColor(24, 26, 31));
    setFrameShape(QFrame::NoFrame);
    setDragMode(QGraphicsView::ScrollHandDrag);
    setTransformationAnchor(QGraphicsView::AnchorUnderMouse);
    setResizeAnchor(QGraphicsView::AnchorViewCenter);
    setRenderHint(QPainter::SmoothPixmapTransform, false);
    setMouseTracking(true);
    viewport()->setMouseTracking(true);
    setMinimumSize(260, 220);
}

void SurfaceView::setSurface(const interferometer::ZygoGrid* grid,
                             const std::vector<double>* values,
                             bool symmetricScale,
                             double forcedMinimum,
                             double forcedMaximum) {
    grid_ = grid;
    values_ = values;
    rebuildImage(symmetricScale, forcedMinimum, forcedMaximum);
    resetView();
}

void SurfaceView::clearSurface() {
    scene_->clear();
    pixmapItem_ = nullptr;
    grid_ = nullptr;
    values_ = nullptr;
    minimum_ = 0.0;
    maximum_ = 1.0;
    viewport()->update();
}

void SurfaceView::showPlaceholder(const QString& text) {
    clearSurface();
    auto* item = scene_->addText(text);
    item->setDefaultTextColor(QColor(205, 210, 220));
    QFont font = item->font();
    font.setPointSize(font.pointSize() + 1);
    item->setFont(font);
    const QRectF bounds = item->boundingRect();
    item->setPos(-0.5 * bounds.width(), -0.5 * bounds.height());
    scene_->setSceneRect(-0.5 * bounds.width() - 80.0,
                         -0.5 * bounds.height() - 60.0,
                         bounds.width() + 160.0,
                         bounds.height() + 120.0);
    fitInView(scene_->sceneRect(), Qt::KeepAspectRatio);
}

void SurfaceView::rebuildImage(bool symmetricScale, double forcedMinimum, double forcedMaximum) {
    scene_->clear();
    pixmapItem_ = nullptr;
    if (!grid_ || !values_ || values_->size() != grid_->z.size()) return;

    std::vector<double> sample;
    const std::size_t targetSamples = 200000;
    const std::size_t step = std::max<std::size_t>(1, values_->size() / targetSamples);
    sample.reserve(std::min(targetSamples, values_->size()));
    for (std::size_t k = 0; k < values_->size(); k += step) {
        if (grid_->valid[k] && std::isfinite((*values_)[k])) sample.push_back((*values_)[k]);
    }
    if (sample.empty()) return;

    if (std::isfinite(forcedMinimum) && std::isfinite(forcedMaximum) && forcedMaximum > forcedMinimum) {
        minimum_ = forcedMinimum;
        maximum_ = forcedMaximum;
    } else {
        minimum_ = percentile(sample, 0.02);
        maximum_ = percentile(sample, 0.98);
        if (symmetricScale) {
            const double limit = std::max(std::abs(minimum_), std::abs(maximum_));
            minimum_ = -limit;
            maximum_ = limit;
        }
    }
    if (!(maximum_ > minimum_)) {
        const double epsilon = std::max(1e-12, std::abs(minimum_) * 1e-9);
        minimum_ -= epsilon;
        maximum_ += epsilon;
    }

    QImage image(grid_->width, grid_->height, QImage::Format_RGB32);
    const double scale = 1.0 / (maximum_ - minimum_);
    for (int y = 0; y < grid_->height; ++y) {
        QRgb* line = reinterpret_cast<QRgb*>(image.scanLine(y));
        for (int x = 0; x < grid_->width; ++x) {
            const int k = y * grid_->width + x;
            if (!grid_->valid[k] || !std::isfinite((*values_)[k])) {
                line[x] = qRgb(42, 44, 50);
            } else {
                line[x] = colorMap(((*values_)[k] - minimum_) * scale);
            }
        }
    }
    pixmapItem_ = scene_->addPixmap(QPixmap::fromImage(image));
    pixmapItem_->setTransformationMode(Qt::FastTransformation);
    scene_->setSceneRect(image.rect());
}

void SurfaceView::fitSurface() {
    if (!pixmapItem_) return;
    fitInView(pixmapItem_->boundingRect(), Qt::KeepAspectRatio);
}

void SurfaceView::resetView() {
    userZoomed_ = false;
    resetTransform();
    fitSurface();
}

void SurfaceView::setSpotSelectionEnabled(bool enabled) {
    spotSelectionEnabled_ = enabled;
    draggedSpotIndex_ = -1;
    resizingSpot_ = false;
    setDragMode(enabled ? QGraphicsView::NoDrag : QGraphicsView::ScrollHandDrag);
    setCursor(enabled ? Qt::CrossCursor : Qt::ArrowCursor);
    viewport()->update();
}

void SurfaceView::setSpotMarkers(const std::vector<interferometer::SpotRegion>& markers) {
    spotMarkers_ = markers;
    if (selectedSpotIndex_ >= static_cast<int>(spotMarkers_.size())) selectedSpotIndex_ = -1;
    viewport()->update();
}

void SurfaceView::setSpotMarkerEditedCallback(SpotMarkerEditedCallback callback) {
    spotMarkerEditedCallback_ = std::move(callback);
}

void SurfaceView::setSpotMarkerRemovedCallback(SpotMarkerRemovedCallback callback) {
    spotMarkerRemovedCallback_ = std::move(callback);
}

int SurfaceView::markerAt(const QPointF& scenePoint, bool edgeOnly) const {
    if (!grid_) return -1;
    int bestIndex = -1;
    double bestScore = std::numeric_limits<double>::infinity();
    for (int i = 0; i < static_cast<int>(spotMarkers_.size()); ++i) {
        const interferometer::SpotRegion& marker = spotMarkers_[static_cast<std::size_t>(i)];
        const double localX = marker.x - grid_->x0;
        const double localY = marker.y - grid_->y0;
        const double distance = std::hypot(scenePoint.x() - localX, scenePoint.y() - localY);
        const double edgeTolerance = std::max(3.0, 0.18 * marker.radius);
        const bool hit = edgeOnly
            ? std::abs(distance - marker.radius) <= edgeTolerance
            : distance <= marker.radius + edgeTolerance;
        if (!hit) continue;
        const double score = edgeOnly ? std::abs(distance - marker.radius) : distance;
        if (score < bestScore) {
            bestScore = score;
            bestIndex = i;
        }
    }
    return bestIndex;
}

void SurfaceView::updateSpotCursor(const QPointF& scenePoint) {
    if (!spotSelectionEnabled_) return;
    if (markerAt(scenePoint, true) >= 0) {
        setCursor(Qt::SizeFDiagCursor);
    } else if (markerAt(scenePoint, false) >= 0) {
        setCursor(Qt::SizeAllCursor);
    } else {
        setCursor(Qt::CrossCursor);
    }
}

void SurfaceView::wheelEvent(QWheelEvent* event) {
    if (spotSelectionEnabled_ && grid_ && !spotMarkers_.empty()) {
        const QPointF scenePoint = mapToScene(event->pos());
        const int index = markerAt(scenePoint, false);
        if (index >= 0 && index < static_cast<int>(spotMarkers_.size())) {
            selectedSpotIndex_ = index;
            interferometer::SpotRegion marker = spotMarkers_[static_cast<std::size_t>(index)];
            const double step = (event->modifiers() & Qt::ShiftModifier) ? 5.0 : 1.0;
            marker.radius = std::clamp(
                marker.radius + (event->angleDelta().y() > 0 ? step : -step), 2.0, 120.0);
            spotMarkers_[static_cast<std::size_t>(index)] = marker;
            if (spotMarkerEditedCallback_) {
                spotMarkerEditedCallback_(index, marker.x, marker.y, marker.radius);
            }
            viewport()->update();
            event->accept();
            return;
        }
    }
    if (!pixmapItem_) {
        QGraphicsView::wheelEvent(event);
        return;
    }
    userZoomed_ = true;
    const double factor = event->angleDelta().y() > 0 ? 1.18 : 1.0 / 1.18;
    const double currentScale = transform().m11();
    if ((factor > 1.0 && currentScale < 30.0) || (factor < 1.0 && currentScale > 0.03)) {
        scale(factor, factor);
    }
    event->accept();
}

void SurfaceView::resizeEvent(QResizeEvent* event) {
    QGraphicsView::resizeEvent(event);
    if (!userZoomed_) fitSurface();
}

void SurfaceView::mousePressEvent(QMouseEvent* event) {
    if (spotSelectionEnabled_ && grid_ && values_ && pixmapItem_
        && (event->button() == Qt::LeftButton || event->button() == Qt::RightButton)) {
        const QPointF scenePoint = mapToScene(event->pos());
        const int x = static_cast<int>(std::floor(scenePoint.x()));
        const int y = static_cast<int>(std::floor(scenePoint.y()));
        if (x >= 0 && x < grid_->width && y >= 0 && y < grid_->height) {
            const int hit = markerAt(scenePoint, false);
            if (event->button() == Qt::RightButton && hit >= 0) {
                selectedSpotIndex_ = -1;
                if (spotMarkerRemovedCallback_) spotMarkerRemovedCallback_(hit);
                event->accept();
                return;
            }
            if (event->button() == Qt::LeftButton && hit >= 0) {
                selectedSpotIndex_ = hit;
                draggedSpotIndex_ = hit;
                const interferometer::SpotRegion& marker = spotMarkers_[static_cast<std::size_t>(hit)];
                const QPointF center(marker.x - grid_->x0, marker.y - grid_->y0);
                const double distance = std::hypot(scenePoint.x() - center.x(), scenePoint.y() - center.y());
                const double tolerance = std::max(3.0, 0.20 * marker.radius);
                resizingSpot_ = (event->modifiers() & Qt::ShiftModifier)
                    || std::abs(distance - marker.radius) <= tolerance;
                dragOffset_ = scenePoint - center;
                viewport()->update();
                event->accept();
                return;
            }
            emit spotClicked(
                static_cast<double>(x + grid_->x0),
                static_cast<double>(y + grid_->y0),
                static_cast<int>(event->button()),
                static_cast<int>(event->modifiers()));
            event->accept();
            return;
        }
    }
    QGraphicsView::mousePressEvent(event);
}

void SurfaceView::mouseMoveEvent(QMouseEvent* event) {
    const QPointF scenePoint = mapToScene(event->pos());
    if (spotSelectionEnabled_ && draggedSpotIndex_ >= 0 && grid_
        && draggedSpotIndex_ < static_cast<int>(spotMarkers_.size())) {
        interferometer::SpotRegion marker = spotMarkers_[static_cast<std::size_t>(draggedSpotIndex_)];
        if (resizingSpot_) {
            const double localX = marker.x - grid_->x0;
            const double localY = marker.y - grid_->y0;
            marker.radius = std::clamp(
                std::hypot(scenePoint.x() - localX, scenePoint.y() - localY), 2.0, 120.0);
        } else {
            const QPointF center = scenePoint - dragOffset_;
            marker.x = std::clamp(center.x(), 0.0, static_cast<double>(grid_->width - 1)) + grid_->x0;
            marker.y = std::clamp(center.y(), 0.0, static_cast<double>(grid_->height - 1)) + grid_->y0;
        }
        spotMarkers_[static_cast<std::size_t>(draggedSpotIndex_)] = marker;
        if (spotMarkerEditedCallback_) {
            spotMarkerEditedCallback_(draggedSpotIndex_, marker.x, marker.y, marker.radius);
        }
        viewport()->update();
        event->accept();
    } else {
        QGraphicsView::mouseMoveEvent(event);
        updateSpotCursor(scenePoint);
    }
    if (!grid_ || !values_ || !pixmapItem_) return;
    const int x = static_cast<int>(std::floor(scenePoint.x()));
    const int y = static_cast<int>(std::floor(scenePoint.y()));
    if (x < 0 || x >= grid_->width || y < 0 || y >= grid_->height) return;
    const int k = y * grid_->width + x;
    QString text;
    if (!grid_->valid[k] || !std::isfinite((*values_)[k])) {
        text = tr("x=%1, y=%2, No Data").arg(x + grid_->x0).arg(y + grid_->y0);
    } else {
        text = tr("x=%1, y=%2, z=%3")
            .arg(x + grid_->x0)
            .arg(y + grid_->y0)
            .arg(formatNumber((*values_)[k]));
    }
    if (selectedSpotIndex_ >= 0 && selectedSpotIndex_ < static_cast<int>(spotMarkers_.size())) {
        const auto& marker = spotMarkers_[static_cast<std::size_t>(selectedSpotIndex_)];
        text += tr("  |  圆斑 #%1：中心 (%2,%3)，半径 %4 px")
            .arg(selectedSpotIndex_ + 1)
            .arg(QString::number(marker.x, 'f', 1))
            .arg(QString::number(marker.y, 'f', 1))
            .arg(QString::number(marker.radius, 'f', 1));
    }
    emit cursorInfoChanged(text);
}

void SurfaceView::mouseReleaseEvent(QMouseEvent* event) {
    if (draggedSpotIndex_ >= 0 && event->button() == Qt::LeftButton) {
        draggedSpotIndex_ = -1;
        resizingSpot_ = false;
        updateSpotCursor(mapToScene(event->pos()));
        event->accept();
        return;
    }
    QGraphicsView::mouseReleaseEvent(event);
}

void SurfaceView::mouseDoubleClickEvent(QMouseEvent* event) {
    resetView();
    event->accept();
}

void SurfaceView::drawForeground(QPainter* painter, const QRectF&) {
    if (!pixmapItem_) return;

    if (grid_ && !spotMarkers_.empty()) {
        painter->save();
        painter->setRenderHint(QPainter::Antialiasing, true);
        QPen pen(QColor(255, 40, 170));
        pen.setWidthF(1.5);
        pen.setCosmetic(true);
        painter->setPen(pen);
        painter->setBrush(Qt::NoBrush);
        for (int i = 0; i < static_cast<int>(spotMarkers_.size()); ++i) {
            const interferometer::SpotRegion& marker = spotMarkers_[static_cast<std::size_t>(i)];
            const double localX = marker.x - grid_->x0;
            const double localY = marker.y - grid_->y0;
            if (i == selectedSpotIndex_) {
                QPen selectedPen(QColor(40, 235, 255));
                selectedPen.setWidthF(2.0);
                selectedPen.setCosmetic(true);
                painter->setPen(selectedPen);
            } else {
                painter->setPen(pen);
            }
            painter->drawEllipse(QPointF(localX, localY), marker.radius, marker.radius);
            painter->drawLine(QPointF(localX - 3.0, localY), QPointF(localX + 3.0, localY));
            painter->drawLine(QPointF(localX, localY - 3.0), QPointF(localX, localY + 3.0));
            const double handle = std::max(2.0, 4.0 / std::max(0.2, transform().m11()));
            painter->drawRect(QRectF(localX + marker.radius - handle,
                                     localY - handle,
                                     2.0 * handle,
                                     2.0 * handle));
        }
        painter->restore();
    }

    painter->save();
    painter->resetTransform();
    painter->setRenderHint(QPainter::Antialiasing, true);

    const int margin = 10;
    const int barWidth = 13;
    const int barHeight = std::min(130, std::max(70, viewport()->height() / 3));
    const QRect barRect(viewport()->width() - margin - barWidth, margin + 18, barWidth, barHeight);
    QLinearGradient gradient(barRect.bottomLeft(), barRect.topLeft());
    gradient.setColorAt(0.00, QColor::fromRgb(colorMap(0.0)));
    gradient.setColorAt(0.25, QColor::fromRgb(colorMap(0.25)));
    gradient.setColorAt(0.50, QColor::fromRgb(colorMap(0.50)));
    gradient.setColorAt(0.75, QColor::fromRgb(colorMap(0.75)));
    gradient.setColorAt(1.00, QColor::fromRgb(colorMap(1.0)));
    painter->fillRect(barRect, gradient);
    painter->setPen(QColor(225, 228, 235));
    painter->drawRect(barRect.adjusted(0, 0, -1, -1));

    const QFontMetrics metrics(painter->font());
    const QString maximumText = formatNumber(maximum_);
    const QString minimumText = formatNumber(minimum_);
    painter->drawText(
        barRect.right() - metrics.horizontalAdvance(maximumText),
        barRect.top() - 4,
        maximumText);
    painter->drawText(
        barRect.right() - metrics.horizontalAdvance(minimumText),
        barRect.bottom() + metrics.ascent() + 4,
        minimumText);
    painter->restore();
}
