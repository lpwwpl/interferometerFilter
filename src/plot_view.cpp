#include "plot_view.h"

#include <QMouseEvent>
#include <QPainter>
#include <QPainterPath>

#include <algorithm>
#include <cmath>
#include <limits>

namespace {

QString tickText(double value) {
    const double magnitude = std::abs(value);
    if ((magnitude > 0.0 && magnitude < 1e-3) || magnitude >= 1e4) {
        return QString::number(value, 'e', 2);
    }
    return QString::number(value, 'g', 4);
}

} // namespace

PlotView::PlotView(QWidget* parent) : QWidget(parent) {
    setMinimumHeight(210);
    setMouseTracking(true);
    setAutoFillBackground(false);
}

void PlotView::setPlot(const QVector<PlotSeries>& series,
                       const QString& xLabel,
                       const QString& yLabel,
                       const QString& title) {
    series_ = series;
    xLabel_ = xLabel;
    yLabel_ = yLabel;
    title_ = title;
    updateBounds();
    update();
}

void PlotView::clearPlot() {
    series_.clear();
    title_.clear();
    updateBounds();
    update();
}

QRectF PlotView::plotRect() const {
    return QRectF(70.0, 35.0, std::max(20.0, width() - 95.0), std::max(20.0, height() - 90.0));
}

void PlotView::updateBounds() {
    xMin_ = yMin_ = std::numeric_limits<double>::infinity();
    xMax_ = yMax_ = -std::numeric_limits<double>::infinity();
    for (const PlotSeries& series : series_) {
        for (const QPointF& point : series.points) {
            if (!std::isfinite(point.x()) || !std::isfinite(point.y())) continue;
            xMin_ = std::min(xMin_, point.x());
            xMax_ = std::max(xMax_, point.x());
            yMin_ = std::min(yMin_, point.y());
            yMax_ = std::max(yMax_, point.y());
        }
    }
    if (!std::isfinite(xMin_) || !(xMax_ > xMin_)) {
        xMin_ = 0.0;
        xMax_ = 1.0;
    }
    if (!std::isfinite(yMin_) || !(yMax_ > yMin_)) {
        yMin_ = 0.0;
        yMax_ = 1.0;
    }
    const double xPadding = 0.025 * (xMax_ - xMin_);
    const double yPadding = 0.08 * (yMax_ - yMin_);
    xMin_ -= xPadding;
    xMax_ += xPadding;
    yMin_ -= yPadding;
    yMax_ += yPadding;
}

QPointF PlotView::toScreen(const QPointF& point, const QRectF& area) const {
    const double x = area.left() + (point.x() - xMin_) / (xMax_ - xMin_) * area.width();
    const double y = area.bottom() - (point.y() - yMin_) / (yMax_ - yMin_) * area.height();
    return QPointF(x, y);
}

void PlotView::paintEvent(QPaintEvent*) {
    QPainter painter(this);
    painter.setRenderHint(QPainter::Antialiasing, true);
    painter.fillRect(rect(), QColor(248, 249, 252));

    const QRectF area = plotRect();
    painter.setPen(QColor(65, 69, 78));
    QFont titleFont = painter.font();
    titleFont.setBold(true);
    painter.setFont(titleFont);
    painter.drawText(QRectF(0, 4, width(), 25), Qt::AlignCenter, title_);
    painter.setFont(QFont());

    if (series_.isEmpty()) {
        painter.setPen(QColor(135, 139, 148));
        painter.drawText(area, Qt::AlignCenter, tr("暂无曲线"));
        return;
    }

    constexpr int tickCount = 5;
    painter.setPen(QColor(220, 223, 230));
    for (int i = 0; i <= tickCount; ++i) {
        const double fraction = static_cast<double>(i) / tickCount;
        const double x = area.left() + fraction * area.width();
        const double y = area.bottom() - fraction * area.height();
        painter.drawLine(QPointF(x, area.top()), QPointF(x, area.bottom()));
        painter.drawLine(QPointF(area.left(), y), QPointF(area.right(), y));
    }

    painter.setPen(QPen(QColor(50, 53, 61), 1.2));
    painter.drawRect(area);
    const QFontMetrics fm(painter.font());
    for (int i = 0; i <= tickCount; ++i) {
        const double fraction = static_cast<double>(i) / tickCount;
        const double xValue = xMin_ + fraction * (xMax_ - xMin_);
        const double yValue = yMin_ + fraction * (yMax_ - yMin_);
        const QString xText = tickText(xValue);
        const QString yText = tickText(yValue);
        const double x = area.left() + fraction * area.width();
        const double y = area.bottom() - fraction * area.height();
        painter.drawText(QRectF(x - 45, area.bottom() + 5, 90, 20), Qt::AlignHCenter | Qt::AlignTop, xText);
        painter.drawText(QRectF(2, y - 10, area.left() - 9, 20), Qt::AlignRight | Qt::AlignVCenter, yText);
    }

    painter.drawText(QRectF(area.left(), height() - 28, area.width(), 20), Qt::AlignCenter, xLabel_);
    painter.save();
    painter.translate(18, area.center().y());
    painter.rotate(-90.0);
    painter.drawText(QRectF(-area.height() / 2, -10, area.height(), 20), Qt::AlignCenter, yLabel_);
    painter.restore();

    painter.save();
    painter.setClipRect(area.adjusted(-1, -1, 1, 1));
    for (const PlotSeries& series : series_) {
        if (series.points.isEmpty()) continue;
        QPainterPath path;
        bool started = false;
        for (const QPointF& point : series.points) {
            if (!std::isfinite(point.x()) || !std::isfinite(point.y())) {
                started = false;
                continue;
            }
            const QPointF screen = toScreen(point, area);
            if (!started) {
                path.moveTo(screen);
                started = true;
            } else {
                path.lineTo(screen);
            }
        }
        painter.setPen(QPen(series.color, 1.7));
        painter.drawPath(path);
    }
    painter.restore();

    int legendX = static_cast<int>(area.left()) + 10;
    const int legendY = static_cast<int>(area.top()) + 8;
    for (const PlotSeries& series : series_) {
        painter.setPen(QPen(series.color, 2.2));
        painter.drawLine(legendX, legendY + 7, legendX + 20, legendY + 7);
        painter.setPen(QColor(55, 58, 66));
        painter.drawText(legendX + 25, legendY, fm.horizontalAdvance(series.name) + 8, 16,
                         Qt::AlignLeft | Qt::AlignVCenter, series.name);
        legendX += 35 + fm.horizontalAdvance(series.name);
    }

    if (mouseInside_ && area.contains(mousePosition_)) {
        painter.setPen(QPen(QColor(90, 93, 101, 150), 1.0, Qt::DashLine));
        painter.drawLine(QPointF(mousePosition_.x(), area.top()), QPointF(mousePosition_.x(), area.bottom()));
        painter.drawLine(QPointF(area.left(), mousePosition_.y()), QPointF(area.right(), mousePosition_.y()));
        const double xValue = xMin_ + (mousePosition_.x() - area.left()) / area.width() * (xMax_ - xMin_);
        const double yValue = yMax_ - (mousePosition_.y() - area.top()) / area.height() * (yMax_ - yMin_);
        const QString text = QStringLiteral("x=%1, y=%2").arg(tickText(xValue), tickText(yValue));
        const QRect textRect = fm.boundingRect(text).adjusted(-5, -3, 5, 3);
        QRect moved = textRect.translated(mousePosition_.x() + 9, mousePosition_.y() - textRect.height() - 7);
        if (moved.right() > width() - 4) moved.moveRight(width() - 4);
        if (moved.top() < 4) moved.moveTop(4);
        painter.fillRect(moved, QColor(255, 255, 255, 230));
        painter.setPen(QColor(70, 73, 81));
        painter.drawRect(moved);
        painter.drawText(moved, Qt::AlignCenter, text);
    }
}

void PlotView::mouseMoveEvent(QMouseEvent* event) {
    mousePosition_ = event->pos();
    mouseInside_ = true;
    update();
}

void PlotView::leaveEvent(QEvent* event) {
    QWidget::leaveEvent(event);
    mouseInside_ = false;
    update();
}
