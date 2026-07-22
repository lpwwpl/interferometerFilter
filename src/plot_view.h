#pragma once

#include <QColor>
#include <QPointF>
#include <QString>
#include <QVector>
#include <QWidget>

struct PlotSeries {
    QString name;
    QVector<QPointF> points;
    QColor color;
};

class PlotView final : public QWidget {
    Q_OBJECT
public:
    explicit PlotView(QWidget* parent = nullptr);

    void setPlot(const QVector<PlotSeries>& series,
                 const QString& xLabel,
                 const QString& yLabel,
                 const QString& title);
    void clearPlot();

protected:
    void paintEvent(QPaintEvent* event) override;
    void mouseMoveEvent(QMouseEvent* event) override;
    void leaveEvent(QEvent* event) override;

private:
    QRectF plotRect() const;
    QPointF toScreen(const QPointF& point, const QRectF& area) const;
    void updateBounds();

    QVector<PlotSeries> series_;
    QString xLabel_;
    QString yLabel_;
    QString title_;
    double xMin_ = 0.0;
    double xMax_ = 1.0;
    double yMin_ = 0.0;
    double yMax_ = 1.0;
    QPoint mousePosition_;
    bool mouseInside_ = false;
};
