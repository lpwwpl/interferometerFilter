#include "result_tab.h"

#include "plot_view.h"
#include "surface_view.h"

#include <QCheckBox>
#include <QComboBox>
#include <QFileInfo>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QImage>
#include <QLabel>
#include <QPainter>
#include <QPushButton>
#include <QSplitter>
#include <QVBoxLayout>

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace {

QVector<QPointF> toPoints(const std::vector<std::pair<double, double>>& source) {
    QVector<QPointF> points;
    points.reserve(static_cast<int>(source.size()));
    for (const auto& point : source) points.append(QPointF(point.first, point.second));
    return points;
}


std::pair<double, double> sharedDisplayRange(const interferometer::ZygoGrid& grid,
                                             const std::vector<double>& first,
                                             const std::vector<double>& second) {
    std::vector<double> sample;
    const std::size_t target = 250000;
    const std::size_t step = std::max<std::size_t>(1, grid.valid.size() / target);
    sample.reserve(std::min<std::size_t>(2 * target, 2 * grid.valid.size()));
    for (std::size_t k = 0; k < grid.valid.size(); k += step) {
        if (!grid.valid[k]) continue;
        if (std::isfinite(first[k])) sample.push_back(first[k]);
        if (std::isfinite(second[k])) sample.push_back(second[k]);
    }
    if (sample.empty()) return {0.0, 1.0};
    const std::size_t lowIndex = static_cast<std::size_t>(0.02 * (sample.size() - 1));
    const std::size_t highIndex = static_cast<std::size_t>(0.98 * (sample.size() - 1));
    std::nth_element(sample.begin(), sample.begin() + static_cast<std::ptrdiff_t>(lowIndex), sample.end());
    const double low = sample[lowIndex];
    std::nth_element(sample.begin(), sample.begin() + static_cast<std::ptrdiff_t>(highIndex), sample.end());
    double high = sample[highIndex];
    if (!(high > low)) high = low + std::max(1e-12, std::abs(low) * 1e-9);
    return {low, high};
}

QString formatMetric(double value) {
    const double magnitude = std::abs(value);
    if ((magnitude > 0.0 && magnitude < 1e-3) || magnitude >= 1e4) {
        return QString::number(value, 'e', 6);
    }
    return QString::number(value, 'g', 8);
}

QWidget* makeSurfacePanel(const QString& title, SurfaceView*& view, QWidget* parent) {
    auto* group = new QGroupBox(title, parent);
    auto* layout = new QVBoxLayout(group);
    view = new SurfaceView(group);
    layout->addWidget(view);
    return group;
}

} // namespace

ResultTab::ResultTab(QWidget* parent) : QWidget(parent) {
    auto* mainLayout = new QVBoxLayout(this);
    mainLayout->setContentsMargins(8, 8, 8, 8);
    mainLayout->setSpacing(7);

    auto* controlLayout = new QHBoxLayout;
    residualCheckBox_ = new QCheckBox(tr("显示去二次面形残差（推荐）"), this);
    residualCheckBox_->setChecked(true);
    removedModeCombo_ = new QComboBox(this);
    removedModeCombo_->addItem(tr("删除分量：综合"), 0);
    removedModeCombo_->addItem(tr("删除分量：全局环"), 1);
    removedModeCombo_->addItem(tr("删除分量：局部周期/局部环"), 2);
    removedModeCombo_->addItem(tr("删除分量：局部圆斑/脏点"), 3);
    auto* resetButton = new QPushButton(tr("重置视图"), this);
    metricsLabel_ = new QLabel(tr("尚未处理数据"), this);
    metricsLabel_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    metricsLabel_->setStyleSheet(QStringLiteral("QLabel { color: #3d4655; padding: 3px 8px; }"));
    controlLayout->addWidget(residualCheckBox_);
    controlLayout->addWidget(removedModeCombo_);
    controlLayout->addWidget(resetButton);
    controlLayout->addSpacing(10);
    controlLayout->addWidget(metricsLabel_, 1);
    mainLayout->addLayout(controlLayout);

    auto* surfaceSplitter = new QSplitter(Qt::Horizontal, this);
    surfaceSplitter->setChildrenCollapsible(false);
    surfaceSplitter->addWidget(makeSurfacePanel(tr("导入数据 / 处理前"), beforeView_, surfaceSplitter));
    surfaceSplitter->addWidget(makeSurfacePanel(tr("处理后"), afterView_, surfaceSplitter));
    surfaceSplitter->addWidget(makeSurfacePanel(tr("删除分量"), removedView_, surfaceSplitter));
    surfaceSplitter->setStretchFactor(0, 1);
    surfaceSplitter->setStretchFactor(1, 1);
    surfaceSplitter->setStretchFactor(2, 1);
    mainLayout->addWidget(surfaceSplitter, 3);

    auto* plotSplitter = new QSplitter(Qt::Horizontal, this);
    plotSplitter->setChildrenCollapsible(false);
    profilePlot_ = new PlotView(plotSplitter);
    psdPlot_ = new PlotView(plotSplitter);
    plotSplitter->addWidget(profilePlot_);
    plotSplitter->addWidget(psdPlot_);
    plotSplitter->setStretchFactor(0, 1);
    plotSplitter->setStretchFactor(1, 1);
    mainLayout->addWidget(plotSplitter, 2);

    connect(residualCheckBox_, &QCheckBox::toggled, this, &ResultTab::refreshSurfaces);
    connect(removedModeCombo_, QOverload<int>::of(&QComboBox::currentIndexChanged),
            this, &ResultTab::refreshSurfaces);
    connect(resetButton, &QPushButton::clicked, this, &ResultTab::resetViews);
    for (SurfaceView* view : {beforeView_, afterView_, removedView_}) {
        connect(view, &SurfaceView::cursorInfoChanged, this, &ResultTab::statusMessage);
    }
    connect(beforeView_, &SurfaceView::spotClicked,
            this, &ResultTab::spotClicked);
    beforeView_->setSpotMarkerEditedCallback(
        [this](int index, double x, double y, double radius) {
            if (spotMarkerEditedCallback_) spotMarkerEditedCallback_(index, x, y, radius);
        });
    beforeView_->setSpotMarkerRemovedCallback(
        [this](int index) {
            if (spotMarkerRemovedCallback_) spotMarkerRemovedCallback_(index);
        });
}

void ResultTab::setResult(const ProcessingResultPtr& owner,
                          const interferometer::DataSetResult* result) {
    previewOwner_.reset();
    owner_ = owner;
    result_ = result;
    previewMode_ = false;
    refreshSurfaces();
    updateMetrics();
    updatePlots();
}

void ResultTab::setPreview(const PreviewResultPtr& preview) {
    owner_.reset();
    previewOwner_ = preview;
    result_ = previewOwner_.get();
    previewMode_ = result_ != nullptr;
    refreshSurfaces();
    updateMetrics();
    updatePlots();
}

void ResultTab::clearResult() {
    owner_.reset();
    previewOwner_.reset();
    result_ = nullptr;
    previewMode_ = false;
    beforeView_->clearSurface();
    afterView_->clearSurface();
    removedView_->clearSurface();
    profilePlot_->clearPlot();
    psdPlot_->clearPlot();
    metricsLabel_->setText(tr("尚未处理数据"));
}

bool ResultTab::hasResult() const noexcept {
    return result_ != nullptr;
}

void ResultTab::setSpotSelectionEnabled(bool enabled) {
    beforeView_->setSpotSelectionEnabled(enabled);
}

void ResultTab::setSpotMarkers(const std::vector<interferometer::SpotRegion>& markers) {
    beforeView_->setSpotMarkers(markers);
    afterView_->setSpotMarkers(markers);
}

void ResultTab::setSpotMarkerEditedCallback(SpotMarkerEditedCallback callback) {
    spotMarkerEditedCallback_ = std::move(callback);
}

void ResultTab::setSpotMarkerRemovedCallback(SpotMarkerRemovedCallback callback) {
    spotMarkerRemovedCallback_ = std::move(callback);
}

void ResultTab::refreshSurfaces() {
    if (!result_) return;
    const bool residual = residualCheckBox_->isChecked();
    const std::vector<double>& before = residual ? result_->residualBefore : result_->originalFull;
    beforeView_->setSurface(&result_->grid, &before, false);
    if (previewMode_) {
        afterView_->showPlaceholder(tr("等待开始处理"));
        removedView_->showPlaceholder(tr("处理完成后显示删除分量"));
        removedModeCombo_->setEnabled(false);
        return;
    }
    removedModeCombo_->setEnabled(true);
    const std::vector<double>& after = residual ? result_->residualAfter : result_->filteredFull;
    const auto range = sharedDisplayRange(result_->grid, before, after);
    beforeView_->setSurface(&result_->grid, &before, false, range.first, range.second);
    afterView_->setSurface(&result_->grid, &after, false, range.first, range.second);
    const int removedMode = removedModeCombo_ ? removedModeCombo_->currentData().toInt() : 0;
    const std::vector<double>* removed = &result_->removed;
    if (removedMode == 1 && result_->removedGlobalRing.size() == result_->removed.size()) {
        removed = &result_->removedGlobalRing;
    } else if (removedMode == 2
               && result_->removedLocalPeriodic.size() == result_->removed.size()) {
        removed = &result_->removedLocalPeriodic;
    } else if (removedMode == 3
               && result_->removedLocalSpots.size() == result_->removed.size()) {
        removed = &result_->removedLocalSpots;
    }
    removedView_->setSurface(&result_->grid, removed, true);
}

void ResultTab::resetViews() {
    beforeView_->resetView();
    afterView_->resetView();
    removedView_->resetView();
}

void ResultTab::updateMetrics() {
    if (!result_) return;
    if (previewMode_) {
        const QString samplingText = result_->centerProfileInMillimetres
            ? tr("%1 mm/pixel").arg(QString::number(result_->lateralSampleMillimetres, 'g', 8))
            : tr("未知（横轴使用 pixel）");
        metricsLabel_->setText(
            tr("已导入预览  |  网格 %1×%2  |  有效点 %3  |  残差 RMS %4  |  PV %5  |  横向采样 %6")
                .arg(result_->grid.width)
                .arg(result_->grid.height)
                .arg(static_cast<qulonglong>(result_->before.validPoints))
                .arg(formatMetric(result_->before.rms))
                .arg(formatMetric(result_->before.pv))
                .arg(samplingText));
        return;
    }
    const double reduction = result_->before.rms > 0.0
        ? 100.0 * (result_->before.rms - result_->after.rms) / result_->before.rms
        : 0.0;
    metricsLabel_->setText(
        tr("网格 %1×%2  |  有效点 %3  |  残差 RMS %4 → %5 (%6%)  |  PV %7 → %8")
            .arg(result_->grid.width)
            .arg(result_->grid.height)
            .arg(static_cast<qulonglong>(result_->before.validPoints))
            .arg(formatMetric(result_->before.rms))
            .arg(formatMetric(result_->after.rms))
            .arg(QString::number(reduction, 'f', 2))
            .arg(formatMetric(result_->before.pv))
            .arg(formatMetric(result_->after.pv)));
}

void ResultTab::updatePlots() {
    if (!result_) return;
    const QColor beforeColor(52, 91, 164);
    const QString profileXLabel = result_->centerProfileInMillimetres
        ? tr("口径中心横向位置 (mm)")
        : tr("口径中心横向位置 (pixel，XYZ 未提供有效采样间隔)");
    const QColor afterColor(202, 75, 61);
    if (previewMode_) {
        profilePlot_->setPlot(
            QVector<PlotSeries>{{tr("导入数据"), toPoints(result_->centerProfileBefore), beforeColor}},
            profileXLabel,
            tr("残差高度"),
            tr("导入数据中心残差剖面"));
        psdPlot_->setPlot(
            QVector<PlotSeries>{{tr("导入数据"), toPoints(result_->radialPsdBefore), beforeColor}},
            tr("空间频率 (cycles/aperture)"),
            tr("归一化径向功率谱 (dB)"),
            tr("导入数据径向频谱"));
        return;
    }
    profilePlot_->setPlot(
        QVector<PlotSeries>{
            {tr("处理前"), toPoints(result_->centerProfileBefore), beforeColor},
            {tr("处理后"), toPoints(result_->centerProfileAfter), afterColor}
        },
        profileXLabel,
        tr("残差高度"),
        tr("中心残差剖面对比"));
    psdPlot_->setPlot(
        QVector<PlotSeries>{
            {tr("处理前"), toPoints(result_->radialPsdBefore), beforeColor},
            {tr("处理后"), toPoints(result_->radialPsdAfter), afterColor}
        },
        tr("空间频率 (cycles/aperture)"),
        tr("归一化径向功率谱 (dB)"),
        tr("径向频谱对比"));
}

bool ResultTab::saveSnapshot(const QString& fileName) const {
    if (!result_ || fileName.isEmpty()) return false;
    const qreal ratio = devicePixelRatioF();
    const QSize imageSize(qRound(width() * ratio), qRound(height() * ratio));
    QImage image(imageSize, QImage::Format_ARGB32_Premultiplied);
    image.setDevicePixelRatio(ratio);
    image.fill(Qt::white);
    QPainter painter(&image);
    const_cast<ResultTab*>(this)->render(&painter);
    painter.end();
    return image.save(fileName);
}
