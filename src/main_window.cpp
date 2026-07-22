#include "main_window.h"

#include "processing_worker.h"
#include "result_tab.h"

#include <QAbstractSpinBox>
#include <QCheckBox>
#include <QCloseEvent>
#include <QComboBox>
#include <QDesktopServices>
#include <QDir>
#include <QDoubleSpinBox>
#include <QFileDialog>
#include <QFileInfo>
#include <QFormLayout>
#include <QFont>
#include <QFrame>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QLineEdit>
#include <QMessageBox>
#include <QPlainTextEdit>
#include <QProgressBar>
#include <QPushButton>
#include <QScrollArea>
#include <QSettings>
#include <QSpinBox>
#include <QSplitter>
#include <QStatusBar>
#include <QStringList>
#include <QTabWidget>
#include <QThread>
#include <QTimer>
#include <QUrl>
#include <QVBoxLayout>
#include <QWheelEvent>

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

namespace {

class SafeDoubleSpinBox final : public QDoubleSpinBox {
public:
    explicit SafeDoubleSpinBox(QWidget* parent = nullptr) : QDoubleSpinBox(parent) {
        setFocusPolicy(Qt::TabFocus);
        setButtonSymbols(QAbstractSpinBox::NoButtons);
        setToolTip(QObject::tr("为防止鼠标误操作，已禁用鼠标滚轮和鼠标焦点；请按 Tab 聚焦后用键盘输入。"));
    }

protected:
    void wheelEvent(QWheelEvent* event) override {
        event->ignore();
    }
};

std::string utf8Path(const QString& path) {
    const QByteArray bytes = QDir::toNativeSeparators(path).toUtf8();
    return std::string(bytes.constData(), static_cast<std::size_t>(bytes.size()));
}

QComboBox* makePowerOfTwoCombo(const QList<int>& values, int selected, QWidget* parent) {
    auto* combo = new QComboBox(parent);
    for (int value : values) combo->addItem(QString::number(value), value);
    const int index = combo->findData(selected);
    if (index >= 0) combo->setCurrentIndex(index);
    return combo;
}

QDoubleSpinBox* makeDoubleSpin(double minimum,
                               double maximum,
                               double value,
                               double step,
                               int decimals,
                               QWidget* parent) {
    auto* spin = new SafeDoubleSpinBox(parent);
    spin->setRange(minimum, maximum);
    spin->setValue(value);
    spin->setSingleStep(step);
    spin->setDecimals(decimals);
    spin->setKeyboardTracking(false);
    return spin;
}

bool parseFrequencyBandsOptional(const QString& text,
                                 std::vector<std::pair<double, double>>& bands,
                                 QString& error) {
    bands.clear();
    const QString normalized = text.normalized(QString::NormalizationForm_KC).trimmed();
    if (normalized.isEmpty()) return true;

    std::vector<double> values;
    QString token;
    auto flushToken = [&]() -> bool {
        if (token.isEmpty()) return true;
        bool ok = false;
        const double value = token.toDouble(&ok);
        if (!ok) {
            error = QObject::tr("无法解析频率数值：%1").arg(token);
            return false;
        }
        values.push_back(value);
        token.clear();
        return true;
    };

    for (int i = 0; i < normalized.size(); ++i) {
        const QChar character = normalized.at(i);
        if (character.isDigit()) {
            token.append(character);
        } else if (character == QLatin1Char('.') && !token.contains(QLatin1Char('.'))) {
            if (token.isEmpty()) token.append(QLatin1Char('0'));
            token.append(character);
        } else if (!flushToken()) {
            return false;
        }
    }
    if (!flushToken()) return false;
    if (values.empty() || (values.size() % 2U) != 0U) {
        error = QObject::tr("频带数值必须成对出现，例如：60-85; 112-140。留空表示自动检测。 ");
        return false;
    }
    for (std::size_t i = 0; i < values.size(); i += 2U) {
        const double low = values[i];
        const double high = values[i + 1U];
        if (!(low >= 0.0 && high > low)) {
            error = QObject::tr("频带 %1-%2 无效，终止频率必须大于起始频率。")
                        .arg(low, 0, 'g', 10)
                        .arg(high, 0, 'g', 10);
            return false;
        }
        bands.emplace_back(low, high);
    }
    return true;
}

QString bandsText(const std::vector<std::pair<double, double>>& bands) {
    QStringList parts;
    for (const auto& band : bands) {
        parts.append(QStringLiteral("%1-%2")
                         .arg(band.first, 0, 'g', 8)
                         .arg(band.second, 0, 'g', 8));
    }
    return parts.join(QStringLiteral("; "));
}

} // namespace

MainWindow::MainWindow(QWidget* parent) : QMainWindow(parent) {
    createInterface();
    restoreSettings();
    setBusy(false);
    if (QFileInfo::exists(QDir::fromNativeSeparators(targetEdit_->text().trimmed()))) {
        QTimer::singleShot(0, this, &MainWindow::targetPathChanged);
    }
}

MainWindow::~MainWindow() {
    if (worker_) worker_->requestCancel();
    if (analysisWorker_) analysisWorker_->requestCancel();
    if (previewWorker_) previewWorker_->requestCancel();
    if (workerThread_) {
        workerThread_->quit();
        workerThread_->wait();
    }
    if (analysisThread_) {
        analysisThread_->quit();
        analysisThread_->wait();
    }
    if (previewThread_) {
        previewThread_->quit();
        previewThread_->wait();
    }
}

void MainWindow::createInterface() {
    setWindowTitle(tr("干涉仪 XYZ 混合环纹/波纹频域处理"));
    resize(1500, 920);
    setMinimumSize(1080, 720);

    auto* central = new QWidget(this);
    auto* layout = new QHBoxLayout(central);
    layout->setContentsMargins(6, 6, 6, 6);
    layout->setSpacing(7);
    auto* splitter = new QSplitter(Qt::Horizontal, central);
    splitter->setChildrenCollapsible(false);

    auto* leftContainer = new QWidget(splitter);
    auto* leftLayout = new QVBoxLayout(leftContainer);
    leftLayout->setContentsMargins(7, 7, 7, 7);
    leftLayout->setSpacing(8);
    auto* title = new QLabel(tr("单文件频域处理工作台"), leftContainer);
    QFont titleFont = title->font();
    titleFont.setPointSize(titleFont.pointSize() + 3);
    titleFont.setBold(true);
    title->setFont(titleFont);
    auto* subtitle = new QLabel(
        tr("只需一份待测 XYZ；正常参考数据可选。支持全局同心环、局部环、方向性波纹及其交叉叠加。"),
        leftContainer);
    subtitle->setWordWrap(true);
    subtitle->setStyleSheet(QStringLiteral("color: #697386;"));
    leftLayout->addWidget(title);
    leftLayout->addWidget(subtitle);
    leftLayout->addWidget(createFilePanel());
    leftLayout->addWidget(createParameterPanel());
    leftLayout->addWidget(createActionPanel());
    leftLayout->addStretch(1);

    auto* scrollArea = new QScrollArea(splitter);
    scrollArea->setWidgetResizable(true);
    scrollArea->setFrameShape(QFrame::NoFrame);
    scrollArea->setWidget(leftContainer);
    scrollArea->setMinimumWidth(405);
    scrollArea->setMaximumWidth(500);

    auto* rightContainer = new QWidget(splitter);
    auto* rightLayout = new QVBoxLayout(rightContainer);
    rightLayout->setContentsMargins(0, 0, 0, 0);
    rightLayout->setSpacing(6);
    thresholdLabel_ = new QLabel(tr("局部窄带阈值：尚未计算"), rightContainer);
    thresholdLabel_->setStyleSheet(QStringLiteral(
        "QLabel { background: #f3f6fa; border: 1px solid #d7dce5; padding: 6px 9px; }"));
    rightLayout->addWidget(thresholdLabel_);

    resultTabs_ = new QTabWidget(rightContainer);
    resultTab_ = new ResultTab(resultTabs_);
    logEdit_ = new QPlainTextEdit(resultTabs_);
    logEdit_->setReadOnly(true);
    logEdit_->setMaximumBlockCount(3000);
    resultTabs_->addTab(resultTab_, tr("数据预览 / 处理结果"));
    resultTabs_->addTab(logEdit_, tr("日志"));
    rightLayout->addWidget(resultTabs_, 1);
    connect(resultTab_, &ResultTab::statusMessage, this,
            [this](const QString& message) { statusBar()->showMessage(message, 0); });

    splitter->addWidget(scrollArea);
    splitter->addWidget(rightContainer);
    splitter->setStretchFactor(0, 0);
    splitter->setStretchFactor(1, 1);
    layout->addWidget(splitter);
    setCentralWidget(central);

    setStyleSheet(QStringLiteral(R"(
        QGroupBox { font-weight: 600; border: 1px solid #d7dce5; border-radius: 5px;
                    margin-top: 9px; padding-top: 8px; }
        QGroupBox::title { subcontrol-origin: margin; left: 9px; padding: 0 4px; }
        QLineEdit, QComboBox, QSpinBox, QDoubleSpinBox, QPlainTextEdit {
            border: 1px solid #cbd2dc; border-radius: 4px; padding: 4px; background: white;
        }
        QPushButton { border: 1px solid #bfc7d2; border-radius: 4px; padding: 5px 10px; background: #f8f9fb; }
        QPushButton:hover { background: #edf2f7; }
        QPushButton:disabled { color: #9aa3af; background: #f4f5f7; }
        QPushButton#primaryButton { color: white; background: #356ea8; border-color: #356ea8; font-weight: 600; }
        QPushButton#primaryButton:hover { background: #2d6094; }
        QProgressBar { border: 1px solid #cbd2dc; border-radius: 4px; text-align: center; }
        QProgressBar::chunk { background: #4f83b7; }
    )"));
}

QWidget* MainWindow::createFilePanel() {
    auto* group = new QGroupBox(tr("数据文件"), this);
    auto* layout = new QVBoxLayout(group);

    auto addFileRow = [this, layout, group](const QString& labelText,
                                            QLineEdit*& edit,
                                            const QString& caption,
                                            const QString& placeholder) {
        layout->addWidget(new QLabel(labelText, group));
        edit = new QLineEdit(group);
        edit->setPlaceholderText(placeholder);
        auto* browse = new QPushButton(tr("浏览…"), group);
        browse->setFixedWidth(72);
        auto* row = new QHBoxLayout;
        row->addWidget(edit, 1);
        row->addWidget(browse);
        layout->addLayout(row);
        connect(browse, &QPushButton::clicked, this,
                [this, edit, caption]() { browseInput(edit, caption); });
    };

    addFileRow(tr("正常参考数据（可选）"), referenceEdit_, tr("选择正常参考 XYZ"),
               tr("可留空；提供后自动检测更可靠"));
    addFileRow(tr("待处理 XYZ（必选）"), targetEdit_, tr("选择待处理 XYZ"),
               tr("1003、MyData 或环纹与波纹混合数据"));

    layout->addWidget(new QLabel(tr("输出目录"), group));
    outputDirectoryEdit_ = new QLineEdit(group);
    outputDirectoryEdit_->setPlaceholderText(tr("结果保存目录"));
    auto* outputBrowse = new QPushButton(tr("浏览…"), group);
    outputBrowse->setFixedWidth(72);
    auto* outputRow = new QHBoxLayout;
    outputRow->addWidget(outputDirectoryEdit_, 1);
    outputRow->addWidget(outputBrowse);
    layout->addLayout(outputRow);
    connect(outputBrowse, &QPushButton::clicked, this, &MainWindow::browseOutputDirectory);

    auto* hint = new QLabel(
        tr("输出名为“原文件名_filtered.xyz”。参考为空时使用待测数据自身的稳健频谱基线。"), group);
    hint->setWordWrap(true);
    hint->setStyleSheet(QStringLiteral("color: #697386; font-size: 11px;"));
    layout->addWidget(hint);
    connect(targetEdit_, &QLineEdit::editingFinished, this, &MainWindow::targetPathChanged);
    connect(referenceEdit_, &QLineEdit::editingFinished, this, &MainWindow::maybeStartAutomaticAnalysis);
    return group;
}

QWidget* MainWindow::createParameterPanel() {
    auto* group = new QGroupBox(tr("分析与处理参数"), this);
    auto* outer = new QVBoxLayout(group);

    autoAnalyzeCheck_ = new QCheckBox(tr("导入待测 XYZ 后自动分析并填入候选频带"), group);
    autoAnalyzeCheck_->setChecked(true);
    enableLocalCheck_ = new QCheckBox(tr("启用局部周期/局部环处理"), group);
    enableLocalCheck_->setChecked(true);
    enableRingCheck_ = new QCheckBox(tr("启用全局同心环处理"), group);
    enableRingCheck_->setChecked(true);
    analyzeButton_ = new QPushButton(tr("立即分析并填入"), group);
    auto* modeRow = new QHBoxLayout;
    modeRow->addWidget(enableLocalCheck_);
    modeRow->addWidget(enableRingCheck_);
    modeRow->addStretch(1);
    modeRow->addWidget(analyzeButton_);
    outer->addWidget(autoAnalyzeCheck_);
    outer->addLayout(modeRow);
    preserveLowOrderCheck_ = new QCheckBox(
        tr("保留低阶面形（piston、倾斜、power、像散）"), group);
    preserveLowOrderCheck_->setChecked(true);
    preserveLowOrderCheck_->setToolTip(
        tr("对最终删除分量重新拟合二次面形并加回，降低误删真实低阶面形的风险。"));
    outer->addWidget(preserveLowOrderCheck_);
    analysisStatusLabel_ = new QLabel(tr("尚未分析。频带留空时，开始处理也会自动检测。"), group);
    analysisStatusLabel_->setWordWrap(true);
    analysisStatusLabel_->setStyleSheet(QStringLiteral("color: #697386; font-size: 11px;"));
    outer->addWidget(analysisStatusLabel_);
    connect(analyzeButton_, &QPushButton::clicked, this, &MainWindow::startArtifactAnalysis);

    auto* tabs = new QTabWidget(group);
    auto* localPage = new QWidget(tabs);
    auto* localForm = new QFormLayout(localPage);
    localBandsEdit_ = new QLineEdit(localPage);
    localBandsEdit_->setPlaceholderText(tr("留空自动检测，例如 60-85; 112-140"));
    localPatchCombo_ = makePowerOfTwoCombo({128, 256, 512}, 256, localPage);
    localStrideSpin_ = new QSpinBox(localPage);
    localStrideSpin_->setRange(8, 512);
    localStrideSpin_->setValue(64);
    thresholdOffsetSpin_ = makeDoubleSpin(-10.0, 10.0, -0.5, 0.1, 2, localPage);
    thresholdOffsetSpin_->setSuffix(tr(" dB"));
    maximumAttenuationSpin_ = makeDoubleSpin(0.0, 80.0, 36.0, 1.0, 1, localPage);
    maximumAttenuationSpin_->setSuffix(tr(" dB"));
    localPassesSpin_ = new QSpinBox(localPage);
    localPassesSpin_->setRange(1, 3);
    localPassesSpin_->setValue(2);
    multiScaleLocalCheck_ = new QCheckBox(tr("启用 512/256 多尺度处理"), localPage);
    multiScaleLocalCheck_->setChecked(true);
    localAttenuationScaleSpin_ = makeDoubleSpin(0.5, 2.5, 1.35, 0.05, 2, localPage);
    localPeakDilationSpin_ = makeDoubleSpin(0.0, 4.0, 1.5, 0.1, 1, localPage);
    localPeakDilationSpin_->setSuffix(tr(" bin"));
    deepCoherentSuppressionCheck_ = new QCheckBox(
        tr("启用宽谱相干深度清除"), localPage);
    deepCoherentSuppressionCheck_->setChecked(true);
    deepCoherentSuppressionCheck_->setToolTip(
        tr("当局部频谱在某一方向高度集中时，在整个候选频带增加软衰减底限；对弯曲、啁啾和相交波纹更有效。"));
    completeResidualBandsCheck_ = new QCheckBox(
        tr("自动补齐残余肩带/频带间隙"), localPage);
    completeResidualBandsCheck_->setChecked(true);
    completeResidualBandsCheck_->setToolTip(
        tr("混合数据中，全局环处理后仍可能留下局部低频弧纹；相邻强频带之间也可能有残余肩带。深度模式会自动加入独立补偿频带。"));
    coherentFloorSpin_ = makeDoubleSpin(0.0, 30.0, 18.0, 1.0, 1, localPage);
    coherentFloorSpin_->setSuffix(tr(" dB"));
    customLocalBandsCheck_ = new QCheckBox(tr("锁定自定义"), localPage);
    customLocalBandsCheck_->setToolTip(tr("勾选后，自动分析和处理结果不会覆盖当前局部频带。"));
    auto* localBandsRow = new QWidget(localPage);
    auto* localBandsLayout = new QHBoxLayout(localBandsRow);
    localBandsLayout->setContentsMargins(0, 0, 0, 0);
    localBandsLayout->addWidget(localBandsEdit_, 1);
    localBandsLayout->addWidget(customLocalBandsCheck_);
    localForm->addRow(tr("局部异常频带"), localBandsRow);
    connect(localBandsEdit_, &QLineEdit::textEdited, this, [this]() {
        customLocalBandsCheck_->setChecked(true);
    });
    localForm->addRow(tr("局部 FFT 窗口"), localPatchCombo_);
    localForm->addRow(tr("窗口步长"), localStrideSpin_);
    localForm->addRow(tr("阈值偏置"), thresholdOffsetSpin_);
    localForm->addRow(tr("最大衰减"), maximumAttenuationSpin_);
    localForm->addRow(tr("迭代次数"), localPassesSpin_);
    localForm->addRow(tr("多尺度"), multiScaleLocalCheck_);
    localForm->addRow(tr("衰减增益"), localAttenuationScaleSpin_);
    localForm->addRow(tr("频谱峰宽扩展"), localPeakDilationSpin_);
    localForm->addRow(tr("宽谱相干清除"), deepCoherentSuppressionCheck_);
    localForm->addRow(tr("残余频带补齐"), completeResidualBandsCheck_);
    localForm->addRow(tr("相干衰减底限上限"), coherentFloorSpin_);
    auto* localHint = new QLabel(
        tr("先用大窗口定位低频，再用小窗口迭代。宽谱相干清除会处理不再表现为单个尖峰的弯曲/啁啾波纹；若删除分量包含真实加工纹理，可关闭或降低底限。"),
        localPage);
    localHint->setWordWrap(true);
    localHint->setStyleSheet(QStringLiteral("color: #697386;"));
    localForm->addRow(localHint);
    tabs->addTab(localPage, tr("局部波纹/局部环"));

    auto* ringPage = new QWidget(tabs);
    auto* ringForm = new QFormLayout(ringPage);
    ringBandsEdit_ = new QLineEdit(ringPage);
    ringBandsEdit_->setPlaceholderText(tr("留空自动检测，例如 4-30"));
    ringStrengthSpin_ = makeDoubleSpin(0.0, 2.0, 1.08, 0.05, 2, ringPage);
    ringRatioThresholdSpin_ = makeDoubleSpin(0.05, 0.80, 0.22, 0.01, 2, ringPage);
    optimizeRingCenterCheck_ = new QCheckBox(tr("自动优化环中心"), ringPage);
    optimizeRingCenterCheck_->setChecked(true);
    ringCenterSearchSpin_ = makeDoubleSpin(0.0, 8.0, 1.5, 0.25, 2, ringPage);
    ringCenterSearchSpin_->setSuffix(tr(" % 口径"));
    ringPassesSpin_ = new QSpinBox(ringPage);
    ringPassesSpin_->setRange(1, 3);
    ringPassesSpin_->setValue(2);
    ringResidualStrengthSpin_ = makeDoubleSpin(0.0, 1.0, 0.65, 0.05, 2, ringPage);
    customRingBandsCheck_ = new QCheckBox(tr("锁定自定义"), ringPage);
    customRingBandsCheck_->setToolTip(tr("勾选后，自动分析和处理结果不会覆盖当前全局同心环频带。"));
    auto* ringBandsRow = new QWidget(ringPage);
    auto* ringBandsLayout = new QHBoxLayout(ringBandsRow);
    ringBandsLayout->setContentsMargins(0, 0, 0, 0);
    ringBandsLayout->addWidget(ringBandsEdit_, 1);
    ringBandsLayout->addWidget(customRingBandsCheck_);
    ringForm->addRow(tr("全局环频带"), ringBandsRow);
    connect(ringBandsEdit_, &QLineEdit::textEdited, this, [this]() {
        customRingBandsCheck_->setChecked(true);
    });
    ringForm->addRow(tr("去除强度"), ringStrengthSpin_);
    ringForm->addRow(tr("轴对称比例阈值"), ringRatioThresholdSpin_);
    ringForm->addRow(tr("环中心优化"), optimizeRingCenterCheck_);
    ringForm->addRow(tr("中心搜索范围"), ringCenterSearchSpin_);
    ringForm->addRow(tr("环迭代次数"), ringPassesSpin_);
    ringForm->addRow(tr("后续迭代强度"), ringResidualStrengthSpin_);
    auto* ringHint = new QLabel(
        tr("自动环中心仅在口径中心附近搜索；使用镜像延拓的径向频谱并进行残差迭代，可减少环中心偏差和频带边缘造成的残留。"),
        ringPage);
    ringHint->setWordWrap(true);
    ringHint->setStyleSheet(QStringLiteral("color: #697386;"));
    ringForm->addRow(ringHint);
    tabs->addTab(ringPage, tr("全局同心环"));

    auto* detectPage = new QWidget(tabs);
    auto* detectForm = new QFormLayout(detectPage);
    referencePatchCombo_ = makePowerOfTwoCombo({64, 128, 256}, 128, detectPage);
    referenceStrideSpin_ = new QSpinBox(detectPage);
    referenceStrideSpin_->setRange(8, 256);
    referenceStrideSpin_->setValue(32);
    referenceQuantileSpin_ = makeDoubleSpin(50.0, 99.9, 95.0, 0.5, 1, detectPage);
    referenceQuantileSpin_->setSuffix(tr(" %"));
    detectionFrequencyMinSpin_ = makeDoubleSpin(0.0, 500.0, 20.0, 1.0, 1, detectPage);
    detectionFrequencyMaxSpin_ = makeDoubleSpin(1.0, 500.0, 180.0, 1.0, 1, detectPage);
    selfDetectionFrequencyMinSpin_ = makeDoubleSpin(0.0, 500.0, 40.0, 1.0, 1, detectPage);
    expandBroadBandsCheck_ = new QCheckBox(tr("无参考时扩展相邻宽波纹频带"), detectPage);
    expandBroadBandsCheck_->setChecked(true);
    expandBroadBandsCheck_->setToolTip(
        tr("以可靠窄峰为种子，向两侧扩展到连续的高支持频谱平台，避免只处理宽波纹的中心频率。"));
    psdSizeCombo_ = makePowerOfTwoCombo({256, 512, 1024}, 512, detectPage);
    detectForm->addRow(tr("阈值标定 FFT 窗口"), referencePatchCombo_);
    detectForm->addRow(tr("标定窗口步长"), referenceStrideSpin_);
    detectForm->addRow(tr("窄带峰分位数"), referenceQuantileSpin_);
    detectForm->addRow(tr("检测频率下限"), detectionFrequencyMinSpin_);
    detectForm->addRow(tr("检测频率上限"), detectionFrequencyMaxSpin_);
    detectForm->addRow(tr("无参考自检下限"), selfDetectionFrequencyMinSpin_);
    detectForm->addRow(tr("宽频带扩展"), expandBroadBandsCheck_);
    detectForm->addRow(tr("显示频谱 FFT 尺寸"), psdSizeCombo_);
    tabs->addTab(detectPage, tr("自动检测/显示"));

    outer->addWidget(tabs);
    return group;
}

QWidget* MainWindow::createActionPanel() {
    auto* group = new QGroupBox(tr("执行与导出"), this);
    auto* layout = new QVBoxLayout(group);
    auto* buttons = new QHBoxLayout;
    startButton_ = new QPushButton(tr("开始处理"), group);
    startButton_->setObjectName(QStringLiteral("primaryButton"));
    cancelButton_ = new QPushButton(tr("取消"), group);
    buttons->addWidget(startButton_, 1);
    buttons->addWidget(cancelButton_);
    layout->addLayout(buttons);
    progressBar_ = new QProgressBar(group);
    progressBar_->setRange(0, 100);
    progressLabel_ = new QLabel(tr("就绪"), group);
    progressLabel_->setWordWrap(true);
    layout->addWidget(progressBar_);
    layout->addWidget(progressLabel_);
    auto* exportRow = new QHBoxLayout;
    exportButton_ = new QPushButton(tr("导出结果图"), group);
    openOutputButton_ = new QPushButton(tr("打开输出目录"), group);
    exportRow->addWidget(exportButton_);
    exportRow->addWidget(openOutputButton_);
    layout->addLayout(exportRow);
    auto* warning = new QLabel(
        tr("自动结果是候选。计量使用前请分别查看“全局环删除分量”和“局部周期删除分量”，避免误删真实加工纹理。"),
        group);
    warning->setWordWrap(true);
    warning->setStyleSheet(QStringLiteral(
        "QLabel { color: #8a4b08; background: #fff7e8; border: 1px solid #f3d29b;"
        " border-radius: 4px; padding: 6px; }"));
    layout->addWidget(warning);
    connect(startButton_, &QPushButton::clicked, this, &MainWindow::startProcessing);
    connect(cancelButton_, &QPushButton::clicked, this, &MainWindow::cancelProcessing);
    connect(exportButton_, &QPushButton::clicked, this, &MainWindow::exportCurrentSnapshot);
    connect(openOutputButton_, &QPushButton::clicked, this, &MainWindow::openOutputDirectory);
    return group;
}

void MainWindow::browseInput(QLineEdit* edit, const QString& caption) {
    const QString initial = edit->text().isEmpty()
        ? QDir::homePath() : QFileInfo(edit->text()).absolutePath();
    const QString fileName = QFileDialog::getOpenFileName(
        this, caption, initial, tr("Zygo XYZ 数据 (*.xyz);;所有文件 (*)"));
    if (fileName.isEmpty()) return;
    edit->setText(QDir::toNativeSeparators(fileName));
    if (outputDirectoryEdit_->text().isEmpty()) {
        outputDirectoryEdit_->setText(QDir::toNativeSeparators(QFileInfo(fileName).absolutePath()));
    }
    if (edit == targetEdit_) {
        targetPathChanged();
    } else {
        maybeStartAutomaticAnalysis();
    }
}

void MainWindow::browseOutputDirectory() {
    const QString initial = outputDirectoryEdit_->text().isEmpty()
        ? QDir::homePath() : outputDirectoryEdit_->text();
    const QString directory = QFileDialog::getExistingDirectory(this, tr("选择输出目录"), initial);
    if (!directory.isEmpty()) outputDirectoryEdit_->setText(QDir::toNativeSeparators(directory));
}

QString MainWindow::outputPathForTarget() const {
    const QFileInfo inputInfo(QDir::fromNativeSeparators(targetEdit_->text().trimmed()));
    return QDir(QDir::fromNativeSeparators(outputDirectoryEdit_->text().trimmed()))
        .filePath(inputInfo.completeBaseName() + QStringLiteral("_filtered.xyz"));
}

interferometer::ProcessingParameters MainWindow::currentParameters(QString* error) const {
    interferometer::ProcessingParameters p;
    QString localError;
    if (!parseFrequencyBandsOptional(localBandsEdit_->text(), p.localPeriodicBands, localError)
        || !parseFrequencyBandsOptional(ringBandsEdit_->text(), p.globalRingBands, localError)) {
        if (error) *error = localError;
        return p;
    }
    p.stftPatch = localPatchCombo_->currentData().toInt();
    p.stftStride = localStrideSpin_->value();
    p.thresholdOffsetDb = thresholdOffsetSpin_->value();
    p.maxAttenuationDb = maximumAttenuationSpin_->value();
    p.localPasses = localPassesSpin_->value();
    p.multiScaleLocal = multiScaleLocalCheck_->isChecked();
    p.localAttenuationScale = localAttenuationScaleSpin_->value();
    p.localPeakDilationSigma = localPeakDilationSpin_->value();
    p.deepCoherentSuppression = deepCoherentSuppressionCheck_->isChecked();
    p.completeResidualBands = completeResidualBandsCheck_->isChecked();
    p.coherentFloorMaxDb = coherentFloorSpin_->value();
    p.expandBroadSelfDetectedBands = expandBroadBandsCheck_->isChecked();
    p.globalRingStrength = ringStrengthSpin_->value();
    p.ringAxisymmetricRatioThreshold = ringRatioThresholdSpin_->value();
    p.optimizeRingCenter = optimizeRingCenterCheck_->isChecked();
    p.ringCenterSearchFraction = ringCenterSearchSpin_->value() / 100.0;
    p.ringPasses = ringPassesSpin_->value();
    p.ringResidualPassStrength = ringResidualStrengthSpin_->value();
    p.preserveLowOrderFigure = preserveLowOrderCheck_->isChecked();
    p.referencePatch = referencePatchCombo_->currentData().toInt();
    p.referenceStride = referenceStrideSpin_->value();
    p.referenceQuantile = referenceQuantileSpin_->value() / 100.0;
    p.referenceFrequencyMin = detectionFrequencyMinSpin_->value();
    p.referenceFrequencyMax = detectionFrequencyMaxSpin_->value();
    p.selfDetectionFrequencyMin = selfDetectionFrequencyMinSpin_->value();
    p.radialPsdSize = psdSizeCombo_->currentData().toInt();
    if (error) error->clear();
    return p;
}

bool MainWindow::buildRequest(interferometer::ProcessingRequest& request, QString& error) const {
    const QString reference = QDir::fromNativeSeparators(referenceEdit_->text().trimmed());
    const QString target = QDir::fromNativeSeparators(targetEdit_->text().trimmed());
    const QString outputDirectory = QDir::fromNativeSeparators(outputDirectoryEdit_->text().trimmed());
    if (target.isEmpty() || !QFileInfo::exists(target)) {
        error = tr("待处理 XYZ 文件不存在：%1").arg(target);
        return false;
    }
    if (!reference.isEmpty() && !QFileInfo::exists(reference)) {
        error = tr("可选参考 XYZ 文件不存在：%1").arg(reference);
        return false;
    }
    if (outputDirectory.isEmpty() || !QDir(outputDirectory).exists()) {
        error = tr("输出目录不存在：%1").arg(outputDirectory);
        return false;
    }
    QString parameterError;
    const interferometer::ProcessingParameters parameters = currentParameters(&parameterError);
    if (!parameterError.isEmpty()) {
        error = parameterError;
        return false;
    }
    if (parameters.stftStride > parameters.stftPatch) {
        error = tr("局部 FFT 窗口步长不能大于窗口尺寸。");
        return false;
    }
    if (parameters.referenceStride > parameters.referencePatch) {
        error = tr("标定窗口步长不能大于标定窗口尺寸。");
        return false;
    }
    if (!(parameters.referenceFrequencyMax > parameters.referenceFrequencyMin)) {
        error = tr("检测频率上限必须大于下限。");
        return false;
    }
    if (customLocalBandsCheck_->isChecked()
        && enableLocalCheck_->isChecked()
        && parameters.localPeriodicBands.empty()) {
        error = tr("已锁定自定义局部频带，但输入为空。");
        return false;
    }
    if (customRingBandsCheck_->isChecked()
        && enableRingCheck_->isChecked()
        && parameters.globalRingBands.empty()) {
        error = tr("已锁定自定义全局环频带，但输入为空。");
        return false;
    }
    if (!autoAnalyzeCheck_->isChecked()) {
        if (enableLocalCheck_->isChecked() && parameters.localPeriodicBands.empty()) {
            error = tr("已启用局部处理，但频带为空且自动分析未启用。");
            return false;
        }
        if (enableRingCheck_->isChecked() && parameters.globalRingBands.empty()) {
            error = tr("已启用全局环处理，但频带为空且自动分析未启用。");
            return false;
        }
    }

    request.referencePath = reference.isEmpty() ? std::string() : utf8Path(reference);
    request.targetPath = utf8Path(target);
    request.outputPath = utf8Path(outputPathForTarget());
    request.parameters = parameters;
    request.enableLocalPeriodicFilter = enableLocalCheck_->isChecked();
    request.enableGlobalRingFilter = enableRingCheck_->isChecked();
    request.autoDetectMissingBands = autoAnalyzeCheck_->isChecked();
    return true;
}

void MainWindow::targetPathChanged() {
    const QString target = QDir::fromNativeSeparators(targetEdit_->text().trimmed());
    result_.reset();
    previewResult_.reset();
    resultTab_->clearResult();
    thresholdLabel_->setText(tr("局部窄带阈值：尚未计算"));
    if (!customLocalBandsCheck_->isChecked()) localBandsEdit_->clear();
    if (!customRingBandsCheck_->isChecked()) ringBandsEdit_->clear();
    pendingAutomaticAnalysis_ = false;
    if (target.isEmpty() || !QFileInfo::exists(target)) {
        progressLabel_->setText(tr("请选择有效的待处理 XYZ。"));
        return;
    }
    pendingAutomaticAnalysis_ = autoAnalyzeCheck_->isChecked();
    startTargetPreview();
}

void MainWindow::maybeStartAutomaticAnalysis() {
    if (!autoAnalyzeCheck_->isChecked()) {
        pendingAutomaticAnalysis_ = false;
        return;
    }
    if (previewThread_) {
        pendingAutomaticAnalysis_ = true;
        return;
    }
    if (workerThread_ || analysisThread_) return;
    const QString target = QDir::fromNativeSeparators(targetEdit_->text().trimmed());
    if (!QFileInfo::exists(target)) return;
    pendingAutomaticAnalysis_ = false;
    QTimer::singleShot(0, this, &MainWindow::startArtifactAnalysis);
}

void MainWindow::startTargetPreview() {
    if (workerThread_ || analysisThread_ || previewThread_) return;
    const QString target = QDir::fromNativeSeparators(targetEdit_->text().trimmed());
    if (target.isEmpty() || !QFileInfo::exists(target)) return;

    progressBar_->setValue(0);
    progressLabel_->setText(tr("正在加载待测数据预览……"));
    appendLog(tr("加载待测数据预览：%1").arg(target));
    previewThread_ = new QThread(this);
    previewWorker_ = new PreviewWorker(
        utf8Path(target),
        psdSizeCombo_ ? psdSizeCombo_->currentData().toInt() : 512);
    previewWorker_->moveToThread(previewThread_);
    connect(previewThread_, &QThread::started, previewWorker_, &PreviewWorker::process);
    connect(previewWorker_, &PreviewWorker::progressChanged, this, &MainWindow::updateProgress);
    connect(previewWorker_, &PreviewWorker::logMessage, this, &MainWindow::appendLog);
    connect(previewWorker_, &PreviewWorker::finished, this, &MainWindow::handlePreviewFinished,
            Qt::BlockingQueuedConnection);
    connect(previewWorker_, &PreviewWorker::failed, this, &MainWindow::handlePreviewFailed);
    connect(previewWorker_, &PreviewWorker::cancelled, this, &MainWindow::handlePreviewCancelled);
    connect(previewWorker_, &PreviewWorker::finished, previewThread_, &QThread::quit);
    connect(previewWorker_, &PreviewWorker::failed, previewThread_, &QThread::quit);
    connect(previewWorker_, &PreviewWorker::cancelled, previewThread_, &QThread::quit);
    connect(previewWorker_, &PreviewWorker::finished, previewWorker_, &QObject::deleteLater);
    connect(previewWorker_, &PreviewWorker::failed, previewWorker_, &QObject::deleteLater);
    connect(previewWorker_, &PreviewWorker::cancelled, previewWorker_, &QObject::deleteLater);
    connect(previewThread_, &QThread::finished, this, [this]() {
        previewThread_->deleteLater();
        previewThread_ = nullptr;
        previewWorker_ = nullptr;
        setBusy(workerThread_ != nullptr || analysisThread_ != nullptr);
        if (pendingAutomaticAnalysis_) maybeStartAutomaticAnalysis();
    });
    setBusy(true);
    previewThread_->start();
}

void MainWindow::startArtifactAnalysis() {
    if (previewThread_) {
        pendingAutomaticAnalysis_ = true;
        return;
    }
    if (workerThread_ || analysisThread_) return;
    const QString target = QDir::fromNativeSeparators(targetEdit_->text().trimmed());
    const QString reference = QDir::fromNativeSeparators(referenceEdit_->text().trimmed());
    if (target.isEmpty() || !QFileInfo::exists(target)) {
        QMessageBox::warning(this, tr("自动分析"), tr("请先选择有效的待处理 XYZ。"));
        return;
    }
    if (!reference.isEmpty() && !QFileInfo::exists(reference)) {
        QMessageBox::warning(this, tr("自动分析"), tr("参考 XYZ 不存在；可清空参考路径后使用无参考模式。"));
        return;
    }
    QString error;
    const interferometer::ProcessingParameters parameters = currentParameters(&error);
    if (!error.isEmpty()) {
        QMessageBox::warning(this, tr("参数错误"), error);
        return;
    }

    progressBar_->setValue(0);
    progressLabel_->setText(tr("正在分析局部周期纹理和全局环纹……"));
    analysisStatusLabel_->setText(reference.isEmpty()
        ? tr("正在使用无参考自校准模式分析……")
        : tr("正在与正常参考数据比较……"));
    analysisStatusLabel_->setStyleSheet(QStringLiteral("color: #356ea8; font-size: 11px;"));
    appendLog(reference.isEmpty()
        ? tr("开始无参考自动分析。")
        : tr("开始参考对比自动分析。"));

    analysisThread_ = new QThread(this);
    analysisWorker_ = new ArtifactAnalysisWorker(
        reference.isEmpty() ? std::string() : utf8Path(reference),
        utf8Path(target),
        parameters);
    analysisWorker_->moveToThread(analysisThread_);
    connect(analysisThread_, &QThread::started, analysisWorker_, &ArtifactAnalysisWorker::process);
    connect(analysisWorker_, &ArtifactAnalysisWorker::progressChanged, this, &MainWindow::updateProgress);
    connect(analysisWorker_, &ArtifactAnalysisWorker::logMessage, this, &MainWindow::appendLog);
    connect(analysisWorker_, &ArtifactAnalysisWorker::finished, this, &MainWindow::handleAnalysisFinished,
            Qt::BlockingQueuedConnection);
    connect(analysisWorker_, &ArtifactAnalysisWorker::failed, this, &MainWindow::handleAnalysisFailed);
    connect(analysisWorker_, &ArtifactAnalysisWorker::cancelled, this, &MainWindow::handleAnalysisCancelled);
    connect(analysisWorker_, &ArtifactAnalysisWorker::finished, analysisThread_, &QThread::quit);
    connect(analysisWorker_, &ArtifactAnalysisWorker::failed, analysisThread_, &QThread::quit);
    connect(analysisWorker_, &ArtifactAnalysisWorker::cancelled, analysisThread_, &QThread::quit);
    connect(analysisWorker_, &ArtifactAnalysisWorker::finished, analysisWorker_, &QObject::deleteLater);
    connect(analysisWorker_, &ArtifactAnalysisWorker::failed, analysisWorker_, &QObject::deleteLater);
    connect(analysisWorker_, &ArtifactAnalysisWorker::cancelled, analysisWorker_, &QObject::deleteLater);
    connect(analysisThread_, &QThread::finished, this, [this]() {
        analysisThread_->deleteLater();
        analysisThread_ = nullptr;
        analysisWorker_ = nullptr;
        setBusy(workerThread_ != nullptr);
    });
    setBusy(true);
    analysisThread_->start();
}

void MainWindow::startProcessing() {
    if (workerThread_ || analysisThread_ || previewThread_) return;
    interferometer::ProcessingRequest request;
    QString error;
    if (!buildRequest(request, error)) {
        QMessageBox::warning(this, tr("参数或文件错误"), error);
        return;
    }
    saveSettings();
    logEdit_->clear();
    progressBar_->setValue(0);
    thresholdLabel_->setText(tr("局部窄带阈值：计算中……"));
    appendLog(tr("开始单文件混合处理。频率单位为 cycles/aperture。"));
    appendLog(tr("输出：%1").arg(QString::fromUtf8(request.outputPath.c_str())));
    setBusy(true);

    workerThread_ = new QThread(this);
    worker_ = new ProcessingWorker(std::move(request));
    worker_->moveToThread(workerThread_);
    connect(workerThread_, &QThread::started, worker_, &ProcessingWorker::process);
    connect(worker_, &ProcessingWorker::progressChanged, this, &MainWindow::updateProgress);
    connect(worker_, &ProcessingWorker::logMessage, this, &MainWindow::appendLog);
    connect(worker_, &ProcessingWorker::finished, this, &MainWindow::handleFinished,
            Qt::BlockingQueuedConnection);
    connect(worker_, &ProcessingWorker::failed, this, &MainWindow::handleFailed);
    connect(worker_, &ProcessingWorker::cancelled, this, &MainWindow::handleCancelled);
    connect(worker_, &ProcessingWorker::finished, workerThread_, &QThread::quit);
    connect(worker_, &ProcessingWorker::failed, workerThread_, &QThread::quit);
    connect(worker_, &ProcessingWorker::cancelled, workerThread_, &QThread::quit);
    connect(worker_, &ProcessingWorker::finished, worker_, &QObject::deleteLater);
    connect(worker_, &ProcessingWorker::failed, worker_, &QObject::deleteLater);
    connect(worker_, &ProcessingWorker::cancelled, worker_, &QObject::deleteLater);
    connect(workerThread_, &QThread::finished, this, [this]() {
        workerThread_->deleteLater();
        workerThread_ = nullptr;
        worker_ = nullptr;
        setBusy(false);
    });
    workerThread_->start();
}

void MainWindow::cancelProcessing() {
    pendingAutomaticAnalysis_ = false;
    if (worker_) worker_->requestCancel();
    if (analysisWorker_) analysisWorker_->requestCancel();
    if (previewWorker_) previewWorker_->requestCancel();
    cancelButton_->setEnabled(false);
    progressLabel_->setText(tr("正在取消……"));
}

void MainWindow::handleAnalysisFinished() {
    const AnalysisResultPtr result = analysisWorker_ ? analysisWorker_->result() : AnalysisResultPtr();
    if (!result) {
        handleAnalysisFailed(tr("自动分析完成，但未取得分析结果。"));
        return;
    }
    if (!customLocalBandsCheck_->isChecked()) {
        localBandsEdit_->setText(bandsText(result->localPeriodicBands));
    }
    if (!customRingBandsCheck_->isChecked()) {
        ringBandsEdit_->setText(bandsText(result->globalRingBands));
    }
    analysisStatusLabel_->setText(QString::fromStdString(result->summary));
    analysisStatusLabel_->setStyleSheet(QStringLiteral("color: #237a3b; font-size: 11px;"));
    progressBar_->setValue(100);
    progressLabel_->setText(tr("自动分析完成；未锁定频带已更新，自定义锁定项保持不变。"));
    appendLog(tr("轴对称 RMS 比例：%1").arg(result->axisymmetricRatio, 0, 'f', 3));
    saveSettings();
}

void MainWindow::handlePreviewFinished() {
    const PreviewResultPtr preview = previewWorker_ ? previewWorker_->result() : PreviewResultPtr();
    if (!preview) {
        handlePreviewFailed(tr("预览加载完成，但未取得数据。"));
        return;
    }
    previewResult_ = preview;
    result_.reset();
    resultTab_->setPreview(previewResult_);
    resultTabs_->setCurrentWidget(resultTab_);
    progressBar_->setValue(100);
    progressLabel_->setText(tr("待测数据已加载并显示。"));
    statusBar()->showMessage(tr("已显示导入数据；可检查残差、剖面和径向频谱。"), 8000);
}

void MainWindow::handlePreviewFailed(const QString& message) {
    pendingAutomaticAnalysis_ = false;
    progressLabel_->setText(tr("预览加载失败"));
    appendLog(tr("预览错误：%1").arg(message));
    QMessageBox::warning(this, tr("预览加载失败"), message);
}

void MainWindow::handlePreviewCancelled() {
    pendingAutomaticAnalysis_ = false;
    progressLabel_->setText(tr("预览加载已取消"));
    appendLog(tr("预览加载已取消。"));
}

void MainWindow::handleFinished() {
    const ProcessingResultPtr result = worker_ ? worker_->result() : ProcessingResultPtr();
    if (!result) {
        handleFailed(tr("处理完成，但未取得处理结果。"));
        return;
    }
    result_ = result;
    previewResult_.reset();
    resultTab_->setResult(result_, &result_->data);
    resultTabs_->setCurrentWidget(resultTab_);
    if (!customLocalBandsCheck_->isChecked()) {
        localBandsEdit_->setText(bandsText(result_->analysis.localPeriodicBands));
    }
    if (!customRingBandsCheck_->isChecked()) {
        ringBandsEdit_->setText(bandsText(result_->analysis.globalRingBands));
    }
    if (result_->narrowBandThresholdDb > 0.0) {
        thresholdLabel_->setText(
            tr("局部窄带阈值：%1 dB（%2）")
                .arg(result_->narrowBandThresholdDb, 0, 'f', 3)
                .arg(result_->thresholdFromReference ? tr("参考标定") : tr("待测数据自标定")));
    } else {
        thresholdLabel_->setText(tr("局部窄带阶段未执行"));
    }
    analysisStatusLabel_->setText(QString::fromStdString(result_->analysis.summary));
    progressBar_->setValue(100);
    progressLabel_->setText(tr("处理完成，XYZ 已写入输出目录。"));
    statusBar()->showMessage(tr("处理完成。可切换综合、全局环和局部周期删除分量。"), 10000);
}

void MainWindow::handleFailed(const QString& message) {
    progressLabel_->setText(tr("处理失败"));
    appendLog(tr("错误：%1").arg(message));
    QMessageBox::critical(this, tr("处理失败"), message);
}

void MainWindow::handleAnalysisFailed(const QString& message) {
    analysisStatusLabel_->setText(tr("自动分析失败：%1").arg(message));
    analysisStatusLabel_->setStyleSheet(QStringLiteral("color: #b42318; font-size: 11px;"));
    progressLabel_->setText(tr("自动分析失败"));
    appendLog(tr("自动分析错误：%1").arg(message));
    QMessageBox::warning(this, tr("自动分析失败"), message);
}

void MainWindow::handleCancelled() {
    progressLabel_->setText(tr("处理已取消"));
    appendLog(tr("处理已取消。"));
}

void MainWindow::handleAnalysisCancelled() {
    progressLabel_->setText(tr("自动分析已取消"));
    analysisStatusLabel_->setText(tr("自动分析已取消。"));
}

void MainWindow::updateProgress(int value, const QString& message) {
    progressBar_->setValue(std::clamp(value, 0, 100));
    progressLabel_->setText(message);
}

void MainWindow::appendLog(const QString& message) {
    logEdit_->appendPlainText(message);
}

void MainWindow::setBusy(bool busy) {
    const bool active = busy || workerThread_ || analysisThread_ || previewThread_;
    startButton_->setEnabled(!active);
    analyzeButton_->setEnabled(!active);
    cancelButton_->setEnabled(active);
    exportButton_->setEnabled(!active && resultTab_->hasResult());
    openOutputButton_->setEnabled(!active && !outputDirectoryEdit_->text().trimmed().isEmpty());
    referenceEdit_->setEnabled(!active);
    targetEdit_->setEnabled(!active);
    outputDirectoryEdit_->setEnabled(!active);
    autoAnalyzeCheck_->setEnabled(!active);
    enableLocalCheck_->setEnabled(!active);
    enableRingCheck_->setEnabled(!active);
    localBandsEdit_->setEnabled(!active);
    ringBandsEdit_->setEnabled(!active);
    customLocalBandsCheck_->setEnabled(!active);
    customRingBandsCheck_->setEnabled(!active);
    deepCoherentSuppressionCheck_->setEnabled(!active);
    completeResidualBandsCheck_->setEnabled(!active);
    coherentFloorSpin_->setEnabled(!active);
    expandBroadBandsCheck_->setEnabled(!active);
}

void MainWindow::exportCurrentSnapshot() {
    if (!resultTab_->hasResult()) return;
    const QString defaultName = QFileInfo(targetEdit_->text()).completeBaseName()
        + QStringLiteral("_result.png");
    const QString path = QFileDialog::getSaveFileName(
        this,
        tr("导出结果图"),
        QDir(outputDirectoryEdit_->text()).filePath(defaultName),
        tr("PNG 图像 (*.png);;JPEG 图像 (*.jpg *.jpeg)"));
    if (path.isEmpty()) return;
    if (!resultTab_->saveSnapshot(path)) {
        QMessageBox::warning(this, tr("导出失败"), tr("无法保存图像：%1").arg(path));
    }
}

void MainWindow::openOutputDirectory() {
    const QString directory = QDir::fromNativeSeparators(outputDirectoryEdit_->text().trimmed());
    if (directory.isEmpty() || !QDir(directory).exists()) {
        QMessageBox::warning(this, tr("输出目录"), tr("输出目录不存在。"));
        return;
    }
    QDesktopServices::openUrl(QUrl::fromLocalFile(directory));
}

void MainWindow::restoreSettings() {
    QSettings settings;
    const int parameterSchema = settings.value(QStringLiteral("parameters/schemaVersion"), 0).toInt();
    const bool useV22Defaults = parameterSchema < 22;
    restoreGeometry(settings.value(QStringLiteral("window/geometry")).toByteArray());
    referenceEdit_->setText(settings.value(QStringLiteral("files/reference")).toString());
    QString target = settings.value(QStringLiteral("files/target")).toString();
    if (target.isEmpty()) target = settings.value(QStringLiteral("files/data1003")).toString();
    if (target.isEmpty()) target = settings.value(QStringLiteral("files/myData")).toString();
    targetEdit_->setText(target);
    outputDirectoryEdit_->setText(settings.value(QStringLiteral("files/outputDirectory")).toString());
    localBandsEdit_->setText(settings.value(QStringLiteral("parameters/localBands")).toString());
    ringBandsEdit_->setText(settings.value(QStringLiteral("parameters/ringBands")).toString());
    customLocalBandsCheck_->setChecked(
        settings.value(QStringLiteral("parameters/customLocalBands"), false).toBool());
    customRingBandsCheck_->setChecked(
        settings.value(QStringLiteral("parameters/customRingBands"), false).toBool());
    autoAnalyzeCheck_->setChecked(settings.value(QStringLiteral("parameters/autoAnalyze"), true).toBool());
    enableLocalCheck_->setChecked(settings.value(QStringLiteral("parameters/enableLocal"), true).toBool());
    enableRingCheck_->setChecked(settings.value(QStringLiteral("parameters/enableRing"), true).toBool());
    localPatchCombo_->setCurrentIndex(std::max(0, localPatchCombo_->findData(
        settings.value(QStringLiteral("parameters/stftPatch"), 256).toInt())));
    localStrideSpin_->setValue(settings.value(QStringLiteral("parameters/stftStride"), 64).toInt());
    thresholdOffsetSpin_->setValue(useV22Defaults ? -1.0
        : settings.value(QStringLiteral("parameters/thresholdOffset"), -1.0).toDouble());
    maximumAttenuationSpin_->setValue(useV22Defaults ? 48.0
        : settings.value(QStringLiteral("parameters/maxAttenuation"), 48.0).toDouble());
    localPassesSpin_->setValue(useV22Defaults ? 3
        : settings.value(QStringLiteral("parameters/localPasses"), 3).toInt());
    multiScaleLocalCheck_->setChecked(settings.value(QStringLiteral("parameters/multiScaleLocal"), true).toBool());
    localAttenuationScaleSpin_->setValue(useV22Defaults ? 1.60
        : settings.value(QStringLiteral("parameters/localAttenuationScale"), 1.60).toDouble());
    localPeakDilationSpin_->setValue(useV22Defaults ? 1.5
        : settings.value(QStringLiteral("parameters/localPeakDilation"), 1.5).toDouble());
    deepCoherentSuppressionCheck_->setChecked(
        settings.value(QStringLiteral("parameters/deepCoherentSuppression"), true).toBool());
    completeResidualBandsCheck_->setChecked(
        settings.value(QStringLiteral("parameters/completeResidualBands"), true).toBool());
    coherentFloorSpin_->setValue(settings.value(
        QStringLiteral("parameters/coherentFloorMaxDb"), 18.0).toDouble());
    ringStrengthSpin_->setValue(useV22Defaults ? 1.12
        : settings.value(QStringLiteral("parameters/ringStrength"), 1.12).toDouble());
    ringRatioThresholdSpin_->setValue(settings.value(QStringLiteral("parameters/ringRatioThreshold"), 0.22).toDouble());
    optimizeRingCenterCheck_->setChecked(settings.value(QStringLiteral("parameters/optimizeRingCenter"), true).toBool());
    ringCenterSearchSpin_->setValue(settings.value(QStringLiteral("parameters/ringCenterSearchPercent"), 1.5).toDouble());
    ringPassesSpin_->setValue(useV22Defaults ? 3
        : settings.value(QStringLiteral("parameters/ringPasses"), 3).toInt());
    ringResidualStrengthSpin_->setValue(useV22Defaults ? 0.75
        : settings.value(QStringLiteral("parameters/ringResidualStrength"), 0.75).toDouble());
    preserveLowOrderCheck_->setChecked(settings.value(QStringLiteral("parameters/preserveLowOrder"), true).toBool());
    referencePatchCombo_->setCurrentIndex(std::max(0, referencePatchCombo_->findData(
        settings.value(QStringLiteral("parameters/referencePatch"), 128).toInt())));
    referenceStrideSpin_->setValue(settings.value(QStringLiteral("parameters/referenceStride"), 32).toInt());
    referenceQuantileSpin_->setValue(settings.value(QStringLiteral("parameters/referenceQuantile"), 95.0).toDouble());
    detectionFrequencyMinSpin_->setValue(settings.value(QStringLiteral("parameters/frequencyMin"), 20.0).toDouble());
    detectionFrequencyMaxSpin_->setValue(settings.value(QStringLiteral("parameters/frequencyMax"), 180.0).toDouble());
    selfDetectionFrequencyMinSpin_->setValue(useV22Defaults ? 40.0
        : settings.value(QStringLiteral("parameters/selfFrequencyMin"), 40.0).toDouble());
    expandBroadBandsCheck_->setChecked(settings.value(
        QStringLiteral("parameters/expandBroadBands"), true).toBool());
    psdSizeCombo_->setCurrentIndex(std::max(0, psdSizeCombo_->findData(
        settings.value(QStringLiteral("parameters/psdSize"), 512).toInt())));
}

void MainWindow::saveSettings() const {
    QSettings settings;
    settings.setValue(QStringLiteral("window/geometry"), saveGeometry());
    settings.setValue(QStringLiteral("files/reference"), referenceEdit_->text());
    settings.setValue(QStringLiteral("files/target"), targetEdit_->text());
    settings.setValue(QStringLiteral("files/outputDirectory"), outputDirectoryEdit_->text());
    settings.setValue(QStringLiteral("parameters/localBands"), localBandsEdit_->text());
    settings.setValue(QStringLiteral("parameters/ringBands"), ringBandsEdit_->text());
    settings.setValue(QStringLiteral("parameters/customLocalBands"), customLocalBandsCheck_->isChecked());
    settings.setValue(QStringLiteral("parameters/customRingBands"), customRingBandsCheck_->isChecked());
    settings.setValue(QStringLiteral("parameters/autoAnalyze"), autoAnalyzeCheck_->isChecked());
    settings.setValue(QStringLiteral("parameters/enableLocal"), enableLocalCheck_->isChecked());
    settings.setValue(QStringLiteral("parameters/enableRing"), enableRingCheck_->isChecked());
    settings.setValue(QStringLiteral("parameters/stftPatch"), localPatchCombo_->currentData());
    settings.setValue(QStringLiteral("parameters/stftStride"), localStrideSpin_->value());
    settings.setValue(QStringLiteral("parameters/thresholdOffset"), thresholdOffsetSpin_->value());
    settings.setValue(QStringLiteral("parameters/maxAttenuation"), maximumAttenuationSpin_->value());
    settings.setValue(QStringLiteral("parameters/localPasses"), localPassesSpin_->value());
    settings.setValue(QStringLiteral("parameters/multiScaleLocal"), multiScaleLocalCheck_->isChecked());
    settings.setValue(QStringLiteral("parameters/localAttenuationScale"), localAttenuationScaleSpin_->value());
    settings.setValue(QStringLiteral("parameters/localPeakDilation"), localPeakDilationSpin_->value());
    settings.setValue(QStringLiteral("parameters/deepCoherentSuppression"), deepCoherentSuppressionCheck_->isChecked());
    settings.setValue(QStringLiteral("parameters/completeResidualBands"), completeResidualBandsCheck_->isChecked());
    settings.setValue(QStringLiteral("parameters/coherentFloorMaxDb"), coherentFloorSpin_->value());
    settings.setValue(QStringLiteral("parameters/expandBroadBands"), expandBroadBandsCheck_->isChecked());
    settings.setValue(QStringLiteral("parameters/ringStrength"), ringStrengthSpin_->value());
    settings.setValue(QStringLiteral("parameters/ringRatioThreshold"), ringRatioThresholdSpin_->value());
    settings.setValue(QStringLiteral("parameters/optimizeRingCenter"), optimizeRingCenterCheck_->isChecked());
    settings.setValue(QStringLiteral("parameters/ringCenterSearchPercent"), ringCenterSearchSpin_->value());
    settings.setValue(QStringLiteral("parameters/ringPasses"), ringPassesSpin_->value());
    settings.setValue(QStringLiteral("parameters/ringResidualStrength"), ringResidualStrengthSpin_->value());
    settings.setValue(QStringLiteral("parameters/preserveLowOrder"), preserveLowOrderCheck_->isChecked());
    settings.setValue(QStringLiteral("parameters/referencePatch"), referencePatchCombo_->currentData());
    settings.setValue(QStringLiteral("parameters/referenceStride"), referenceStrideSpin_->value());
    settings.setValue(QStringLiteral("parameters/referenceQuantile"), referenceQuantileSpin_->value());
    settings.setValue(QStringLiteral("parameters/frequencyMin"), detectionFrequencyMinSpin_->value());
    settings.setValue(QStringLiteral("parameters/frequencyMax"), detectionFrequencyMaxSpin_->value());
    settings.setValue(QStringLiteral("parameters/selfFrequencyMin"), selfDetectionFrequencyMinSpin_->value());
    settings.setValue(QStringLiteral("parameters/psdSize"), psdSizeCombo_->currentData());
    settings.setValue(QStringLiteral("parameters/schemaVersion"), 23);
}

void MainWindow::closeEvent(QCloseEvent* event) {
    if (workerThread_ || analysisThread_ || previewThread_) {
        const auto answer = QMessageBox::question(
            this,
            tr("任务仍在进行"),
            tr("任务尚未完成。是否取消并退出？"),
            QMessageBox::Yes | QMessageBox::No,
            QMessageBox::No);
        if (answer != QMessageBox::Yes) {
            event->ignore();
            return;
        }
        if (worker_) worker_->requestCancel();
        if (analysisWorker_) analysisWorker_->requestCancel();
        if (previewWorker_) previewWorker_->requestCancel();
        if (workerThread_) {
            workerThread_->quit();
            workerThread_->wait();
        }
        if (analysisThread_) {
            analysisThread_->quit();
            analysisThread_->wait();
        }
        if (previewThread_) {
            previewThread_->quit();
            previewThread_->wait();
        }
    }
    saveSettings();
    QMainWindow::closeEvent(event);
}
