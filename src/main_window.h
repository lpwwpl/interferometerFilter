#pragma once

#include "processing_types.h"

#include <QMainWindow>

#include <vector>

class QCheckBox;
class QCloseEvent;
class QComboBox;
class QDoubleSpinBox;
class QDockWidget;
class QLabel;
class QLineEdit;
class QPlainTextEdit;
class QProgressBar;
class QPushButton;
class QSpinBox;
class QTabWidget;
class QThread;
class ProcessingWorker;
class ArtifactAnalysisWorker;
class PreviewWorker;
class ResultTab;
class QWidget;

class MainWindow final : public QMainWindow {
    Q_OBJECT
public:
    explicit MainWindow(QWidget* parent = nullptr);
    ~MainWindow() override;

protected:
    void closeEvent(QCloseEvent* event) override;

private slots:
    void startProcessing();
    void startArtifactAnalysis();
    void startTargetPreview();
    void cancelProcessing();
    void exportCurrentSnapshot();
    void openOutputDirectory();
    void handleFinished();
    void handleAnalysisFinished();
    void handlePreviewFinished();
    void handleFailed(const QString& message);
    void handleAnalysisFailed(const QString& message);
    void handlePreviewFailed(const QString& message);
    void handleCancelled();
    void handleAnalysisCancelled();
    void handlePreviewCancelled();
    void updateProgress(int value, const QString& message);
    void appendLog(const QString& message);
    void handleSpotClicked(double x, double y, int mouseButton, int keyboardModifiers);
    void handleSpotMarkerEdited(int index, double x, double y, double radius);
    void handleSpotMarkerRemoved(int index);
    void autoDetectSpotMarkers();
    void undoSpotMarker();
    void clearSpotMarkers();
    void refreshSpotMarkers();

private:
    void createInterface();
    void applyDefaultDockLayout();
    QWidget* createFilePanel();
    QWidget* createParameterPanel();
    QWidget* createActionPanel();
    void browseInput(QLineEdit* edit, const QString& caption);
    void browseOutputDirectory();
    void maybeStartAutomaticAnalysis();
    void targetPathChanged();
    interferometer::ProcessingParameters currentParameters(QString* error = nullptr) const;
    bool buildRequest(interferometer::ProcessingRequest& request, QString& error) const;
    void setBusy(bool busy);
    void restoreSettings();
    void saveSettings() const;
    QString outputPathForTarget() const;

    QLineEdit* referenceEdit_ = nullptr;
    QLineEdit* targetEdit_ = nullptr;
    QLineEdit* outputDirectoryEdit_ = nullptr;

    QCheckBox* autoAnalyzeCheck_ = nullptr;
    QCheckBox* enableLocalCheck_ = nullptr;
    QCheckBox* enableRingCheck_ = nullptr;
    QPushButton* analyzeButton_ = nullptr;
    QLabel* analysisStatusLabel_ = nullptr;
    QLabel* parameterEditStatusLabel_ = nullptr;
    QDockWidget* fileDock_ = nullptr;
    QDockWidget* analysisDock_ = nullptr;
    QDockWidget* localDock_ = nullptr;
    QDockWidget* detectionDock_ = nullptr;
    QDockWidget* ringDock_ = nullptr;
    QDockWidget* spotDock_ = nullptr;
    QDockWidget* actionDock_ = nullptr;
    QWidget* parameterPanel_ = nullptr;
    std::vector<QWidget*> parameterPanels_;
    std::vector<QDockWidget*> toolDocks_;

    QLineEdit* localBandsEdit_ = nullptr;
    QCheckBox* customLocalBandsCheck_ = nullptr;
    QComboBox* localPatchCombo_ = nullptr;
    QSpinBox* localStrideSpin_ = nullptr;
    QDoubleSpinBox* thresholdOffsetSpin_ = nullptr;
    QDoubleSpinBox* maximumAttenuationSpin_ = nullptr;
    QSpinBox* localPassesSpin_ = nullptr;
    QCheckBox* multiScaleLocalCheck_ = nullptr;
    QDoubleSpinBox* localAttenuationScaleSpin_ = nullptr;
    QDoubleSpinBox* localPeakDilationSpin_ = nullptr;
    QCheckBox* deepCoherentSuppressionCheck_ = nullptr;
    QCheckBox* completeResidualBandsCheck_ = nullptr;
    QDoubleSpinBox* coherentFloorSpin_ = nullptr;
    QCheckBox* localFrftCheck_ = nullptr;
    QSpinBox* frftProfileSamplesSpin_ = nullptr;
    QDoubleSpinBox* frftAlphaMinSpin_ = nullptr;
    QDoubleSpinBox* frftAlphaMaxSpin_ = nullptr;
    QDoubleSpinBox* frftAlphaStepSpin_ = nullptr;
    QDoubleSpinBox* frftMinGainSpin_ = nullptr;
    QDoubleSpinBox* frftBandExpansionSpin_ = nullptr;
    QDoubleSpinBox* frftDirectionWidthSpin_ = nullptr;
    QDoubleSpinBox* frftFloorSpin_ = nullptr;
    QDoubleSpinBox* frftFloorScaleSpin_ = nullptr;

    QCheckBox* enableSpotRepairCheck_ = nullptr;
    QLineEdit* spotRegionsEdit_ = nullptr;
    QComboBox* spotRepairModeCombo_ = nullptr;
    QSpinBox* spotRadiusSpin_ = nullptr;
    QPushButton* spotMarkButton_ = nullptr;
    QPushButton* spotAutoDetectButton_ = nullptr;
    QCheckBox* spotAutoDetectOnLoadCheck_ = nullptr;
    QDoubleSpinBox* spotAutoThresholdSpin_ = nullptr;
    QSpinBox* spotAutoMinRadiusSpin_ = nullptr;
    QSpinBox* spotAutoMaxRadiusSpin_ = nullptr;
    QDoubleSpinBox* spotAutoSymmetrySpin_ = nullptr;
    QSpinBox* spotAutoMaximumCountSpin_ = nullptr;
    QPushButton* spotUndoButton_ = nullptr;
    QPushButton* spotClearButton_ = nullptr;
    QDoubleSpinBox* spotBlendSpin_ = nullptr;
    QDoubleSpinBox* spotStrengthSpin_ = nullptr;
    QSpinBox* spotIterationsSpin_ = nullptr;

    QLineEdit* ringBandsEdit_ = nullptr;
    QCheckBox* customRingBandsCheck_ = nullptr;
    QDoubleSpinBox* ringStrengthSpin_ = nullptr;
    QDoubleSpinBox* ringRatioThresholdSpin_ = nullptr;
    QCheckBox* optimizeRingCenterCheck_ = nullptr;
    QDoubleSpinBox* ringCenterSearchSpin_ = nullptr;
    QSpinBox* ringPassesSpin_ = nullptr;
    QDoubleSpinBox* ringResidualStrengthSpin_ = nullptr;
    QCheckBox* preserveLowOrderCheck_ = nullptr;

    QComboBox* referencePatchCombo_ = nullptr;
    QSpinBox* referenceStrideSpin_ = nullptr;
    QDoubleSpinBox* referenceQuantileSpin_ = nullptr;
    QDoubleSpinBox* detectionFrequencyMinSpin_ = nullptr;
    QDoubleSpinBox* detectionFrequencyMaxSpin_ = nullptr;
    QDoubleSpinBox* selfDetectionFrequencyMinSpin_ = nullptr;
    QCheckBox* expandBroadBandsCheck_ = nullptr;
    QComboBox* psdSizeCombo_ = nullptr;

    QPushButton* startButton_ = nullptr;
    QPushButton* cancelButton_ = nullptr;
    QPushButton* exportButton_ = nullptr;
    QPushButton* openOutputButton_ = nullptr;
    QProgressBar* progressBar_ = nullptr;
    QLabel* progressLabel_ = nullptr;
    QLabel* thresholdLabel_ = nullptr;
    QPlainTextEdit* logEdit_ = nullptr;
    QTabWidget* resultTabs_ = nullptr;
    ResultTab* resultTab_ = nullptr;

    QThread* workerThread_ = nullptr;
    ProcessingWorker* worker_ = nullptr;
    QThread* analysisThread_ = nullptr;
    ArtifactAnalysisWorker* analysisWorker_ = nullptr;
    QThread* previewThread_ = nullptr;
    PreviewWorker* previewWorker_ = nullptr;
    bool pendingAutomaticAnalysis_ = false;
#ifndef Q_MOC_RUN
    ProcessingResultPtr result_;
    PreviewResultPtr previewResult_;
#endif
};
