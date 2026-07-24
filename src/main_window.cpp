#include "main_window.h"

#include "processing_worker.h"
#include "result_tab.h"

#include <QAbstractSpinBox>
#include <QAction>
#include <QApplication>
#include <QCheckBox>
#include <QCloseEvent>
#include <QComboBox>
#include <QDesktopServices>
#include <QDockWidget>
#include <QDir>
#include <QDoubleSpinBox>
#include <QEventLoop>
#include <QFileDialog>
#include <QFileInfo>
#include <QFormLayout>
#include <QFont>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QLayout>
#include <QLineEdit>
#include <QIntValidator>
#include <QMouseEvent>
#include <QMenu>
#include <QMenuBar>
#include <QMessageBox>
#include <QPlainTextEdit>
#include <QProgressBar>
#include <QPushButton>
#include <QSettings>
#include <QSizePolicy>
#include <QSpinBox>
#include <QStatusBar>
#include <QStringList>
#include <QTabWidget>
#include <QThread>
#include <QToolBar>
#include <QTimer>
#include <QUrl>
#include <QVBoxLayout>
#include <QWheelEvent>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace {

	class EditableDoubleSpinBox final : public QDoubleSpinBox {
	public:
		explicit EditableDoubleSpinBox(QWidget* parent = nullptr) : QDoubleSpinBox(parent) {
			setFocusPolicy(Qt::StrongFocus);
			setButtonSymbols(QAbstractSpinBox::UpDownArrows);
			setKeyboardTracking(false);
			if (lineEdit()) lineEdit()->setReadOnly(false);
			setToolTip(QObject::tr("可单击后直接输入，或使用上下箭头。为避免误操作，仅按住 Ctrl 且控件已聚焦时响应滚轮。"));
		}

	protected:
		void mousePressEvent(QMouseEvent* event) override {
			QDoubleSpinBox::mousePressEvent(event);
			if (lineEdit()) {
				lineEdit()->setReadOnly(false);
				lineEdit()->setFocus(Qt::MouseFocusReason);
				lineEdit()->selectAll();
			}
		}

		void wheelEvent(QWheelEvent* event) override {
			if (hasFocus() && (event->modifiers() & Qt::ControlModifier)) {
				QDoubleSpinBox::wheelEvent(event);
			}
			else {
				event->ignore();
			}
		}
	};

	class EditableSpinBox final : public QSpinBox {
	public:
		explicit EditableSpinBox(QWidget* parent = nullptr) : QSpinBox(parent) {
			setFocusPolicy(Qt::StrongFocus);
			setButtonSymbols(QAbstractSpinBox::UpDownArrows);
			setKeyboardTracking(false);
			if (lineEdit()) lineEdit()->setReadOnly(false);
			setToolTip(QObject::tr("可单击后直接输入，或使用上下箭头。为避免误操作，仅按住 Ctrl 且控件已聚焦时响应滚轮。"));
		}

	protected:
		void mousePressEvent(QMouseEvent* event) override {
			QSpinBox::mousePressEvent(event);
			if (lineEdit()) {
				lineEdit()->setReadOnly(false);
				lineEdit()->setFocus(Qt::MouseFocusReason);
				lineEdit()->selectAll();
			}
		}

		void wheelEvent(QWheelEvent* event) override {
			if (hasFocus() && (event->modifiers() & Qt::ControlModifier)) {
				QSpinBox::wheelEvent(event);
			}
			else {
				event->ignore();
			}
		}
	};


	void applyCompactInputSizing(QWidget* panel, bool filePanel = false) {
		if (!panel) return;

		const int spinMinimum = 92;
		const int spinMaximum = 138;
		const int comboMinimum = 118;
		const int comboMaximum = 190;
		const int lineMinimum = filePanel ? 170 : 145;
		const int lineMaximum = filePanel ? 300 : 250;

		const auto spinBoxes = panel->findChildren<QAbstractSpinBox*>();
		for (QAbstractSpinBox* spin : spinBoxes) {
			if (!spin) continue;
			spin->setMinimumWidth(spinMinimum);
			spin->setMaximumWidth(spinMaximum);
			spin->setSizePolicy(QSizePolicy::Fixed, QSizePolicy::Fixed);
		}

		const auto combos = panel->findChildren<QComboBox*>();
		for (QComboBox* combo : combos) {
			if (!combo) continue;
			combo->setMinimumWidth(comboMinimum);
			combo->setMaximumWidth(comboMaximum);
			combo->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon);
			combo->setMinimumContentsLength(8);
			combo->setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Fixed);
		}

		const auto lineEdits = panel->findChildren<QLineEdit*>();
		for (QLineEdit* edit : lineEdits) {
			if (!edit) continue;
			// The line editors embedded in spin boxes and editable combo boxes are
			// governed by their parent controls and must not receive a second width.
			if (qobject_cast<QAbstractSpinBox*>(edit->parentWidget()) ||
				qobject_cast<QComboBox*>(edit->parentWidget())) {
				continue;
			}
			edit->setMinimumWidth(lineMinimum);
			edit->setMaximumWidth(lineMaximum);
			edit->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Fixed);
		}

		const auto forms = panel->findChildren<QFormLayout*>();
		for (QFormLayout* form : forms) {
			if (!form) continue;
			form->setFieldGrowthPolicy(QFormLayout::FieldsStayAtSizeHint);
			form->setRowWrapPolicy(QFormLayout::WrapLongRows);
			form->setLabelAlignment(Qt::AlignLeft | Qt::AlignVCenter);
			form->setHorizontalSpacing(8);
			form->setVerticalSpacing(5);
		}
	}

	std::string utf8Path(const QString& path) {
		const QByteArray bytes = QDir::toNativeSeparators(path).toUtf8();
		return std::string(bytes.constData(), static_cast<std::size_t>(bytes.size()));
	}

	QComboBox* makePowerOfTwoCombo(const QList<int>& values,
		int selected,
		int minimum,
		int maximum,
		QWidget* parent) {
		auto* combo = new QComboBox(parent);
		combo->setEditable(true);
		combo->setInsertPolicy(QComboBox::NoInsert);
		combo->setFocusPolicy(Qt::StrongFocus);
		if (combo->lineEdit()) {
			combo->lineEdit()->setReadOnly(false);
			combo->lineEdit()->setValidator(new QIntValidator(minimum, maximum, combo));
		}
		combo->setToolTip(QObject::tr("可从列表选择，也可直接输入范围内的 2 的整数次幂。"));
		for (int value : values) combo->addItem(QString::number(value), value);
		const int index = combo->findData(selected);
		if (index >= 0) combo->setCurrentIndex(index);
		else combo->setEditText(QString::number(selected));
		return combo;
	}

	int comboIntegerValue(const QComboBox* combo) {
		bool ok = false;
		const int typed = combo ? combo->currentText().trimmed().toInt(&ok) : 0;
		if (ok) return typed;
		return combo ? combo->currentData().toInt() : 0;
	}

	void setComboIntegerValue(QComboBox* combo, int value) {
		if (!combo) return;
		const int index = combo->findData(value);
		if (index >= 0) combo->setCurrentIndex(index);
		else combo->setEditText(QString::number(value));
	}

	bool isPositivePowerOfTwo(int value) {
		return value > 0 && (value & (value - 1)) == 0;
	}

	QSpinBox* makeIntSpin(int minimum,
		int maximum,
		int value,
		int step,
		QWidget* parent) {
		auto* spin = new EditableSpinBox(parent);
		spin->setRange(minimum, maximum);
		spin->setValue(value);
		spin->setSingleStep(step);
		return spin;
	}

	QDoubleSpinBox* makeDoubleSpin(double minimum,
		double maximum,
		double value,
		double step,
		int decimals,
		QWidget* parent) {
		auto* spin = new EditableDoubleSpinBox(parent);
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
			}
			else if (character == QLatin1Char('.') && !token.contains(QLatin1Char('.'))) {
				if (token.isEmpty()) token.append(QLatin1Char('0'));
				token.append(character);
			}
			else if (!flushToken()) {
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


	bool parseSpotRegionsOptional(const QString& text,
		std::vector<interferometer::SpotRegion>& regions,
		QString& error) {
		regions.clear();
		const QString normalized = text.normalized(QString::NormalizationForm_KC).trimmed();
		if (normalized.isEmpty()) return true;
		std::vector<double> values;
		QString token;
		bool hasSign = false;
		auto flushToken = [&]() -> bool {
			if (token.isEmpty() || token == QStringLiteral("-") || token == QStringLiteral("+")) {
				token.clear();
				hasSign = false;
				return true;
			}
			bool ok = false;
			const double value = token.toDouble(&ok);
			if (!ok) {
				error = QObject::tr("无法解析圆斑坐标/半径：%1").arg(token);
				return false;
			}
			values.push_back(value);
			token.clear();
			hasSign = false;
			return true;
		};
		for (int i = 0; i < normalized.size(); ++i) {
			const QChar c = normalized.at(i);
			if (c.isDigit()) {
				token.append(c);
			}
			else if ((c == QLatin1Char('-') || c == QLatin1Char('+')) && token.isEmpty() && !hasSign) {
				token.append(c);
				hasSign = true;
			}
			else if (c == QLatin1Char('.') && !token.contains(QLatin1Char('.'))) {
				if (token.isEmpty() || token == QStringLiteral("-") || token == QStringLiteral("+")) token.append(QLatin1Char('0'));
				token.append(c);
			}
			else if (!flushToken()) {
				return false;
			}
		}
		if (!flushToken()) return false;
		if (values.empty()) return true;
		if ((values.size() % 3U) != 0U) {
			error = QObject::tr("圆斑必须按 x,y,半径 三个数一组，例如：520,328,12; 640,475,10。");
			return false;
		}
		for (std::size_t i = 0; i < values.size(); i += 3U) {
			if (!(values[i + 2U] >= 2.0 && values[i + 2U] <= 120.0)) {
				error = QObject::tr("圆斑半径必须在 2～120 像素之间。");
				return false;
			}
			regions.push_back({ values[i], values[i + 1U], values[i + 2U] });
		}
		return true;
	}

	QString spotRegionsText(const std::vector<interferometer::SpotRegion>& regions) {
		QStringList parts;
		for (const auto& region : regions) {
			parts.append(QStringLiteral("%1,%2,%3")
				.arg(region.x, 0, 'g', 10)
				.arg(region.y, 0, 'g', 10)
				.arg(region.radius, 0, 'g', 8));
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
	setWindowTitle(tr("干涉仪 XYZ 混合环纹/波纹频域处理 v2.5.4.6（左右 Dock 工具栏，基于 v2.5.2）"));
	resize(1680, 940);
	setMinimumSize(1180, 740);
	setDockNestingEnabled(true);
	setDockOptions(QMainWindow::AnimatedDocks |
		QMainWindow::AllowNestedDocks |
		QMainWindow::AllowTabbedDocks);
	setTabPosition(Qt::LeftDockWidgetArea, QTabWidget::North);
	setTabPosition(Qt::RightDockWidgetArea, QTabWidget::North);
	setCorner(Qt::TopLeftCorner, Qt::LeftDockWidgetArea);
	setCorner(Qt::BottomLeftCorner, Qt::LeftDockWidgetArea);
	setCorner(Qt::TopRightCorner, Qt::RightDockWidgetArea);
	setCorner(Qt::BottomRightCorner, Qt::RightDockWidgetArea);

	// The result viewer is the only central widget. Every control group is an
	// independent QDockWidget and may be moved, floated, hidden or tabified.
	auto* resultContainer = new QWidget(this);
	auto* resultLayout = new QVBoxLayout(resultContainer);
	resultLayout->setContentsMargins(0, 0, 0, 0);
	resultLayout->setSpacing(6);
	thresholdLabel_ = new QLabel(tr("局部窄带阈值：尚未计算"), resultContainer);
	thresholdLabel_->setStyleSheet(QStringLiteral(
		"QLabel { background: #f3f6fa; border: 1px solid #d7dce5; padding: 6px 9px; }"));
	resultLayout->addWidget(thresholdLabel_);

	resultTabs_ = new QTabWidget(resultContainer);
	resultTab_ = new ResultTab(resultTabs_);
	logEdit_ = new QPlainTextEdit(resultTabs_);
	logEdit_->setReadOnly(true);
	logEdit_->setMaximumBlockCount(3000);
	resultTabs_->addTab(resultTab_, tr("数据预览 / 处理结果"));
	resultTabs_->addTab(logEdit_, tr("日志"));
	resultLayout->addWidget(resultTabs_, 1);
	connect(resultTab_, &ResultTab::statusMessage, this,
		[this](const QString& message) { statusBar()->showMessage(message, 0); });
	connect(resultTab_, &ResultTab::spotClicked,
		this, &MainWindow::handleSpotClicked);
	resultTab_->setSpotMarkerEditedCallback(
		[this](int index, double x, double y, double radius) {
		handleSpotMarkerEdited(index, x, y, radius);
	});
	resultTab_->setSpotMarkerRemovedCallback(
		[this](int index) { handleSpotMarkerRemoved(index); });
	setCentralWidget(resultContainer);

	auto* viewMenu = menuBar()->addMenu(tr("视图"));
	auto makeDock = [this, viewMenu](const QString& title,
		const QString& objectName,
		QWidget* content,
		Qt::DockWidgetArea area) -> QDockWidget* {
		auto* dock = new QDockWidget(title, this);
		dock->setObjectName(objectName);
		dock->setAllowedAreas(Qt::LeftDockWidgetArea | Qt::RightDockWidgetArea);
		dock->setFeatures(QDockWidget::DockWidgetMovable |
			QDockWidget::DockWidgetFloatable |
			QDockWidget::DockWidgetClosable);
		dock->setMinimumWidth(400);
		dock->setMaximumWidth(600);
		if (content) {
			content->setMinimumWidth(280);
			content->setMaximumWidth(480);
			content->setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Expanding);
			dock->setWidget(content);
		}
		addDockWidget(area, dock);
		QAction* action = dock->toggleViewAction();
		action->setText(title);
		viewMenu->addAction(action);
		toolDocks_.push_back(dock);
		connect(dock, &QDockWidget::topLevelChanged, this,
			[this, dock, title](bool floating) {
			if (floating) dock->resize(420, 820);
			statusBar()->showMessage(
				floating ? tr("%1 已浮动；可拖回主窗口左右两侧停靠。").arg(title)
				: tr("%1 已停靠。").arg(title),
				2500);
		});
		return dock;
	};

	QWidget* filePanel = createFilePanel();
	parameterPanel_ = createParameterPanel();
	QWidget* actionPanel = createActionPanel();

	// createParameterPanel() continues to own all parameter construction and
	// signal wiring. Here its four tab pages are detached and promoted to
	// independent dock widgets; the remaining top section becomes Analysis.
	QWidget* localPanel = nullptr;
	QWidget* ringPanel = nullptr;
	QWidget* spotPanel = nullptr;
	QWidget* detectionPanel = nullptr;
	if (auto* parameterTabs = parameterPanel_->findChild<QTabWidget*>()) {
		auto takeFirstPage = [parameterTabs]() -> QWidget* {
			if (parameterTabs->count() <= 0) return nullptr;
			QWidget* page = parameterTabs->widget(0);
			parameterTabs->removeTab(0);
			if (page) page->setParent(nullptr);
			return page;
		};
		localPanel = takeFirstPage();
		ringPanel = takeFirstPage();
		spotPanel = takeFirstPage();
		detectionPanel = takeFirstPage();
		delete parameterTabs;
	}

	auto makeFallback = [this](const QString& text) -> QWidget* {
		auto* panel = new QWidget(this);
		auto* layout = new QVBoxLayout(panel);
		auto* label = new QLabel(text, panel);
		label->setWordWrap(true);
		layout->addWidget(label);
		layout->addStretch(1);
		return panel;
	};
	if (!localPanel) localPanel = makeFallback(tr("局部 FFT / FrFT 参数页创建失败。"));
	if (!ringPanel) ringPanel = makeFallback(tr("全局同心环参数页创建失败。"));
	if (!spotPanel) spotPanel = makeFallback(tr("圆斑/脏点参数页创建失败。"));
	if (!detectionPanel) detectionPanel = makeFallback(tr("自动检测参数页创建失败。"));

	if (auto* box = qobject_cast<QGroupBox*>(filePanel)) box->setTitle(QString());
	if (auto* box = qobject_cast<QGroupBox*>(parameterPanel_)) box->setTitle(QString());
	if (auto* box = qobject_cast<QGroupBox*>(actionPanel)) box->setTitle(QString());

	// Keep all parameter docks visually compact. File paths may use a slightly
	// wider editor; numeric and selection controls remain narrow enough for a
	// 300--500 px dock without sacrificing direct editing.
	applyCompactInputSizing(filePanel, true);
	applyCompactInputSizing(parameterPanel_);
	applyCompactInputSizing(localPanel);
	applyCompactInputSizing(ringPanel);
	applyCompactInputSizing(spotPanel);
	applyCompactInputSizing(detectionPanel);
	applyCompactInputSizing(actionPanel);

	fileDock_ = makeDock(tr("数据文件与输出"),
		QStringLiteral("fileDockWidget"),
		filePanel,
		Qt::LeftDockWidgetArea);
	actionDock_ = makeDock(tr("执行与导出"),
		QStringLiteral("actionDockWidget"),
		actionPanel,
		Qt::LeftDockWidgetArea);

	analysisDock_ = makeDock(tr("分析控制与状态"),
		QStringLiteral("analysisDockWidget"),
		parameterPanel_,
		Qt::LeftDockWidgetArea);
	detectionDock_ = makeDock(tr("自动检测与显示"),
		QStringLiteral("detectionDockWidget"),
		detectionPanel,
		Qt::LeftDockWidgetArea);


	ringDock_ = makeDock(tr("全局同心环"),
		QStringLiteral("ringDockWidget"),
		ringPanel,
		Qt::RightDockWidgetArea);
	localDock_ = makeDock(tr("局部 FFT / FrFT"),
		QStringLiteral("localDockWidget"),
		localPanel,
		Qt::RightDockWidgetArea);
	spotDock_ = makeDock(tr("局部圆斑 / 脏点"),
		QStringLiteral("spotDockWidget"),
		spotPanel,
		Qt::RightDockWidgetArea);


	// Toolbar buttons control the docks that are currently located on the
	// left or right side. Floating docks are intentionally not affected.
	auto* dockVisibilityToolBar = new QToolBar(tr("Dock 面板显示"), this);
	dockVisibilityToolBar->setObjectName(QStringLiteral("dockVisibilityToolBar"));
	dockVisibilityToolBar->setAllowedAreas(Qt::TopToolBarArea | Qt::BottomToolBarArea);
	dockVisibilityToolBar->setMovable(true);
	dockVisibilityToolBar->setFloatable(false);
	dockVisibilityToolBar->setToolButtonStyle(Qt::ToolButtonTextOnly);
	addToolBar(Qt::TopToolBarArea, dockVisibilityToolBar);

	auto* toggleLeftDocksAction =
		dockVisibilityToolBar->addAction(tr("隐藏左侧 Dock"));
	toggleLeftDocksAction->setObjectName(QStringLiteral("toggleLeftDocksAction"));
	toggleLeftDocksAction->setCheckable(true);
	toggleLeftDocksAction->setChecked(true);
	toggleLeftDocksAction->setToolTip(
		tr("隐藏或显示当前停靠在主窗口左侧的全部 Dock 面板。"));

	auto* toggleRightDocksAction =
		dockVisibilityToolBar->addAction(tr("隐藏右侧 Dock"));
	toggleRightDocksAction->setObjectName(QStringLiteral("toggleRightDocksAction"));
	toggleRightDocksAction->setCheckable(true);
	toggleRightDocksAction->setChecked(true);
	toggleRightDocksAction->setToolTip(
		tr("隐藏或显示当前停靠在主窗口右侧的全部 Dock 面板。"));

	auto setDockAreaVisible =
		[this](Qt::DockWidgetArea area, bool visible) {
		for (QDockWidget* dock : toolDocks_) {
			if (!dock || dockWidgetArea(dock) != area) continue;
			dock->setVisible(visible);
		}
	};

	auto updateDockAreaAction =
		[this](QAction* action,
			Qt::DockWidgetArea area,
			const QString& sideName) {
		bool hasDock = false;
		bool anyVisible = false;
		for (QDockWidget* dock : toolDocks_) {
			if (!dock || dockWidgetArea(dock) != area) continue;
			hasDock = true;
			anyVisible = anyVisible || dock->isVisible();
		}

		action->setEnabled(hasDock);
		action->setChecked(anyVisible);
		action->setText(anyVisible
			? tr("隐藏%1 Dock").arg(sideName)
			: tr("显示%1 Dock").arg(sideName));
	};

	auto updateLeftDockAction =
		[updateDockAreaAction, toggleLeftDocksAction]() {
		updateDockAreaAction(toggleLeftDocksAction,
			Qt::LeftDockWidgetArea,
			QObject::tr("左侧"));
	};
	auto updateRightDockAction =
		[updateDockAreaAction, toggleRightDocksAction]() {
		updateDockAreaAction(toggleRightDocksAction,
			Qt::RightDockWidgetArea,
			QObject::tr("右侧"));
	};

	connect(toggleLeftDocksAction, &QAction::triggered, this,
		[this, setDockAreaVisible, updateLeftDockAction](bool visible) {
		setDockAreaVisible(Qt::LeftDockWidgetArea, visible);
		updateLeftDockAction();
		statusBar()->showMessage(
			visible ? tr("已显示左侧 Dock 面板。")
			: tr("已隐藏左侧 Dock 面板。"),
			2000);
	});
	connect(toggleRightDocksAction, &QAction::triggered, this,
		[this, setDockAreaVisible, updateRightDockAction](bool visible) {
		setDockAreaVisible(Qt::RightDockWidgetArea, visible);
		updateRightDockAction();
		statusBar()->showMessage(
			visible ? tr("已显示右侧 Dock 面板。")
			: tr("已隐藏右侧 Dock 面板。"),
			2000);
	});

	// Keep toolbar button states synchronized when a dock is individually
	// closed, restored, moved to the opposite side or changed to floating.
	for (QDockWidget* dock : toolDocks_) {
		if (!dock) continue;
		connect(dock, &QDockWidget::visibilityChanged, this,
			[updateLeftDockAction, updateRightDockAction](bool) {
			updateLeftDockAction();
			updateRightDockAction();
		});
		connect(dock, &QDockWidget::dockLocationChanged, this,
			[updateLeftDockAction, updateRightDockAction](Qt::DockWidgetArea) {
			updateLeftDockAction();
			updateRightDockAction();
		});
		connect(dock, &QDockWidget::topLevelChanged, this,
			[updateLeftDockAction, updateRightDockAction](bool) {
			updateLeftDockAction();
			updateRightDockAction();
		});
	}

	viewMenu->addSeparator();
	QAction* dockToolBarAction = dockVisibilityToolBar->toggleViewAction();
	dockToolBarAction->setText(tr("Dock 面板显示工具栏"));
	viewMenu->addAction(dockToolBarAction);

	parameterPanels_ = {
		 localPanel, ringPanel, spotPanel,analysisDock_,detectionDock_
	};

	viewMenu->addSeparator();
	auto* resetDockAction = viewMenu->addAction(tr("恢复默认左右 Dock 布局"));
	connect(resetDockAction, &QAction::triggered,
		this, &MainWindow::applyDefaultDockLayout);

	applyDefaultDockLayout();
	updateLeftDockAction();
	updateRightDockAction();

	setStyleSheet(QStringLiteral(R"(
        QDockWidget::title { background: #eef2f7; border-bottom: 1px solid #d7dce5;
                             padding: 5px 8px; font-weight: 600; }
        QGroupBox { font-weight: 600; border: 1px solid #d7dce5; border-radius: 5px;
                    margin-top: 5px; padding-top: 5px; }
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

void MainWindow::applyDefaultDockLayout() {
	const std::vector<QDockWidget*> docks = {
		fileDock_, analysisDock_, localDock_, detectionDock_,
		ringDock_, spotDock_, actionDock_
	};
	for (QDockWidget* dock : docks) {
		if (!dock) continue;
		dock->setFloating(false);
		removeDockWidget(dock);
		dock->show();
	}

	// Left: the data/output dock remains independently visible at the top.
	// Analysis, local FFT/FrFT and detection share a tab group below it.
	addDockWidget(Qt::LeftDockWidgetArea, fileDock_);
	addDockWidget(Qt::LeftDockWidgetArea, actionDock_);
	tabifyDockWidget(fileDock_, actionDock_);
	//splitDockWidget(fileDock_, actionDock_, Qt::Vertical);
	addDockWidget(Qt::LeftDockWidgetArea, analysisDock_);
	addDockWidget(Qt::LeftDockWidgetArea, detectionDock_);
	tabifyDockWidget(analysisDock_, detectionDock_);
	analysisDock_->raise();

	// Right: ring and spot are independent tabified docks. Execution remains
	// visible below them so Start/Cancel/Export do not disappear when tabs are
	// switched.
	addDockWidget(Qt::RightDockWidgetArea, ringDock_);
	addDockWidget(Qt::RightDockWidgetArea, spotDock_);
	addDockWidget(Qt::RightDockWidgetArea, localDock_);
	tabifyDockWidget(ringDock_, spotDock_);
	tabifyDockWidget(ringDock_, localDock_);
	ringDock_->raise();


	statusBar()->showMessage(
		tr("已恢复默认布局：左上为独立的数据文件与输出 Dock；左下为分析/局部/检测标签组；右侧为全局环/圆斑和执行区。"),
		5000);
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
		browse->setFixedWidth(64);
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
	outputBrowse->setFixedWidth(64);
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
	auto* modeRow = new QVBoxLayout;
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
	parameterEditStatusLabel_ = new QLabel(tr("参数状态：可编辑（预览和自动分析期间也可修改；正式处理期间锁定）"), group);
	parameterEditStatusLabel_->setWordWrap(true);
	parameterEditStatusLabel_->setStyleSheet(QStringLiteral(
		"color: #237a3b; background: #edf9f0; border: 1px solid #b9e0c2; border-radius: 4px; padding: 5px;"));
	outer->addWidget(parameterEditStatusLabel_);
	connect(analyzeButton_, &QPushButton::clicked, this, &MainWindow::startArtifactAnalysis);

	auto* tabs = new QTabWidget(group);
	auto* localPage = new QWidget(tabs);
	auto* localForm = new QFormLayout(localPage);
	localBandsEdit_ = new QLineEdit(localPage);
	localBandsEdit_->setPlaceholderText(tr("留空自动检测，例如 60-85; 112-140"));
	localPatchCombo_ = makePowerOfTwoCombo({ 64, 128, 256, 512, 1024 }, 256, 32, 2048, localPage);
	localStrideSpin_ = makeIntSpin(8, 1024, 64, 1, localPage);
	thresholdOffsetSpin_ = makeDoubleSpin(-10.0, 10.0, -0.5, 0.1, 2, localPage);
	thresholdOffsetSpin_->setSuffix(tr(" dB"));
	maximumAttenuationSpin_ = makeDoubleSpin(0.0, 80.0, 36.0, 1.0, 1, localPage);
	maximumAttenuationSpin_->setSuffix(tr(" dB"));
	localPassesSpin_ = makeIntSpin(1, 8, 2, 1, localPage);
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
	localFrftCheck_ = new QCheckBox(tr("启用局部 FrFT 啁啾辅助"), localPage);
	localFrftCheck_->setChecked(true);
	localFrftCheck_->setToolTip(
		tr("仅在方向性强、疑似频率漂移的局部窗口扫描有限 FrFT 阶次；FrFT 只辅助扩大局部 FFT 软掩膜，不直接在多个分数域删除数据。"));
	frftProfileSamplesSpin_ = makeIntSpin(32, 128, 64, 8, localPage);
	frftAlphaMinSpin_ = makeDoubleSpin(0.10, 1.95, 0.70, 0.05, 3, localPage);
	frftAlphaMaxSpin_ = makeDoubleSpin(0.10, 1.95, 1.30, 0.05, 3, localPage);
	frftAlphaStepSpin_ = makeDoubleSpin(0.005, 0.50, 0.05, 0.005, 3, localPage);
	frftMinGainSpin_ = makeDoubleSpin(0.0, 8.0, 1.00, 0.25, 2, localPage);
	frftMinGainSpin_->setSuffix(tr(" dB"));
	frftBandExpansionSpin_ = makeDoubleSpin(0.0, 40.0, 16.0, 1.0, 1, localPage);
	frftBandExpansionSpin_->setSuffix(tr(" cycles/aperture"));
	frftDirectionWidthSpin_ = makeDoubleSpin(2.0, 45.0, 12.0, 1.0, 1, localPage);
	frftDirectionWidthSpin_->setSuffix(tr(" °"));
	frftFloorSpin_ = makeDoubleSpin(0.0, 30.0, 14.0, 1.0, 1, localPage);
	frftFloorSpin_->setSuffix(tr(" dB"));
	frftFloorScaleSpin_ = makeDoubleSpin(0.0, 10.0, 3.0, 0.25, 2, localPage);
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
	localForm->addRow(tr("局部 FrFT"), localFrftCheck_);
	localForm->addRow(tr("FrFT 剖面采样数"), frftProfileSamplesSpin_);
	localForm->addRow(tr("FrFT 阶次下限 αmin"), frftAlphaMinSpin_);
	localForm->addRow(tr("FrFT 阶次上限 αmax"), frftAlphaMaxSpin_);
	localForm->addRow(tr("FrFT 阶次步长 Δα"), frftAlphaStepSpin_);
	localForm->addRow(tr("FrFT 最小集中增益"), frftMinGainSpin_);
	localForm->addRow(tr("FrFT 最大频带扩展"), frftBandExpansionSpin_);
	localForm->addRow(tr("FrFT 方向半宽"), frftDirectionWidthSpin_);
	localForm->addRow(tr("FrFT 辅助衰减上限"), frftFloorSpin_);
	localForm->addRow(tr("FrFT 辅助衰减增益"), frftFloorScaleSpin_);
	auto* localHint = new QLabel(
		tr("先用大窗口定位低频，再用小窗口迭代。宽谱相干清除处理频带内的弯曲/宽谱能量；局部 FrFT 进一步识别近似线性啁啾并按方向扩展 FFT 掩膜。若删除分量包含真实加工纹理，可关闭 FrFT 或提高最小集中增益。"),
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
	ringPassesSpin_ = makeIntSpin(1, 8, 2, 1, ringPage);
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

	auto* spotPage = new QWidget(tabs);
	auto* spotForm = new QFormLayout(spotPage);
	enableSpotRepairCheck_ = new QCheckBox(tr("启用局部圆斑/脏点修复"), spotPage);
	enableSpotRepairCheck_->setChecked(false);
	enableSpotRepairCheck_->setToolTip(
		tr("用于孤立牛眼圆斑、灰尘污染或局部相位异常；不使用频域全局衰减。请只标记确认属于伪影的区域。"));
	spotRepairModeCombo_ = new QComboBox(spotPage);
	spotRepairModeCombo_->addItem(tr("分析时临时屏蔽，输出前插值恢复（推荐）"), 0);
	spotRepairModeCombo_->addItem(tr("不临时屏蔽，直接在最终结果中插值"), 1);
	spotRegionsEdit_ = new QLineEdit(spotPage);
	spotRegionsEdit_->setPlaceholderText(tr("x,y,半径；例如 520,328,12; 640,475,10"));
	spotRadiusSpin_ = makeIntSpin(2, 240, 12, 1, spotPage);
	spotRadiusSpin_->setSuffix(tr(" px"));
	spotMarkButton_ = new QPushButton(tr("预览标记"), spotPage);
	spotMarkButton_->setCheckable(true);
	spotAutoDetectButton_ = new QPushButton(tr("自动识别全部圆斑"), spotPage);
	spotAutoDetectOnLoadCheck_ = new QCheckBox(tr("导入后自动识别圆斑"), spotPage);
	spotAutoDetectOnLoadCheck_->setChecked(true);
	spotAutoThresholdSpin_ = makeDoubleSpin(1.5, 10.0, 4.5, 0.25, 2, spotPage);
	spotAutoThresholdSpin_->setSuffix(tr(" σ"));
	spotAutoMinRadiusSpin_ = makeIntSpin(2, 160, 3, 1, spotPage);
	spotAutoMinRadiusSpin_->setSuffix(tr(" px"));
	spotAutoMaxRadiusSpin_ = makeIntSpin(3, 240, 36, 1, spotPage);
	spotAutoMaxRadiusSpin_->setSuffix(tr(" px"));
	spotAutoSymmetrySpin_ = makeDoubleSpin(0.0, 0.95, 0.18, 0.02, 2, spotPage);
	spotAutoMaximumCountSpin_ = makeIntSpin(1, 5000, 256, 1, spotPage);
	spotUndoButton_ = new QPushButton(tr("撤销Last"), spotPage);
	spotClearButton_ = new QPushButton(tr("清空标记"), spotPage);
	auto* spotButtons = new QWidget(spotPage);
	auto* spotButtonsLayout = new QVBoxLayout(spotButtons);
	spotButtonsLayout->setContentsMargins(0, 0, 0, 0);
	spotButtonsLayout->addWidget(spotMarkButton_, 1);
	spotButtonsLayout->addWidget(spotAutoDetectButton_, 1);
	spotButtonsLayout->addWidget(spotUndoButton_);
	spotButtonsLayout->addWidget(spotClearButton_);
	spotBlendSpin_ = makeDoubleSpin(0.0, 30.0, 4.0, 0.5, 1, spotPage);
	spotBlendSpin_->setSuffix(tr(" px"));
	spotStrengthSpin_ = makeDoubleSpin(0.0, 1.0, 1.0, 0.05, 2, spotPage);
	spotIterationsSpin_ = makeIntSpin(20, 5000, 250, 10, spotPage);
	spotForm->addRow(enableSpotRepairCheck_);
	spotForm->addRow(tr("处理方式"), spotRepairModeCombo_);
	spotForm->addRow(tr("圆斑列表"), spotRegionsEdit_);
	spotForm->addRow(tr("新标记默认半径"), spotRadiusSpin_);
	spotForm->addRow(tr("标记/识别"), spotButtons);
	spotForm->addRow(spotAutoDetectOnLoadCheck_);
	spotForm->addRow(tr("自动识别阈值"), spotAutoThresholdSpin_);
	spotForm->addRow(tr("自动最小半径"), spotAutoMinRadiusSpin_);
	spotForm->addRow(tr("自动最大半径"), spotAutoMaxRadiusSpin_);
	spotForm->addRow(tr("最小径向对称度"), spotAutoSymmetrySpin_);
	spotForm->addRow(tr("最大候选数量"), spotAutoMaximumCountSpin_);
	spotForm->addRow(tr("边缘过渡宽度"), spotBlendSpin_);
	spotForm->addRow(tr("修复强度"), spotStrengthSpin_);
	spotForm->addRow(tr("调和插值迭代"), spotIterationsSpin_);
	auto* spotHint = new QLabel(
		tr("标记模式使用十字光标：空白处左键添加；拖动圆内可移动圆心；拖动圆周方形手柄或 Shift+拖动可调整半径；鼠标位于圆内时滚轮缩放半径；右键圆斑删除。自动识别会生成可继续拖动修正的候选圆。"),
		spotPage);
	spotHint->setWordWrap(true);
	spotHint->setStyleSheet(QStringLiteral("color: #8a4b08;"));
	spotForm->addRow(spotHint);
	tabs->addTab(spotPage, tr("局部圆斑/脏点"));
	connect(spotMarkButton_, &QPushButton::toggled, this, [this](bool checked) {
		spotMarkButton_->setText(checked ? tr("退出标记模式") : tr("在右侧预览中标记"));
		resultTab_->setSpotSelectionEnabled(checked);
		if (checked) {
			resultTabs_->setCurrentWidget(resultTab_);
			statusBar()->showMessage(tr("十字标记模式：空白处左键添加；拖动圆内移动；拖动圆周/Shift+拖动改半径；圆内滚轮缩放；右键删除。"), 0);
		}
	});
	connect(spotAutoDetectButton_, &QPushButton::clicked,
		this, &MainWindow::autoDetectSpotMarkers);
	connect(spotUndoButton_, &QPushButton::clicked, this, &MainWindow::undoSpotMarker);
	connect(spotClearButton_, &QPushButton::clicked, this, &MainWindow::clearSpotMarkers);
	connect(spotRegionsEdit_, &QLineEdit::textChanged, this, &MainWindow::refreshSpotMarkers);
	connect(spotRepairModeCombo_, QOverload<int>::of(&QComboBox::currentIndexChanged),
		this, [this](int) {
		spotBlendSpin_->setEnabled(isEnabled());
		spotStrengthSpin_->setEnabled(isEnabled());
		spotIterationsSpin_->setEnabled(isEnabled());
	});

	auto* detectPage = new QWidget(tabs);
	auto* detectForm = new QFormLayout(detectPage);
	referencePatchCombo_ = makePowerOfTwoCombo({ 32, 64, 128, 256, 512 }, 128, 16, 2048, detectPage);
	referenceStrideSpin_ = makeIntSpin(1, 1024, 32, 1, detectPage);
	referenceQuantileSpin_ = makeDoubleSpin(50.0, 99.9, 95.0, 0.5, 1, detectPage);
	referenceQuantileSpin_->setSuffix(tr(" %"));
	detectionFrequencyMinSpin_ = makeDoubleSpin(0.0, 500.0, 20.0, 1.0, 1, detectPage);
	detectionFrequencyMaxSpin_ = makeDoubleSpin(1.0, 500.0, 180.0, 1.0, 1, detectPage);
	selfDetectionFrequencyMinSpin_ = makeDoubleSpin(0.0, 500.0, 40.0, 1.0, 1, detectPage);
	expandBroadBandsCheck_ = new QCheckBox(tr("无参考时扩展相邻宽波纹频带"), detectPage);
	expandBroadBandsCheck_->setChecked(true);
	expandBroadBandsCheck_->setToolTip(
		tr("以可靠窄峰为种子，向两侧扩展到连续的高支持频谱平台，避免只处理宽波纹的中心频率。"));
	psdSizeCombo_ = makePowerOfTwoCombo({ 128, 256, 512, 1024, 2048 }, 512, 64, 4096, detectPage);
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
	}
	else {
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
	p.enableLocalSpotRepair = enableSpotRepairCheck_->isChecked();
	if (p.enableLocalSpotRepair
		&& !parseSpotRegionsOptional(spotRegionsEdit_->text(), p.localSpotRegions, localError)) {
		if (error) *error = localError;
		return p;
	}
	p.stftPatch = comboIntegerValue(localPatchCombo_);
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
	p.enableLocalFrftAssist = localFrftCheck_->isChecked();
	p.frftProfileSamples = frftProfileSamplesSpin_->value();
	p.frftAlphaMin = frftAlphaMinSpin_->value();
	p.frftAlphaMax = frftAlphaMaxSpin_->value();
	p.frftAlphaStep = frftAlphaStepSpin_->value();
	p.frftMinimumConcentrationGainDb = frftMinGainSpin_->value();
	p.frftMaximumBandExpansion = frftBandExpansionSpin_->value();
	p.frftDirectionHalfWidthDegrees = frftDirectionWidthSpin_->value();
	p.frftFloorMaxDb = frftFloorSpin_->value();
	p.frftFloorScale = frftFloorScaleSpin_->value();
	p.spotMaskAsNoData = spotRepairModeCombo_->currentData().toInt() == 0;
	p.spotBlendWidthPixels = spotBlendSpin_->value();
	p.spotRepairStrength = spotStrengthSpin_->value();
	p.spotHarmonicIterations = spotIterationsSpin_->value();
	p.expandBroadSelfDetectedBands = expandBroadBandsCheck_->isChecked();
	p.globalRingStrength = ringStrengthSpin_->value();
	p.ringAxisymmetricRatioThreshold = ringRatioThresholdSpin_->value();
	p.optimizeRingCenter = optimizeRingCenterCheck_->isChecked();
	p.ringCenterSearchFraction = ringCenterSearchSpin_->value() / 100.0;
	p.ringPasses = ringPassesSpin_->value();
	p.ringResidualPassStrength = ringResidualStrengthSpin_->value();
	p.preserveLowOrderFigure = preserveLowOrderCheck_->isChecked();
	p.referencePatch = comboIntegerValue(referencePatchCombo_);
	p.referenceStride = referenceStrideSpin_->value();
	p.referenceQuantile = referenceQuantileSpin_->value() / 100.0;
	p.referenceFrequencyMin = detectionFrequencyMinSpin_->value();
	p.referenceFrequencyMax = detectionFrequencyMaxSpin_->value();
	p.selfDetectionFrequencyMin = selfDetectionFrequencyMinSpin_->value();
	p.radialPsdSize = comboIntegerValue(psdSizeCombo_);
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
	if (!isPositivePowerOfTwo(parameters.stftPatch)) {
		error = tr("局部 FFT 窗口必须是 2 的整数次幂，例如 64、128、256、512。");
		return false;
	}
	if (!isPositivePowerOfTwo(parameters.referencePatch)) {
		error = tr("阈值标定 FFT 窗口必须是 2 的整数次幂。");
		return false;
	}
	if (!isPositivePowerOfTwo(parameters.radialPsdSize)) {
		error = tr("显示频谱 FFT 尺寸必须是 2 的整数次幂。");
		return false;
	}
	if (parameters.enableLocalFrftAssist
		&& (!(parameters.frftAlphaMax >= parameters.frftAlphaMin)
			|| parameters.frftAlphaStep <= 0.0)) {
		error = tr("FrFT 阶次范围无效：αmax 必须不小于 αmin，且 Δα 必须大于 0。");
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
	if (enableSpotRepairCheck_->isChecked() && parameters.localSpotRegions.empty()) {
		error = tr("已启用局部圆斑修复，但尚未标记任何圆斑。");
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
	if (spotMarkButton_) spotMarkButton_->setChecked(false);
	if (spotRegionsEdit_) spotRegionsEdit_->clear();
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
		psdSizeCombo_ ? comboIntegerValue(psdSizeCombo_) : 512);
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
	refreshSpotMarkers();
	resultTabs_->setCurrentWidget(resultTab_);
	progressBar_->setValue(100);
	progressLabel_->setText(tr("待测数据已加载并显示。"));
	statusBar()->showMessage(tr("已显示导入数据；可检查残差、剖面和径向频谱。"), 8000);
	if (spotAutoDetectOnLoadCheck_ && spotAutoDetectOnLoadCheck_->isChecked()) {
		QTimer::singleShot(0, this, &MainWindow::autoDetectSpotMarkers);
	}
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
	refreshSpotMarkers();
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
	}
	else {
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

void MainWindow::handleSpotClicked(double x,
	double y,
	int mouseButton,
	int keyboardModifiers) {
	std::vector<interferometer::SpotRegion> regions;
	QString error;
	if (!parseSpotRegionsOptional(spotRegionsEdit_->text(), regions, error)) {
		QMessageBox::warning(this, tr("圆斑列表格式错误"), error);
		return;
	}
	const bool remove = mouseButton == static_cast<int>(Qt::RightButton)
		|| (keyboardModifiers & static_cast<int>(Qt::ShiftModifier));
	if (remove) {
		if (regions.empty()) return;
		std::size_t best = 0;
		double bestDistance = std::numeric_limits<double>::infinity();
		for (std::size_t i = 0; i < regions.size(); ++i) {
			const double distance = std::hypot(regions[i].x - x, regions[i].y - y);
			if (distance < bestDistance) {
				bestDistance = distance;
				best = i;
			}
		}
		regions.erase(regions.begin() + static_cast<std::ptrdiff_t>(best));
	}
	else {
		regions.push_back({ x, y, static_cast<double>(spotRadiusSpin_->value()) });
		enableSpotRepairCheck_->setChecked(true);
	}
	spotRegionsEdit_->setText(spotRegionsText(regions));
	refreshSpotMarkers();
}

void MainWindow::handleSpotMarkerEdited(int index,
	double x,
	double y,
	double radius) {
	std::vector<interferometer::SpotRegion> regions;
	QString error;
	if (!parseSpotRegionsOptional(spotRegionsEdit_->text(), regions, error)) return;
	if (index < 0 || index >= static_cast<int>(regions.size())) return;
	regions[static_cast<std::size_t>(index)] = {
		x, y, std::clamp(radius, 2.0, 120.0) };
	spotRegionsEdit_->setText(spotRegionsText(regions));
}

void MainWindow::handleSpotMarkerRemoved(int index) {
	std::vector<interferometer::SpotRegion> regions;
	QString error;
	if (!parseSpotRegionsOptional(spotRegionsEdit_->text(), regions, error)) return;
	if (index < 0 || index >= static_cast<int>(regions.size())) return;
	regions.erase(regions.begin() + static_cast<std::ptrdiff_t>(index));
	spotRegionsEdit_->setText(spotRegionsText(regions));
}

void MainWindow::autoDetectSpotMarkers() {
#ifndef Q_MOC_RUN
	const interferometer::DataSetResult* source = nullptr;
	if (previewResult_) source = previewResult_.get();
	else if (result_) source = &result_->data;
	if (!source) {
		QMessageBox::information(this, tr("自动识别圆斑"), tr("请先导入待测 XYZ 数据。"));
		return;
	}
	if (spotAutoMinRadiusSpin_->value() > spotAutoMaxRadiusSpin_->value()) {
		QMessageBox::warning(this, tr("自动识别圆斑"), tr("自动最小半径不能大于最大半径。"));
		return;
	}

	interferometer::SpotDetectionParameters parameters;
	parameters.thresholdSigma = spotAutoThresholdSpin_->value();
	parameters.minimumRadiusPixels = spotAutoMinRadiusSpin_->value();
	parameters.maximumRadiusPixels = spotAutoMaxRadiusSpin_->value();
	parameters.minimumRadialSymmetry = spotAutoSymmetrySpin_->value();
	parameters.maximumCount = spotAutoMaximumCountSpin_->value();
	parameters.radiusPaddingPixels = 2.0;

	QApplication::setOverrideCursor(Qt::WaitCursor);
	spotAutoDetectButton_->setEnabled(false);
	progressLabel_->setText(tr("正在自动识别圆斑……"));
	std::vector<interferometer::SpotRegion> detected;
	try {
		detected = interferometer::detectCircularSpots(
			source->grid,
			source->residualBefore,
			parameters,
			[this](int value, const std::string& message) {
			progressBar_->setValue(std::clamp(value, 0, 100));
			progressLabel_->setText(QString::fromStdString(message));
			QApplication::processEvents(QEventLoop::ExcludeUserInputEvents);
		},
			[this](const std::string& message) {
			appendLog(QString::fromStdString(message));
		});
	}
	catch (const std::exception& error) {
		QApplication::restoreOverrideCursor();
		spotAutoDetectButton_->setEnabled(true);
		QMessageBox::warning(this, tr("自动识别圆斑"), QString::fromUtf8(error.what()));
		return;
	}
	QApplication::restoreOverrideCursor();
	spotAutoDetectButton_->setEnabled(true);
	spotRegionsEdit_->setText(spotRegionsText(detected));
	enableSpotRepairCheck_->setChecked(!detected.empty());
	refreshSpotMarkers();
	progressBar_->setValue(100);
	progressLabel_->setText(tr("自动识别完成：%1 个候选圆斑，可在预览中拖动修正。")
		.arg(static_cast<qulonglong>(detected.size())));
	statusBar()->showMessage(progressLabel_->text(), 10000);
#endif
}

void MainWindow::undoSpotMarker() {
	std::vector<interferometer::SpotRegion> regions;
	QString error;
	if (!parseSpotRegionsOptional(spotRegionsEdit_->text(), regions, error) || regions.empty()) return;
	regions.pop_back();
	spotRegionsEdit_->setText(spotRegionsText(regions));
	refreshSpotMarkers();
}

void MainWindow::clearSpotMarkers() {
	spotRegionsEdit_->clear();
	refreshSpotMarkers();
}

void MainWindow::refreshSpotMarkers() {
	std::vector<interferometer::SpotRegion> regions;
	QString error;
	if (!parseSpotRegionsOptional(spotRegionsEdit_->text(), regions, error)) {
		spotRegionsEdit_->setStyleSheet(QStringLiteral("QLineEdit { border: 1px solid #c9362b; }"));
		statusBar()->showMessage(error, 6000);
		return;
	}
	spotRegionsEdit_->setStyleSheet(QString());
	resultTab_->setSpotMarkers(regions);
}

void MainWindow::setBusy(bool busy) {
	const bool anyActive = busy || workerThread_ || analysisThread_ || previewThread_;
	// startProcessing() calls setBusy(true) immediately before workerThread_ is
	// constructed. Preview/analysis already have their thread pointers set.
	const bool processingActive = workerThread_ != nullptr
		|| (busy && previewThread_ == nullptr && analysisThread_ == nullptr);

	startButton_->setEnabled(!anyActive);
	analyzeButton_->setEnabled(!anyActive);
	cancelButton_->setEnabled(anyActive);
	exportButton_->setEnabled(!anyActive && resultTab_->hasResult());
	openOutputButton_->setEnabled(!anyActive && !outputDirectoryEdit_->text().trimmed().isEmpty());

	referenceEdit_->setEnabled(!anyActive);
	targetEdit_->setEnabled(!anyActive);
	outputDirectoryEdit_->setEnabled(!anyActive);

	// Parameter editing remains available during import preview and automatic
	// analysis. The active worker owns a parameter snapshot, so edits apply to
	// the next analysis/process. Only formal output processing locks controls.
	for (QWidget* panel : parameterPanels_) {
		if (panel) panel->setEnabled(!processingActive);
	}
	if (parameterEditStatusLabel_) {
		if (processingActive) {
			parameterEditStatusLabel_->setText(tr("参数状态：正式处理运行中，当前参数已锁定"));
			parameterEditStatusLabel_->setStyleSheet(QStringLiteral(
				"color: #8a4b08; background: #fff7e8; border: 1px solid #f3d29b; border-radius: 4px; padding: 5px;"));
		}
		else if (previewThread_ || analysisThread_) {
			parameterEditStatusLabel_->setText(tr("参数状态：可编辑；当前预览/分析使用启动时快照，修改值将在下一次运行生效"));
			parameterEditStatusLabel_->setStyleSheet(QStringLiteral(
				"color: #245b8f; background: #eef6ff; border: 1px solid #b8d5f0; border-radius: 4px; padding: 5px;"));
		}
		else {
			parameterEditStatusLabel_->setText(tr("参数状态：可编辑（单击输入框直接键入；下拉框可选择或输入）"));
			parameterEditStatusLabel_->setStyleSheet(QStringLiteral(
				"color: #237a3b; background: #edf9f0; border: 1px solid #b9e0c2; border-radius: 4px; padding: 5px;"));
		}
	}

	const bool markerAvailable = !anyActive && resultTab_->hasResult();
	spotMarkButton_->setEnabled(markerAvailable);
	spotAutoDetectButton_->setEnabled(markerAvailable);
	spotUndoButton_->setEnabled(!anyActive);
	spotClearButton_->setEnabled(!anyActive);
	if (anyActive && spotMarkButton_->isChecked()) spotMarkButton_->setChecked(false);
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
	const QByteArray dockState = settings.value(QStringLiteral("window/dockState")).toByteArray();
	if (!dockState.isEmpty()) restoreState(dockState, 2545);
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
	setComboIntegerValue(localPatchCombo_,
		settings.value(QStringLiteral("parameters/stftPatch"), 256).toInt());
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
	localFrftCheck_->setChecked(settings.value(
		QStringLiteral("parameters/enableLocalFrftAssist"), true).toBool());
	frftProfileSamplesSpin_->setValue(settings.value(
		QStringLiteral("parameters/frftProfileSamples"), 64).toInt());
	frftAlphaMinSpin_->setValue(settings.value(
		QStringLiteral("parameters/frftAlphaMin"), 0.70).toDouble());
	frftAlphaMaxSpin_->setValue(settings.value(
		QStringLiteral("parameters/frftAlphaMax"), 1.30).toDouble());
	frftAlphaStepSpin_->setValue(settings.value(
		QStringLiteral("parameters/frftAlphaStep"), 0.05).toDouble());
	frftMinGainSpin_->setValue(settings.value(
		QStringLiteral("parameters/frftMinimumGainDb"), 1.00).toDouble());
	frftBandExpansionSpin_->setValue(settings.value(
		QStringLiteral("parameters/frftMaximumBandExpansion"), 16.0).toDouble());
	frftDirectionWidthSpin_->setValue(settings.value(
		QStringLiteral("parameters/frftDirectionHalfWidthDegrees"), 12.0).toDouble());
	frftFloorSpin_->setValue(settings.value(
		QStringLiteral("parameters/frftFloorMaxDb"), 14.0).toDouble());
	frftFloorScaleSpin_->setValue(settings.value(
		QStringLiteral("parameters/frftFloorScale"), 3.0).toDouble());
	enableSpotRepairCheck_->setChecked(false);
	spotRepairModeCombo_->setCurrentIndex(std::max(0, spotRepairModeCombo_->findData(
		settings.value(QStringLiteral("parameters/spotRepairMode"), 0).toInt())));
	spotRegionsEdit_->clear();
	spotRadiusSpin_->setValue(settings.value(
		QStringLiteral("parameters/spotDefaultRadius"), 12).toInt());
	spotAutoDetectOnLoadCheck_->setChecked(settings.value(
		QStringLiteral("parameters/spotAutoDetectOnLoad"), true).toBool());
	spotAutoThresholdSpin_->setValue(settings.value(
		QStringLiteral("parameters/spotAutoThresholdSigma"), 4.5).toDouble());
	spotAutoMinRadiusSpin_->setValue(settings.value(
		QStringLiteral("parameters/spotAutoMinRadius"), 3).toInt());
	spotAutoMaxRadiusSpin_->setValue(settings.value(
		QStringLiteral("parameters/spotAutoMaxRadius"), 36).toInt());
	spotAutoSymmetrySpin_->setValue(settings.value(
		QStringLiteral("parameters/spotAutoSymmetry"), 0.18).toDouble());
	spotAutoMaximumCountSpin_->setValue(settings.value(
		QStringLiteral("parameters/spotAutoMaximumCount"), 256).toInt());
	spotBlendSpin_->setValue(settings.value(
		QStringLiteral("parameters/spotBlendWidth"), 4.0).toDouble());
	spotStrengthSpin_->setValue(settings.value(
		QStringLiteral("parameters/spotRepairStrength"), 1.0).toDouble());
	spotIterationsSpin_->setValue(settings.value(
		QStringLiteral("parameters/spotHarmonicIterations"), 250).toInt());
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
	setComboIntegerValue(referencePatchCombo_,
		settings.value(QStringLiteral("parameters/referencePatch"), 128).toInt());
	referenceStrideSpin_->setValue(settings.value(QStringLiteral("parameters/referenceStride"), 32).toInt());
	referenceQuantileSpin_->setValue(settings.value(QStringLiteral("parameters/referenceQuantile"), 95.0).toDouble());
	detectionFrequencyMinSpin_->setValue(settings.value(QStringLiteral("parameters/frequencyMin"), 20.0).toDouble());
	detectionFrequencyMaxSpin_->setValue(settings.value(QStringLiteral("parameters/frequencyMax"), 180.0).toDouble());
	selfDetectionFrequencyMinSpin_->setValue(useV22Defaults ? 40.0
		: settings.value(QStringLiteral("parameters/selfFrequencyMin"), 40.0).toDouble());
	expandBroadBandsCheck_->setChecked(settings.value(
		QStringLiteral("parameters/expandBroadBands"), true).toBool());
	setComboIntegerValue(psdSizeCombo_,
		settings.value(QStringLiteral("parameters/psdSize"), 512).toInt());
}

void MainWindow::saveSettings() const {
	QSettings settings;
	settings.setValue(QStringLiteral("window/geometry"), saveGeometry());
	settings.setValue(QStringLiteral("window/dockState"), saveState(2545));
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
	settings.setValue(QStringLiteral("parameters/stftPatch"), comboIntegerValue(localPatchCombo_));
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
	settings.setValue(QStringLiteral("parameters/enableLocalFrftAssist"), localFrftCheck_->isChecked());
	settings.setValue(QStringLiteral("parameters/frftProfileSamples"), frftProfileSamplesSpin_->value());
	settings.setValue(QStringLiteral("parameters/frftAlphaMin"), frftAlphaMinSpin_->value());
	settings.setValue(QStringLiteral("parameters/frftAlphaMax"), frftAlphaMaxSpin_->value());
	settings.setValue(QStringLiteral("parameters/frftAlphaStep"), frftAlphaStepSpin_->value());
	settings.setValue(QStringLiteral("parameters/frftMinimumGainDb"), frftMinGainSpin_->value());
	settings.setValue(QStringLiteral("parameters/frftMaximumBandExpansion"), frftBandExpansionSpin_->value());
	settings.setValue(QStringLiteral("parameters/frftDirectionHalfWidthDegrees"), frftDirectionWidthSpin_->value());
	settings.setValue(QStringLiteral("parameters/frftFloorMaxDb"), frftFloorSpin_->value());
	settings.setValue(QStringLiteral("parameters/frftFloorScale"), frftFloorScaleSpin_->value());
	settings.setValue(QStringLiteral("parameters/spotRepairMode"), spotRepairModeCombo_->currentData());
	settings.setValue(QStringLiteral("parameters/spotDefaultRadius"), spotRadiusSpin_->value());
	settings.setValue(QStringLiteral("parameters/spotAutoDetectOnLoad"), spotAutoDetectOnLoadCheck_->isChecked());
	settings.setValue(QStringLiteral("parameters/spotAutoThresholdSigma"), spotAutoThresholdSpin_->value());
	settings.setValue(QStringLiteral("parameters/spotAutoMinRadius"), spotAutoMinRadiusSpin_->value());
	settings.setValue(QStringLiteral("parameters/spotAutoMaxRadius"), spotAutoMaxRadiusSpin_->value());
	settings.setValue(QStringLiteral("parameters/spotAutoSymmetry"), spotAutoSymmetrySpin_->value());
	settings.setValue(QStringLiteral("parameters/spotAutoMaximumCount"), spotAutoMaximumCountSpin_->value());
	settings.setValue(QStringLiteral("parameters/spotBlendWidth"), spotBlendSpin_->value());
	settings.setValue(QStringLiteral("parameters/spotRepairStrength"), spotStrengthSpin_->value());
	settings.setValue(QStringLiteral("parameters/spotHarmonicIterations"), spotIterationsSpin_->value());
	settings.setValue(QStringLiteral("parameters/expandBroadBands"), expandBroadBandsCheck_->isChecked());
	settings.setValue(QStringLiteral("parameters/ringStrength"), ringStrengthSpin_->value());
	settings.setValue(QStringLiteral("parameters/ringRatioThreshold"), ringRatioThresholdSpin_->value());
	settings.setValue(QStringLiteral("parameters/optimizeRingCenter"), optimizeRingCenterCheck_->isChecked());
	settings.setValue(QStringLiteral("parameters/ringCenterSearchPercent"), ringCenterSearchSpin_->value());
	settings.setValue(QStringLiteral("parameters/ringPasses"), ringPassesSpin_->value());
	settings.setValue(QStringLiteral("parameters/ringResidualStrength"), ringResidualStrengthSpin_->value());
	settings.setValue(QStringLiteral("parameters/preserveLowOrder"), preserveLowOrderCheck_->isChecked());
	settings.setValue(QStringLiteral("parameters/referencePatch"), comboIntegerValue(referencePatchCombo_));
	settings.setValue(QStringLiteral("parameters/referenceStride"), referenceStrideSpin_->value());
	settings.setValue(QStringLiteral("parameters/referenceQuantile"), referenceQuantileSpin_->value());
	settings.setValue(QStringLiteral("parameters/frequencyMin"), detectionFrequencyMinSpin_->value());
	settings.setValue(QStringLiteral("parameters/frequencyMax"), detectionFrequencyMaxSpin_->value());
	settings.setValue(QStringLiteral("parameters/selfFrequencyMin"), selfDetectionFrequencyMinSpin_->value());
	settings.setValue(QStringLiteral("parameters/psdSize"), comboIntegerValue(psdSizeCombo_));
	settings.setValue(QStringLiteral("parameters/schemaVersion"), 2544);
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