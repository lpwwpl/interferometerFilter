#pragma once

// Qt 5.12 的 moc 对 std::shared_ptr 类型别名支持不稳定。
// 这些别名只供 C++ 编译器使用，不进入 Qt 元对象系统。
#ifndef Q_MOC_RUN
#include "filter_core.h"
#include <memory>

typedef std::shared_ptr<interferometer::ProcessingResult> ProcessingResultPtr;
typedef std::shared_ptr<interferometer::ArtifactAnalysisResult> AnalysisResultPtr;
typedef std::shared_ptr<interferometer::DataSetResult> PreviewResultPtr;
#endif
