# 干涉仪非球面频域处理（Qt 6）

这是一个基于 **Qt 6 Widgets + C++17** 的桌面程序，用于处理 Zygo XYZ Format 1 干涉仪数据。

- `6018`：作为较好参考数据，自动标定正常窄带频谱阈值。
- `1003`：采用重叠局部二维 FFT，自适应抑制局部、方向变化的规则波纹。
- `MyData`：提取极坐标 `m=0` 轴对称分量，只处理指定径向频带内的同心环。

GUI 与命令行程序共用 `filter_core`，不会出现两套算法结果不一致的问题。

## 界面功能

1. 选择参考数据、1003、MyData 和输出目录。
2. 调整频带、FFT 窗口、步长、阈值偏置、最大衰减和环纹去除强度。
3. 后台线程执行处理，界面不会在 FFT 期间冻结。
4. 分别查看 1003 和 MyData：
   - 处理前二维伪彩色图；
   - 处理后二维伪彩色图；
   - 被删除分量；
   - 中心残差剖面；
   - 归一化径向功率谱；
   - 残差 RMS、PV 和有效点数。
5. 默认显示去除二次面形后的残差，也可切换为完整面形。
6. 处理前、处理后二维图使用相同色标，便于直接比较。
7. 表面图支持滚轮缩放、鼠标拖动、双击重置；悬停显示坐标和数值。
8. 可导出当前结果页为 PNG/JPEG，并可直接打开输出目录。
9. 自动保存上一次文件路径和参数。

## 项目结构

```text
InterferometerFilterQt/
├─ CMakeLists.txt
├─ README_zh.md
├─ src/
│  ├─ filter_core.h/.cpp          # XYZ 读写、去低阶、FFT 与两类滤波
│  ├─ cli_main.cpp                # 命令行入口
│  ├─ main.cpp
│  ├─ main_window.h/.cpp          # 主窗口、参数、后台任务管理
│  ├─ processing_worker.h/.cpp    # QThread 工作对象
│  ├─ result_tab.h/.cpp           # 结果页
│  ├─ surface_view.h/.cpp         # 二维伪彩色图，QGraphicsView
│  └─ plot_view.h/.cpp            # 剖面与频谱曲线，QPainter
└─ docs/
   └─ 界面与参数说明.md
```

程序不依赖 OpenCV、FFTW 或 Qt Charts。FFT、伪彩色图和曲线绘制均包含在项目中。

## 开发环境

- CMake 3.21 或更高版本
- 支持 C++17 的编译器
- Qt 6.5 或更高版本，组件：`Widgets`

建议直接使用 Qt Creator 打开项目根目录的 `CMakeLists.txt`。

## Windows 编译

在 Qt 的开发者命令行中执行，路径按本机 Qt 安装位置修改：

```bat
cmake -S . -B build -G Ninja ^
  -DCMAKE_BUILD_TYPE=Release ^
  -DCMAKE_PREFIX_PATH=C:\Qt\6.x.x\msvc2022_64

cmake --build build
```

运行：

```bat
build\InterferometerFilterQt.exe
```

复制到没有安装 Qt 的电脑前，执行：

```bat
C:\Qt\6.x.x\msvc2022_64\bin\windeployqt.exe build\InterferometerFilterQt.exe
```

MinGW 套件需要把 `CMAKE_PREFIX_PATH` 改为对应的 `mingw_64` 目录，并使用相同套件的编译器。

## Linux 编译

确保已安装 Qt 6 Widgets 开发包、CMake 和编译器，然后执行：

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/InterferometerFilterQt
```

若 CMake 找不到 Qt，可设置：

```bash
cmake -S . -B build -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH=/path/to/Qt/6.x.x/gcc_64
```

## macOS 编译

```bash
cmake -S . -B build -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH=/path/to/Qt/6.x.x/macos
cmake --build build
open build/InterferometerFilterQt.app
```

发布应用可使用 Qt 安装目录中的 `macdeployqt`。

## 仅编译命令行程序

未安装 Qt 时可以只构建核心和 CLI：

```bash
cmake -S . -B build-core -DBUILD_QT_GUI=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build-core
```

运行：

```bash
./build-core/interferometer_filter_cli \
  6018.xyz 1003.xyz MyData.xyz \
  1003_filtered.xyz MyData_filtered.xyz
```

## 推荐初始参数

### 1003

| 参数 | 初始值 | 含义 |
|---|---:|---|
| 异常频带 | `60-85; 112-140` | 单位为 cycles/aperture |
| 局部 FFT 窗口 | `256` | 必须为 2 的幂 |
| 窗口步长 | `64` | 越小越平滑，但计算量越大 |
| 参考阈值偏置 | `-0.5 dB` | 更负会增强处理 |
| 最大衰减 | `30 dB` | 限制窄带峰最大抑制量 |

### MyData

| 参数 | 初始值 | 含义 |
|---|---:|---|
| 环纹频带 | `8-22` | 轴对称径向频率范围 |
| 去除强度 | `1.10` | 建议先在 `0.8-1.25` 内调整 |

### 参考数据

| 参数 | 初始值 |
|---|---:|
| 参考 FFT 窗口 | `128` |
| 参考步长 | `32` |
| 峰值分位数 | `95%` |
| 标定频率范围 | `20-160 cycles/aperture` |

## 操作建议

1. 首先使用默认参数处理。
2. 检查“删除分量”：它应主要包含规则波纹或同心环，不应出现明显的整体面形结构。
3. 查看径向功率谱：目标频带应下降，非目标频带不应大范围变化。
4. 对 1003，优先小幅调整阈值偏置，例如 `-0.5 → -1.0 dB`，不要直接做强全局低通。
5. 对 MyData，优先调整频带边界，再微调去除强度。
6. 正式计量前，用原有分析软件复核 PV、RMS、Zernike 系数和空间频率指标。

## 输出

输出文件自动命名为：

```text
<原始文件名>_filtered.xyz
```

程序保留原始 XYZ 头部、ROI 坐标和 `No Data` 掩膜；滤波只改变有效点的高度值。
