# photonic-invdes-matlab

[English](README.md)

被動光子元件的電磁解算器與伴隨法逆向設計，以 MATLAB 寫成，三維解算器可用 GPU（CUDA）加速：

- **三維 FDTD**：Yee 網格、CPML；一個 MATLAB 參考核心（CPU 或 `gpuArray`），以及跑同一組更新式的 **CUDA 核心**（MEX）；
- **二維 FDFD**：TE、拉伸座標 PML、稀疏直接解；
- **離散波導模態求解器**：用和模擬器相同的離散算子建立；
- **伴隨梯度**：由離散更新式推導。

## 目錄

| 資料夾 | 內容 |
|---|---|
| `core/` | 與元件無關的引擎。輸入網格、每格介電常數 / 電導率、光源、監測面；輸出頻域場、重疊、通量，以及對每個像素介電常數與電導率的梯度。 |
| `examples/straight_waveguide/` | 用手動建立的場景直接呼叫三維核心的最小範例。 |
| `examples/grating_coupler/` | 光柵耦合器的流程：設計參數化、場景、參考模擬、指標、目標函數、二維與三維最佳化迴圈與工具。 |
| `tests/` | 引擎與範例的檢查（`runAllTests`）。 |
| `docs/` | [理論筆記](docs/theory.md)、[驗證](docs/verification.md)、[效能](docs/performance.md)（英文）。 |
| `compat/octave/` | 讓 CPU 路徑能在 GNU Octave 上執行的小型替代函式。 |

## 需求

- MATLAB（以 R2026b 開發與測試）。二維引擎與三維參考核心只需要基本 MATLAB。
- GPU：Parallel Computing Toolbox、NVIDIA GPU、編譯 CUDA 核心用的 CUDA toolkit（`fd3_buildCoreMex`；測過 CUDA 13.1、compute capability 7.5 與 8.9）。
- 選用：Image Processing Toolbox 與 Python 套件 `imageruler`（線寬量測）、Symbolic Math Toolbox（一項測試）、WGMODES（模態求解器的獨立對照）。

## 快速開始

```matlab
setupPaths
run_straight_waveguide                     % 三維核心在 CPU 上：模態注入直波導
runAllTests('fast')                        % 設計鏈與二維檢查（幾秒到幾分鐘）
fd3_buildCoreMex                           % 為目前選定的 GPU 編譯 CUDA 核心
run_straight_waveguide(struct('core', 'mex', 'prec', 'single'))
```

## 硬體與耗時

| | 機器 A | 機器 B |
|---|---|---|
| GPU | 2 × NVIDIA Quadro RTX 6000(24 GB) | 2 × NVIDIA RTX 6000 Ada(48 GB) |
| CUDA 核心，正式網格，1 個波長 | 35.1 ms/步 | 17.1 ms/步 |
| 同上，21 個監測波長 | 40.6 ms/步 | 20.0 ms/步 |

正式網格 825 × 375 × 386 格（1.2 億節點，y 方向半域對稱，20 nm 格），1 個波長時 GPU 記憶體 5.1 GB；不用對稱的全域 10.1 GB。三維最佳化每輪（3 次正向 + 1 次伴隨模擬，2 張 GPU）在機器 B 上約 25 分鐘。細節見 [docs/performance.md](docs/performance.md)。

## 驗證（節錄）

除另註明外皆為相對差。

| 檢查 | 結果 |
|---|---|
| 三維伴隨梯度對中央差分（參考核心、雙精度、逐像素） | ≤ 1.1e-7 |
| CUDA 核心（單精度）對參考核心（雙精度）的梯度 | 5.5e-8 |
| 真空：封閉盒流出通量對光源做功 | 1.5e-13 |
| 離散模態注入直波導：模態功率對通量 / 反向功率 | ≤ 5.5e-7 / −82.5 dB |
| 半域對全域 | 5.6e-14（CE）、3.0e-14（梯度） |
| 三維薄切片對二維 FDFD | 1.1e-4（CE） |
| Quadro RTX 6000 對 RTX 6000 Ada（正式網格、二值化的 500 × 500 像素圖） | ≤ 4.3e-8（CE） |

完整列表見 [docs/verification.md](docs/verification.md)。

## 引用與授權

學術使用請引用本專案（見 [CITATION.cff](CITATION.cff)）。以 MIT 授權釋出（[LICENSE](LICENSE)）。
