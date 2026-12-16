# Atomic Coordinate Perturbation Sensitivity Analysis

本研究使用 9KAY 的 mmCIF label chain A（auth chain Aa）與 emd_62216_rawmap.map。目標為 1,257 顆原子，包含 C 789、N 229、O 233、S 6。研究以 [正式驗收資料](../../../../docs/developer/element-prediction-acceptance.json) 的 v8 模型和校準值為準，實驗條件與檔案指紋見 [study_manifest.json](study_manifest.json)。9KAY 沒有現成的正式驗收結果，需以未擾動的原始資料建立對照。每組結果寫入 `output/coordinate_perturbation/9KAY/`，不使用既有分析資料庫。

擴充後的研究包含一次原始對照及每軸 σ = 0.01、0.02、0.03、0.04、0.05、0.10、0.20 Å 各五次擾動（seed 188–192）。有原始 21 份快照時，執行完整研究命令會沿用已驗證快照，只新增 15 組 JCE。

## 重現

本次使用 Python 3.11。建置沿用專案 release preset，研究用 driver 不參與預設建置。各組依序執行，每組 CLI 與混合特徵推論各用 4 threads。

```sh
D=resources/tools/research/coordinate_perturbation
python3.11 -m pip install --only-binary=:all: --target build/coordinate-packages gemmi==0.7.5 numpy==2.4.6 pandas==3.1.2 matplotlib==3.11.2
export PYTHONPATH="$PWD/build/coordinate-packages"
export MPLCONFIGDIR="$PWD/build/mpl-cache" XDG_CACHE_HOME="$PWD/build/.cache"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cmake --preset release
cmake --build build/release -j 4 --target rhbm_gem_cli coordinate_diagnostics
python3.11 "$D/test_sensitivity.py"
python3.11 "$D/run_sensitivity_study.py" "$HOME/data/test_set" --pilot
python3.11 "$D/analyze_sensitivity.py" --pilot
python3.11 "$D/run_sensitivity_study.py" "$HOME/data/test_set"
python3.11 "$D/analyze_sensitivity.py"
python3.11 "$D/plot_sensitivity.py"
python3.11 "$D/verify_study.py" "$HOME/data/test_set/9KAY.cif"
```

可直接執行完整研究。重跑相同命令時會檢查既有輸入、執行命令及快照指紋。若程序中斷留下沒有執行紀錄的 SQLite，請先將該組資料夾移至別處保存，避免覆寫未驗證資料。pilot 與完整研究共用 seed 188 的快照。分析程式重建相同名稱的彙總表，完整研究後再次執行 pilot 分析會將彙總範圍縮小。

單獨產生擾動資料可用下列命令。

```sh
python3.11 "$D/perturb_atomic_model.py" --input 9KAY.cif --output 9KAY_sigma_0.05_seed_188.cif --sigma 0.05 --seed 188
```

## 實驗與資料契約

- 每份 mmCIF 只處理單一 data block 的 atom_site 表。所有有限且元素非 H、D、T 的列依原順序套用獨立三維標準常態向量，包括未選鏈與替代構象。PCG64 以 seed 和來源 SHA-256 整數初始化，同來源、同 seed 的七個正 σ 使用相同向量。原始值直接加上 σ 乘向量，保留 17 位有效數字。σ 為各軸標準差，單位 Å。σ=0 保留原檔位元組。非零 σ 經 Gemmi 重新排版，原子順序及非座標欄位保留。
- baseline 對應 P00。其餘每組保存一份完整新 JCE，P11 直接使用該組正式預測。C++ driver 透過 PrepareClassificationFeatures 重算各自的 Output + Buffer 統計。P10 將原始訊號配上擾動幾何，P01 將原始幾何配上重估訊號，只供診斷。所有推論使用同一份 frozen v8。比較每組前先核對序號與元素。
- CLI 回傳 2、3、4 時保存診斷快照，分別對應初始化失敗、數值未通過及通過但下游重建不可用。沒有發布的結果在 P11 和 P01 計為 unavailable，P10 仍可用原始訊號。其他執行錯誤會中止。conditional 僅比較當次有可用輸出的資料與其配對 baseline，end_to_end 保留全部目標。失敗組的效果分解含結果不可用的影響。
- 對照組核對 A 鏈序號 SHA-256、元素數量及研究 driver 和正式 CLI 的逐原子投票、元素與狀態。各組都報告 all、main_chain、side_chain。KEA 與 closed accuracy 使用固定 CNO 分母，KFR 只計 unknown，UFA 計非 CNO 被接受，無分母留空。單一資料集不計算跨資料集平均。每個 seed 先計算各指標及配對差，再報平均、樣本 SD 和有效次數。比例以 0–1 表示，差乘 100 為百分點。單次 baseline 沒有 SD。

## 輸出

9KAY 的 baseline 或 seed_σ 目錄保存 inputs、命令和耗時、日誌、SQLite、qualification、正式預測 CSV 和 metadata（含 run-local medians）、研究 diagnostics 及 atoms.csv.gz。擾動組另有 mmCIF、位移 JSON 及依合格列排列的 N×3 標準常態 .npy。

- runs.csv 包含數值認證、失敗原因、目標數、初始化寬度 donor 比率、Output + Buffer 寬度邊界比例與相對殘差範數 √(2 × Joint objective)。快照保留完整 evidence。
- performance.csv、effects.csv、stability.csv 及各自的 _summary.csv 分別列出性能、KEA 雙因子分解及特徵變化。各組分類含真實非 CNO 數及實際誤接受數。P00 的欄位在 atoms.csv.gz 內沿用 p11 前綴代表該組正式輸出，baseline 的兩個混合欄位均為原始特徵經研究 driver 得到的對照值。
- sum2 為 2 Å 範圍內距離總和除以 2 Å。members 是鄰居序號，top30 是 v8 參考樣本的零起算索引。空集合對空集合的 Jaccard 設為 1。support 只計 CNO 真實類別。ratio 為真實元素的 nonconformity / cutoff，超過 1 表示不相容。訊號與 ratio 缺值不補零。各 _scaled_rmse 使用 v8 凍結 MAD 尺度，便於比較不同單位。ECDF 合併各 seed 的可用 CNO 比值，圖例 n 是可用 run 數。
- 曲線為逐 seed 平均與 ±1 樣本 SD。五次擾動描述固定資料上的隨機變異。9KAY 與訓練集的 apoferritin 同屬 ferritin 家族，原子與重複擾動不能當成獨立蛋白質樣本。

驗證程式重新讀取所有擾動座標，確認與原始位置加共同向量相符，還原座標後比對整份 mmCIF。每組逐原子核對真實元素候選支持率，每隔 40 顆目標以 94,045 筆參考樣本暴力重算最小 30 個幾何距離，並核對 KEA 分解恆等式。

## 比較兩階段與直接五維 KNN

在 36 份快照、預測與診斷輸出均已存在時，從專案根目錄套用前述 Python 環境後執行以下命令。比較工具以唯讀模式開啟快照，不執行 potential_analysis。四執行緒依序重播各組，輸出至 `output/coordinate_perturbation/9KAY/knn_comparison/`。

```sh
cmake --build build/release -j 4 --target coordinate_knn_comparison
python3.11 "$D/compare_knn.py"
python3.11 "$D/verify_knn.py"
python3.11 "$D/plot_knn.py"
```

兩種搜尋都在 v8 的 frozen MAD 座標使用相同先驗與 15 票。v8 先以兩項幾何特徵選 30 筆再以五維重排，global 直接對全部 94,045 筆參考做精確五維搜尋。兩者共用全域逐類 1-NN 非相容分數，依各自的投票結果分別呼叫 DecideIntegratedRejection。P01 的原始幾何候選缺失狀態沿用 P00。若指紋、母群或 v8 重播結果不符即停止。若 JCE 未通過，仍保留該快照與 P10，P01、P11 兩法皆列為 unavailable。

- baseline.csv 與各 seed_σ.csv 保存每顆原子的標準化五維座標、三個非相容分數、兩種方法的投票類別、狀態和按距離排列的 15 筆參考索引。predicted 的最終元素即投票類別，其他結果依狀態判定。
- performance、paired、effects 各有逐次、_summary 端到端與 _conditional_summary 合格快照彙總 CSV。n 是該組執行次數。比較圖及交叉區間以合格快照為準。差值一律為 global 減 v8，change 是相對各自 P00 的 KEA 變化，change_difference 是這兩個變化量之差。比例與比例差乘 100 分別為百分比與百分點。gains、losses 為改用 global 後由不正確變正確、由正確變不正確的 CNO 數，recovered 是原本 Top‑30 缺少真實類別而由 global 正確接受的數量。近鄰 Jaccard 及五維平方距離和的相對降幅按原子平均。confusion.csv 只列非零格。
- verify_knn.py 核對 SHA-256、混合特徵、所有投票和拒絕狀態、原研究性能，並對每組每隔 40 顆目標獨立掃描全部參考，驗證 Global-15 近鄰及三個非相容分數。

- crossovers.csv 以 Global‑15 正確接受顆數減 v8 正確接受顆數，分別找出各 seed 及平均值在相鄰可用 σ 間的變號區間。各分組分母固定，因此與 KEA 差同號。失敗組不算平手，不補值。每個 seed 共用一次原始對照，若實測平手則記為上下界相同。linear_estimate 為兩端連線的零點，單位 Å，只供描述，不能視為實測或部署門檻。
