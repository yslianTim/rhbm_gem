# Atomic Coordinate Perturbation Sensitivity Analysis

本研究使用 9KAY 的 mmCIF label chain A（auth chain Aa）與 emd_62216_rawmap.map。目標為 1,257 顆原子，包含 C 789、N 229、O 233、S 6。研究以 [正式驗收資料](../../../../docs/developer/element-prediction-acceptance.json) 的 v10 模型和校準值為準，實驗條件與檔案指紋見 [study_manifest.json](study_manifest.json)。使用目前的 BCD v3 求解政策，結果寫入 `output/coordinate_perturbation_v10_bcd_v3/9KAY/`。

固定 26 組，包含一次原始對照及每軸 σ = 0.01、0.02、0.03、0.04、0.05 Å 各五次擾動（seed 188–192）。各組使用同一份 Global-15 及逐類 LORO 門檻，無依擾動強度切換的規則。

## 重現

本次使用 Python 3.11。建置沿用專案 release preset，研究用 driver 不參與預設建置。各組依序執行，每組 CLI 與混合特徵推論各用 4 threads。

```sh
D=resources/tools/research/coordinate_perturbation
python3.11 -m pip install --only-binary=:all: --target build/coordinate-packages gemmi==0.7.5 numpy==2.4.6 pandas==3.1.2 matplotlib==3.11.2
export PYTHONPATH="$PWD/build/coordinate-packages"
export MPLCONFIGDIR="$PWD/build/mpl-cache" XDG_CACHE_HOME="$PWD/build/.cache"
export OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cmake --preset release
cmake --build build/release -j 4 --target rhbm_gem_cli coordinate_diagnostics
python3.11 "$D/test_sensitivity.py"
python3.11 "$D/run_sensitivity_study.py" "$HOME/data/test_set"
python3.11 "$D/analyze_sensitivity.py"
python3.11 "$D/plot_sensitivity.py"
python3.11 "$D/verify_study.py" "$HOME/data/test_set/9KAY.cif"
```

若已有符合新版政策及核准建置的 9KAY 研究快照並另存於封存目錄，在首次執行 runner 時改用下列命令，其餘步驟相同。

```sh
python3.11 "$D/run_sensitivity_study.py" "$HOME/data/test_set" --reuse-jce "$HOME/archive/9KAY_bcd_v3"
```

重播會從原始座標重建擾動輸入，檢查每份模型與 map 的 SHA-256、選鏈、求解政策、核准的歷史建置指紋、數值認證和 SQLite 指紋。新目錄只連結既有快照，請保留原目錄。舊預測不會複製，v10 對可用組重新分類，未通過的組保留停止原因。無快照時省略 --reuse-jce，會重新執行完整 JCE。舊版比較工具、模型及重現指令保存在 Git 版本 `f2658a20`。

重跑相同命令時會檢查既有輸入、執行命令及快照指紋。若程序中斷留下沒有執行紀錄的 SQLite，請先將該組資料夾移至別處保存，避免覆寫未驗證資料。runner 與分析程式支援 `--pilot`，pilot 與完整研究共用 seed 188 的快照。分析程式重建相同名稱的彙總表，完整研究後再次執行 pilot 分析會將彙總範圍縮小。

單獨產生擾動資料可用下列命令。

```sh
python3.11 "$D/perturb_atomic_model.py" --input 9KAY.cif --output 9KAY_sigma_0.05_seed_188.cif --sigma 0.05 --seed 188
```

## 實驗與資料契約

- 每份 mmCIF 只處理單一 data block 的 atom_site 表。所有有限且元素非 H、D、T 的列依原順序套用獨立三維標準常態向量，包括未選鏈與替代構象。PCG64 以 seed 和來源 SHA-256 整數初始化，同來源、同 seed 的五個正 σ 使用相同向量。原始值直接加上 σ 乘向量，保留 17 位有效數字。σ 為各軸標準差，單位 Å。σ=0 保留原檔位元組。非零 σ 經 Gemmi 重新排版，原子順序及非座標欄位保留。
- baseline 對應 P00。其餘每組使用獨立的完整 JCE，P11 直接使用該組正式預測。C++ driver 透過 PrepareClassificationFeatures 重算各自的 Output + Buffer 統計。P10 將原始訊號配上擾動幾何，P01 將原始幾何配上重估訊號，只供診斷。所有推論使用同一份 frozen v10。比較每組前先核對序號與元素。
- CLI 回傳 2、3、4 時保存診斷快照，分別對應初始化失敗、數值未通過及通過但下游重建不可用。沒有發布的結果在 P11 和 P01 計為 unavailable，P10 仍可用原始訊號。其他執行錯誤會中止。conditional 僅比較當次有可用輸出的資料與其配對 baseline，end_to_end 保留全部目標。失敗組的效果分解含結果不可用的影響。
- 對照組核對 A 鏈序號 SHA-256、元素數量及研究 driver 和正式 CLI 的逐原子投票、元素與狀態。各組都報告 all、main_chain、side_chain。KEA 與 closed accuracy 使用固定 CNO 分母，KFR 只計 unknown，UFA 計非 CNO 被接受，無分母留空。單一資料集不計算跨資料集平均。每個 seed 先計算各指標及配對差，再報平均、樣本 SD 和有效次數。比例以 0–1 表示，差乘 100 為百分點。單次 baseline 沒有 SD。

## 輸出

9KAY 的 baseline 或 seed_σ 目錄保存 inputs、命令和耗時、日誌、SQLite、qualification、正式預測 CSV 和 metadata（含 run-local medians）、研究 diagnostics 及 atoms.csv.gz。擾動組另有 mmCIF、位移 JSON 及依合格列排列的 N×3 標準常態 .npy。

- runs.csv 包含數值認證、失敗原因、目標數、初始化寬度 donor 比率、Output + Buffer 寬度邊界比例與相對殘差範數 √(2 × Joint objective)。快照保留完整 evidence。
- performance.csv、effects.csv、stability.csv 及各自的 _summary.csv 分別列出性能、KEA 雙因子分解及特徵變化。各組分類含真實非 CNO 數及實際誤接受數。P00 的欄位在 atoms.csv.gz 內沿用 p11 前綴代表該組正式輸出，baseline 的兩個混合欄位均為原始特徵經研究 driver 得到的對照值。
- sum2 為 2 Å 範圍內距離總和除以 2 Å。members 是鄰居序號，top15 是依五維距離、原始索引排序的 15 個參考索引（從 0 開始）。x0–x4 是實際查詢的五項 MAD 標準化座標。缺少訊號時，近鄰、類別支持率與 Jaccard 留空。空集合對空集合的 Jaccard 設為 1。support 只計 CNO 真實類別。ratio 為真實元素的 nonconformity / cutoff，超過 1 表示不相容。訊號與 ratio 缺值不補零。各 _scaled_rmse 使用 v10 凍結 MAD 尺度，便於比較不同單位。ECDF 合併各 seed 的可用 CNO 比值，圖例 n 是可用 run 數。
- 曲線為逐 seed 平均與 ±1 樣本 SD。五次擾動描述固定資料上的隨機變異。9KAY 與訓練集的 apoferritin 同屬 ferritin 家族，原子與重複擾動不能當成獨立蛋白質樣本。

驗證程式重新讀取所有擾動座標，確認與原始位置加共同向量相符，還原座標後比對整份 mmCIF。逐一核對可用組的 Global Top-15 真實類別支持率、先驗調整投票與拒絕狀態。每隔 40 顆目標，以 94,045 筆參考完整排序，核對五維 Top-15 索引及三類最小距離。已知元素分成不可用、近鄰無真實類別、有支持但投票錯誤、投票正確但未接受、正確接受五個互斥結果。檢查各組分母和 KEA 分解恆等式。

## v10 的 K 值比較

此研究固定採用驗收 JSON 的 `knn_study.runs` 內列出的 29 份 SQLite 快照與對應 v9 預測。需保留本機封存資料夾 `output/coordinate_perturbation_v9/9KAY` 、`output/coordinate_perturbation/{8DQV,7UUR}/baseline` 和 `output/element-v9/{8DQV,7UUR,9EVX}`。Git 版本 `71654163` 保存原模型與設定。重播前檢查快照和原始 CSV 的 SHA-256。此處使用舊政策的封存推論及診斷 `output/coordinate_perturbation_v10/9KAY`，可由 Git 版本 `79b1c0e1` 重現。在同一工作目錄及環境執行下列命令。四組基準的 CLI 輸出需使用空目錄，已有結果時可跳過迴圈。

```sh
V=output/element-v10
cmake --build build/release -j 4 --target coordinate_knn_sweep
python3.11 "$D/run_knn_sweep.py" --verify-prefixes
for pdb in 9KAY 8DQV 7UUR 9EVX; do
    db="output/coordinate_perturbation/$pdb/baseline/snapshot.sqlite"
    if [ "$pdb" = 9EVX ]; then db=output/element-v9/9EVX/snapshot.sqlite; fi
    if [ "$pdb" = 9KAY ]; then db=output/coordinate_perturbation_v9/9KAY/baseline/snapshot.sqlite; fi
    for j in 1 4; do
        build/release/bin/RHBM-GEM element_prediction -k "$pdb" -d "$db" --evaluate-labels -o "$V/$pdb/j$j" -j "$j"
    done
    cmp "$V/$pdb/j1/${pdb}_element_prediction.csv" "$V/$pdb/j4/${pdb}_element_prediction.csv"
done
python3.11 "$D/verify_knn_sweep.py"
python3.11 "$D/plot_knn_sweep.py"
```

每個可用特徵向量共用一次 Top-100 搜尋及三個全類別最短距離，依前綴投票。`--verify-prefixes` 另以獨立搜尋逐筆驗證前綴。Python 驗證器重新投票，每份資料每隔 80 個查詢另以完整穩定排序核對 Top-100 和最短距離，並逐筆比對 v10 推論與混合特徵診斷。

`output/element-v10` 下的原始 CSV 含序號、分組、五維座標、三類距離、四種候選與鄰居索引。`analyze_knn_sweep.py` 可直接從原始 CSV 重算下表，無須再搜尋或執行 JCE。

| 檔案 | 內容 |
|---|---|
| performance.csv、confusion.csv | 每個設定、資料集、seed、σ、分組和特徵組合的指標及非零混淆格 |
| gates.csv | v9 和四種 K 各 44 項未擾動驗收結果 |
| curves.csv、sensitivity.png | 條件式及端到端均值、樣本標準差，圖中為條件式均值 |
| effects.csv | 各 seed 的 P00、P10、P01、P11 及效應，分析條件式效應時篩選 available |
| scores.csv | V、R、端到端 nAUC、損失及 Q，均為 0 至 1 尺度 |

[選擇規則與完整報告](../../../../docs/developer/element-prediction-acceptance.md)
