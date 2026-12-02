# RHBM-GEM 座標擾動、訊號可靠度與物理資訊保留研究

## A. Git 與環境

研究自乾淨的 `develop` 工作目錄與 `7c18bf303de63fc8f36b479475682a51d90ea636` 開始。GitHub 的 `refs/heads/develop` 也回報相同 revision。起始紀錄保存兩個 worktree 的路徑、HEAD 及分支形態。所有修改均在現有的 `develop` 工作目錄進行。Release 建構分別使用 UMAP／ROOT ON／ON 與 OFF／OFF。研究程序依序執行，OpenMP 與 BLAS 的巢狀數值工作限制為單執行緒，個別 runner 使用其明確的 worker 數，上限為四。

## B. 基準證據

先前七個研究 commits 均存在於起始 HEAD 的歷史。V3 政策的實測 SHA-256 為 `e778909bf19125dfa70dc40c97dcad0603b7036509d044d80683303224fa7e67`，V3 inventory 的實測 SHA-256 為 `383f9218da31e4ebb6383b0798f7ebbe11ebdd8a634c56d05be627ff37d3e134`，均符合既定基準。

D-APF 八組來源重新從原始檔案計算 Model／Map SHA-256，並與固定訓練 ledger、Joint snapshot、選鏈及 V3 政策相互核對。四群合計 CNO 12,378、CNOS 12,426，其中 C 7,094、N 1,987、O 3,297、S 48。四群的 CNOS 母群依序為 7,909、1,519、1,482、1,516。0.025 Å、seed 20261201 的歷史四群代表資料具有 6,074 個配對目標。額外核對 6Z6U 已保存的 0.05／0.10 Å 結果，包含原始及擾動 Model SHA-256、固定 Map、Joint run identity、選鏈及逐原子 identity／metadata。既有 synthetic truth 包含 20 個 conditions，每個 384 個 targets。V-Known registry 保留 13 個歷史來源與三個 V3 來源的原始角色。 [Pinned baseline inventory](docs/developer/classification-geometry-reliability/research_baseline_manifest.json)

主要研究保留 F1、F2、Y0、Y1、Y2、Y5、YC、Y6、Y7，以及 K0、有限既有 prior-adjusted 政策和固定 Geometry／Conditional KNN。S0 用於真實資料，S1 作近常數特徵對照。Y2／Y5 依各 run 自己的合格 accepted optimized contributor 統計，包含共同估計的 Buffer 與合格 Width-bound points。既有估計、擷取、轉換與近鄰程式維持原有責任。新增工作以獨立的研究稽核和評估程式承接，沿用既有 runner。

歷史 0.025 Å 的配對 tail features 與固定政策分數已重跑，兩份 CSV 逐位元相同。V3 的 predictions、source metrics、element metrics 和 paired corrections 共四份 CSV 也逐位元相同。V3 重播為 16.66 秒、峰值 RSS 2.63 GB。 [Baseline replay evidence](local/classification-geometry-reliability/research-baseline)

## C. 真實座標擾動設計

四個實驗群分別使用 6Z6U、8RQB、7KOD、7VD8，共 6,074 個 CNOS 配對 targets。各 Cartesian 軸加上獨立高斯誤差。表內 σ 為單軸標準差，三維位移 RMS 為 √3σ。seed 依全域 seed、固定來源 index 與角色 0 衍生。Replay 固定原 Map 與完整 deposited Model 的 contributor scope，在保留選鏈、原子身分、元素及非座標 metadata 的前提下移動合法非氫 contributors。每個擾動 Joint run 重新執行 production 流程並擷取自己的 accepted medians。這是受控數值壓力測試。

GS-D1 用其他實驗群的 clean realizations 擬合，GS-D2 用其他群的相同 σ／seed realizations 擬合。比較保留原有 CNOS 固定規則 k=15、kg=51、α=0.5、peeling 權重 0、signal 權重 0.1，另將同一規則用於 CNO 固定對照。G0 用 k=3 uniform F1，G1 用同 k 與 α 的 Geometry，G2 對 GS 的相同合格訓練原子重擬合 Geometry。訓練查詢保持 experimental-parent 隔離，transformation、scaler 與 priors 只由當前 fold 的訓練資料估計。每個比較保留全 targets、共同合格與單一表徵自然合格母群。

## D. 真實座標擾動結果

表中 BA 為四群等權平均，增益為相對 G1 的百分點差，補償為該增益扣除同 seed 的 clean 增益。全部數字使用 end-to-end 母群。分元素 recall、precision、corrected／introduced、不可用轉移、每群 accuracy 與 coverage 保存於本機 CSV。 [固定比較及成對計數](local/classification-geometry-reliability/geometry-degraded)

| Task | Design | σ Å | Geometry BA | +Y2 BA | +Y5 BA | Y5 增益 | Y5 補償 | Y5 coverage |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CNO | clean | 0 | 98.77% | 98.55% | 98.54% | -0.23 pp | +0.00 pp | 100.00% |
| CNO | GS-D1 | 0.025 | 83.85% | 85.36% | 85.64% | +1.79 pp | +2.02 pp | 100.00% |
| CNO | GS-D2 | 0.025 | 90.26% | 91.69% | 91.65% | +1.39 pp | +1.62 pp | 100.00% |
| CNO | GS-D1 | 0.05 | 75.63% | 77.46% | 77.31% | +1.68 pp | +1.91 pp | 100.00% |
| CNO | GS-D2 | 0.05 | 85.58% | 86.43% | 86.52% | +0.94 pp | +1.16 pp | 100.00% |
| CNO | GS-D1 | 0.1 | 66.33% | 52.04% | 51.85% | -14.48 pp | -14.25 pp | 75.00% |
| CNO | GS-D2 | 0.1 | 77.35% | 0.00% | 0.00% | -77.35 pp | -77.12 pp | 0.00% |
| CNOS | clean | 0 | 97.71% | 97.53% | 97.52% | -0.19 pp | +0.00 pp | 100.00% |
| CNOS | GS-D1 | 0.025 | 84.75% | 87.68% | 87.81% | +3.06 pp | +3.25 pp | 100.00% |
| CNOS | GS-D2 | 0.025 | 91.32% | 92.39% | 92.38% | +1.07 pp | +1.26 pp | 100.00% |
| CNOS | GS-D1 | 0.05 | 77.33% | 80.44% | 80.33% | +3.00 pp | +3.19 pp | 100.00% |
| CNOS | GS-D2 | 0.05 | 86.85% | 88.39% | 88.52% | +1.67 pp | +1.86 pp | 100.00% |
| CNOS | GS-D1 | 0.1 | 66.91% | 52.81% | 52.73% | -14.18 pp | -13.99 pp | 75.00% |
| CNOS | GS-D2 | 0.1 | 72.92% | 0.00% | 0.00% | -72.92 pp | -72.73 pp | 0.00% |


0.025 Å 的 CNOS Y5／Y6 歷史結果重現。0.05 Å 的 Y2／Y5 在兩種設計皆有正向增益，效應未隨 σ 一律增加。例如 CNOS GS-D1 的 Y5 增益由 3.06 降至 3.00 pp。GS-D2 在這兩個尺度的絕對 BA 較高，且同政策 Geometry 本身已有 6.56 和 9.52 pp 改善。Y5 standalone 在 0.05 Å 的 GS-D1／GS-D2 分別為 49.70%、47.71%。目前無法以單一 fitted-signal shift 解釋訓練條件的整體效應。

0.10 Å 時 7VD8 的 1,516 個 CNOS targets 仍有 Geometry 結果，Joint 訊號不可用。三個合格群保留 4,558／6,074 個訊號 queries。原固定 GS-D2 規則要求整個 51 候選池都有訊號，造成合格 queries 也全部失去預測。限制在相同合格訓練原子後，CNOS GS-D2 的 G2 為 73.52%、Y5 為 55.86%、pooled coverage 為 75.04%。這保留了可比較的訓練母群，同時顯示整體效益依賴訊號可用性。GS-D3 暫不啟動，因為較低尺度的 GS-D2 恢復同時出現在 Geometry，且強擾動缺少必需的 Joint 支援。 [Qualification 與 failure accounting](local/classification-geometry-reliability/geometry-degraded/geometry_stress_qualification.csv)

## E. Geometry 與 fitted signal shift

以同一 clean-training transformation／scaler 比較 Y5，CNOS 目標的 median scaled shift 在三個 σ 依序為 Geometry 0.119／0.228／0.458、fitted signal 0.186／0.359／0.680。perturbed-training scaler 的對應數字為 Geometry 0.138／0.286／0.514、fitted signal 0.185／0.342／0.589。兩種量尺各自保存在 per-query CSV。分開保存原始 A／τ／C、run-local Y2／Y5 分量差、實測 atom displacement、nearest distances、geometry sums、original-grid tail support 與 peeling 變化。各 run 的 median population、Width-bound 及 zero-amplitude counts 保存在 clean／shifted audit。 [Feature shifts and fold states](local/classification-geometry-reliability/geometry-degraded)

0.025 Å 首個 seed 的 predictions、preprocessing、配對特徵和 shifted medians 在 1／2／4 workers 逐位元相同。移除 7VD8 的 Joint snapshot 後，模型樣本測試保留 9,075 筆跨 task／representation 的該群查詢，GS-D1 Geometry 預測逐筆相同，合成缺失的訊號明確留空。首個 seed 的四群矩陣包含 12 筆來源條件，0.025／0.05 Å 的額外 real seeds 尚未驗收。 [Thread parity 與分母測試](local/classification-geometry-reliability/geometry-degraded)

## F. 訓練域化學多樣性

TD0 的 1,987 個 N observations 對應 247 個 homologous polymer sites。48 個 S observations 包含八個已對齊位點，分別為三個 Cys 與五個 Met，以及五個未指派同源位點的 ligand／other observations。O 中 1,105／3,297 為水。候選的位點數在各自已鎖定的來源內去重，保留與 TD0 同源去重的估計量差異。化學環境標籤由 residue／atom identity 與 polymer metadata 定義。

| 家族 | PDB | FSC 0.143 Å | Symmetry | Independent parents | N sites | S sites | JCE | 角色 |
| --- | --- | ---: | --- | ---: | ---: | ---: | --- | --- |
| β-galactosidase | 6CVM | 1.90 | D2 | 1 | 1,450 | 39 | Passed | V-Known／TD1 候選 |
| Archaeal 20S proteasome | 8F7K | 1.94 | D7 | 1 | 303 | 4 | Passed | V-Known／TD1 候選 |
| Glutamate dehydrogenase | 5K12 | 1.80 | D3 | 1 | 409 | 12 | Unavailable | V-Known／來源稽核 |

6CVM 提供 16 個 Cys、23 個 Met、107 個芳香族 N、105 個側鏈醯胺 N 及 217 個鹼性側鏈 N 位點。8F7K 提供不同序列環境的 224 個 backbone amide N、54 個鹼性側鏈 N 及四個 S 位點。5K12 的化學統計來自已核對的 Model-only inventory，其 Joint 仍沿用既有 unavailable 紀錄。來源指紋、原始角色、處理 provenance、coverage、Width-bound 與水／ligand 分層保存於稽核輸出。 [6CVM deposition](https://www.rcsb.org/experimental/6CVM) [8F7K acquisition](https://www.nature.com/articles/s42003-023-05123-3) [5K12 deposition](https://www.rcsb.org/experimental/5K12) [Candidate manifest](docs/developer/classification-geometry-reliability/candidate_training_domain_manifest.json)

**Expanded training experiment deferred — user authorization required.** 已凍結的候選設計比較 TD0-full、TD1-matched、TD1-full，先配對各類別 support，再比較總訓練量。抽樣只在 training fold 內執行。日後 TD1 內部以 biological-family holdout 診斷，TD0／TD1 的正式比較在共同保留的外部家族進行。


## G. Matched-fit fixture

四個合成 classes 共用 A=7.2、τ=0.70 Å、C=0.05。九個徑向 basis 以偶對稱 Gaussian bumps 乘上在 2.5 Å 截止的三次 taper，中心距離由 0 至 2.4 Å，每格 0.3 Å。使用 canonical kernel 的 A、log τ、C Jacobian。Joint objective 在 active support 上採等權 residual，parent observation norm 是共同尺度，因此在零空間投影中消去。用 Eigen SVD 在 JᵀΦ 上取 rank 3 的零空間，再產生兩條 W-norm 正交的方向及其反向。四個方向的相對 tangent 投影為 2.26×10⁻¹⁵ 至 2.80×10⁻¹⁵。

四個 parents 使用各自旋轉及 subvoxel offsets。每個 parent 的四次 label permutation 讓每個固定 site 各出現一次四個 classes，使用同一 observation support。JCE 擬合時只見 blinded C labels。Map 以原有 writer 儲存為 float32，完整經過 production 求解、qualification、重建與 peeling。數值驗收在讀取分類結果前固定，要求正 amplitude 與 interior width、非零 true contrast ≥0.03×baseline norm、各參數差在共同 A／τ／C reference scales 的 3% 以內、fitted distance ≤0.30×true distance、residual distance ≥0.70×true distance。 [Pre-registered generator](docs/developer/classification-geometry-reliability/matched_fit_simulation_manifest.json)

## H. Nonlinear 物理驗收

各 condition 均有 576 個同 site 的成對 comparisons。表列中位數。三個距離分別除以表中所示基準。「參數差」為每一對三個無因次差值的最大值，再取中位數。所有條件的 576 對都具合格、正 amplitude、interior width 的估計。

| Condition | True／baseline | 參數差 | Fitted／true | Residual／true | 通過物理條件 |
| --- | ---: | ---: | ---: | ---: | ---: |
| MF0 | 0.0000 | 0.0000 | — | — | 0/576 |
| MF1 | 0.1079 | 0.0059 | 0.0326 | 0.9995 | 551/576 |
| MF2 | 0.0539 | 0.0029 | 0.0325 | 0.9995 | 576/576 |
| MF3-coarse | 0.1113 | 0.0211 | 0.1112 | 0.9938 | 356/576 |
| MF3-fine | 0.1068 | 0.0069 | 0.0252 | 0.9997 | 576/576 |
| MF3-noise5 | 0.1079 | 0.0060 | 0.0325 | 0.9995 | 550/576 |
| MF4-close | 0.1077 | 0.0122 | 0.0482 | 0.9999 | 496/576 |


MF0 的 underlying response 完全相同，保留為零差負對照。MF1 在全部 pairs 有可觀測形狀差異，551／576 通過物理條件，但 parent-3 只有 124／144（86.11%），低於每個 parent 90% 的預先門檻。MF2 的較弱擾動 576／576 通過，提供受控的 nonlinear 壓縮證據。MF3 coarse 降至 356／576，鄰近混合的 MF4 為 496／576。這些結果顯示 grid 與 neighbor contributions 仍會影響參數等效性。 [Physical pairs](local/classification-geometry-reliability/matched-fit/fit-j4/matched_fit_physical_pairs.csv)

## I. Matched-fit 分類

固定 K0、k=15、T0，以 synthetic parent holdout 分析。表中的數字為四群等權 BA 百分比。兩種 scaler 的 coverage 均為 100%。

| Condition | Scaler | Y0 | Y2 | Y5 | YC | Y6 | Y7 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| MF0 | S0 | 25.00 | 25.00 | 25.00 | 25.00 | 25.00 | 25.00 |
| MF0 | reference-floor | 25.00 | 25.00 | 25.00 | 25.00 | 25.00 | 25.00 |
| MF1 | S0 | 33.33 | 29.95 | 36.46 | 62.50 | 66.93 | 86.98 |
| MF1 | reference-floor | 30.47 | 28.91 | 31.77 | 50.00 | 59.38 | 93.23 |
| MF2 | S0 | 33.85 | 29.43 | 33.85 | 61.46 | 68.23 | 88.02 |
| MF2 | reference-floor | 30.99 | 25.78 | 33.07 | 51.56 | 61.46 | 92.71 |
| MF3-coarse | S0 | 70.57 | 68.23 | 72.92 | 71.35 | 71.61 | 91.41 |
| MF3-coarse | reference-floor | 70.05 | 65.10 | 75.78 | 66.93 | 74.74 | 94.79 |
| MF3-fine | S0 | 99.48 | 99.22 | 100.00 | 100.00 | 97.40 | 100.00 |
| MF3-fine | reference-floor | 98.44 | 98.18 | 100.00 | 61.98 | 83.07 | 100.00 |
| MF3-noise5 | S0 | 26.04 | 26.82 | 25.26 | 53.65 | 60.16 | 86.98 |
| MF3-noise5 | reference-floor | 23.70 | 23.96 | 25.52 | 48.96 | 56.77 | 91.93 |
| MF4-close | S0 | 44.27 | 43.23 | 47.66 | 48.70 | 58.33 | 88.02 |
| MF4-close | reference-floor | 45.05 | 42.71 | 46.61 | 39.84 | 49.74 | 94.01 |


MF0 在所有表徵為 25%。MF1 的 reference-floor 將 Y5 由 36.46% 降至 31.77%，Y7 則為 93.23%，較 matched fitted-tail YC 高 43.23 pp。較弱且全數物理合格的 MF2 亦有明顯 Y7 優勢。這支持受控條件下 actual peeled observations 含有三參數擬合僅部分保留的形狀資訊。Fine grid 的 Y5 即使使用 reference floor 仍為 100%，顯示在固定 margin 內，小而可重現的擬合殘差仍可能高度可分類。這些人工形狀不對應沉積蛋白質的元素勢。 [Matched-fit scores](local/classification-geometry-reliability/matched-fit/results-j4/matched_fit_summary.csv)

## J. Signed Radial Profiles

**Not Run。** MF1 未通過每個 parent 的預先啟動門檻。MF2 雖符合物理條件，Y7 已恢復大部分可辨識訊號。目前尚無證據將剩餘分類誤差歸因於 tail fraction 本身的壓縮。未用這些結果調整門檻或生成函式。

Fixture 產生和完整 JCE 的四 worker wall time 為 26.18 秒，峰值 RSS 約 129 MB。1／2／4 workers 的真值、solver recovery、physical pairs、分類預測、metrics 與前處理六項輸出逐位元相同。Numerical fixture 與既有 derived／observed tests 共 13 項通過。生成 manifest 記錄執行時的 base HEAD，生成程式由 P5J.3-A commit 固定。 [Numerical and thread evidence](local/classification-geometry-reliability/matched-fit)


## K. Geometry reliability 分層

raw margin 使用 k=15 的前兩位票數差除以 k。以整數票差確定區間 [0,0.2]、(0.2,0.4]、(0.4,0.6]、(0.6,0.8]、(0.8,1]，另保留 Geometry unavailable 層。prior-adjusted score margin 獨立保存。兩者均屬近鄰投票診斷。每個群的分層 BA attribution 使用該群完整母群的 class support，包含 correct-to-missing 與 missing-to-correct，並在所有資料組驗證分層總和重建 end-to-end 配對 BA。空分層的比率留空。

以下為 CNOS 的 Y5，列出最低與最高 raw margin 層。分層 BA 在各群以其實際 supported classes 計算，再等權平均。Attribution 的分母仍是每個群完整的類別 support。

| Condition | σ Å | Stratum | Targets | Geometry BA | Signal BA | Corrected | Introduced | BA attribution |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| clean | 0 | B0 | 190 | 59.85% | 58.54% | 36 | 15 | -1.633 pp |
| clean | 0 | B4 | 11807 | 98.25% | 98.18% | 79 | 67 | -0.076 pp |
| GS-D1 | 0.025 | B0 | 196 | 52.91% | 63.69% | 46 | 15 | +0.024 pp |
| GS-D1 | 0.025 | B4 | 5472 | 85.47% | 88.65% | 48 | 13 | +2.528 pp |
| GS-D2 | 0.025 | B0 | 373 | 43.43% | 67.33% | 108 | 29 | +0.370 pp |
| GS-D2 | 0.025 | B4 | 4663 | 96.12% | 96.05% | 2 | 4 | -0.032 pp |
| GS-D1 | 0.05 | B0 | 329 | 55.00% | 70.22% | 113 | 17 | +0.604 pp |
| GS-D1 | 0.05 | B4 | 5196 | 76.41% | 79.07% | 31 | 9 | +2.172 pp |
| GS-D2 | 0.05 | B0 | 729 | 50.03% | 70.38% | 156 | 59 | +0.030 pp |
| GS-D2 | 0.05 | B4 | 3905 | 78.17% | 78.24% | 1 | 6 | -0.027 pp |
| GS-D1 | 0.1 | B0 | 459 | 40.90% | 46.60% | 174 | 10 | -0.030 pp |
| GS-D1 | 0.1 | B4 | 4857 | 66.26% | 51.56% | 17 | 12 | -11.900 pp |
| GS-D2 | 0.1 | B0 | 1229 | 60.92% | 0.00% | 0 | 0 | -19.346 pp |
| GS-D2 | 0.1 | B4 | 2972 | 53.95% | 0.00% | 0 | 0 | -27.467 pp |


GS-D1 在 0.025／0.05 Å 的 B4 分別修正 48／31 個錯誤，並貢獻 +2.53／+2.17 pp 的整體 BA。0.025 Å 的 B4 在四個實驗群方向均為正。GS-D2 的增益分布不同，0.05 Å 最大單層貢獻來自 B3。Clean 全八來源與強擾動的結果也受各分層的少數類支援與訊號可用性影響。明確保存 raw／adjusted distributions、high-margin errors、true-class availability、Synthetic M1、MF 條件及全部元素分層。全八來源 clean queries 在 1／2／4 workers 逐位元一致。 [Reliability evidence](local/classification-geometry-reliability/reliability)

## L. Adaptive integration

**Not Run。** D-APF 的正向訊號貢獻未一致集中在低 margin，高 margin 在 GS-D1 可提供主要效益。本次保留分層結果，沒有選擇 threshold 或 fallback。


## M. 外部政策凍結

凍結 SHA-256 為 `e6e805c62c1cfc21fd90df02b116da82993ae03fc99fb81bdb7273b19bf880bb`。Clean validation 保留原 V-F1、V-F1-B、V-Y2、V-Y5 與 CNO V-Y5-B，並增加同政策 Geometry、Geometry+Y2／Y5。Clean 以八組 D-APF 為開發域。0.025／0.05 Å 的 GS-D1／GS-D2 比較使用同四群代表原子的 clean 或已核對的相應 replay，seed 20261201。所有 preprocessing、active columns、priors、權重及 source/Joint identities 由開發域固定並於 inference 檢查。V4 鎖定的來源、選鏈、resolution、指紋及主要 contrasts 隨政策保存。 [Frozen policy](geometry_reliability_frozen_policy_manifest.json) [V4 source lock](docs/developer/classification-geometry-reliability/v4_independent_protein_validation_manifest.json)
