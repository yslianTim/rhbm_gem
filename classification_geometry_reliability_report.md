# RHBM-GEM 座標擾動、訊號可靠度與物理資訊保留研究

## A. Git 與環境

研究自乾淨的 `develop` 工作目錄與 `7c18bf303de63fc8f36b479475682a51d90ea636` 開始。GitHub 的 `refs/heads/develop` 也回報相同 revision。起始紀錄保存兩個 worktree 的路徑、HEAD 及分支形態。所有修改均在現有的 `develop` 工作目錄進行。Release 建構分別使用 UMAP／ROOT ON／ON 與 OFF／OFF。1／2／4 一致性測試依序執行。個別 runner 使用明確的 worker 數，任何時間合計最多四。OpenMP 控制巢狀平行工作，BLAS／Accelerate 限制為單執行緒。

起始與最終工作目錄為 `/Users/yslian/Project/em_map_analysis`。另一個既有 worktree 維持原先的 HEAD `2833e712`。最終 HEAD 為包含本報告的交付 commit，完整 commit SHA 和 worktree 紀錄保存於 `local/classification-geometry-reliability/classification_experiment_metadata.json`。

## B. 基準證據

先前七個研究 commits 均存在於起始 HEAD 的歷史。V3 政策的實測 SHA-256 為 `e778909bf19125dfa70dc40c97dcad0603b7036509d044d80683303224fa7e67`，V3 inventory 的實測 SHA-256 為 `383f9218da31e4ebb6383b0798f7ebbe11ebdd8a634c56d05be627ff37d3e134`，均符合既定基準。

D-APF 八組來源重新從原始檔案計算 Model／Map SHA-256，並與固定訓練 ledger、Joint snapshot、選鏈及 V3 政策相互核對。四群合計 CNO 12,378、CNOS 12,426，其中 C 7,094、N 1,987、O 3,297、S 48。四群的 CNOS 母群依序為 7,909、1,519、1,482、1,516。0.025 Å、seed 20261201 的歷史四群代表資料具有 6,074 個配對目標。額外核對 6Z6U 已保存的 0.05／0.10 Å 結果，包含原始及擾動 Model SHA-256、固定 Map、Joint run identity、選鏈及逐原子 identity／metadata。既有 synthetic truth 包含 20 個 conditions，每個 384 個 targets。V-Known registry 保留 13 個歷史來源與三個 V3 來源的原始角色。 [Pinned baseline inventory](docs/developer/classification-geometry-reliability/research_baseline_manifest.json)

主要研究保留 F1、F2、Y0、Y1、Y2、Y5、YC、Y6、Y7，以及 K0、有限既有 prior-adjusted 政策和固定 Geometry／Conditional KNN。S0 用於真實資料，S1 作近常數特徵對照。Y2／Y5 依各 run 自己的合格 accepted optimized contributor 統計，包含共同估計的 Buffer 與合格 Width-bound points。既有估計、擷取、轉換與近鄰程式維持原有責任。新增工作以獨立的研究稽核和評估程式承接，沿用既有 runner。

歷史 0.025 Å 的配對 tail features 與固定政策分數已重跑，兩份 CSV 逐位元相同。V3 的 predictions、source metrics、element metrics 和 paired corrections 共四份 CSV 也逐位元相同。V3 重播為 16.66 秒、峰值 RSS 2.63 GB。 [Baseline replay evidence](local/classification-geometry-reliability/research-baseline)

## C. 真實座標擾動設計

四個實驗群分別使用 6Z6U、8RQB、7KOD、7VD8，共 6,074 個 CNOS 配對 targets。各 Cartesian 軸加上獨立高斯誤差。表內 σ 為單軸標準差，三維位移 RMS 為 √3σ。seed 依全域 seed、固定來源 index 與角色 0 衍生。Replay 固定原 Map 與完整 deposited Model 的 contributor scope，在保留選鏈、原子身分、元素及非座標 metadata 的前提下移動合法非氫 contributors。每個擾動 Joint run 重新執行 production 流程並擷取自己的 accepted medians。這是受控數值壓力測試。

GS-D1 用其他實驗群的 clean realizations 擬合，GS-D2 用其他群的相同 σ／seed realizations 擬合。比較保留原有 CNOS 固定規則 k=15、kg=51、α=0.5、peeling 權重 0、signal 權重 0.1，另將同一規則用於 CNO 固定對照。G0 用 k=3 uniform F1，G1 用同 k 與 α 的 Geometry，G2 對 GS 的相同合格訓練原子重擬合 Geometry。訓練查詢保持 experimental-parent 隔離，transformation、scaler 與 priors 只由當前 fold 的訓練資料估計。每個比較保留全 targets、共同合格與單一表徵自然合格母群。

## D. 真實座標擾動結果

下表為 seed 20261201。BA 為四群等權平均，增益為相對 G1 的百分點差，補償為該增益扣除同 seed 的 clean 增益。全部數字使用 end-to-end 母群。分元素 recall、precision、corrected／introduced、不可用轉移、每群 accuracy 與 coverage 保存於本機 CSV。 [固定比較及成對計數](local/classification-geometry-reliability/geometry-degraded)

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


0.025 Å 的 CNOS Y5／Y6 歷史結果重現。0.05 Å 首個 seed 的 Y2／Y5 在兩種設計皆有正向增益，效應未隨 σ 一律增加。例如 CNOS GS-D1 的 Y5 增益由 3.06 降至 3.00 pp。GS-D2 在這兩個尺度的絕對 BA 較高，且同政策 Geometry 本身已有 6.56 和 9.52 pp 改善。Y5 standalone 在 0.05 Å 的 GS-D1／GS-D2 分別為 49.70%、47.71%。目前無法以單一 fitted-signal shift 解釋訓練條件的整體效應。

0.10 Å 時 7VD8 的 1,516 個 CNOS targets 仍有 Geometry 結果，Joint 訊號不可用。三個合格群保留 4,558／6,074 個訊號 queries。原固定 GS-D2 規則要求整個 51 候選池都有訊號，造成合格 queries 也全部失去預測。限制在相同合格訓練原子後，CNOS GS-D2 的 G2 為 73.52%、Y5 為 55.86%、pooled coverage 為 75.04%。這保留了可比較的訓練母群，同時顯示整體效益依賴訊號可用性。GS-D3 暫不啟動，因為較低尺度的 GS-D2 恢復同時出現在 Geometry，且強擾動缺少必需的 Joint 支援。 [Qualification 與 failure accounting](local/classification-geometry-reliability/geometry-degraded/geometry_stress_qualification.csv)


Y5 相對 G1 的實際增益，使用同一四群代表性母群。下表列出已驗收的 seeds，各 seed 等權。

| Task | σ Å | Design | Seed 20261201 | Seed 20261202 | Seed 20261203 | Mean | Min | Max |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CNO | 0.025 | GS-D1 | +1.79 pp | +1.44 pp | +1.67 pp | +1.63 pp | +1.44 pp | +1.79 pp |
| CNO | 0.025 | GS-D2 | +1.39 pp | +2.23 pp | +2.12 pp | +1.92 pp | +1.39 pp | +2.23 pp |
| CNO | 0.05 | GS-D1 | +1.68 pp | +1.02 pp | -17.99 pp | -5.09 pp | -17.99 pp | +1.68 pp |
| CNO | 0.05 | GS-D2 | +0.94 pp | +1.12 pp | -85.08 pp | -27.67 pp | -85.08 pp | +1.12 pp |
| CNOS | 0.025 | GS-D1 | +3.06 pp | +1.94 pp | +2.98 pp | +2.66 pp | +1.94 pp | +3.06 pp |
| CNOS | 0.025 | GS-D2 | +1.07 pp | +1.60 pp | +1.60 pp | +1.42 pp | +1.07 pp | +1.60 pp |
| CNOS | 0.05 | GS-D1 | +3.00 pp | +1.66 pp | -16.36 pp | -3.90 pp | -16.36 pp | +3.00 pp |
| CNOS | 0.05 | GS-D2 | +1.67 pp | -0.79 pp | -84.37 pp | -27.83 pp | -84.37 pp | +1.67 pp |

CNOS 的 Y5 方向一致性。0.025 Å GS-D1 有 3／3 個 seeds 的實際增益為正。0.025 Å GS-D2 有 3／3 個 seeds 的實際增益為正。0.05 Å GS-D1 有 2／3 個 seeds 的實際增益為正。0.05 Å GS-D2 有 1／3 個 seeds 的實際增益為正。

第一個 seed 的各 experimental parent 實際增益，仍以各群完整母群且有 support 的 classes 計算。

| Task | σ Å | Design | APF-G1 | APF-G2 | APF-G3 | APF-G4 |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| CNO | 0.025 | GS-D1 | +3.11 pp | +1.55 pp | +1.51 pp | +0.98 pp |
| CNO | 0.025 | GS-D2 | +1.45 pp | +2.44 pp | +2.49 pp | -0.81 pp |
| CNO | 0.05 | GS-D1 | +1.32 pp | +2.35 pp | +1.52 pp | +1.55 pp |
| CNO | 0.05 | GS-D2 | +1.97 pp | +2.11 pp | +1.39 pp | -1.72 pp |
| CNO | 0.1 | GS-D1 | +1.77 pp | +2.69 pp | +2.26 pp | -64.63 pp |
| CNO | 0.1 | GS-D2 | -76.17 pp | -77.97 pp | -77.27 pp | -77.98 pp |
| CNOS | 0.025 | GS-D1 | +2.15 pp | +1.17 pp | +1.06 pp | +7.85 pp |
| CNOS | 0.025 | GS-D2 | +1.09 pp | +1.93 pp | +1.87 pp | -0.61 pp |
| CNOS | 0.05 | GS-D1 | +0.83 pp | +1.69 pp | +1.14 pp | +8.33 pp |
| CNOS | 0.05 | GS-D2 | +1.38 pp | +1.90 pp | +1.17 pp | +2.24 pp |
| CNOS | 0.1 | GS-D1 | +1.37 pp | +2.29 pp | +1.89 pp | -62.27 pp |
| CNOS | 0.1 | GS-D2 | -66.85 pp | -73.63 pp | -82.42 pp | -68.80 pp |

以下來源的 Joint 訊號不可用。所有列出的 targets 均留在 end-to-end 分母，Geometry 採用已驗證的同條件座標。

| σ Å | Seed | Experimental group | Source | CNOS targets | Joint status |
| ---: | ---: | --- | --- | ---: | --- |
| 0.05 | 20261203 | APF-G1 | 6Z6U | 1557 | Unavailable |
| 0.1 | 20261201 | APF-G4 | 7VD8 | 1516 | Unavailable |

若 GS-D2 的固定完整候選集合因 training source 缺少訊號而失格，G2 仍報告 matched eligible training identities 的歸因對照。

在 0.05 Å 的 seed 20261203，GS-D1 Y5 在共同合格三群仍有 +2.42 pp，完整四群為 −16.36 pp。GS-D2 的固定候選規則失去全部整合預測。G2 共同合格比較保留 +0.78 pp，納入缺訊號群後為 −18.98 pp。全母群差異同時反映訊號資格與比較母群。


## E. Geometry 與 fitted signal shift

以同一 clean-training transformation／scaler 比較 Y5，CNOS 目標的 median scaled shift 在三個 σ 依序為 Geometry 0.119／0.228／0.458、fitted signal 0.186／0.359／0.680。perturbed-training scaler 的對應數字為 Geometry 0.138／0.286／0.514、fitted signal 0.185／0.342／0.589。兩種量尺各自保存在 per-query CSV。分開保存原始 A／τ／C、run-local Y2／Y5 分量差、實測 atom displacement、nearest distances、geometry sums、original-grid tail support 與 peeling 變化。各 run 的 median population、Width-bound 及 zero-amplitude counts 保存在 clean／shifted audit。 [Feature shifts and fold states](local/classification-geometry-reliability/geometry-degraded)

0.025 Å 首個 seed 的 predictions、preprocessing、配對特徵和 shifted medians 在 1／2／4 workers 逐位元相同。移除 7VD8 的 Joint snapshot 後，模型樣本測試保留 9,075 筆跨 task／representation 的該群查詢，GS-D1 Geometry 預測逐筆相同，合成缺失的訊號明確留空。首個 seed 的四群矩陣包含 12 筆來源條件，0.025／0.05 Å 的三個 real seeds 已完成。0.10 Å 以首個 seed 評估，全八來源擴展為 Not Run。 [Thread parity 與分母測試](local/classification-geometry-reliability/geometry-degraded)

seed 20261201 的四群資料另提供原始位移、最鄰近距離改變、擬合變化與候選類別可用率。除位移 RMS 外，Δ 欄採有雙邊資料者之絕對差中位數。A／C 採各 Map 的處理後訊號刻度，這裡為配對診斷。

| σ Å | 實測位移 RMS Å | ΔNearest Å | ΔA | Δτ Å | ΔC | Width-bound | Zero A | GS-D1 true-class candidate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.025 | 0.0431 | 0.0228 | 1.5394 | 0.0054 | 0.0567 | 41 | 33 | 96.56% |
| 0.05 | 0.0862 | 0.0433 | 2.9825 | 0.0105 | 0.1047 | 44 | 35 | 92.08% |
| 0.1 | 0.1724 | 0.0847 | 4.9574 | 0.0210 | 0.1668 | 23 | 23 | 86.27% |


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

四個 parents 使用各自旋轉及 subvoxel offsets。每個 parent 的四次 label permutation 讓每個固定 site 各出現一次四個 classes，使用同一 observation support。JCE 擬合時只見 blinded C labels。Nominal grid 為 0.50 Å，fine／coarse 分別為 0.35／0.75 Å。Noise stress 的設定為 5%，neighbor mixing 將中心間距從 6.2 Å 改為 1.8 Å。Map 以原有 writer 儲存為 float32，完整經過 production 求解、qualification、重建與 peeling。數值驗收在讀取分類結果前固定，要求正 amplitude 與 interior width、非零 true contrast ≥0.03×baseline norm、各參數差在共同 A／τ／C reference scales 的 3% 以內、fitted distance ≤0.30×true distance、residual distance ≥0.70×true distance。 [Pre-registered generator](docs/developer/classification-geometry-reliability/matched_fit_simulation_manifest.json)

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

CNOS GS-D1 的 seed sensitivity。各數字為四個實驗群等權的整體 BA attribution。

| σ Å | Stratum | Seed 20261201 | Seed 20261202 | Seed 20261203 |
| ---: | --- | ---: | ---: | ---: |
| 0.025 | B0 | +0.02 pp | +0.01 pp | +0.22 pp |
| 0.025 | B4 | +2.53 pp | +1.48 pp | +2.32 pp |
| 0.05 | B0 | +0.60 pp | +0.40 pp | -1.70 pp |
| 0.05 | B4 | +2.17 pp | +1.13 pp | -14.57 pp |


## L. Adaptive integration

**Not Run。** D-APF 的正向訊號貢獻未一致集中在低 margin，高 margin 在 GS-D1 可提供主要效益。本次保留分層結果，沒有選擇 threshold 或 fallback。


## M. 外部政策凍結

凍結 commit 為 `456ea4ac`，SHA-256 為 `e6e805c62c1cfc21fd90df02b116da82993ae03fc99fb81bdb7273b19bf880bb`。Clean validation 保留原 V-F1、V-F1-B、V-Y2、V-Y5 與 CNO V-Y5-B，並增加同政策 Geometry、Geometry+Y2／Y5。Clean 以八組 D-APF 為開發域。0.025／0.05 Å 的 GS-D1／GS-D2 比較使用同四群代表原子的 clean 或已核對的相應 replay，seed 20261201。所有 preprocessing、active columns、priors、權重及 source/Joint identities 由開發域固定並於 inference 檢查。V4 鎖定的來源、選鏈、resolution、指紋及主要 contrasts 隨政策保存。 [Frozen policy](geometry_reliability_frozen_policy_manifest.json) [V4 source lock](docs/developer/classification-geometry-reliability/v4_independent_protein_validation_manifest.json)


## N. V-Known 固定政策重播

13 組歷史來源與三組 V3 來源分開記錄。這些家族維持 previously evaluated cross-protein transfer 角色。歷史 v1／v2／v3 既有政策回歸另見 Q 節。壓力診斷使用預先鎖定的 6CVM、8DQV、9EVX 在 0.05 Å 的固定 Map replays，clean 與擾動使用相同原子選擇。9EVX 使用已存檔的 R 鏈對照。

End-to-end 的家族等權 BA，元素 recall／precision 與 pooled prediction coverage。

| Condition | Task | Policy | Families | Family-average BA | Worst-family BA | N Recall | N Precision | S Recall | S Precision | Coverage |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Historical clean | CNO | V-F1 | 8 | 98.88% | 98.30% | 96.83% | 97.95% | — | — | 100.00% |
| Historical clean | CNO | V-GS-G1 | 8 | 99.15% | 97.98% | 97.43% | 98.63% | — | — | 100.00% |
| Historical clean | CNO | V-GS-Y2 | 8 | 82.48% | 0.00% | 81.04% | 98.88% | — | — | 85.44% |
| Historical clean | CNO | V-GS-Y5 | 8 | 82.49% | 0.00% | 80.98% | 98.90% | — | — | 85.44% |
| Historical clean | CNOS | V-F1 | 8 | 96.40% | 91.06% | 96.82% | 97.94% | 82.66% | 97.80% | 100.00% |
| Historical clean | CNOS | V-GS-G1 | 8 | 96.95% | 92.70% | 97.43% | 98.63% | 85.76% | 80.76% | 100.00% |
| Historical clean | CNOS | V-GS-Y2 | 8 | 82.50% | 0.00% | 81.03% | 98.89% | 82.04% | 69.01% | 85.43% |
| Historical clean | CNOS | V-GS-Y5 | 8 | 82.40% | 0.00% | 80.99% | 98.90% | 82.04% | 68.30% | 85.43% |
| V3 clean | CNO | V-F1 | 3 | 99.31% | 98.37% | 97.75% | 97.38% | — | — | 100.00% |
| V3 clean | CNO | V-GS-G1 | 3 | 99.41% | 98.71% | 98.50% | 97.76% | — | — | 100.00% |
| V3 clean | CNO | V-GS-Y2 | 3 | 65.66% | 0.00% | 47.06% | 99.73% | — | — | 50.14% |
| V3 clean | CNO | V-GS-Y5 | 3 | 65.66% | 0.00% | 47.06% | 99.73% | — | — | 50.14% |
| V3 clean | CNOS | V-F1 | 3 | 98.79% | 96.71% | 97.75% | 97.50% | 94.44% | 100.00% | 100.00% |
| V3 clean | CNOS | V-GS-G1 | 3 | 98.85% | 96.92% | 98.50% | 97.76% | 94.44% | 89.47% | 100.00% |
| V3 clean | CNOS | V-GS-Y2 | 3 | 65.87% | 0.00% | 47.06% | 99.73% | 33.33% | 60.00% | 50.08% |
| V3 clean | CNOS | V-GS-Y5 | 3 | 65.87% | 0.00% | 47.06% | 99.73% | 33.33% | 60.00% | 50.08% |
| 0.05 Å GS-D1 | CNO | V-GS-G1 | 3 | 75.57% | 74.65% | 55.32% | 45.50% | — | — | 100.00% |
| 0.05 Å GS-D1 | CNO | V-GS-Y2 | 3 | 77.26% | 75.61% | 55.70% | 50.67% | — | — | 100.00% |
| 0.05 Å GS-D1 | CNO | V-GS-Y5 | 3 | 77.44% | 75.48% | 56.01% | 49.83% | — | — | 100.00% |
| 0.05 Å GS-D1 | CNOS | V-GS-G1 | 3 | 77.68% | 74.25% | 55.35% | 45.53% | 77.78% | 75.90% | 100.00% |
| 0.05 Å GS-D1 | CNOS | V-GS-Y2 | 3 | 82.03% | 80.94% | 55.74% | 50.76% | 96.30% | 56.93% | 100.00% |
| 0.05 Å GS-D1 | CNOS | V-GS-Y5 | 3 | 82.15% | 80.74% | 56.01% | 49.79% | 96.30% | 56.52% | 100.00% |
| 0.05 Å GS-D2 | CNO | V-GS-G1 | 3 | 85.51% | 83.94% | 73.06% | 55.62% | — | — | 100.00% |
| 0.05 Å GS-D2 | CNO | V-GS-Y2 | 3 | 85.54% | 83.22% | 69.85% | 60.64% | — | — | 100.00% |
| 0.05 Å GS-D2 | CNO | V-GS-Y5 | 3 | 86.45% | 83.45% | 70.04% | 61.70% | — | — | 100.00% |
| 0.05 Å GS-D2 | CNOS | V-GS-G1 | 3 | 88.20% | 86.05% | 73.06% | 55.65% | 96.30% | 59.54% | 100.00% |
| 0.05 Å GS-D2 | CNOS | V-GS-Y2 | 3 | 87.96% | 84.70% | 69.81% | 60.42% | 95.06% | 66.38% | 100.00% |
| 0.05 Å GS-D2 | CNOS | V-GS-Y5 | 3 | 85.95% | 83.21% | 70.04% | 61.67% | 93.83% | 67.26% | 100.00% |

原始逐來源、逐元素、confusion matrices、共同合格及 margin 資料均已保存。 [V-Known evidence](local/classification-geometry-reliability/external-validation/known)

在 0.05 Å，CNOS 的 Y5 相對 G1 在 GS-D1 為 +4.47 pp，在 GS-D2 為 −2.25 pp，合計 16,234 個 CNOS 成對查詢，兩種設計的預測 coverage 均為 100%。GS-D1 的 pooled Sulfur precision 從 75.90% 降到 56.52%。候選 availability、worst-family BA 與各家族的 paired effects 仍需一起解讀。 [配對實際增益與補償](local/classification-geometry-reliability/external-validation/known/paired-stress)

## O. V4 獨立家族確認

預先鎖定三個未參與 TD0、既有選參或 V-Known outcomes 的生物家族及其獨立實驗 acquisition。使用完整 deposited Model 為 contributor，評估母群事前固定為各 deposition 的一條代表 polymer 鏈。Map 使用 deposited primary volume。 [9T0K／EMD-55403](https://www.ebi.ac.uk/emdb/EMD-55403) [7MBX／EMD-23749](https://www.ebi.ac.uk/emdb/EMD-23749) [8PRW／EMD-17840](https://www.ebi.ac.uk/emdb/EMD-17840)

來源及實際 CNOS coverage 計數。

| Condition | PDB | Family | FSC 0.143 Å | Chains | JCE qualification | CNOS targets | Geometry predicts | Geometry+Y5 predicts |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| clean | 9T0K | human-erythrocyte-catalase | 1.87 | A | Passed | 4021 | 4021 | 4021 |
| clean | 7MBX | cholecystokinin-1-receptor | 1.95 | F | Unavailable | 2304 | 2304 | 0 |
| clean | 8PRW | yeast-type-i-fatty-acid-synthase | 1.9 | A | Passed | 12379 | 12379 | 12379 |
| 0.025 Å GS-D1 | 9T0K | human-erythrocyte-catalase | 1.87 | A | Passed | 4021 | 4021 | 4021 |
| 0.025 Å GS-D1 | 7MBX | cholecystokinin-1-receptor | 1.95 | F | Unavailable | 2304 | 2304 | 0 |
| 0.025 Å GS-D1 | 8PRW | yeast-type-i-fatty-acid-synthase | 1.9 | A | Passed | 12379 | 12379 | 12379 |
| 0.05 Å GS-D1 | 9T0K | human-erythrocyte-catalase | 1.87 | A | Passed | 4021 | 4021 | 4021 |
| 0.05 Å GS-D1 | 7MBX | cholecystokinin-1-receptor | 1.95 | F | Unavailable | 2304 | 2304 | 0 |
| 0.05 Å GS-D1 | 8PRW | yeast-type-i-fatty-acid-synthase | 1.9 | A | Passed | 12379 | 12379 | 12379 |

End-to-end 固定政策結果。

| Condition | Task | Policy | Families | Family-average BA | Worst-family BA | N Recall | N Precision | S Recall | S Precision | Coverage |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| clean | CNO | V-F1 | 3 | 98.48% | 97.85% | 95.71% | 96.72% | — | — | 100.00% |
| clean | CNO | V-F1-B | 3 | 98.75% | 98.08% | 97.10% | 95.53% | — | — | 100.00% |
| clean | CNO | V-GS-G1 | 3 | 98.50% | 97.80% | 96.66% | 95.87% | — | — | 100.00% |
| clean | CNO | V-GS-Y2 | 3 | 65.54% | 0.00% | 84.77% | 98.28% | — | — | 87.75% |
| clean | CNO | V-GS-Y5 | 3 | 65.45% | 0.00% | 84.65% | 98.10% | — | — | 87.75% |
| clean | CNO | V-Y2 | 3 | 33.26% | 0.00% | 4.16% | 31.81% | — | — | 87.75% |
| clean | CNO | V-Y5 | 3 | 32.72% | 0.00% | 5.64% | 29.11% | — | — | 87.75% |
| clean | CNO | V-Y5-B | 3 | 34.18% | 0.00% | 32.41% | 22.74% | — | — | 87.75% |
| clean | CNOS | V-F1 | 3 | 97.96% | 96.97% | 95.71% | 96.72% | 95.24% | 93.02% | 100.00% |
| clean | CNOS | V-F1-B | 3 | 98.19% | 97.19% | 97.16% | 95.57% | 95.24% | 79.21% | 100.00% |
| clean | CNOS | V-GS-G1 | 3 | 97.96% | 97.24% | 96.66% | 95.87% | 95.24% | 79.21% | 100.00% |
| clean | CNOS | V-GS-Y2 | 3 | 65.14% | 0.00% | 84.77% | 98.28% | 71.43% | 63.83% | 87.68% |
| clean | CNOS | V-GS-Y5 | 3 | 65.06% | 0.00% | 84.65% | 98.10% | 71.43% | 63.83% | 87.68% |
| clean | CNOS | V-Y2 | 3 | 28.52% | 0.00% | 11.22% | 22.43% | 25.00% | 7.69% | 87.68% |
| clean | CNOS | V-Y5 | 3 | 32.34% | 0.00% | 11.54% | 25.58% | 36.90% | 7.29% | 87.68% |
| 0.025 Å GS-D1 | CNO | V-GS-G1 | 3 | 82.33% | 80.96% | 67.37% | 65.96% | — | — | 100.00% |
| 0.025 Å GS-D1 | CNO | V-GS-Y2 | 3 | 55.94% | 0.00% | 60.91% | 72.28% | — | — | 87.75% |
| 0.025 Å GS-D1 | CNO | V-GS-Y5 | 3 | 55.88% | 0.00% | 60.97% | 71.63% | — | — | 87.75% |
| 0.025 Å GS-D1 | CNOS | V-GS-G1 | 3 | 82.89% | 80.17% | 67.37% | 65.98% | 86.90% | 71.57% | 100.00% |
| 0.025 Å GS-D1 | CNOS | V-GS-Y2 | 3 | 58.55% | 0.00% | 60.91% | 72.28% | 72.62% | 56.48% | 87.68% |
| 0.025 Å GS-D1 | CNOS | V-GS-Y5 | 3 | 58.51% | 0.00% | 61.00% | 71.64% | 72.62% | 56.48% | 87.68% |
| 0.025 Å GS-D2 | CNO | V-GS-G1 | 3 | 88.26% | 87.65% | 81.68% | 71.20% | — | — | 100.00% |
| 0.025 Å GS-D2 | CNO | V-GS-Y2 | 3 | 59.89% | 0.00% | 72.10% | 77.82% | — | — | 87.75% |
| 0.025 Å GS-D2 | CNO | V-GS-Y5 | 3 | 59.81% | 0.00% | 71.94% | 78.45% | — | — | 87.75% |
| 0.025 Å GS-D2 | CNOS | V-GS-G1 | 3 | 91.05% | 90.65% | 81.68% | 71.22% | 100.00% | 57.93% | 100.00% |
| 0.025 Å GS-D2 | CNOS | V-GS-Y2 | 3 | 61.52% | 0.00% | 72.10% | 77.92% | 72.62% | 57.55% | 87.68% |
| 0.025 Å GS-D2 | CNOS | V-GS-Y5 | 3 | 61.48% | 0.00% | 72.01% | 78.49% | 72.62% | 58.10% | 87.68% |
| 0.05 Å GS-D1 | CNO | V-GS-G1 | 3 | 72.92% | 70.99% | 54.48% | 47.85% | — | — | 100.00% |
| 0.05 Å GS-D1 | CNO | V-GS-Y2 | 3 | 50.02% | 0.00% | 49.68% | 53.90% | — | — | 87.75% |
| 0.05 Å GS-D1 | CNO | V-GS-Y5 | 3 | 49.92% | 0.00% | 49.62% | 53.39% | — | — | 87.75% |
| 0.05 Å GS-D1 | CNOS | V-GS-G1 | 3 | 74.20% | 72.37% | 54.51% | 47.85% | 82.14% | 68.32% | 100.00% |
| 0.05 Å GS-D1 | CNOS | V-GS-Y2 | 3 | 52.94% | 0.00% | 49.75% | 53.97% | 67.86% | 48.72% | 87.68% |
| 0.05 Å GS-D1 | CNOS | V-GS-Y5 | 3 | 52.87% | 0.00% | 49.75% | 53.44% | 67.86% | 48.31% | 87.68% |
| 0.05 Å GS-D2 | CNO | V-GS-G1 | 3 | 83.10% | 82.16% | 72.19% | 57.54% | — | — | 100.00% |
| 0.05 Å GS-D2 | CNO | V-GS-Y2 | 3 | 56.13% | 0.00% | 61.60% | 63.34% | — | — | 87.75% |
| 0.05 Å GS-D2 | CNO | V-GS-Y5 | 3 | 56.29% | 0.00% | 62.11% | 63.96% | — | — | 87.75% |
| 0.05 Å GS-D2 | CNOS | V-GS-G1 | 3 | 86.65% | 86.22% | 72.23% | 57.59% | 96.43% | 51.27% | 100.00% |
| 0.05 Å GS-D2 | CNOS | V-GS-Y2 | 3 | 58.22% | 0.00% | 61.73% | 63.49% | 69.05% | 53.21% | 87.68% |
| 0.05 Å GS-D2 | CNOS | V-GS-Y5 | 3 | 57.48% | 0.00% | 62.01% | 63.95% | 66.67% | 52.83% | 87.68% |

以相同代表訓練 identities 的 clean-reference 對比所得實際增益與補償。共同合格列在 clean 與 stress 取相同 queries。

| Condition | Task | Signal | Population | Families | Paired queries | Actual gain | Compensation | Positive families |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.025 Å GS-D1 | CNO | Y2 | common-qualified-both | 2 | 16339 | +0.90 pp | +1.15 pp | 2 |
| 0.025 Å GS-D1 | CNO | Y2 | end-to-end | 3 | 18620 | -26.39 pp | +6.64 pp | 2 |
| 0.025 Å GS-D1 | CNO | Y5 | common-qualified-both | 2 | 16339 | +0.82 pp | +1.06 pp | 2 |
| 0.025 Å GS-D1 | CNO | Y5 | end-to-end | 3 | 18620 | -26.44 pp | +6.58 pp | 2 |
| 0.025 Å GS-D1 | CNOS | Y2 | common-qualified-both | 2 | 16400 | +3.58 pp | +3.06 pp | 2 |
| 0.025 Å GS-D1 | CNOS | Y2 | end-to-end | 3 | 18704 | -24.34 pp | +7.93 pp | 2 |
| 0.025 Å GS-D1 | CNOS | Y5 | common-qualified-both | 2 | 16400 | +3.53 pp | +3.01 pp | 2 |
| 0.025 Å GS-D1 | CNOS | Y5 | end-to-end | 3 | 18704 | -24.37 pp | +7.90 pp | 2 |
| 0.025 Å GS-D2 | CNO | Y2 | common-qualified-both | 2 | 16339 | +1.57 pp | +1.81 pp | 2 |
| 0.025 Å GS-D2 | CNO | Y2 | end-to-end | 3 | 18620 | -28.38 pp | +4.65 pp | 2 |
| 0.025 Å GS-D2 | CNO | Y5 | common-qualified-both | 2 | 16339 | +1.44 pp | +1.68 pp | 2 |
| 0.025 Å GS-D2 | CNO | Y5 | end-to-end | 3 | 18620 | -28.46 pp | +4.56 pp | 2 |
| 0.025 Å GS-D2 | CNOS | Y2 | common-qualified-both | 2 | 16400 | +1.19 pp | +0.67 pp | 2 |
| 0.025 Å GS-D2 | CNOS | Y2 | end-to-end | 3 | 18704 | -29.53 pp | +2.74 pp | 2 |
| 0.025 Å GS-D2 | CNOS | Y5 | common-qualified-both | 2 | 16400 | +1.12 pp | +0.61 pp | 2 |
| 0.025 Å GS-D2 | CNOS | Y5 | end-to-end | 3 | 18704 | -29.57 pp | +2.70 pp | 2 |
| 0.05 Å GS-D1 | CNO | Y2 | common-qualified-both | 2 | 16339 | +1.15 pp | +1.40 pp | 2 |
| 0.05 Å GS-D1 | CNO | Y2 | end-to-end | 3 | 18620 | -22.90 pp | +10.13 pp | 2 |
| 0.05 Å GS-D1 | CNO | Y5 | common-qualified-both | 2 | 16339 | +1.00 pp | +1.24 pp | 2 |
| 0.05 Å GS-D1 | CNO | Y5 | end-to-end | 3 | 18620 | -23.00 pp | +10.03 pp | 2 |
| 0.05 Å GS-D1 | CNOS | Y2 | common-qualified-both | 2 | 16400 | +4.46 pp | +3.94 pp | 2 |
| 0.05 Å GS-D1 | CNOS | Y2 | end-to-end | 3 | 18704 | -21.25 pp | +11.02 pp | 2 |
| 0.05 Å GS-D1 | CNOS | Y5 | common-qualified-both | 2 | 16400 | +4.35 pp | +3.83 pp | 2 |
| 0.05 Å GS-D1 | CNOS | Y5 | end-to-end | 3 | 18704 | -21.33 pp | +10.95 pp | 2 |
| 0.05 Å GS-D2 | CNO | Y2 | common-qualified-both | 2 | 16339 | +0.62 pp | +0.87 pp | 2 |
| 0.05 Å GS-D2 | CNO | Y2 | end-to-end | 3 | 18620 | -26.97 pp | +6.06 pp | 2 |
| 0.05 Å GS-D2 | CNO | Y5 | common-qualified-both | 2 | 16339 | +0.87 pp | +1.11 pp | 2 |
| 0.05 Å GS-D2 | CNO | Y5 | end-to-end | 3 | 18620 | -26.81 pp | +6.21 pp | 2 |
| 0.05 Å GS-D2 | CNOS | Y2 | common-qualified-both | 2 | 16400 | +0.55 pp | +0.03 pp | 2 |
| 0.05 Å GS-D2 | CNOS | Y2 | end-to-end | 3 | 18704 | -28.43 pp | +3.84 pp | 2 |
| 0.05 Å GS-D2 | CNOS | Y5 | common-qualified-both | 2 | 16400 | -0.54 pp | -1.06 pp | 0 |
| 0.05 Å GS-D2 | CNOS | Y5 | end-to-end | 3 | 18704 | -29.16 pp | +3.11 pp | 0 |

逐原子 predictions、source／family／element metrics、paired eligibility、修正與引入錯誤、confusion 及 margin attribution 均保存於本機研究目錄。 [V4 evidence](local/classification-geometry-reliability/external-validation/v4)
另從逐原子 prediction 重建五個評估條件的 query identities、家族等權與最差家族 BA、prediction coverage。結果與 summary 一致。 [Independent result check](local/classification-geometry-reliability/external-validation/v4/delivery-verification.log)

Clean 的 18,704 個 CNOS targets 皆有 Geometry 預測，其中 16,400 個有 Y5 整合預測。家族等權 Geometry BA 為 97.96%，Y5 整合為 65.06%。在共同合格家族中，V-GS-Y5 分別在 FAS +1.49 pp、catalase −1.84 pp。

V4 的壓力驗證涵蓋事前固定的 seed 20261201 與 0.025／0.05 Å。額外 seeds 與 0.10 Å 為 Not Run。

同一 training condition 的 Geometry 與整合政策在凍結前核對 eligible training identities 全數相同，因此外部的 G1 同時提供 matched-training 對照。共同合格的配對表另要求 clean 和 stress 使用相同的 query identities。

- 0.025 Å GS-D1 的 CNOS Y5 end-to-end 家族平均增益為 -24.37 pp。同時具 clean／stress 訊號的家族為 9T0K +4.49 pp, 8PRW +2.56 pp。
- 0.025 Å GS-D2 的 CNOS Y5 end-to-end 家族平均增益為 -29.57 pp。同時具 clean／stress 訊號的家族為 9T0K +1.21 pp, 8PRW +1.04 pp。
- 0.05 Å GS-D1 的 CNOS Y5 end-to-end 家族平均增益為 -21.33 pp。同時具 clean／stress 訊號的家族為 9T0K +6.47 pp, 8PRW +2.23 pp。
- 0.05 Å GS-D2 的 CNOS Y5 end-to-end 家族平均增益為 -29.16 pp。同時具 clean／stress 訊號的家族為 9T0K -1.02 pp, 8PRW -0.07 pp。

CCK1R 的 JCE 在各已驗收條件不可用，仍有 Geometry 預測並列入每個端到端分母。該家族的 Geometry BA 若隨擾動下降，即使整合政策仍沒有訊號預測，完整母群的補償差也可能變大。跨蛋白質辨識以各條件的實際增益及 coverage 解讀。

## P. 科學結論

1. 0.025 Å 的四群代表性正向增益重現，CNOS Y5 在 GS-D1／D2 分別為 +3.06／+1.07 pp。
2. 增益未隨座標擾動單調增加。0.05 Å 的 Y5 在 GS-D1 2／3 個 seeds 的實際增益為正，GS-D2 1／3 個 seeds 的實際增益為正。0.10 Å 的完整母群有明顯的資格與 coverage 損失。
3. 0.025／0.05 Å 的 GS-D2 絕對 BA 較高，Geometry 本身也改善。V-Known 的 Y5 實際增益從 GS-D1 的正向變為 GS-D2 的負向。
4. Fitted signal shift 隨 σ 增長。現有設計亦量化 Geometry shift 和候選可用性，尚不足以將主要限制單獨歸於訊號分布。
5. Y2／Y5 能在輕度、同類型的座標壓力下提供增量資訊。強擾動下的量測資格與候選集合仍實質影響可用性。
6. 目前維持 GS-D3 為 Not Run。GS-D2 的改善同時出現在 Geometry，尚缺乏啟動所需的特定 signal condition-shift 證據。
7. TD0 的 247 個 N 與八個 S 對齊位點顯示化學支援有限。獨立 site／family 的數量遠小於 observations。
8. 6CVM 增加芳香族、醯胺、鹼性側鏈 N 與 Cys／Met。8F7K 提供不同蛋白質序列環境的 N 及 S。5K12 提供 Model-only site inventory。
9. TD1 擬合 Deferred，樣本量及家族多樣性的因果貢獻待授權後的 matched-size 比較。
10. MF2 在 576／576 對通過 nonlinear physical gate。MF1 整體 551／576，但有一個 parent 未達門檻。
11. 在 MF2 與通過驗收的配對中，不同真實 radial responses 可產生等效範圍內的 fitted A／τ／C，且保留 fit residual contrast。
12. Y7 在 MF1／MF2 回復多數 shape-class 辨識力。現有資料無法確定剩餘的錯誤來自 tail fraction 壓縮。
13. Signed radial profile 為 Not Run，尚未形成其恢復訊號的證據。
14. 實際評估的 observed–fitted tail difference Y7 在控制實驗超越 YC。Signed profiles 的獨立 matched-fit comparison 尚未執行。
15. Matched original support 與 S0／reference-floor 對照排除了部分混淆。Fine／coarse grid、noise 及近鄰混合仍影響結果，限制外推。
16. Own Signal 效益並未一致限於低 margin。0.025／0.05 Å 的 TD0 GS-D1，最高 raw-margin 層貢獻主要 CNOS BA 增益。
17. 高 margin 仍可能錯分。GS-D1 的兩個輕擾動條件在該層分別修正 48 與 31 個錯誤。
18. Adaptive integration 為 Not Run，未取得可支持一致 paired gain 的內部證據。
19. V4 完成 clean 和 0.025／0.05 Å 的固定政策驗證。0.025 Å GS-D1 的共同合格家族中 2／2 有正增益。0.025 Å GS-D2 的共同合格家族中 2／2 有正增益。0.05 Å GS-D1 的共同合格家族中 2／2 有正增益。0.05 Å GS-D2 的共同合格家族中 0／2 有正增益。完整三家族的 Y5 端到端比較在各已驗收條件均為負，受 JCE 訊號不可用影響。
20. 目前維持 P4 與 P5F-C 暫緩。提升訊號取得與跨家族驗證仍有較直接的研究價值。

## Q. 效能與回歸

Apple clang 21.0.0、CMake／Ninja、既有 Eigen／Boost.JSON／SQLite／libomp，及 ON 組態的既有 ROOT／UMAP，沿用本機工具鏈。Release ON／ON 的 CTest 24／24 通過（49.41 s），OFF／OFF 23／23 通過（34.00 s）。Python certification 8／8，外部 coordinate replay wiring 與 reliability 數值測試合計 3／3。凍結 v1、v2、v3 各四種輸出均逐位元相同。兩階段 UMAP 在同 worker 數的 12 份數值產物逐位元相同。Mixed-cohort 131 項全部重算，逐位元符合歷史參考。

1／2／4 依序執行。代表性完整 coordinate replay 的擾動 CIF 位元一致，原子／觀測 identities、Map／Model hashes、assembled JCE state 與 target eligibility 一致。D-APF 的 0.025 Å 固定分類、matched-fit 的物理及分類結果、全八組 clean reliability，以及 V4 clean 的預測和配對統計各自達成逐位元一致。外部角色測試拒絕改動 V4 chain 和凍結後改寫的 stress-training cohort。 [Release、frozen 與 UMAP regression](local/classification-geometry-reliability/baseline-regression) [External guards](local/classification-geometry-reliability/external-validation/guards)

| Research workload | Wall s | Peak RSS | Scope |
| --- | ---: | ---: | --- |
| Matched-fit generation and full JCE | 26.18 | 129 MB | Four workers, seven conditions |
| Matched-fit feature extraction and prediction | 2.98 | 72 MB | Four workers |
| D-APF clean reliability | 10.68 | 2.94 GB | Four workers, all eight sources |
| V4 clean frozen prediction | 26.17 | 5.20 GB | Four workers |
| V4 clean qualification | 1,183.94 | 6.97 GB | Three sequential qualifications, includes 510 s suspension |

0.025 Å 四群固定分類的 SQLite loading 為 clean／stress 9.96／6.13 s，reconstruction 為 0.17／0.09 s，feature extraction 為 3.82 s，fit／query／write 為 2.54 s。其他尺度的 per-run JCE／replay、RSS 和擬合／推論計時保存在 qualification、timing 與各 stage log。徑向 basis 與 SVD 零空間建構耗時 3.22 ms，包含在 fixture generation 的總計內。Exact neighbor search、voting 和寫檔共用 fit／query／write 計時。Reliability 與推論分開保存，adaptive grouped selection 為 Not Run。FAS clean 的 wall time 包含暫停該程序以序列執行 V-Known 與 Release 回歸。 [Geometry timing evidence](local/classification-geometry-reliability/geometry-degraded) [V4 timing evidence](local/classification-geometry-reliability/external-validation/v4)

本次 repository diff 限於 developer research tools、測試、research manifests 與研究報告。JCE、資料 schema、原始特徵、既有 classifiers 與兩階段 UMAP 的行為由既有測試、固定政策重播及工件對照驗證。

從起始 Git 稽核到產生交付報告的實際經過時間約 7:58:45，包含資料準備、等待及程序暫停。

完整 reliability diagnostics 彙整以單 worker 用時 5.89 s，峰值 RSS 246 MB，五份輸出與正式彙整逐位元一致。 [Diagnostics timing](local/classification-geometry-reliability/reliability/final-diagnostics-timing.log)

補充 D-APF seeds 用一個 worker。V4 stress 用至多三個 workers，與補充 replay 合計最多四個。

| V4 stress workload | Wall s | Peak RSS GB |
| --- | ---: | ---: |
| 0.025 Å qualification | 619.70 | 4.69 |
| 0.025 Å GS-D1 prediction | 25.04 | 3.90 |
| 0.025 Å GS-D2 prediction | 33.14 | 3.41 |
| 0.05 Å qualification | 736.12 | 3.36 |
| 0.05 Å GS-D1 prediction | 25.07 | 4.12 |
| 0.05 Å GS-D2 prediction | 32.01 | 3.49 |


## R. Roadmap 驗收

| Phase | Implementation | Numerical tests | Integration tests | Scientific validation | Commit |
| --- | --- | --- | --- | --- | --- |
| P5J.0 | Passed | Passed | Passed | Passed | c1aee242 |
| P5J.1 | Passed | Passed | Passed | Passed，四群及三 seeds 的主要尺度 | 00f639a6 |
| P5J.2-A | Passed | Passed | Passed | Passed | 4274959b |
| P5J.2-B | Deferred | Not Run | Not Run | Deferred | — |
| P5J.3-A | Passed | Passed | Passed | Partial，MF2 Passed、MF1 per-parent gate Failed | aba1fb37 |
| P5J.3-B | Not Run | Not Run | Not Run | Not Run | — |
| P5J.4-A | Passed | Passed | Passed | Passed | 3272e4fc |
| P5J.4-B | Not Run | Not Run | Not Run | Not Run | — |
| P5G.3 | Passed | Passed | Passed | Partial，三家族均評估，Joint 可用性限制覆蓋 | 456ea4ac、bba4a259、交付 commit |

## S. 下一階段

1. 若取得明確授權，優先用 6CVM／8F7K 做兩個獨立家族的 TD1 matched-size 對照，維持共同 holdout。
2. 保留 Y2／Y5 為主要 fitted signal，另報 Geometry 與匹配訓練／查詢母群。
3. Signed radial profiles 維持條件式研究，待主要 nonlinear fixture 在各 parent 達成預定等效條件。
4. 若新增 physical fixture 能和 real-data noise／support 診斷對照，可評估 richer actual radial response。
5. P4 Logistic Regression 暫緩，先釐清訊號可用性與 training-domain 效應。
6. P5F-C Conditional Signal Likelihood 暫緩，先取得跨實驗群與家族的穩定條件效應。
7. 可靠度證據可擴展為前瞻性固定診斷。現有 raw margin 並不支持單一 low-margin gate。
8. 先驗證更多物理對照及量測可用率，現階段保留既有 JCE 模型。
9. P6 Calibration／OOD 暫緩，raw KNN margin 繼續以診斷量解讀。
10. 保留 developer research scope，在足夠的獨立 family、coverage 與 minority precision 證據前暫緩 production integration。
