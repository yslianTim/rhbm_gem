# RHBM-GEM 跨域 Joint 訊號研究

## A. Git 與執行環境

起始 branch 為 `develop`，起始 HEAD 為 `a105f83e2670118a1e1b37164388e2acf745f425`，工作樹乾淨。GitHub 的 develop 與起始 revision 相同。使用目前的 worktree，並保留既有 detached worktree `d178` 的 `2833e712`。使用本機 macOS arm64、AppleClang、CMake／Ninja Release。建構最多四個 jobs，同一時間只執行一組建構、回歸或研究運算。CTest 逐組執行，允許既有顯式 1／2／4 threads 案例。OpenMP 限四個、單層、關閉動態調整。Eigen 和 BLAS／Accelerate 等內部 pools 的一般執行數設為一。新增依賴為零。各產物保存在 `local/classification-cross-domain-validation/`，大型 Maps、SQLite 和逐筆預測使用本機忽略路徑。

[Initial／final HEAD、commits、worktree 與執行組態](local/classification-cross-domain-validation/classification_experiment_metadata.json)

## B. Baseline and Regression

既有 pinned manifest SHA-256 為 `306b7a162bfe4f1193afeee57fb9b798e282affee719f0ce2258abc5d6780ed7`。五組來源維持原 Model／Map fingerprints、四個生物結構群、CNO 39,694 與 CNOS 39,861 顆。X0／R0 重現 F3／T0 的 CNO 37.28% 與 CNOS 31.65%。F4／T0 與 F5／T0 的重播分別為 CNO 38.45%／38.61%、CNOS 34.19%／33.58%。Conditional C0 重現 F1 的 98.34%／94.80%。

E5-fine F3／T0 Direct KNN 的四組端到端 BA 平均是 90.625%。Pooled 也是 90.625%，因每組各元素均有相同 support。24 顆未通過校準的目標留在分母。前次報告中的 90.82% 已修正，CSV 保留原值。

Release UMAP ON／ROOT ON 通過 24 項 CTest，OFF／OFF 通過 23 項。6Z6U 的 seed-42 UMAP embedding、兩階段分箱及 metadata 與保存版逐位元相同。Python certification 的 8 項測試皆通過。代表性合成重播依序使用 1／2／4 jobs，group metrics、selected k、成功或失敗的預測、raw probabilities、truth ratios、cross-condition results、fold scaler state 逐位元相同。6Z6U 成對非氫 label permutation 的 accepted median 和逐筆 derived quantities 也完全相同。

在最終實作重新執行 CNO／CNOS 的全部 F1–F6 與既往適用的 T0–T3 矩陣、原始 weighted、原始 conditional。舊組態的 116 個對照檔案逐位元相同，涵蓋群組 metrics、predictions、fold manifests、鄰域候選分數和 selected parameters。兩種 Release 組態建構全部 developer runners。 [基準逐檔回歸](local/classification-cross-domain-validation/baseline-regression/baseline_parity.csv) [ON CTest](local/classification-cross-domain-validation/p5g-ctest-on.log) [OFF CTest](local/classification-cross-domain-validation/p5g-ctest-off.log) [Python 測試](local/classification-cross-domain-validation/python-certification.log)

## C. Derived Feature Definitions

`R_C = C/A` 取同一 Joint run、同一顆原子、同一個已發布的 accepted component point。Gaussian 核依 Å⁻³ 縮放，charge 核依 Å⁻¹ 縮放，因此 C/A 的單位為 Å⁻²。C 是核係數。A 的合法下界含零。A 為零、非法或非有限時不可用。C 為零時保留零，C 為負時保留符號。Overflow 與非零比值 underflow 到零有各自的原因碼。有限極端值維持原樣。解析敏感度為 d(C/A) = dC/A − C·dA/A²，小 A 會放大兩項誤差。

`R_τ = τ / median(accepted Joint τ)` 無因次。母群依實際 fitting contributor mapping，以 JointStage 發布所用的認證 component points 與 assembled endpoint evidence 判定。Output 與實際共同最佳化的 Buffer 計入，每個 identity 計一次。合法上下界與 donor 資格未通過的 accepted points 計入。InitialStage、Fixed Halo、reconstructed external parameters、GroupingStage replacements 及 rejected candidates 不提供數值。重播曾發現 assembled τ 與 component τ 差一個 ULP，因此數值取實際發布來源。Global 作用域是這次 fitting run 的 contributor population。Calibration q50 是既有上游另算的 InitialStage 統計量。

中位數只接受有限正 Width。偶數母群取穩定 midpoint。空母群不可用，單一點的比值為 1 並留下小母群旗標。Median 完全獨立於元素標籤或 class set。同一 test run 的無標籤 Width 可依事先定義的 batch-aware 資訊契約使用。轉換尺度、MAD 和模型選參只使用 training fold。單原子查詢若沒有該 Joint run 的母群資訊，relative width 不可用。

## D. Global Joint Median Audit

| Model／Map | 實際 selected chains | Output | Optimized Buffer | Fixed Halo | Valid | 下界／上界 | Joint median Å | Calibration q50 Å |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 6CVM／EMD-7770 | A、Y | 9,240 | 1 | 808 | 9,241 | 25／71 | 0.901832 | 0.880136 |
| 6Z6U／EMD-11103 | A、YA | 1,557 | 1 | 608 | 1,558 | 0／2 | 0.626094 | 0.623767 |
| 8DQV／EMD-27661 | A、B、U、V | 6,795 | 1 | 496 | 6,796 | 2／24 | 0.699020 | 0.734950 |
| 8RQB／EMD-19436 | A、CB | 1,519 | 1 | 664 | 1,520 | 0／5 | 0.527650 | 0.551355 |
| 9EVX／EMD-50019 | A–S、QI | 20,750 | 1 | 5,150 | 20,751 | 19／111 | 0.767514 | 0.796979 |

各 run 的 Width 缺失皆為零。加入 Buffer 相對 Output-only median 的差小於 0.00004 Å。原始合法母群相對 interior-only／adequate-only 的中位數差，最大分別約 0.00052／0.00178 Å。五組 accepted medians 對 q50 的比為 0.951–1.025。兩組 apoferritin 的原始中位數分別為 0.626 與 0.528 Å，仍視為同一生物獨立群。各個 run ID、晶格與選鏈證據保存在 median CSV／JSONL。

## E. Analytic and Synthetic Invariance

正共同乘性 A、C 變換讓 C/A 保持等價。共同正乘性 Width 變換讓 relative width 保持等價。Gaussian variance addition 通常改變 relative width。數值測試涵蓋 signed／zero ratio、非法分母、overflow／underflow、極小振幅、奇偶母群、run isolation、optimized Buffer、excluded Halo、邊界點及不可用值。

Matched M1 在原始 0.5×／2× Map 尺度的跨條件 R0 KNN，X0 端到端 BA 為 30.99%／48.70%，X1 均為 100%，X3 均為 98.44%。正規化後，F5 兩側均為 98.18%。Neutral scattering 的原始 0.5×／2× 幅度中，X1 均為 99.74%，X3 均為 100%；同條件的 X0 跨域為 25%。固定 class allocation 與 geometry 後，0.45／0.75 Å 的 neutral blur 令 X3 跨域降到 48.18%／50.00%，X4 均為 100%；這組 fixture 的 A 有分類訊息。共同 Width 0.8×／1.25× 在 E3 variable-width 的基準範圍中，X0、X1、X3、X4、X6 全部達 100%，因此此控制條件只可證明既有 class separation 在這些範圍可以保留。實際 C/A／relative-width shifts、Grid、Noise 和 mixing 配對記錄在 `simulation/signal_ratio_*.csv`。

## F. Truth versus Estimated Signal

Matched simulation 的真值屬於生成時的原子中心和已定義的 kernel coefficients。U-neutral／U-core-tail 有模型失配，保留 estimated 指標與 response diagnostics。M0 的 estimated X0–X7 維持 25%，M2 的 X3／R0 是 25.26%。M1 的 X1／R0 端到端 100%，X3／R0 98.44%，表示 ratio 可以保留這組控制中的元素訊號。前次噪音 10% 的受控 A–C、A–τ 估計誤差相關為 −0.830、0.769。這些是經驗誤差與補償證據，local conditioning 指標只用來診斷 numerical feasibility。

| Condition／表示 | Truth BA | Estimated BA | Difference | Estimated coverage |
|---|---:|---:|---:|---:|
| M1／X1 | 100.00% | 100.00% | 0.00 pp | 384／384 |
| M1／X3 | 100.00% | 98.44% | −1.56 pp | 384／384 |
| M2／X0 | 30.73% | 30.21% | −0.52 pp | 384／384 |
| M2／X3 | 25.00% | 25.26% | +0.26 pp | 384／384 |
| E3-width／X3 | 100.00% | 100.00% | 0.00 pp | 384／384 |
| U-neutral／X3 | Unavailable | 100.00% | Unavailable | 384／384 |

M0 真值的 C/A 全零、relative width 全一，X1／X2／X3 的 Direct KNN 全欄 inactive，預測覆蓋為零。M0 的 fitted ratios 受數值微差影響，estimated 分類仍維持 25%。這個差別保留在 truth 與 estimated 狀態欄。

## G. Real-data Domain Analysis

| Feature | 固定 C／N／O 後的來源間變異分率 | 全體元素間分率 | 可用 |
|---|---|---:|---:|
| A | 6.72%／3.39%／0.05% | 0.029% | 39,861 |
| τ | 21.54%／15.33%／9.37% | 0.917% | 39,861 |
| C | 10.03%／8.66%／11.67% | 1.681% | 39,861 |
| C/A | 0.002%／0.014%／0.029% | 0.013% | 39,640 |
| Relative Width | 0.062%／0.179%／0.039% | 1.432% | 39,861 |

各分率使用所述母群並具描述性。C/A 以 −0.01787 Å⁻² 為中位數，99% 分位數為 0.0415 Å⁻²，最大值約 1.92×10¹⁰ Å⁻²。221 個零振幅為不可用。極端比值增加總變異，使來源分率縮小也可能反映分母敏感度。Relative width 的 MAD 為 0.0760，範圍 0.1766–4.2056。9EVX serial 2770 的 accepted A、τ、C 為 224705.17、0.143500 Å、−3.52821，C/A 為 −1.57015×10⁻⁵ Å⁻²，relative width 為 0.186967。H₀、I_G、I_C 分別為 4.82821×10⁶、224705.17、−21.7119；τ 在下界，local conditioning 為 Adequate。

同一 R0 表示下，M1 clean→variable-width 的 X0、X3、X4、F5 都降至 25%，單獨 X1 仍為 100%。Clean→1／5／10% Noise 的 X1 亦維持 100%，有 Width 的多欄組合約為 chance。以該變寬或噪音條件重訓時，相關多欄表示仍可利用本控制的強 class signal。Relative Width 保留變異的尺度，無法單獨解決近乎常數 training width 的 MAD 問題。

以 M1 的 parent-0 為例，X0／R0 training τ 的 raw MAD 為 2.58×10⁻⁹ Å，effective denominator 為 3.83×10⁻⁹ Å，zero-MAD fallback 未啟用。同條件 holdout 的最大 |z| 約 19.7。E3-width 和 5% noise 的最大 |z| 分別達 3.87×10⁷ 和 8.01×10⁵。固定 training scaler 的這些變化顯示，near-zero MAD 本身即可讓 Width 距離支配鄰居排序。9EVX atom 2770 在 CNO X0／R1 的 A、τ、C z-value 約為 14.83、−4.23、−1.19，預測 C。在 X3／R1 兩欄為 +1.52 與 −8.21，預測為 O。這個案例保留為逐筆診斷。

[Fold MAD 與標準化距離](local/classification-cross-domain-validation/simulation/derived_signal_scaling_diagnostics.csv) [9EVX atom 2770](local/classification-cross-domain-validation/real-domain/9evx-2770-training-only-trace.csv)

## H. Representation Evaluation

以下以完整 CNO／CNOS 母群的端到端 group-average BA 比較 Direct KNN。原始 F3（X0）與 F4／F5 使用 T0、T2 作對照。另有 pooled、worst group、LDA／QDA、macro F1、每類指標和 common-qualified 配對結果，保存於 `real-domain/` 的研究 CSV。

| Representation | CNO R0 | CNO R1 | CNOS R0 | CNOS R1 | 成功預測 CNO／CNOS |
|---|---:|---:|---:|---:|---:|
| X0 | 37.28% | 37.27% | 31.65% | 29.85% | 39,694／39,861 |
| X1 | 38.54% | 38.47% | 28.92% | 28.85% | 39,473／39,640 |
| X2 | 43.75% | 43.75% | 32.81% | 32.81% | 39,694／39,861 |
| X3 | 43.74% | 43.77% | 32.80% | 32.83% | 39,473／39,640 |
| X4 | 46.15% | 46.33% | 37.37% | 37.89% | 39,694／39,861 |
| X5 | 37.06% | 37.48% | 27.75% | 28.29% | 39,473／39,640 |
| X6 | 45.91% | 45.90% | 36.15% | 37.00% | 39,473／39,640 |
| X7 | 41.17% | 41.14% | 33.87% | 33.77% | 39,473／39,640 |

X2 與 X3 的 CNO 端到端差小於 0.02 pp。X4 在 R1 相對 X0 的同政策增益約為 +9.06／+8.05 pp。X6 相對 X3 上升，說明此 development cohort 有保留振幅的價值。X7 的結果低於 X4。X7 的 derived 欄位可由 Joint parameters 和 run 統計推得，沒有新增獨立的 Map 觀測。

主 CNO R1 的 KNN 指標如下。前三個 BA 指標在有預測的母群計算。端到端指標見前表。LDA／QDA 使用各自 nested tuning 與 uniform prior，指標包含缺失的端到端分母。

| Representation | KNN group-average BA | KNN worst-group BA | KNN pooled BA | KNN group-average Macro F1 | KNN coverage | LDA end-to-end BA | QDA end-to-end BA |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| X0 | 37.27% | 31.90% | 38.80% | 33.19% | 100% | 47.18% | 46.69% |
| X1 | 38.62% | 37.00% | 38.77% | 35.34% | 99.44% | 44.80% | 40.36% |
| X2 | 43.75% | 41.67% | 43.63% | 40.58% | 100% | 44.93% | 35.61% |
| X3 | 43.96% | 41.77% | 43.86% | 41.50% | 99.44% | 48.92% | 40.86% |
| X4 | 46.33% | 43.95% | 46.10% | 42.80% | 100% | 46.73% | 47.72% |
| X5 | 37.61% | 34.30% | 37.03% | 32.97% | 99.44% | 42.16% | 41.75% |
| X6 | 46.11% | 43.74% | 46.04% | 42.59% | 99.44% | 47.67% | 45.53% |
| X7 | 41.31% | 35.90% | 42.17% | 37.38% | 99.44% | 45.09% | 45.71% |

[完整 CNO／CNOS、R0／R1、KNN／LDA／QDA 矩陣](local/classification-cross-domain-validation/real-domain/signal_representation_results.csv) [逐群組與選參](local/classification-cross-domain-validation/real-domain/signal_representation_group_results.csv) [完整及共同母群的配對差](local/classification-cross-domain-validation/real-domain/signal_representation_paired_differences.csv)

## I. Weighted／Conditional Classification

三個 relative conditional 完整測試（X3、X6、X7）中的 C8，在 CNO／CNOS 各四組的 24 次 outer selections 都將 signal 權重定在零。三者的 C8 BA 為 98.47%／96.07%，涵蓋全部目標。強制使用 X3 的 C6，CNO BA 為 90.11%、CNOS 為 88.41%，成功預測 37,164／37,325 顆。除了 query 的 ratio 缺失外，候選池內缺失的 ratio 也讓現有 exact reranking 依契約回報不可用。候選可用性、修正與新增錯誤以逐群組和逐類計數保存。

全域 R1 加權的自適應 A5 在 X0、X3、X6、X7 合計 32 次 outer 權重選擇中，只有 X3 的一個 CNOS fold 選了正 signal weight。X3／CNOS 的 group-average／worst-group 端到端 BA 為 96.28%／91.65%，成功 39,811／39,861。X0、X6、X7 在 CNOS 都是 96.86%／93.97%，全部目標可預測。CNO 的四個 A5 都是 98.34%，且全部選 zero signal weight。固定正權重的 X3／A3 在 CNOS 為 90.81%，X0／A3 為 83.29%；這組比較顯示替換後的訊號 block 尺度影響分類，但沒有在訓練受限的完整比較中帶來穩定的正權重或改善。

唯一的正權重為 CNOS／beta-galactosidase 的 X3 A5，`k=1, w_p=0.01, w_s=0.01`。以實際第一近鄰的 saved scaler 重算，9,190 筆的 signal squared-distance contribution 中位數為 0.000597，在非零總距離中的比重中位數為 31.22%。數值權重與實際距離比重需各自報告。 [逐筆距離貢獻](local/classification-cross-domain-validation/relative-weighted/X3/relative_signal_weighted_distance.csv)

| Clean CNOS | Group-average end-to-end BA | Worst-group end-to-end BA | Pooled N recall | Pooled S recall | $N_+-N_-$ 相對 F1 |
|---|---:|---:|---:|---:|---:|
| F1 | 94.80% | 91.59% | 96.67% | 86.23% | 0 |
| Original weighted | 96.86% | 93.97% | 96.92% | 94.01% | −47 |
| X3 weighted | 96.28% | 91.65% | 96.69% | 92.22% | −66 |
| X3 conditional | 96.07% | 92.62% | 97.03% | 92.22% | +10 |

固定同一 voting k、採 0.5 pseudocount 後，X3 C8 相對 geometry voting 的平均 smoothed Log Loss gain 為 CNO +0.00040、CNOS −0.00161 nats，兩者皆完整覆蓋。CNOS C6 強制使用 signal，在 37,325 筆共同成功預測中為 +0.00246 nats。這些是 paired predictive diagnostics，可用率另有分母，解讀範圍限於此模型與 voting 設計。 [同 k 的群組對照](local/classification-cross-domain-validation/relative-conditional-final/relative_signal_conditional_same_k_summary.csv)

| Synthetic condition，vs matched baseline | median absolute Δ C/A（Å⁻²） | median absolute Δ relative width | Qualification |
|---|---:|---:|---:|
| M1 Map 0.5×／2× | 0／0 | 0／0 | 384／384，各條件 |
| U-neutral Map 0.5×／2× | 0／0 | 0／0 | 384／384，各條件 |
| E3 Width 0.8×／1.25× | 3.16×10⁻¹⁰／3.14×10⁻¹⁰ | 1.20×10⁻⁸／9.51×10⁻⁹ | 384／384，各條件 |
| U-neutral blur 0.45／0.75 Å | 0.001248／0.000750 | 0.005400／0.004008 | 384／384，各條件 |

基準 C/A 和 relative width 以已完成的實際 Joint 參數計算。尺度試驗的非零配對數值偏差保存於 CSV，表中的零是中位數。Width-scale 的真值範圍 0.44–1.0625 Å，既有 bounds 保留。這些控制符合縮放不變性，也顯示 additive blur 會改變同一 relative representation。

## J. Geometry-degraded Signal Contribution

擾動使用每軸 Gaussian σ。Seed derivation 為 `std::seed_seq{seed, source_index, 0}`，同一來源的同一 atom 在全流程保持同一擾動。累計更新全部存入研究用模型副本，保留 serial、元素、鏈和 atom names。Map 的 SHA-256 在各次 fitting 前後固定。每個 run 經公開 `potential_analysis` 重跑 model import、map sampling、InitialStage、Width Calibration、JointStage、Buffer／Halo、重建和 Peeling，並擷取自己的 accepted-width median。D1 由 clean development folds 選參與做 scaler，D2 在同一 sigma 的各獨立來源重選、重擬。

固定幾何合成控制包含 M0、M1、M2、U-neutral。M1 的真值分離度固定。下表顯示匹配模型 M1 同一強訊號生成條件下的 recovery，估計與生成的中心隨 σ 分離。Radial RMSE 各自以自身中心評估。Spatial RMSE 在同一組原始 clean voxel 座標評估。

| σ Å | Median absolute C/A error | Median absolute relative-width error | Median radial RMSE | Median common-grid spatial RMSE | Ratio pairs |
|---|---:|---:|---:|---:|---:|
| 0 | 2.09×10⁻¹⁰ | 4.56×10⁻⁹ | 3.75×10⁻⁹ | 1.20×10⁻⁹ | 384／384 |
| 0.025 | 0.000374 | 0.003697 | 0.003063 | 0.009826 | 384／384 |
| 0.050 | 0.000680 | 0.007301 | 0.007606 | 0.018614 | 384／384 |
| 0.100 | 0.001253 | 0.014721 | 0.020313 | 0.035750 | 384／384 |

下表使用 M1、seed 20261201 的 group-average 端到端 BA。每欄皆有 384／384 預測。幾何固定控制的 F1 在全部條件為 25%。「訊號增益」欄是 X3 weighted 相對 F1 的配對差。

| σ Å | D1 F5／X3 weighted | D1 F5／X3 conditional | D1 X3 訊號增益 | D2 F5／X3 weighted | D2 F5／X3 conditional | D2 X3 訊號增益 |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 97.40%／88.28% | 98.44%／85.68% | +63.28 pp | 97.40%／88.28% | 98.44%／85.68% | +63.28 pp |
| 0.025 | 25.00%／34.64% | 28.13%／29.43% | +9.64 pp | 98.96%／87.50% | 98.70%／87.76% | +62.50 pp |
| 0.050 | 25.00%／35.16% | 29.17%／29.43% | +10.16 pp | 99.22%／92.71% | 98.44%／87.76% | +67.71 pp |
| 0.100 | 25.00%／34.90% | 31.25%／30.21% | +9.90 pp | 98.96%／88.54% | 98.44%／85.68% | +63.54 pp |

在 0.050 Å，X3 weighted 的補償增益相對 σ=0 為 D1 −53.13 pp、D2 +4.43 pp。重擬 training preprocessing 能找回受控的分離訊號。M1 的幾何設計在所有 σ 保持 chance，這項 synthetic 證據限於 center misalignment 與訓練條件轉移。需用真實群組判斷幾何高基線退化後的分類補償。

另外兩組 seeds（20261202、20261203）都完成 0.025／0.050 Å 的 M0／M1／M2／U-neutral 重播。M1 0.050 Å 的 X3 weighted across-seed BA 範圍為 D1 35.16%–36.98%、D2 90.10%–92.71%。代表性 0.050 Å 依序以 1／2／4 threads 完整重估，truth、recovery、radial／spatial response、weighted／conditional 群組 metrics、直接 KNN 預測、raw probabilities 和 cross-condition 數值逐位元相同。

6Z6U／EMD-11103 的真實 pilot 使用原選鏈 A、YA，seed 20261201。所有擾動都通過 Joint qualification，Output 保持 1,557 顆，每次各有一顆 optimized Buffer，accepted Width 母群均為 1,558。

| σ Å | Fixed Halo | Fitting rows | Joint τ median Å | Calibration q50 Å | Full fit wall 秒 |
|---|---:|---:|---:|---:|---:|
| 0 | 608 | 243,848 | 0.626094 | 0.623767 | 83.47 |
| 0.025 | 615 | 243,736 | 0.626101 | 0.623812 | 139.85 |
| 0.050 | 615 | 243,653 | 0.628406 | 0.628164 | 152.52 |
| 0.100 | 620 | 243,484 | 0.637093 | 0.634224 | 192.81 |

在 0.050 Å，C/A 配對可用 1,556／1,557 顆，absolute shift 中位數是 0.002151 Å⁻²。Relative width 的 absolute shift 中位數是 0.01536，兩項 Peeling 則分別為 0.01949 和 0.01383。Pilot peak RSS 為 2.56 GB。這些單來源數值描述 physical fitting／coverage 敏感度。跨結構分類效應使用獨立四組輸出另行判讀。

四組真實比較固定在 0／0.050 Å、seed 20261201。6CVM、6Z6U、8DQV 保留原選鏈，9EVX 採 pinned inventory 中最短且含 CNO／S 的 R 鏈。6CVM、8DQV 的 clean 參考沿用原始 pinned runs；6Z6U 和 9EVX 的 clean 參考完整重跑。四個擾動來源均通過 Joint qualification。6CVM、8DQV 的 0.050 Å fitting wall 分別為 361.01 與 464.25 秒。9EVX R 鏈的 clean／0.050 Å fitting wall 為 25.49／23.50 秒。此矩陣中的 apoferritin 組由 6Z6U 代表。

配對母群共有 17,705 個 CNO 與 17,791 個 CNOS 目標。下表提供 group-average 端到端 BA。依該臂的 nested selection 使用 weighted／conditional model，包含選權重零的 fold。

| 0.050 Å 擾動 | Geometry | Peeling | F5 weighted／conditional | X3 weighted／conditional |
|---|---:|---:|---:|---:|
| CNO D1 | 73.04% | 72.47% | 73.04%／72.88% | 73.04%／72.15% |
| CNO D2 | 82.17% | 80.66% | 81.42%／83.17% | 81.81%／82.17% |
| CNOS D1 | 75.64% | 77.59% | 76.10%／74.99% | 76.00%／75.50% |
| CNOS D2 | 79.10% | 81.12% | 81.02%／78.97% | 76.93%／81.40% |

Clean geometry 的 CNO／CNOS 分別為 98.09%／94.05%。CNO D2 的 F5 conditional 比 geometry 高 1.00 pp，修正 59 筆、引入 25 筆錯誤。Apoferritin 與 PSII 的正 signal weight 對應 +2.53／+1.46 pp，另一半群組採零權重。此 F5 政策的 clean 增益為 +0.24 pp，補償增益約 +0.76 pp。CNOS D2 的 X3 conditional 高 2.30 pp，但四組 signal weight 都是零。相同條件的 X3 weighted 三組採正權重，BA 低於幾何 2.17 pp，成功預測 17,736／17,791。其 CNO D2 版本一組採正權重，成功預測 17,700／17,705，其 BA 低於 geometry 0.37 pp。以固定比較而言，原始 F5 在重擬合後提供有限補償，X3 這次缺乏穩定的額外貢獻。

真實四組只執行 σ=0／0.050 Å、seed 20261201。0.025／0.100 Å 的真實研究限於 pilot。8RQB 的 paired JCE、其餘完整鏈範圍矩陣與兩個額外真實 seeds 為 Not Run。逐群組 common-qualified BA、N／S recall、candidate class availability 和 corrected／introduced 計數保存在 real-grouped 下。

四組 audit 的 0.050 Å Joint median shift 分別為 6CVM +0.00097 Å、6Z6U +0.00231 Å、8DQV +0.00244 Å、9EVX R −0.00539 Å。每個 run 都有一顆 optimized Buffer，合法 accepted width count 未下降。 [四組 Joint 品質及 median](local/classification-cross-domain-validation/geometry-degraded/real-grouped/geometry_degraded_jce_quality.csv) [配對特徵位移](local/classification-cross-domain-validation/geometry-degraded/real-grouped/geometry_degraded_feature_shift.csv) [四組 signal compensation](local/classification-cross-domain-validation/geometry-degraded/real-grouped/geometry_degraded_signal_compensation.csv)

[合成 recovery](local/classification-cross-domain-validation/geometry-degraded/geometry_degraded_simulation_recovery.csv) [逐群組、尺度及 D1／D2 分類](local/classification-cross-domain-validation/geometry-degraded/geometry_degraded_signal_compensation.csv) [6Z6U Joint 品質](local/classification-cross-domain-validation/geometry-degraded/real-pilot/geometry_degraded_jce_quality.csv)

## K. Independent Cohort Confirmation

A priori scope 固定使用 clean coordinates 和 deposited label chain A。共同以四個原 development groups 訓練。F1／T0 為主要 endpoint，X4／R1 為主要 standalone signal 比較，並保留 F2、F3、F5、X3、原始和相對訊號的 weighted／conditional 政策。投票數和 block weights 從四次 development outer 選擇的眾數固定。固定候選池、tie-break、資格與可用率均寫入版本控制下的 frozen manifest。該 manifest 在任何外部結果前產生。分類階段的 source-local 統計量為待分類 Joint run 的無標籤 accepted Width median，其餘尺度擬合全用 development。Map normalization 與 Joint estimating workflow 使用 production 設定。 [Frozen policy](classification_frozen_policy_manifest.json)

| 獨立家族 | Model／Map | Deposited resolution Å | 本機 voxel spacing Å | 格式與 refinement 證據 |
|---|---|---:|---:|---|
| Mitochondrial calcium uniporter | 6XJX／EMD-22216 | 4.60 | 1.6660 | 局部保存的 deposited volume。已盤點的 refinement metadata 未列細項。 [EMDB](https://www.ebi.ac.uk/emdb/EMD-22216) [PDB](https://www.rcsb.org/structure/6XJX) |
| GABA-A receptor β3 | 7A5V／EMD-11657 | 1.70 | 0.8117 | 局部保存的 deposited volume。mmCIF 記錄 REFMAC。 [EMDB](https://www.ebi.ac.uk/emdb/EMD-11657) [PDB](https://www.rcsb.org/structure/7A5V) |
| Phycobilisome rod | 8TO5／EMD-41435 | 1.87 | 0.7270 | 本機檔名標示 unsharpened。Deposited reconstruction 為 C1 local refinement。 [EMDB](https://www.ebi.ac.uk/emdb/EMD-41435) [PDB](https://www.rcsb.org/structure/8TO5) |

家族判定基於 deposition 的分子組成、experimental parent 和 Model／Map fingerprints。8TO5 來自 phycobilisome 天線複合體。相同生物來源或光合功能仍須檢查 experimental parent。6DRV、7KOD、7N8O、7UTD 分別與已有 beta-galactosidase、apoferritin、PSII、Huc 家族相連；8TO2 與 8TO5 共享實驗來源；8GLP 為 RNP domain-extension 候選。三個選定來源在可取得的前次 manifests、驗收紀錄和報告都沒有出現。執行器重新驗證 development 與 holdout 的 map family、structure family、model SHA-256 和 map SHA-256 無交集。 [Source audit](independent_source_manifest.json)

三個來源都執行了凍結的完整流程。6XJX 有 1,106／1,281 顆可用的 InitialStage targets，未達既有 95% Width Calibration 資格。7A5V 有通過的 calibration q50，但缺 trusted Joint state，assembled endpoint verification 和 independent replay 等檢查失敗。兩個來源維持原始 scope 和完整分類分母。P5G 的 F1／F2 沿用凍結的原有 qualification eligibility。8TO5 的 1,240 個 Output 與一個 optimized Buffer 皆提供 accepted Width，median 為 0.81477 Å，q50 為 0.87152 Å，兩項 derived features 在 1,240 個 Output 均可用。

| 來源 | CNO 預測／目標 | CNOS 預測／目標 | CNO F1／X3／X4 端到端 BA | CNOS F1／X3／X4 端到端 BA |
|---|---:|---:|---:|---:|
| 6XJX | 0／1,274 | 0／1,281 | 0%／0%／0% | 0%／0%／0% |
| 7A5V | 0／2,725 | 0／2,741 | 0%／0%／0% | 0%／0%／0% |
| 8TO5 | 1,237／1,237 | 1,240／1,240 | 99.53%／45.11%／42.28% | 99.65%／33.84%／46.91% |

下表用三個獨立來源的完整類別分母。所有政策的 worst-group 端到端 BA 都是 0%。CNO coverage 為 1,237／5,236（23.62%），CNOS 為 1,240／5,262（23.57%）。只在成功預測母群計算的 BA 來自 8TO5，與上表同一範圍。

| Frozen policy | CNO group-average end-to-end BA | CNO pooled end-to-end BA | CNOS group-average end-to-end BA | CNOS pooled end-to-end BA | CNOS pooled N／S recall |
|---|---:|---:|---:|---:|---:|
| F1 | 33.18% | 24.22% | 33.22% | 21.05% | 24.04%／11.54% |
| F2 | 32.75% | 23.91% | 32.89% | 20.82% | 23.47%／11.54% |
| F3 | 13.52% | 9.57% | 15.56% | 8.94% | 2.72%／7.69% |
| F5 | 12.11% | 8.39% | 15.15% | 8.61% | 0.79%／7.69% |
| X3 | 15.04% | 10.68% | 11.28% | 8.01% | 0.34%／0.00% |
| X4 | 14.09% | 9.94% | 15.64% | 9.02% | 0.34%／7.69% |
| Original weighted | 33.18% | 24.22% | 33.17% | 21.01% | 23.92%／11.54% |
| Original conditional | 33.18% | 24.22% | 33.09% | 20.96% | 23.70%／11.54% |
| Relative weighted | 33.18% | 24.22% | 33.09% | 20.96% | 23.70%／11.54% |
| Relative conditional | 33.18% | 24.22% | 33.09% | 20.96% | 23.70%／11.54% |

在 8TO5，X3 相對 F3 的 CNO BA 提高 4.56 pp，修正 204 筆、引入 84 筆錯誤。CNOS BA 下降 12.85 pp。X4 相對 F3 的 CNO／CNOS 改變為 +1.73／+0.23 pp，低於 development 中的同政策增幅。Frozen relative blocks 的 signal weights 已在 development 階段全數定為零，外部結果反映該政策。兩個外部來源的 eligibility 失敗和僅一個可分類家族，使跨家族科學確認維持 **Partial**。外部擾動確認為 Not Run。

[每個外部家族](local/classification-cross-domain-validation/independent-cohort/independent_cohort_group_results.csv) [逐元素 metrics](local/classification-cross-domain-validation/independent-cohort/independent_cohort_element_results.csv) [配對錯誤](local/classification-cross-domain-validation/independent-cohort/independent_cohort_corrections.csv) [每個 Joint run 的母群與資格結果](local/classification-cross-domain-validation/independent-cohort/independent_joint_run_audit.jsonl)

## L. Scientific Conclusions

**C/A。** 共同乘性 Map scaling 的兩個控制確實維持 C/A。Matched M1 能保留強元素分離，U-neutral blur 卻破壞其跨條件穩定性。真實資料保留 signed values，221 個零振幅成為不可用，極小 A 形成四到十個數量級外的尾部。固定元素後的 source 方差分率下降，該比例受到極端值放大總變異的影響。C/A 適合保留為對尺度和估計補償的研究診斷。跨域高穩定性及穩定啟用 signal block 的證據仍不足。

**Relative width。** SQLite v28 的 certified component states 足夠完整回溯所有合法共同估計 Widths。此研究中 optimized Buffer 與 donor／boundary 診斷的中位數差很小，scope 的定義仍屬每一個 fitting run。共同 width scaling 的估計結果與理論不變性一致。Additive blur、真實座標偏移和不同來源組成仍影響 τ 和 median。CNO／CNOS 的 X4 結果支持在研究中保留相對 width 和原始 A、C，固定保留原始 τ 作物理追蹤。

**Combined signal。** X3 的 CNO KNN 高於 F3／F5，增益主要可由 relative width 提供。CNOS 的 X3 沒有穩定的提升。X6 保留振幅的結果較強；X7 未超過較簡潔的 X4。四組實際座標重估後，原始 F5 的 D2 conditional 在兩組有正貢獻；X3 的 positive-weight weighted 結果不穩定。固定座標及已知強訊號的合成物能在同條件重訓恢復分離，並呈現 clean-to-perturbed 的大幅退化。

**Independent confirmation。** 三個新來源存在且均按 frozen policy 嘗試。有效物理 estimates 僅覆蓋一個獨立家族。8TO5 局部結果重現部分 CNO 方向，對 CNOS 和全域 signal contribution 的證據較弱。端到端失敗屬於此 inference contract 的科學結果。

## M. 效能及架構

| 路徑 | 責任 |
|---|---|
| `resources/tools/developer/DerivedSignalStudy.hpp` | Accepted component mapping、ratio 數值狀態、run-local median 與研究 layout |
| `src/core/classifier/{ClassificationDataset,FeatureScaler,FeatureTransformation,GroupedValidation,ClassificationEvaluation}.*` | 將獨立命名研究欄接入既有十欄容量的 packed scaler／classifier 和 grouped validation |
| `SignalRepresentationStudyMain.cpp`、`classification_signal_representation_summary.py` | 固定資料審計、X0–X7、truth／estimated、跨條件及 scaler 診斷 |
| `SignalStudy.hpp`、`SignalStudyMain.cpp` | 既有信號 generator 的 width、blur 和 fixed-Map coordinate 實驗 |
| `ClassificationEvaluationMain.cpp`、`ConditionalKnnStudyMain.cpp`、`KnnNeighborhoodStudy.hpp` | 共用 weighted／conditional 流程與既有精確距離、tie-break、零權重和同 k 對照 |
| `CoordinateReplay.hpp`、`GeometryReplayMain.cpp`、`GeometrySignalStudy.hpp`、`classification_geometry_replay*.py` | mmCIF 副本擾動、完整重估、D1／D2、資格及 signal compensation |
| `FrozenSignalStudy.*`、`FrozenSignalStudyMain.cpp`、`classification_frozen_policy.py` | 家族和來源隔離、development-only fitting、凍結政策與 external metrics |
| `DerivedSignalStudy_test.cpp`、`SignalStudy_test.cpp`、`FrozenSignalStudy_test.cpp` | Ratio 數值域、run mapping、尺度、座標重播、獨立來源及測試標籤隔離的數值回歸 |

固定來源載入 SQLite 約 25.31 秒，classification reconstruction 約 0.34 秒，五個 runs 的 median audit 合計約 0.010 秒。40 個主要 real-domain 表示／cohort 重播約 213.49 秒。四個全域 weighted 表示的 neighbor search 分別約為 151.5、137.3、146.3、148.8 秒。X3 conditional 的 preprocessing、geometry search、reranking 約為 1.21、13.95、1.92 秒。九個新增 scale／width／blur 條件的 simulation generation、fitting、loading 約為 0.74、21.02、2.10 秒。JCE perturbation runtime 與 peak RSS 見 J 節，獨立 fitting 分別約 2.31、70.85、38.03 秒。完整 real-domain 評估的 peak RSS 在執行環境未取得。每次 loader callback 以 source identity 和 persisted run ID 提取一次 accepted-width population，並復用至所有表示和 class sets。大型逐原子資料與 SQLite 只保存在本機。

## N. Roadmap 驗收總表

| Phase | Implementation | Numerical tests | Integration tests | Real／Simulation validation | Commit |
|---|---|---|---|---|---|
| P5E.1 | Passed | Passed | Passed | Passed · 固定四組、控制、加權與條件式主比較 | `2e7b2cd8`, `bd60de01` |
| P5E.2 | Passed | Passed | Passed | Partial · 四組配對 0／0.050 Å、單來源全尺度、合成額外兩 seeds | `097d857a` |
| P5G | Passed | Passed | Passed | Partial · 三來源已執行，一個有合格的 Joint output | `6c6b3a45` 事前凍結和本報告的確認提交 |

## O. 下一階段建議

1. 將 C/A 保留為研究候選與共同幅度縮放診斷，正式採用仍需小 A 與 coverage 的跨家族證據。
2. 將 Relative Width 保留為研究候選，持續以完整可證明的 Joint run 母群作分母。
3. 精簡 X3 適合作控制與 benchmark，通用分類表示需要跨源和跨 class-set 一致增益。
4. 保留原始 A／τ／C。優先比較 X4 與原始表示，追蹤絕對訊號和 width 正規化各自的貢獻。
5. 新一輪證據不足以提高 Conditional Signal Likelihood 的優先順序。
6. P4 Logistic Regression 的優先順序低於 representation 和估計穩健性。
7. 優先研究固定 training 條件的 near-constant MAD 敏感度。
8. 同時優先量測 JCE center misalignment 的空間重建誤差與資格損失。
9. 獨立確認仍需要更多可取得合格 estimates 的結構家族，並保留所有來源的端到端證據。
10. P6 的首要問題是區分數值／資料不可用與可校準的不確定性，保留按結構家族隔離的盲測。
11. 目前證據支持 developer research。正式 production integration 需要跨家族 coverage 與規則凍結後的穩定增益。
