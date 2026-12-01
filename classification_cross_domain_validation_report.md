# RHBM-GEM 跨域 Joint 訊號研究

## A. Git 與執行環境

起始 branch 為 `develop`，起始 HEAD 為 `a105f83e2670118a1e1b37164388e2acf745f425`，工作樹乾淨。GitHub 的 develop 與起始 revision 相同。使用目前的 worktree，並保留既有 detached worktree `d178` 的 `2833e712`。使用本機 macOS arm64、AppleClang、CMake／Ninja Release。建構最多四個 jobs，同一時間只執行一組建構、回歸或研究運算。CTest 逐組執行，允許既有顯式 1／2／4 threads 案例。OpenMP 限四個、單層、關閉動態調整。Eigen 和 BLAS／Accelerate 等內部 pools 的一般執行數設為一。新增依賴為零。各產物保存在 `local/classification-cross-domain-validation/`，大型 Maps、SQLite 和逐筆預測使用本機忽略路徑。

## B. Baseline and Regression

既有 pinned manifest SHA-256 為 `306b7a162bfe4f1193afeee57fb9b798e282affee719f0ce2258abc5d6780ed7`。五組來源維持原 Model／Map fingerprints、四個生物結構群、CNO 39,694 與 CNOS 39,861 顆。X0／R0 重現 F3／T0 的 CNO 37.28% 與 CNOS 31.65%。F4／T0 與 F5／T0 的重播分別為 CNO 38.45%／38.61%、CNOS 34.19%／33.58%。Conditional C0 重現 F1 的 98.34%／94.80%。

E5-fine F3／T0 Direct KNN 的四組端到端 BA 平均是 90.625%。Pooled 也是 90.625%，因每組各元素均有相同 support。24 顆未通過校準的目標留在分母。前次報告中的 90.82% 已修正，CSV 保留原值。

Release UMAP ON／ROOT ON 通過 24 項 CTest，OFF／OFF 通過 23 項。6Z6U 的 seed-42 UMAP embedding、兩階段分箱及 metadata 與保存版逐位元相同。Python certification 的 8 項測試皆通過。代表性合成重播依序使用 1／2／4 jobs，group metrics、selected k、成功或失敗的預測、raw probabilities、truth ratios、cross-condition results、fold scaler state 逐位元相同。6Z6U 成對非氫 label permutation 的 accepted median 和逐筆 derived quantities 也完全相同。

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

| Condition／表示 | Truth BA | Estimated BA | Estimated coverage |
|---|---:|---:|---:|
| M1／X1 | 100.00% | 100.00% | 384／384 |
| M1／X3 | 100.00% | 98.44% | 384／384 |
| M2／X0 | 30.73% | 30.21% | 384／384 |
| M2／X3 | 25.00% | 25.26% | 384／384 |
| E3-width／X3 | 100.00% | 100.00% | 384／384 |
| U-neutral／X3 | Unavailable | 100.00% | 384／384 |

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

## I. Weighted／Conditional Classification

三個 relative conditional 完整測試（X3、X6、X7）中的 C8，在 CNO／CNOS 各四組的 24 次 outer selections 都將 signal 權重定在零。三者的 C8 BA 為 98.47%／96.07%，涵蓋全部目標。強制使用 X3 的 C6，CNO BA 為 90.11%、CNOS 為 88.41%，成功預測 37,164／37,325 顆。除了 query 的 ratio 缺失外，候選池內缺失的 ratio 也讓現有 exact reranking 依契約回報不可用。候選可用性、修正與新增錯誤以逐群組和逐類計數保存。

全域 R1 加權的自適應 A5 在 X0、X3、X6、X7 合計 32 次 outer 權重選擇中，只有 X3 的一個 CNOS fold 選了正 signal weight。X3／CNOS 的 group-average／worst-group 端到端 BA 為 96.28%／91.65%，成功 39,811／39,861。X0、X6、X7 在 CNOS 都是 96.86%／93.97%，全部目標可預測。CNO 的四個 A5 都是 98.34%，且全部選 zero signal weight。固定正權重的 X3／A3 在 CNOS 為 90.81%，X0／A3 為 83.29%；這組比較顯示替換後的訊號 block 尺度影響分類，但沒有在訓練受限的完整比較中帶來穩定的正權重或改善。

| Synthetic condition，vs matched baseline | median absolute Δ C/A（Å⁻²） | median absolute Δ relative width | Qualification |
|---|---:|---:|---:|
| M1 Map 0.5×／2× | 0／0 | 0／0 | 384／384，各條件 |
| U-neutral Map 0.5×／2× | 0／0 | 0／0 | 384／384，各條件 |
| E3 Width 0.8×／1.25× | 3.16×10⁻¹⁰／3.14×10⁻¹⁰ | 1.20×10⁻⁸／9.51×10⁻⁹ | 384／384，各條件 |
| U-neutral blur 0.45／0.75 Å | 0.001248／0.000750 | 0.005400／0.004008 | 384／384，各條件 |

基準 C/A 和 relative width 以已完成的實際 Joint 參數計算。尺度試驗的非零配對數值偏差保存於 CSV，表中的零是中位數。Width-scale 的真值範圍 0.44–1.0625 Å，既有 bounds 保留。這些控制符合縮放不變性，也顯示 additive blur 會改變同一 relative representation。
