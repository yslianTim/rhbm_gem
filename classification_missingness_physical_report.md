# RHBM-GEM 缺失容忍、Geometry fallback 與物理訊號研究

兩個已知 source-level 缺失條件都使原 strict GS-D2 失去所有 integrated predictions。MT-M1／M2 恢復仍具合法訊號的 queries，Geometry fallback 再將兩個條件的總 coverage 恢復到 100%。在 TD0 的 CNOS／Y5 比較中，MT-M1-FB 相對完整 G1 的增益分別為 +1.75 與 +0.13 個百分點。物理模擬的 fitted Y2／Y5 已能分辨所有中性元素資料，包含本次兩個跨 blur 的轉移。TD1 維持 Deferred，Signed Radial Profiles 維持 Not Run。

## A. Git 與環境

起始 `develop` 與 GitHub 遠端皆為 `04bde373d20e91a6f41770004583e0dfe70e2670`，起始工作區乾淨。使用現有 `/Users/yslian/Project/em_map_analysis`。另一個既有 worktree 仍為 `2833e712d276fd5946e9b469ff849167da9f96f9`。最終 HEAD 為收錄本報告的提交，完整值保存在本機 experiment metadata。使用 CMake、Ninja、Apple clang、Eigen、Boost.JSON、SQLite、libomp 與既有 ROOT／UMAP。各工作依序執行，個別研究 runner 至多四個 workers。OpenMP 巢狀平行、Eigen 與 BLAS／Accelerate 受控。無 Notion 寫入、遠端推送或新增分支。 [起始清單與 SHA-256](docs/developer/classification-missingness-physical/research_baseline_manifest.json) [最終 Git 與工件資訊](local/classification-missingness-physical/classification_experiment_metadata.json)

## B. Baseline 與成對證據

TD0 八組為 8RQB、7A6A、6Z6U、7A6B、6Z9E、6Z9F、7KOD、7VD8。總計 CNOS 12,426，CNO 12,378，元素數 C 7,094、N 1,987、O 3,297、S 48。四個代表來源 6Z6U、8RQB、7KOD、7VD8 共 6,074 個 CNOS targets。V-Known 保留 13 個歷史來源、三個 V3 與三個 V4。歷史 MF1 551／576 通過，而且 parent-3 124／144 低於原 90% 門檻。MF2 576／576，原門檻沿用。重新計算 manifests、預測與物理證據 SHA-256。七個開發條件的 strict 預測與前處理、V4 五組 clean／stress 預測皆和前次工件逐位元一致。新 runner 的 MT-M0 亦逐筆重現 509,040 列 Y2／Y5 歷史預測與 failure status。 [基準清單](docs/developer/classification-missingness-physical/research_baseline_manifest.json) [重播資料](local/classification-missingness-physical/baseline-regression)

完整母群保留 unavailable targets。同條件共同合格要求該對照的兩支政策都有結果。跨條件補償在 clean 與 stress 同時符合此條件的 atom identities 上重新計算兩個 gains。下表按 CNOS／Y5／GS-D2 列出歷史共同母群減法與新配對結果。新版本保留兩欄，既有摘要檔保留。

| σ Å、seed | 對照 | 跨條件配對 targets | 歷史補償 | 配對補償 |
|---|---|---:|---:|---:|
| 0.025、20261201 | G1／strict | 6,074 | +1.26 pp | +1.26 pp |
| 0.050、20261203 | G1／strict | 0 | −86.00 pp | Unavailable |
| 0.050、20261203 | G2／common-training | 4,517 | +1.20 pp | +1.20 pp |
| 0.100、20261201 | G1／strict | 0 | −74.21 pp | Unavailable |
| 0.100、20261201 | G2／common-training | 4,558 | −0.54 pp | −0.54 pp |

覆蓋率有獨立欄位區分 target 數加權、parent 平均及外部 family 平均。0.05 Å、seed 20261203 的共同訓練 Y5 便有 74.37% pooled coverage、75.00% group-average coverage。四代表來源的 clean reliability 沿用 raw 與 prior-adjusted vote margin 分箱，以同母群核對每箱的 BA 歸因。完整八組歷史 clean 仍保留作不同母群的參考。 [成對補償與 clean reliability](local/classification-missingness-physical/paired-evidence)

擾動 provenance 用 Model／Map 指紋、sigma、seed、source index、選鏈、資料庫 Joint run identity 與 replay record 核對。八種產生端拒絕情況通過測試，其中缺少同條件 Model 的 fixture 保留來源並標為 unavailable。實際把 V4 9T0K 的 Joint ID 改成錯誤值時，runner 在寫出預測前拒絕。 [擾動 provenance 證據](local/classification-missingness-physical/paired-evidence/changed-joint.log)

另以 V4 7MBX 測試明確不存在合法擾動 replay 的分支。經指紋驗證的原始 Model 提供 2,304 個 CNOS target identities，該 stress 條件的 Geometry 和 integrated predictions 全部保留 unavailable。把凍結 priors 改值的獨立測試也在讀取外部 dataset 前拒絕。 [外部 guard 結果](local/classification-missingness-physical/paired-evidence/geometry_replay_guard_results.json)

## C. Missingness-tolerant 政策

固定 k=15、kg=51、α=0.5、peeling weight=0、Own Signal weight=0.1。MT-M0 保留歷史 strict 排序，完整 Geometry top-51 中任一候選欠缺該訊號即 unavailable。MT-M1 使用訊號合格池內擬合 Geometry，再在同一池搜尋及 rerank。MT-M2 使用完整 Geometry fit 評估合格列的精確 top-51，reranking 的 Geometry 部分引用同一完整 fit，Signal 部分沿用合格池 fit。MT-M1／M2 的 priors 均用合格訓練池 empirical support。G-M1 使用同訓練 identities 及 Geometry fit，G-M2 使用 MT-M2 的同候選 identities 與完整 Geometry metric。缺少訓練類別或合格列少於 51 即回報 unavailable。Exact ties 先按 canonical atom row 決距離順序，再按 canonical class 決投票。 [政策及遮罩定義](docs/developer/classification-missingness-physical/missingness_policy_manifest.json)

相同 metric 下，先直接搜尋 eligible top-kg 與從完整排序中過濾，候選 identities 在獨立 reference fixture 一致。實際 MT-M1／M2 可能因 Geometry 前處理擬合母群而不同，差異在 GS-D2 缺失條件很小。依 TD0 選擇較簡單的 MT-M1-FB，Y2 為主要訊號、Y5 為次要訊號，固定保留 M2 對照。未啟動 MT-Partial、CM5 或外部調參。

## D. 受控缺失

下表為 CNOS／Y5。隨機遮罩數值平均三個固定 seeds。Parent 遮罩不包含已 hold out 的 APF-G1，因此該列與其他列的評估母群不同。完整 CNO／CNOS、Y2／Y5、各 seed、各 parent、same-population BA 與參考對照保存在逐條件摘要。

| 遮罩 | Strict BA | Strict pooled coverage | MT-M1 BA | MT-M1 pooled coverage | MT-M2 BA |
|---|---:|---:|---:|---:|---:|
| CM0 無缺失 | 97.52% | 100.00% | 97.52% | 100.00% | 97.52% |
| CM1 training 1% | 65.29% | 66.11% | 97.50% | 100.00% | 97.50% |
| CM1 training 5% | 5.37% | 6.31% | 97.46% | 100.00% | 97.46% |
| CM1 training 10% | 0.21% | 0.34% | 97.40% | 100.00% | 97.40% |
| CM1 training 25% | 0.00% | 0.00% | 97.34% | 100.00% | 97.33% |
| CM2 APF-G1 parent | 11.06% | 12.04% | 98.47% | 100.00% | 98.47% |
| CM3 query 25% | 72.55% | 74.55% | 72.55% | 74.55% | 72.55% |
| CM4 training／query 各 25% | 0.00% | 0.00% | 72.41% | 74.55% | 72.40% |

CM0 三組 integrated labels 與 raw votes 逐筆一致。CM1 的 25% 遮罩即使保留 75% training 訊號也使 strict 無法預測。CM3 各政策留下同一批 query-level 缺口。 [所有受控與真實條件](local/classification-missingness-physical/missingness/summaries)

## E. 真實 Geometry stress

下表列出優先 CNOS／Y5 結果。BA 為四個 parents 等權，coverage 為 pooled integrated coverage。

| Design | σ Å | Seed | G1 BA | Strict BA | MT-M1 BA | MT-M2 BA | MT-M1／M2 coverage |
|---|---:|---:|---:|---:|---:|---:|---:|
| GS-D2 | 0.050 | 20261203 | 84.37% | 0.00% | 66.56% | 66.61% | 74.37% |
| GS-D2 | 0.100 | 20261201 | 72.92% | 0.00% | 55.86% | 55.86% | 75.04% |

MT-M1 在 0.05 Å 的共同子集相對 G-M1 為 +0.78 pp，在 0.10 Å 為 −0.63 pp。0.05 Å 的 1,557 個 6Z6U queries 與 0.10 Å 的 1,516 個 7VD8 queries 仍沒有合法整合訊號。報表保留其 Qualification 與 Geometry。 [真實缺失與對照](local/classification-missingness-physical/missingness/summaries/missingness_condition_results.csv)

## F. Geometry locality 與類別支援

在上述兩個 GS-D2 條件中，當訓練 pool 遺失整個來源時，CNOS／Y5 的 C queries 最後入選 Geometry rank 中位數約為 75.5–77。其距離比中位數約 1.26–1.29，極端個案接近兩倍。缺失來源為 held-out 時，這些 folds 的 rank 為 51、距離比 1。這些結果顯示 eligible continuation 有可量測的 locality 代價。保留完整各元素與來源的候選組成、原始候選空缺、各類 priors、N／S recall 與 precision。現有真實 stress 沒有大量落在 15–50 個合格 training 候選的情況。 [候選 locality 與逐元素支援](local/classification-missingness-physical/missingness/summaries)

在 CM1 training 25%、seed 20261201，G1／G-M1／MT-M1 的 S precision 分別為 70.58%、58.08%、59.18%。在兩個優先真實失敗條件中，MT-M1 的 predicted-only N／S precision 都高於 G1，但受 query coverage 差異影響。加上 fallback 後，各群平均 N／S precision 在 0.05 Å 為 62.99%／62.77%，在 0.10 Å 為 53.74%／30.17%。遮罩同時改變了合格訓練來源、scaler、候選與先驗，這些實驗無法單獨把 precision 變化歸因於 priors。

## G. Explicit Geometry fallback

Fallback 使用同一個完整 G1 預測，允許既定的訊號 availability reasons。Integrity error 會留在結果中或在輸入驗證處拒絕。逐 atom 輸出包含 Geometry、integrated、final、branch、failure、votes、調整後得分及 k。

| CNOS／Y5 GS-D2 | G1 BA | Strict BA | MT-M1 BA | MT-M1-FB BA | vs G1 | Integrated／fallback／final |
|---|---:|---:|---:|---:|---:|---:|
| 0.050 Å、seed 20261203 | 84.37% | 0.00% | 66.56% | 86.12% | +1.75 pp | 74.37%／25.63%／100% |
| 0.100 Å、seed 20261201 | 72.92% | 0.00% | 55.86% | 73.05% | +0.13 pp | 75.04%／24.96%／100% |

全 query signal、全 training signal 缺失的兩個端點逐筆重現 G1。零權重端點透過單元測試重現 Geometry-only，CM0 逐筆重現原 integrated verdict。開發比較中所有 fallback 的 class decision 和 G1 逐筆一致。 [Fallback 摘要與 branches](local/classification-missingness-physical/geometry-fallback)

## H. 正誤與 coverage 歸因

每個 transition 使用完整 parent 的類別 support 與 supported-class 數。可用性恢復保留 missing-to-wrong 和 missing-to-correct 的不同貢獻。所有群組中，三種對照的逐元素 transition 項重加總後與 BA 差在 1e-12 內一致。對完整 G1 而言，geometry-fallback branch 的逐原子 correctness 差為零，hybrid 的淨變化來自 integrated branch。100% coverage 可同時伴隨持平、改善或變差的 BA。 [逐類別 transition 與 BA 歸因](local/classification-missingness-physical/geometry-fallback/fallback_ba_attribution.csv)

| 0.050 Å、20261203、GS-D2、CNOS／Y5 | Atom count | BA 貢獻 |
|---|---:|---:|
| Strict missing → hybrid correct | 5,310 | +86.12 pp |
| Strict missing → hybrid wrong | 764 | 0.00 pp |
| G1 wrong → hybrid correct | 180 | +3.49 pp |
| G1 correct → hybrid wrong | 106 | −1.73 pp |
| G1 correct → hybrid correct | 5,130 | 0.00 pp |
| G1 wrong → hybrid wrong | 658 | 0.00 pp |

## I. Training-domain diversity

`Expanded training experiment deferred — user authorization required`。TD0 為唯一真實訓練域。先前候選 6CVM、8F7K、5K12 的角色維持原本稽核用途。沒有 source-role transition。若將來獲准，預定比較 TD0、按元素訓練數匹配的 TD1 與 TD1-full，並保留 experimental parent／family 隔離。 [授權紀錄](docs/developer/classification-missingness-physical/training_domain_authorization.json)

## J. 物理來源稽核

沿用既有 U-neutral 採用的 `ElectricPotential` 中性五 Gaussian 模型。U-core-tail 的經驗混合模型留在前次研究。C、N、O、S 係數逐項符合 IUCr 表 4.3.2.3 的 neutral elastic electron scattering factors，原表以 s 到 6 Å⁻¹ 表示。以 q 表示 cycles／Å、s=q/2。各 Gaussian 逆轉換的實空間 variance 為 b/(8π²)，卷積 Gaussian blur σ 後加上 σ²。程式沿用 47.87764193 的 potential 常數。在上述傅立葉 convention 下，以 Å 表示 scattering amplitude，將常數視為 h²/(2πmₑe) 的 V·Å² 換算，實空間輸出量綱為 V。正規化的 Maps 逐 run 保存除數。C 核以 reciprocal-space 徑向積分獨立核對三個 blur、四個半徑。係數沿用專案已有資料，溯源至出版原表。使用中性、孤立原子的近似、相同 radial cutoff 2.5 Å 與 isotropic blur。模擬的 1.50 Å 欄位是固定 JCE 分析設定，與模擬 blur 及沉積 FSC 分開。 [Peng 等人的參數來源](https://doi.org/10.1107/S0108767395014371) [IUCr 原始係數表](https://it.iucr.org/Cb/ch4o3v0001/ch4o3.html)

## K. 物理模擬設計

PR0–PR6 使用 12 個條件、每條件四個獨立 parents、每 parent 四個標籤排列及每 Map 24 個 targets。每個 parent 的位置、grid、旋轉與支援在同條件配對。JCE 只讀全 C 的 blinded Model。真實元素由 sidecar 在估計後恢復。Map 先 float64 生成、再用 CCP4 float32 寫入，PR4 以同一 parent noise stream 加入全格點 RMS 的 5%。PR5 測試靠近的 1.8 Å，PR6 控制全 Map 倍率及正規化。Oracle peeling 在 estimated peeling 的可用 original-grid rows 上扣除真實鄰近貢獻，保存 Map 噪音和量化誤差。PR7 ionic state 維持 Not Run。 [固定模擬規格](docs/developer/classification-missingness-physical/physical_simulation_manifest.json)

## L. 物理差異保留

192／192 Maps 通過 JCE qualification。每個條件 576／576 pairs 有雙側 accepted fit 和 interior width。PR0 每 parent 四種標籤的 Map SHA-256 相同，true contrast 為零。下表比例為 norm ratios 的中位數。配對參數差另以各條件 median absolute A／τ／C 作描述性尺度，分元素輸出保存 within-class spread、class means、width statuses 與零 amplitude 統計。

| Condition | Fitted／true | Residual／true | 可比較 pairs |
|---|---:|---:|---:|
| PR0 | Unavailable | Unavailable | 576，true contrast 為零 |
| PR1，0.60 Å blur | 1.000 | 0.022 | 576 |
| PR2，0.45 Å blur | 1.002 | 0.061 | 576 |
| PR2，0.75 Å blur | 1.000 | 0.007 | 576 |
| PR3 coarse、PR4 noise、PR5 close | 約 1.000 | 約 0.022 | 各 576 |

Fitted response 追蹤這些 neutral contrasts，仍有小而可量測的殘差。表示分類效能需由獨立 parent 的預測衡量，norm ratios 與分類並無直接換算關係。 [反應距離、參數差與分布](local/classification-missingness-physical/physical-signal/summaries)

在 leave-one-parent-out、reference-floor 的 Y5 表示上，PR0 的同類與異類最近鄰 squared distance 中位數同為 6.77×10⁻⁷。PR1 的同類為 8.35×10⁻⁷、異類為 1.47。這些 standardized distances 依各 fold 的 training scaler 計算，輸出按條件、表示、scaler 及真實類別保存。 [Standardized feature separation](local/classification-missingness-physical/physical-signal/results-final/physical_standardized_separation.csv)

## M. 物理分類

以下為 reference-floor sensitivity、15-NN 與 leave-one-parent-out。各欄 coverage 為 100%。Oracle variants、S0、grid、noise、mixing、倍率及反方向轉移均存入分類原始與摘要表。

| Train → test | Y0 | Y2 | Y5 | YC | Y6 | Y7 |
|---|---:|---:|---:|---:|---:|---:|
| PR0 → PR0 | 25% | 25% | 25% | 25% | 25% | 25% |
| PR1 → PR1 | 100% | 100% | 100% | 100% | 100% | 100% |
| PR1 → blur 0.45 Å | 50% | 100% | 100% | 50% | 50% | 100% |
| PR1 → blur 0.75 Å | 50% | 100% | 100% | 50% | 50% | 100% |
| PR1 → coarse grid | 100% | 100% | 100% | 99.48% | 99.74% | 100% |
| PR1 → 5% noise | 100% | 100% | 100% | 100% | 100% | 100% |
| PR1 → normalized scale 0.5 | 25% | 100% | 100% | 100% | 100% | 100% |

相對於 YC，Y7 在這兩個跨 blur 例子回到 100%，與 Y5 相同。用 Oracle 代替 estimated peeling 也呈現同樣方向。Y2 和 Y5 的飽和限制了本實驗對額外 residual discrimination 的分辨能力。 [全條件分類、Oracle 與 reference-floor 比較](local/classification-missingness-physical/physical-signal/summaries/physical_cross_condition_results.csv)

## N. Signed Radial Profiles

Not Run。事前條件要求 fitted 表示保留不足，以及超過既有 Y6／Y7 且經 reference floors 檢驗的殘餘可辨識資訊。現有中性 fixture 沒有達到啟動條件。 [啟動決策](docs/developer/classification-missingness-physical/signed_profile_activation_decision.json)

## O. 政策凍結

`e4077ca4` 在讀取 V5 outcomes 前保存政策及來源清單。實際 Geometry 和 signal fit、active columns、canonical training serial ranges、source／Joint identities 與 priors 已保存。Frozen policy SHA-256 為 `ceb15585357ec19720a02b2108733e6197abcd953aec0098444c6e9131a7613a`。主政策 MT-M1-FB／Y2，次政策 MT-M1-FB／Y5。完整 G1、strict、MT-M1／M2 及其 matched Geometry、有明確 fallback 的對照都保留。Inference 在載入評估資料以前驗證訓練狀態。 [實際前處理、來源與主要對照](docs/developer/classification-missingness-physical/missingness_tolerant_frozen_policy_manifest.json)

## P. V-Known 與 V4 重播

已執行 historical、V3 與 V4 clean，以及 V4 的 0.025／0.05 Å GS-D1／D2。V4 的新 runner 和原 frozen runner 逐筆核對 Geometry、strict signal 和完整 targets。7MBX 的 2,304 個 CNOS queries 每個條件都由合法同條件 G1 fallback。9T0K 與 8PRW 的 Y2／Y5 integrated class decisions 與歷史結果一致。V4 pooled integrated coverage 87.68%，family-average integrated coverage 66.67%，完整 hybrid 皆為 100%。 [V-Known 與 V4 新重播](local/classification-missingness-physical/external-validation/known)

V4 在 0.05 Å GS-D1、CNOS／Y5，實測完整 family-average BA 由 74.20% 升至 77.09%，差 +2.90 pp。7MBX fallback 和 G1 逐筆相同，兩個有訊號 families 的 target 和 class support 保留，實測與先前 77.10% 的四捨五入推算相差約 0.01 pp。相同 σ 的 GS-D2，Y5 則由 86.64% 到 86.28%，相差 −0.36 pp。這些是既有家族的 retrospective replay。 [V4 cohort 統計](local/classification-missingness-physical/external-validation/known/v4/summaries/frozen_cohort_results.csv)

## Q. V5 獨立確認

三個家族均完成 clean 與 0.025／0.05 Å 的 GS-D1／GS-D2。以沉積 FSC 0.143 global resolution 核對 Model／Map pair，選鏈 A，保留全 deposited contributor Model scope。鎖定清單在執行前核對家族、採集來源、Map 與 Model 的獨立性。兩個不可用 Joint 來源保留在完整分母與 Geometry 路徑。 [來源、指紋與採集清單](docs/developer/classification-missingness-physical/v5_independent_protein_validation_manifest.json)

| PDB | Family | FSC Å | CNOS targets | S targets | Signal qualification |
|---|---|---:|---:|---:|---|
| 7EFC | Streptavidin | 1.70 | 896 | 0 | Unavailable，not-run |
| 8YT4 | Lumazine synthase | 1.42 | 1,165 | 3 | Unavailable |
| 7O6Q | Plant borneol dehydrogenase | 1.88 | 1,813 | 10 | Passed |

每組條件共 3,874 個 CNOS targets，CNO 是 3,861。所有條件 pooled integrated／fallback／final coverage 為 46.80%／53.20%／100%，family-average 則是 33.33%／66.67%／100%。下表為主要 MT-M1-FB／Y2 的 CNOS 結果。S recall 只平均有 S targets 的 families，precision 依實際 assigned 元素。完整 Y5、CNO、strict、tolerant、共同合格與同政策對照保存在逐 family 和 cohort 工件。 [V5 family 與 coverage 結果](local/classification-missingness-physical/external-validation/v5/summaries)

| 設計 | G1 BA | Hybrid BA | 最差 family BA | N recall | N precision | S recall | S precision | Final coverage |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Clean | 93.06% | 95.51% | 90.65% | 93.11% | 90.68% | 95.00% | 78.12% | 100% |
| GS-D1 0.025 Å | 79.02% | 80.59% | 74.74% | 63.07% | 63.66% | 83.33% | 64.58% | 100% |
| GS-D1 0.050 Å | 70.20% | 72.02% | 64.94% | 53.39% | 45.62% | 78.33% | 59.80% | 100% |
| GS-D2 0.025 Å | 90.75% | 89.66% | 86.69% | 82.93% | 74.65% | 95.00% | 60.00% | 100% |
| GS-D2 0.050 Å | 84.61% | 83.85% | 79.85% | 73.16% | 60.39% | 90.00% | 33.33% | 100% |

MT-M0 與 MT-M1 使用相同完整凍結訓練池，因此這些外部比較的候選缺失政策效果為零。不同分支對完整母群的影響如下。共同合格 signal gain 只有 7O6Q 可計算。其 clean-reference Signal Gain 為 +9.49 pp，因此兩個 GS-D1 的跨條件 paired compensation 為 −4.78／−4.03 pp。兩個 GS-D2 則為 −12.75／−11.77 pp。C6 訓練域及 C7 新觀測政策維持未啟動。 [V5 配對補償及逐原子歸因](local/classification-missingness-physical/external-validation/v5/summaries/frozen_paired_compensation.csv)

| 比較 | Clean | GS-D1 0.025 Å | GS-D1 0.050 Å | GS-D2 0.025 Å | GS-D2 0.050 Å |
|---|---:|---:|---:|---:|---:|
| Y2 integrated 對 G-M1，共同合格 | +7.37 pp | +4.71 pp | +5.46 pp | −3.26 pp | −2.28 pp |
| Y2 hybrid 對 G1，三家族完整 | +2.46 pp | +1.57 pp | +1.82 pp | −1.09 pp | −0.76 pp |
| Y5 hybrid 對 G1，三家族完整 | +3.36 pp | +1.66 pp | +1.84 pp | −0.06 pp | −0.56 pp |

CNO／Y2 的完整 family-average gains 依上表順序為 −0.02、−0.09、+0.25、−0.34、−1.05 pp。CNOS 的正向增益對 class set 敏感。7EFC 沒有 S targets，整個 V5 的 S support 也只有 13，應和完整元素表一起解讀。

同一 V5 clean CNOS 母群的歷史 V-F1、standalone V-Y2、standalone V-Y5 完整 family-average BA 分別為 93.13%、11.54%、12.18%。V-F1 有 3,874 個預測，兩個 standalone 各有 1,813 個。 [Clean standalone 對照](local/classification-missingness-physical/external-validation/v5/clean/standalone-controls/external_source_results.csv)

V5 完成三家族端到端 replay 並確認 fallback 的 coverage 效果。分類辨識的跨家族確認為 **Partial**。只有一個家族具有合法訊號，且其 GS-D1 與 GS-D2 方向不同。 [7EFC 沉積](https://www.ebi.ac.uk/emdb/EMD-31083) [8YT4 沉積](https://www.ebi.ac.uk/emdb/EMD-39478) [7O6Q 沉積](https://www.ebi.ac.uk/emdb/EMD-12740)

## R. Performance 與回歸

### Release 與 Python

UMAP／ROOT ON／ON 的 Release CTest 24／24 通過，耗時 52.97 s。OFF／OFF 的 CTest 23／23 通過，耗時 34.46 s。CTest suites 依序執行，保留單項測試可要求的實際 workers。Python qualification certification 8／8，study、paired evidence 與 fallback 測試 10／10。 [Release 與 Python 記錄](local/classification-missingness-physical/baseline-regression)

### Mixed cohort 與既有 frozen replay

131／131 個 mixed-cohort 工件全部重算，對原歷史參考逐位元相同。v1／v2／v3 各四份 frozen CSV 重播逐位元一致，V4 的五組原始預測及 Matched-fit 的 truth、fitted params、physical pairs、分類預測、metrics 與 preprocessing 亦通過逐位元比對。新增程式位於 developer research tools 及測試。原十項 features、SQLite v28、JCE、既有 classifiers 和兩階段 UMAP 的回歸均通過。 [Mixed-cohort 工件比對](local/classification-missingness-physical/baseline-regression/mixed-parity.csv) [原始與新增回歸](local/classification-missingness-physical/baseline-regression)

### Workers 與時間

1／2／4 workers 依序執行。代表性 0.05 Å、seed 20261203 missingness 預測及擬合狀態逐位元一致。物理資料的 truth、估計、response pairs、oracle peeling、分類與 scaler 也逐位元一致。六份 ON／OFF 組態的 release 和測試日誌保留。兩階段 UMAP 對 1／2／4 workers 的 12 份數值工件都與歷史同 worker 數版本逐位元一致。

使用四個 workers 時，各真實 development stress 流程約 25–33 s，controlled matrix 約 64 s，整批子程序的峰值 RSS 約 3.07 GB。物理 fixture 的 Map 生成 1.25 s、JCE 36.36 s、基礎 load 3.64 s，另保存各研究 runner 的 preprocessing、搜尋與 locality、reranking 及投票時間。候選搜尋與 locality diagnostics 共用計時，這些數字無法提供各政策獨立的 wall-time 或 RSS 比較。V5 每個 run 的 wall time、RSS 和 qualification status 保存在其 ledger。 [分類時間與資源](local/classification-missingness-physical/missingness) [物理 Map 與 JCE 時間](local/classification-missingness-physical/physical-signal/fit-j4/signal_simulation_manifest.json)

## S. 科學結論

| 問題 | 研究結論 |
|---|---|
| 1. Strict 是否放大缺失 | 是。10% 獨立 training 遮罩使 CNOS／Y5 的平均 pooled coverage 降到 0.34%。兩個真實 GS-D2 failure 的 strict coverage 為零。 |
| 2. MT-M1 是否恢復合法預測 | 是。兩個重點條件各保留 4,517 與 4,558 個 integrated predictions，其餘 queries 仍按原 qualification 處理。 |
| 3. MT-M2 有額外價值嗎 | 它保留完整 Geometry metric，適合當 locality 對照。真實缺失比較的 BA 差異很小，沒有顯示穩定的額外效益。 |
| 4. 相同 metric 的候選是否等價 | 是。以完整 canonical 排序過濾的獨立 reference 和直接 eligible top-kg 搜尋取得相同 identities。 |
| 5. Preprocessing 母群會造成差異嗎 | 會。0.05 Å、seed 20261203、CNOS／Y5 GS-D2 的 M1／M2 BA 差為 0.05 pp。 |
| 6. 局部性是否改變 | 源級 training 缺失時，典型最遠 eligible neighbour 由 rank 51 擴展到約 76，距離比約 1.3。少數 queries 接近兩倍距離。 |
| 7. 類別 priors 與 minority precision | 部分受控條件的 S precision 下降。合格訓練池、priors、scalers 與鄰域一起改變，因此尚無單獨先驗的因果估計。 |
| 8. 0.05 Å、seed 20261203 | CNOS／Y5 hybrid 達 86.12% BA、100% coverage，完整 G1 為 84.37%。 |
| 9. 0.10 Å GS-D2 | 同政策恢復 75.04% integrated coverage 和 100% hybrid coverage。相對 G1 的 BA 增益為 0.13 pp。 |
| 10. Fallback 是否保存基準 | 有合法 Geometry 的 fallback 逐筆重現 G1。所有 availability 端點也符合原 Geometry 或原 integrated 結果。 |
| 11. Coverage 或 discrimination | 與 strict 相比，主要改善來自新增有效預測。與完整 G1 相比，BA 改變全由 integrated branch 的轉移構成。 |
| 12. Hybrid 是否勝過完整 G1 | 輕度 stress 多數比較有正向增益。Clean CNOS 的 Y2／Y5 仍分別低約 0.18／0.19 pp。 |
| 13. 真實 missingness 是否 source-clustered | 兩個既知 stress failures 分別涵蓋一個完整來源。兩次觀察支持源級缺失的實務重要性。 |
| 14. TD1 是否仍值得研究 | 值得以事前匹配 class support 和 acquisition family 的設計進行。這能檢驗目前狹窄訓練域的轉移限制，仍需另外授權。 |
| 15. 物理殘餘是否提供可辨識資訊 | 模擬有非零殘餘差，但本次獨立 parent 實驗的 fitted Y2／Y5 已到上限，無法證實額外 residual discrimination。 |
| 16. Fitted 表示保留多少 | 在這個中性原子模型下，fitted norm 接近 true contrast，Y2／Y5 的同條件與主要跨條件 BA 多為 100%。 |
| 17. Y7 的額外價值 | Y7 在兩個 cross-blur 對比優於 YC，Y5 同樣為 100%。 |
| 18. Signed profiles | 核准門檻未達，維持 Not Run。 |
| 19. V5 獨立確認 | 三家族皆完成端到端重播。跨家族 signal discrimination 為 Partial，僅一個家族具備合法訊號，其 GS-D1 與 GS-D2 的效果方向不同。 |
| 20. 後續研究與 production | 現有結果支持保留研究用 hybrid 與擴充獨立訊號驗證。P4、P5F-C、P6 及 production 採用缺乏充分的跨家族證據。 |

## T. Roadmap 驗收

| Phase | Implementation | Numerical tests | Integration tests | Scientific validation | Commit |
|---|---|---|---|---|---|
| P5K.0 | Passed | Passed | Passed | Passed，歷史重播與修正後的母群 | `9413cf1c` |
| P5K.1 | Passed | Passed | Passed | Passed，受控遮罩及七個真實條件 | `8b0cc319` |
| P5K.2 | Passed | Passed | Passed | Passed，端點與逐原子 BA 歸因 | `8caff29c` |
| P5J.2-B | Deferred | Not Run | Not Run | Deferred，需另行授權 | 授權紀錄隨 `fa4b3af1` |
| P5K.3-A | Passed | Passed | Passed | Passed，中性電子散射實驗。PR7 ionic Not Run | `fa4b3af1` |
| P5K.3-B | Not Run | Not Run | Not Run | Not Run，未符合啟動條件 | 決策隨 `fa4b3af1` |
| P5G.4-A | Passed | Passed | Passed | Passed，訓練狀態及來源鎖定 | `e4077ca4` |
| P5G.4-B | Passed | Passed | Passed | Partial，三家族端到端完成，僅一家族 signal-qualified | 包含本報告的提交 |

## U. 下一階段建議

採用一個簡單的 missingness-tolerant 研究主政策 MT-M1-FB。MT-M2 留作完整 Geometry metric 的對照。保留明確的 G1 fallback 及原逐原子歸因，以辨識增加 coverage 能否轉化為比完整 Geometry 更好的 BA。Y2／Y5 保留為主要 fitted signal representations。若取得授權，可優先進行事先固定 family 與元素數的 TD1 擴充比較。

本次 neutral fixtures 支持保留現有觀測與 fitted 表示。未來若有可信的化學態或真實資料證據顯示 fitted 表示不足，再進行 physically grounded residual profiles 研究。現有結果未支持修改 JCE physical model。P4 Logistic Regression、Conditional Signal Likelihood、Calibration／OOD 與 production integration 留待獨立、多家族、包含少數類別的重複證據。
