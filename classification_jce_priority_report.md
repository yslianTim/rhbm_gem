# RHBM-GEM 固定資料域 JCE 優先政策收斂

**A-JCE — JCE-inclusive Classification Objective Achieved。** 以合法 JCE 政策優先並按逐來源精確分數排名，選出 **B5（MT-M1-FB／Y5）**。最低 CNOS BA 為 **97.73%**，最低 Accuracy 為 **98.64%**，皆出現在 6CVM。三個來源的 **22,637** 個 targets 都由 integrated branch 產生預測，Geometry fallback 為 **0**。研究使用已暴露的固定 benchmark 作政策選擇與重播。 [正式驗收](docs/developer/classification-jce-priority/fixed_jce_priority_acceptance_gate.json)

## A. Git 與執行環境

在既有 `develop` worktree `/Users/yslian/Project/em_map_analysis` 執行。起始 HEAD 與 GitHub 的 `develop` 都是 `3f2d49fa2b78588a79008fe3f13945c73f68e94f`。起始 working tree 乾淨。另一個現有 detached worktree 仍位於 `2833e712`。P5L.9 文件提交即為交付時的 HEAD，可用 `git log -1 --format=%H -- classification_production_integration_readiness.md` 取得。各階段提交見第 N 節。

Release 組態為 UMAP／ROOT ON／ON 與 OFF／OFF。使用既有 Apple toolchain、CMake、Eigen、OpenMP、Boost 1.92、SQLite 與 Python 標準函式庫。ON／ON 另使用已有 UMAP 與 ROOT。建構最多 4 jobs，CTest 序列排程，1／2／4 workers 測試各自依序執行。使用單層 OpenMP，並限制 Eigen、BLAS／Accelerate 及數值函式庫 thread pools。 [基線與 worktree 記錄](docs/developer/classification-jce-priority/jce_priority_baseline_replay.json)

## B. 歷史證據閉合

TD-U8 沿用 8RQB、7A6A、6Z6U、7A6B、6Z9E、6Z9F、7KOD、7VD8 的 apoferritin 重建。12,426 個 CNOS training atoms 含 C 7,094、N 1,987、O 3,297、S 48。VD-U3 沿用 8DQV A/B/U/V、9EVX A/B、6CVM A/Y，共 22,637 個 CNOS 及 22,531 個 CNO targets。十一個固定 Model／Map fingerprints、Joint IDs、選鏈及 feature hashes 都已核對。9EVX 使用 `25d26d8c-91d0-483b-a40f-f2317d5edec8`，6,602 Output、1 accepted Buffer、4,493 Fixed Halo，width-bound 為 lower 5／upper 14。其 median A、τ、M 分別為 `163.50871158995767`、`0.74598054522454549` Å、`75.860021651848811`。Joint re-extraction 沿用合格 SQLite snapshots，ledger 除兩個時間欄外一致。 [Run-local statistics](docs/developer/classification-fixed-unsharpened/fixed_unsharpened_run_local_statistics.csv)

| 證據 | SHA-256 |
|---|---|
| Dataset manifest | `cf3ebd6712a8fec121b9ecb1eacaa3d1f1f07759e36e09ab629c0f4f7393a529` |
| Target inventory | `a0639d777d23f18441c7dc29acb41f8e0aaf02216ad5d58c5f84886b3267512b` |
| Joint ledger | `0de99f17f415e969ad1e4057856451d19eae8c8be463c8099d28134d4c1b987f` |
| Baseline freeze | `7f65a4ea22730637ee2ff05d59ed7e551899c135a16ce92b19fb74e92a6f9c71` |
| Historical B0 freeze | `9533f805e7eb8173b03501acc8a8906b4379bc926d18122b2e0245f702c4b9f8` |
| Exact baseline predictions | `168dceb29abb62c60de65cb1952ef0fbc54445211851d2727be3b0aa6dac6c3a` |
| Grouped folds manifest | `cd33c491a4317fa378e4a471fa984ac9a541f16d88319c6227b813135a86252d` |
| Grouped fold predictions | `a820642076001b605a663b4aa9893fc08e644cdc34d66af54645b8274c9300f9` |

B0–B5 與四個 attribution controls 的 CNO/CNOS replay 及八重建／四 parent folds 的 predictions、fitted states 都逐位元重現。原 B0 final acceptance 也獨立重播。歷史 physical simulation reconciliation 仍為 11 conditions、176 realizations、176 qualified distinct Joint IDs、148 unique Map SHA-256。 [來源與雜湊](docs/developer/classification-jce-priority/jce_priority_baseline_manifest.json) · [重播](docs/developer/classification-jce-priority/jce_priority_baseline_replay.json)

## C. 選擇契約

歷史 `classification_fixed_final.py` 中，`frozen_state()` 直接檢查 B0 gate，並凍結 B0 的 F1 與 `k=3, α=0`。這條 v1 路徑及其結果可重播。歷史 baseline 預登記的 primary 是 B4。新路徑以 committed baseline closure 綁定十一個來源、fitted states、targets 及 predictions。

明確登錄 B0–B5 為候選，B4-G、B4-I、B5-G、B5-I 為對照。先逐來源用 confusion counts 重建 full-target BA、Accuracy 與 coverage。Unavailable 為未正確，仍在分母。每個政策需有三個來源的完整合法資料，BA 與 Accuracy 各達精確的 `17/20`。資格判定核對 policy representation、有效 Signal 權重為正、active columns、qualified Joint 證據及實際 Signal-only 或 Integrated prediction。至少一個來源實際使用 Signal 才算 JCE-inclusive。

合格 JCE 政策優先。排名依序最大化最低來源 BA、等權來源平均 BA、最低來源 Accuracy、pooled full-target coverage。再以 exact KNN tier 1、同複雜度的 integrated fallback tier 2 及固定 registry 順序裁決完全平手。缺少必要證據或 integrity failure 會阻止 selection。若僅 Geometry 政策達標，仍可選為 fixed-domain 基準，JCE 目標記為 Not Achieved。沒有合格政策時不產生已驗收 freeze。 [選擇器](resources/tools/developer/classification_fixed_selection.py) · [精確選擇紀錄](docs/developer/classification-jce-priority/fixed_jce_priority_selection.json)

## D. 候選資格

| 政策 | 類型 | BA gate | Accuracy gate | Integrity | 實際 JCE | Selectable | 結果 |
|---|---|---|---|---|---|---|---|
| B0 | Simple Geometry | Pass | Pass | Passed | 0 | Yes | Qualified Geometry-only |
| B1 | Matched Geometry | Pass | Pass | Passed | 0 | Yes | Qualified Geometry-only |
| B2 | Signal-only Y2 | Fail | Fail | Passed | 22,637 | Yes | Performance Failed |
| B3 | Signal-only Y5 | Fail | Fail | Passed | 22,637 | Yes | Performance Failed |
| B4 | F1＋Y2 with fallback | Pass | Pass | Passed | 22,637 | Yes | Qualified JCE-inclusive |
| B5 | F1＋Y5 with fallback | Pass | Pass | Passed | 22,637 | Yes | Qualified JCE-inclusive |
| B4-G／B5-G | Matched qualified Geometry | Pass | Pass | Passed | 0 | No | Attribution controls |
| B4-I／B5-I | Integrated-only | Pass | Pass | Passed | 各 22,637 | No | Attribution controls |

真實 benchmark 的證據完整。獨立 fixtures 驗證了 Evidence Incomplete、Integrity Failed、all-fallback、零權重、零 Signal dimensions、standalone 合法通過及 control exclusion。 [逐來源分支與 Signal 欄位](docs/developer/classification-jce-priority/jce_priority_signal_participation.csv)

## E. 精確排名

合格集合為 B0、B1、B4、B5。合格 JCE 集合為 B4、B5。B4／B5 的最低 BA 分別是 `1089677/1123200` 和 `31831897/32572800`，首個 ranking metric 即分出勝負。

| 政策 | Worst BA | Mean BA | Worst Accuracy | 最終 coverage | JCE-inclusive | Rank |
|---|---:|---:|---:|---:|---|---:|
| B0 | 90.31% | 93.26% | 98.21% | 100% | No | — |
| B1 | 91.71% | 94.65% | 98.37% | 100% | No | — |
| B2 | 38.06% | 47.32% | 57.15% | 100% | Yes | — |
| B3 | 47.20% | 53.09% | 61.72% | 100% | Yes | — |
| B4 | 97.02% | 97.92% | 98.58% | 100% | Yes | 2 |
| B5 | 97.73% | 98.37% | 98.64% | 100% | Yes | 1 |

B4 為次選，B0／B1 因 JCE 優先原則留作 Geometry 基準，B2／B3 低於性能門檻。顯示百分比為閱讀用途。 [完整 exact 排名](docs/developer/classification-jce-priority/fixed_jce_priority_ranking.csv)

## F. 凍結

P5L.8-C 建立 `5e5aae6065fac5bd3115dac1f1c63502d1d23c6a`，先於新 acceptance。v2 manifest SHA-256 為 `c0e6df48cd4fb8a54ea051911afde379dbf633b84a719b39755447de35b4909b`。它綁定已提交的選擇證據、Dataset／Joint ledger、合格 F1/Y5 feature JSONL、run-local statistics、canonical target inventory 與 exact prediction bytes。CNO/CNOS 各保存 integrated F1＋Y5、qualified Geometry search、B1 full Geometry fallback 的 transformations、MAD、active indices、packed metric scales、training identity ranges 與 empirical class priors。

兩個 CNOS Geometry states 與 integrated state 都用相同 12,426 個 identities。CNOS priors 以 C、N、O、S 排序，等於 `[7094, 1987, 3297, 48] / 12426`。B5 使用 `k=15`、`kg=51`、`α=0.5`、Signal weight 0.1、peeling weight 0、MT-M1 與 B1 same-k same-alpha availability fallback。歷史 B0 final v1 與原始 baseline predictions 可用舊 CLI 核對。重播 v2 需要已凍結的 research inputs。Portable KNN 所需的 transformed reference rows 與 labels 仍是 P7 工作。 [完整 v2 manifest](docs/developer/classification-jce-priority/fixed_unsharpened_frozen_policy_v2_manifest.json)

## G. 固定三來源驗收

| 政策 | 8DQV BA | 9EVX BA | 6CVM BA | Worst BA | Worst Accuracy | Gate |
|---|---:|---:|---:|---:|---:|---|
| B0 | 91.45% | 98.02% | 90.31% | 90.31% | 98.21% | Pass |
| B1 | 93.03% | 99.19% | 91.71% | 91.71% | 98.37% | Pass |
| B2 | 50.83% | 53.06% | 38.06% | 38.06% | 57.15% | Fail |
| B3 | 55.04% | 57.04% | 47.20% | 47.20% | 61.72% | Fail |
| B4 | 98.04% | 98.70% | 97.02% | 97.02% | 98.58% | Pass |
| B5 | 98.68% | 98.70% | 97.73% | 97.73% | 98.64% | Pass |

| B5 Source | CNOS Targets | BA | Accuracy | Macro F1 | Integrated | Fallback | Final |
|---|---:|---:|---:|---:|---:|---:|---:|
| 8DQV | 6,795 | 98.68% | 98.93% | 96.21% | 100% | 0% | 100% |
| 9EVX | 6,602 | 98.70% | 98.91% | 94.37% | 100% | 0% | 100% |
| 6CVM | 9,240 | 97.73% | 98.64% | 93.57% | 100% | 0% | 100% |

B5 最低 BA 為 `31831897/32572800`，最低 Accuracy 為 `217/220`。Integrity failures 為零。 [逐來源與 coverage](docs/developer/classification-jce-priority/fixed_jce_priority_source_results.csv) · [分支對帳](docs/developer/classification-jce-priority/fixed_jce_priority_coverage.csv)

## H. 逐元素結果

| B5 元素 | Support | Recall | Precision | F1 | FP | FN |
|---|---:|---:|---:|---:|---:|---:|
| C | 13,653 | 99.40% | 98.68% | 99.04% | 182 | 82 |
| N | 3,648 | 94.96% | 98.86% | 96.87% | 40 | 184 |
| O | 5,230 | 99.92% | 99.87% | 99.89% | 7 | 4 |
| S | 106 | 99.06% | 71.43% | 83.00% | 42 | 1 |

B5 的 S recall 為 105／106，precision 為 105／147。8DQV、9EVX、6CVM 的 S precision 分別是 79.59%、68.29%、66.67%。B4 的 pooled S recall／precision／F1 為 97.17%／71.53%／82.40%。B0 只找回 80 個 S，但 80 個皆正確，S F1 為 86.02%。B1 找回 85 個、S precision 為 82.52%。B5 的 N recall 為 94.96%，低於 B0 的 96.46% 及 B1 的 97.29%，B4 為 94.79%。 [逐來源 C／N／O／S support、Recall、Precision、F1、FP、FN](docs/developer/classification-jce-priority/fixed_jce_priority_element_results.csv) · [完整混淆矩陣](docs/developer/classification-jce-priority/fixed_jce_priority_confusion_matrices.csv)

## I. 實際 Signal 歸因

| Source | Matched Geometry BA | Integrated BA | Hybrid BA | Actual Signal Gain | Training Pool Effect | Fallback Effect |
|---|---:|---:|---:|---:|---:|---:|
| 8DQV | 93.03% | 98.68% | 98.68% | +5.65 pp | 0 | 0 |
| 9EVX | 99.19% | 98.70% | 98.70% | −0.49 pp | 0 | 0 |
| 6CVM | 91.71% | 97.73% | 97.73% | +6.01 pp | 0 | 0 |

兩個 matched attribution controls 都在同 target IDs、同 training population、同 k／α、同 Geometry scaler 及 priors 上比較。支持 Signal 的 paired targets 等於固定完整母群，故 matched common-target BA 差等於 full-target BA 差。8DQV 與 6CVM 分別淨修正 S 10 與 10 個，S recall 是主要 BA 增益來源。9EVX 的 S 已全數正確，reranking 新增 C errors 18、N errors 19，只修正 2 個 N。8DQV／6CVM 也分別引入 31／40 個 N errors。B4 在三來源的 paired gain 為 +5.01、−0.50、+5.30 pp。 [歸因總表](docs/developer/classification-jce-priority/fixed_jce_priority_signal_attribution.csv) · [逐元素配對](docs/developer/classification-jce-priority/fixed_jce_priority_matched_signal_gain.csv)

## J. Internal grouped validation

| 政策 | 八重建 LORO Mean BA | 八重建 LORO Worst BA | 四 parent Mean BA |
|---|---:|---:|---:|
| B0 | 95.84% | 92.79% | 97.42% |
| B1 | 97.42% | 93.14% | 97.79% |
| B4 | 97.22% | 93.77% | 96.93% |
| B5 | 96.84% | 93.90% | 96.12% |

B5 的八重建最低值略高，B4 的兩個平均值較高。八組重建屬同一 biological family，四個 parent groups 為 sensitivity grouping。既有 homologous-site provenance 保留。政策選擇以已事先定義的 VD-U3 JCE priority 和 worst-source BA 為準。 [分組比較](docs/developer/classification-fixed-unsharpened/apoferritin_grouping_comparison.csv) · [分折 manifest](docs/developer/classification-fixed-unsharpened/apoferritin_reconstruction_fold_manifest.json)

## K. 回歸與完整性

| 驗證 | 結果 |
|---|---|
| Release UMAP／ROOT ON／ON | Build passed。CTest 24／24，51.59 s |
| Release UMAP／ROOT OFF／OFF | Build passed。CTest 23／23，35.47 s |
| Python | Certification 8／8，developer suite 23／23 |
| 1／2／4 worker 固定研究 | 逐原子預測、鄰居順序、raw votes、adjusted scores、分支、fitted states、fold manifest、精確排名及 v2 驗收相同 |
| 完整候選順序 | 可選 audit 匯出 90,336 組 top-51 Geometry 候選，各 worker counts 逐位元相同。前 15 筆重建 matched votes，並核對 truth-candidate oracle 與 reranked neighbor membership |
| 完整性拒絕 | 12 個 baseline freeze 與 17 個 v2 語意篡改案例被拒，錯誤的 Joint run 也被拒 |
| Geometry fallback | CM0、all-training、all-query 各比對 24,240 prediction rows，涵蓋同 k／α Geometry 取代、integrated 與 zero-weight endpoints。非法 provenance 由既有 fixtures 驗證為 integrity failure |
| 歷史分類 | B0 v1、frozen V1／V2／V3、V4／V5 clean、controlled missingness、Matched-fit 與保存的 physical classification 逐位元重播 |
| Mixed cohort | 重新產生並核對 131／131 pinned artifacts，逐位元一致 |
| 既有兩階段 UMAP | 1、2、4 workers 各自與其同 worker count 的歷史 CSV、metadata 完全一致 |

Developer runner 在兩種 Release 組態均建構成功。候選 sidecar 補齊 B4-G／B5-G 在原 JSONL 中省略的 Geometry 候選順序。比對排除新執行的 elapsed timing。逐原子分類數值與歷史 frozen evidence 一致。 [回歸證據與工件雜湊](docs/developer/classification-jce-priority/jce_priority_regression_results.json) · [實驗 metadata](docs/developer/classification-jce-priority/jce_priority_experiment_metadata.json)

## L. Production Integration Readiness

Exact KNN、Geometry、response evaluation、scaler 與 transformation 已有可重用實作。F1/Y5 的合格輸入、run-local 統計與 stable ID join 需從 developer 策略擷取共用責任。Frozen artifact loader、label-independent inference、explicit result status、命令行及 persistence 仍需在 P7 定義及實作。建議先建立 core API，再評估獨立 downstream 命令與 sidecar。 [P5L.9 架構盤點與 P7 路線](classification_production_integration_readiness.md)

## M. 科學結論

1. 原 final freeze 明確寫死 B0。
2. 新路徑以可驗證的 registry、Qualification、JCE participation 及 exact ranking 運作。
3. B0／B1／B4／B5 重現合格狀態。
4. B2／B3 繼續低於兩項性能 gate。
5. 合格 JCE-inclusive 集合是 B4／B5。
6. B5 排第一，B4 為次選。
7. 選擇取自逐原子 confusion counts 重建的 exact rational ranking。
8. B5 在三組資料都達 85% BA 與 Accuracy。
9. B5 實際使用合格 Joint runs 的 Y5，三欄皆 active。
10. Integrated coverage 為 22,637／22,637。
11. Geometry fallback coverage 為 0／22,637。
12. 8DQV 與 6CVM 的 matched BA 分別改善 5.65、6.01 pp。
13. 9EVX 有 −0.49 pp 的 matched Signal Gain。
14. S recall 改善伴隨相比 B0／B1 的 precision 下降。
15. B4／B5 內部分組平均 BA 的順序與固定外部 benchmark 的順序不同。
16. 固定目標已達成。新 classifier 或特徵研究已無需列為正式整合的前置工作。
17. 研究資格已具備。P7.0 仍需核定 runtime scope、artifact 和接口。
18. API 需負責 provenance、feature eligibility、凍結轉換、搜尋、rerank、vote、fallback/status 和結果導出。
19. 現行 target filtering 和 oracle diagnostics 讀取 ground truth。正式 inference 要移除這兩項依賴並明定 non-H scope。
20. Portable model 需加入各 reference pool 的 transformed features、training labels、identity row mapping，以及精確格式、相容性及完整性驗證。

## N. Roadmap 驗收

| Phase | Implementation | Numerical Tests | Integration Tests | Scientific Validation | Commit |
|---|---|---|---|---|---|
| P5L.8-A | Passed | Passed | Passed | Passed | `c85e83f301782873efcbfbe4bfc85b235a8cb86c` |
| P5L.8-B | Passed | Passed | Passed | Passed | `e5aaecf72caae23c450b3382b5373d24f85a83f1` |
| P5L.8-C | Passed | Passed | Passed | Passed | `5e5aae6065fac5bd3115dac1f1c63502d1d23c6a` |
| P5L.8-D | Passed | Passed | Passed | Passed | `fea52c4030c0368f793ac99cef99d0c2776f0eda` |
| P5L.9 | Passed，架構盤點與規劃 | Deferred 至 P7 | Deferred 至 P7 | 已引用 P5L.8-D | 本報告的提交 |
