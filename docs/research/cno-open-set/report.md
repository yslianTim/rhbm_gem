# RHBM-GEM CNO Open-set Element Prediction 交付報告

**正式遷移未通過驗收。** B4 在獨立 Integrated reconstruction 的 CNO 有效準確率為 97.63%，S Unknown recall 為 73.33%。在獨立且真實的 Geometry Fallback reconstruction，76/76 個 P 被判 Unknown，也有 1,032/1,960 個合法 CNO 被判 Unknown。現行正式模型仍為 B0 CNOS。研究政策、數值、測試與重現工具均已保存。

## A. Git Status

開發於 `develop`，初始 HEAD 為 `517cadc8744ba75f3dbf58a2ebea834e87c43a4d`。所有研究 commit 都在這個 checkout。分支及 worktree 清單維持起始狀態。交付版另附封存時的完整 HEAD 與 working tree 查核。

## B. Roadmap Completion

| Phase | Status | 證據 | Commit |
|---|---|---|---|
| P0 | PASS | [基準](baseline.md)、[B0 元資料與 digests](b0.json)、[資料 inventory](inventory.json) | `a2c9cc6e` |
| P1 | PASS | [12,378 筆 CNO references 與 B0/B1 比對](p1.md) | `4792046e` |
| P2 | PASS | [無因次化與 binary64 驗證](p2.md) | `692a12c0` |
| P3 | PASS | [等權重與全域 KNN 診斷](p3.md) | `caf1a509` |
| P4 | PASS | [完整類別近鄰與 m 研究](p4.md) | `6ca705a6` |
| P5 | PASS | [政策凍結](p5.md)、[開發格點](development.json)、[凍結 policy](policy.json) | `7d0d6361` |
| P6 | FAIL | [獨立驗證](p6.md)、[歷史回歸](regression-validation.json) | `d5794ffb` |
| P7 | NOT PROMOTED | B4 未達 P6 驗收，正式路徑繼續使用 B0 | — |
| P8 | PARTIAL | [研究與保留路徑的回歸驗證](p8.md) | 本次 P8 commit |

P0–P5 的 PASS 表示研究與該階段交付完成。P6 的 FAIL 表示凍結政策已實際測試，且未符合採用門檻。

## C. Dataset Inventory

| Role | PDB／EMDB | Resolution Å | Output chains | Signal／targets | Width-bound Output |
|---|---|---:|---|---:|---:|
| 歷史回歸／開發 | 6CVM／EMD-7770 | 1.9 | A,Y | 9,240／9,240 | 96 |
| fallback-calibration | 6V21／EMD-21024 | 1.75 | A,Y | 0／1,490 | 0 |
| reference | 6Z6U／EMD-11103 | 1.25 | A,YA | 1,557／1,557 | 2 |
| reference | 6Z9E／EMD-11121 | 1.55 | A,FB | 1,570／1,570 | 7 |
| reference | 6Z9F／EMD-11122 | 1.56 | A,EB | 1,590／1,590 | 5 |
| reference | 7A6A／EMD-11668 | 1.15 | A,EB | 1,612／1,612 | 4 |
| reference | 7A6B／EMD-11669 | 1.33 | A,EB | 1,580／1,580 | 3 |
| reference | 7KOD／EMD-22972 | 1.655 | A,Y | 1,482／1,482 | 17 |
| integrated-calibration | 7N8O／EMD-24239 | 1.93 | A,B | 6,559／6,559 | 138 |
| reference | 7VD8／EMD-31910 | 1.96 | A,PM | 1,516／1,516 | 24 |
| 歷史回歸／開發 | 8DQV／EMD-27661 | 1.52 | A,B,U,V | 6,795／6,795 | 26 |
| reference | 8RQB／EMD-19436 | 1.09 | A,CB | 1,519／1,519 | 5 |
| regression | 9EVX／EMD-50019 | 1.71 | A,B | 6,602／6,602 | 19 |
| test | 8TO5／EMD-41435 | 1.87 | A,B,M,N | 4,822／4,822 | 11 |
| test | 9GHE／EMD-51354 | 1.87 | A,CA | 0／2,036 | 0 |

各重建的原始 Model/Map SHA-256、Joint run identity、非氫元素個數、accepted Output/Buffer、Fixed Halo、width bounds 與資料排除原因收錄於 [Inventory](inventory.json) 和 [分割清單](../../../resources/tools/cno-open-set/split.tsv)。6Z9E／6Z9F 的正確 map 為 EMD-11121／EMD-11122。7N8O 與 9GHE 為本次重新建立的快照，8TO5 的既有目標 scope 完整保留。所有正式納入的 maps 低於 2.0 Å，使用本機已標示 unsharpened 且與快照 SHA-256 一致的檔案。Map 的原始處理歷史未另行驗證。

資料以 reconstruction 分割。八組 references 集中於 apoferritin，6V21 fallback calibration 也屬同一家族。7N8O 與歷史 9EVX 均為 PSII。續用歷史 8DQV／6CVM 作 development，額外保留 9EVX 作 regression；統整時明示兩種用途的交集。8TO5 和 9GHE 的 score 在政策凍結後生成，兩組屬不同生物分子環境。

## D. Controlled Policy Comparison

| 歷史三組合併 | B0 | B1 | B2 | B3 | B4 |
|---|---:|---:|---:|---:|---:|
| CNO 有效準確率 | 98.80% | 98.98% | 98.98% | 98.98% | 96.52% |
| CNO macro recall | 98.09% | 98.19% | 98.19% | 98.19% | 95.85% |
| Other recall | 105/106 | 0/106 | 0/106 | 0/106 | 93/106 |

B0 的 S 只在共同 CNO/Other 評估中映射成「Other decision」。B1 移除 48 個 S reference 並重新 fit，42 個 CNO sulfur false positives 隨之消失。B2 逐筆維持所有用於判定的數值。B3 提升 Signal 的平方距離貢獻，836 組 top-15 近鄰集合改變，這三組預測維持同一標籤。移除 Geometry gate 的五維全域對照準確率下降至 88.60%。

獨立測試的共同母群，B0 的 CNO 準確率是 90.62%，Other recall 15/91；B3 的 CNO 準確率是 90.72%；B4 的相應值是 80.02% 與 87/91。B4 提高合併 Other recall 的同時，S recall 在 8TO5 從 B0 映射的 15/15 降為 11/15。[歷史各政策](closed.json) [獨立閉集對照](final-closed.json) [獨立拒絕結果](final-validation.json)

## E. Open-set Rejection Research

每類以完整 reference state 計算前 m 個平方距離的均值。研究 m 為 1、3、5、10、15。Integrated 與 Geometry 各分支使用獨立的 C/N/O calibration samples。範圍包含 empirical inverse-CDF quantile、class-conditional conformal ranks，以及五個預先設定的 α。最大 vote、margin、全域距離、Geometry-only 與 Signal-only 都有對照。

在先滿足開發集 known 門檻再最大化 S recall 的規則下，凍結 conformal m=1、α=0.10。開發 CNO coverage 96.95%、有效準確率 95.98%、S recall 65/78（83.33%）。m 增加到 15 時，同 α 的 Integrated S recall 降至 48.72%。p-value 使用 ties-inclusive 排名。由於 reconstruction 內相依、來源稀少與結構域差異，分數的經驗校準不能提供 nominal coverage 保證。[各 m、分布與對照](p4.md) [方法及門檻](p5.md) [完整結果](development.json)

## F. Independent Validation

| Ground truth | C | N | O | Unknown | Ambiguous | Unavailable |
|---|---:|---:|---:|---:|---:|---:|
| C | 3,353 | 7 | 0 | 611 | 17 | 0 |
| N | 63 | 924 | 0 | 224 | 21 | 0 |
| O | 136 | 16 | 1,138 | 254 | 3 | 0 |
| Other | 4 | 0 | 0 | 87 | 0 | 0 |

| B4 指標 | 8TO5 Integrated | 9GHE Fallback | 合併 |
|---|---:|---:|---:|
| Known Coverage | 98.04% | 47.14% | 83.30% |
| Known Effective Accuracy | 97.63% | 36.84% | 80.02% |
| Known False Rejection Rate | 1.19% | 52.65% | 16.09% |
| Unknown Recall | 73.33% | 100.00% | 95.60% |
| Unknown Precision | 16.18% | 6.86% | 7.40% |
| Unknown False Acceptance Rate | 26.67% | 0.00% | 4.40% |
| Ambiguous Rate | 0.77% | 0.20% | 0.60% |
| Unavailable Rate | 0.00% | 0.00% | 0.00% |
| AUROC | 0.9903 | 0.9156 | 0.9580 |
| OSCR | 0.9809 | 0.6902 | 0.8937 |

S 的 CYS 5/5、MET 6/10 成功拒絕。P 的 76/76 來自同一真實 fallback reconstruction。8TO5 的 11 個 width-bound CNO 僅 1 個分類正確，interior 是 97.83%。其他元素的 support、逐類 OvR 指標、AUROC/OSCR 定義、以原子為單位的描述性區間與 reconstruction 相依的限制，詳見 [完整獨立驗證](p6.md)。

## G. Numerical Correctness

固定半徑除以 2 後，frozen median 和 MAD scale 同比例縮放。12,378 個 reference 與 22,637 個歷史 query 的 standardized 座標、距離、候選、排名、投票、scores 和預測逐位元一致。若將除以 2 移到 frozen decimal decoder 前，最大 standardized 偏差 5.55e-16，這三組預測仍一致。研究 probe 驗證了 equal-weight 距離、ties、m 不足、極端值下溢及溢出。1／2／4 workers 的 B3 與 B4 細節輸出 byte-identical，重排 held-out 真實標籤後的 B4 預測 CSV 也 byte-identical。[重現性](p8.md)

## H. Production Architecture

正式 CLI／C++／Python 仍用 `element_prediction --assume-cnos`、`ElementPredictionRequest` 及既有 `element_model_training`，沿用既存 artifact 契約。當前 bundled model 是 `atom-classification-v1`。現行 CSV、checksum JSON、logger、custom model 與只讀 SQLite 契約詳見 [developer guide](../../developer/element-prediction.md) 和 [user guide](../../user/command/element_prediction.md)。

研究 B4 的 CNO winner 由 B3 Geometry top-51、等權重 top-15 與 prior-adjusted vote 得出。每類全參考母群的 nonconformity 使用五維 Integrated 或二維 fallback。兩個 calibration 分布分開保存來源及 digest。`p > α` 的集合決定 Known、Unknown 或 Ambiguous，缺 Geometry 時為 Unavailable。研究 TSV、CSV 和 JSON 由 [獨立工具](../../../resources/tools/cno-open-set) 產生。P7 所列 production Open-set model version、CLI、API、CSV/JSON 與 logger 屬未推廣項目。

## I. Performance & Runtime

B0 三個回歸工作 wall 4.15–6.56 秒，peak RSS 1.88–2.63 GiB。模型讀取、索引、Geometry、Joint 統計、feature preparation、conditional search、重排、發布的逐組計時收錄於 [B0](b0.json)。B1–B3 陳列各候選及全域對照的 worker sums 和 wall。B4 probe 在五組合計 29,495 個 targets 上，以 4 workers 計算完整研究分數約 2.44 秒，RSS 峰值約 62.0 MiB。該量測讀取先前匯出的 features，含研究診斷與 TSV 發布。 [封閉政策研究](closed.json) [B4 經驗計時](final-validation.json) [重現與峰值](verification.json)

## J. Build & Test Results

Release 使用 Ninja、OpenMP、ROOT、UMAP 和 Python bindings，建構與 CTest 皆上限四 threads。P0 及後續乾淨的 Release build 與完整測試結果另列於 [P8 驗證](p8.md)。既有 CTest 覆蓋 CLI 與 Python requests、custom fit、SQLite、publication、Joint numerical tests 及 embedding。研究 verifier 額外驗證數學 boundaries、分支決策、凍結輸出、評估標籤及 read-only 原始資料。

## K. Cleanup

新增研究文件、結構化結果、分割、校準與 C++／Python 研究工具。版本控制只涵蓋重現工具與壓縮過的結構化研究證據。大型 map、SQLite、逐原子輸出及建構產物留在本機。JCE、shared feature extraction、embedding、正式模型和參數仍為起始版本。正式遷移未符合門檻，保留舊 CLI 及 artifact。未建立分支或 worktree，未更新 Notion，未使用 half-maps。

## L. Final Acceptance

| 驗收項目 | 狀態 | 數值 |
|---|---|---|
| B1/B2 固定資料預測 100% 一致 | PASS | 22,637/22,637 |
| CNO 閉集 Accuracy ≥95% | FAIL | 歷史 98.98%，獨立 90.72% |
| CNO 閉集 Balanced Accuracy ≥95% | FAIL | 歷史 98.19%，獨立 86.80% |
| Known Coverage ≥95% | FAIL | 獨立 83.30% |
| Known Effective Accuracy ≥95% | FAIL | 獨立 80.02% |
| 各 C/N/O Recall ≥90% | FAIL | 84.08%／75.00%／73.56% |
| S Unknown Recall ≥85% | FAIL | 獨立 11/15，73.33% |
| 整體非 CNO Unknown Recall ≥85% | PASS | 獨立 87/91，95.60%，支持僅 S/P |
| Unknown False Acceptance Rate ≤15% | PASS | 獨立合併 4.40%，Integrated 26.67% |
| Known False Rejection Rate ≤5% | FAIL | 獨立 16.09%，Fallback 52.65% |
| OpenMP 1／2／4 一致性 100% | PASS | 五組 B3/B4 完整輸出 |
| Ground-truth label leakage | PASS | 重排 8TO5 labels 後 CSV 逐位元一致 |
| 跨非 CNO 元素的泛化 | NOT VALIDATED | P 一組真實 fallback，Mg、Ca、Fe、Zn、Cl 尚無有效支持 |
| 正式 Open-set CLI 與 model contract | NOT VALIDATED | P7 未進入 |

1. CNO 在合格 Integrated 資料的表現穩定。整體獨立測試顯示跨到 9GHE Geometry Fallback 時，可靠性不足。
2. 移除 S 將歷史 CNO 準確率由 98.80% 增為 98.98%，增加 0.18 個百分點。
3. 無因次化以訓練和查詢共用的 frozen decode 順序維持數學及 binary64 一致。
4. 等權重確實提高 JCE features 的距離貢獻，本組最終標籤沒有改善。保留 Geometry gate 有直接的準確率證據。
5. S 能部分辨識，獨立 recall 73.33%，低於 85% 目標。
6. 只有 P 在單一真實 fallback reconstruction 的觀察，尚不足以建立其他非 CNO 元素的泛化。
7. 9GHE 上 B4 拒絕 52.65% 合法 CNO，超過門檻。
8. 真實 Geometry Fallback 的 CNO coverage 47.14%，不足以正式採用。
9. 整體 production deployment 驗收失敗。
10. 研究沿用專案的 C++20 特徵、frozen preprocessing 和 KNN primitives，驗證程式獨立於現行正式程式。再次考慮推廣時，應新增跨分子家族且具真實 fallback 的校準來源，以及具獨立 S、P 和金屬支持的最終 reconstructions。
