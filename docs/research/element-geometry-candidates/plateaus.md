# Geometry candidate count 性能平台

| 候選數量 | 預定區間 | 已測整數 | 最大 Effective Accuracy 中心偏移 | 最大 Closed-set BA 中心偏移 | 區間門檻 | 完整認證 |
|---:|---|---:|---:|---:|---|---|
| 30 | [24,36] | 13 | 0.1304 pp | 0.1815 pp | 全通過 | 是 |
| 50 | [40,60] | 21 | 0.1673 pp | 0.2289 pp | 全通過 | 是 |
| 100 | [80,120] | 41 | 0.1848 pp | 0.3029 pp | 全通過 | 是 |

16 個初始探測點全數通過。三個區間共 75 個不同整數，各自通過 11 項絕對門檻、中心偏移限制及逐原子不變性。100 的局部穩定區間成立，中心仍因相對基準退化而不具採用資格。各組中心偏移及 peak-to-peak 分別記錄。 [完整數值、邊界使用率、近鄰分位及失敗點](plateaus.json) · [實測性能曲線](performance-curves.svg)

相對 51，30 的 pooled Integrated Top-15 平均 Jaccard 為 0.4310，22,637 顆中有 64 顆最終決策改變。48 顆由錯轉對，15 顆由對轉錯。50 的 Jaccard 為 0.9632，10 顆決策改變。100 的 Jaccard 為 0.3589，109 顆決策改變，其中 43 顆由 Predicted 轉為 Ambiguous。三個中心均無新增 Other 誤接受。 [按重建、元素、residue 類型、width bound、magnitude 及邊界分層](candidates.json)
