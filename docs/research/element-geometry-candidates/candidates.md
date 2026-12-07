# 正式候選比較

| Geometry candidates | Worst-group Effective Accuracy | Mean Effective Accuracy | Pooled Effective Accuracy | Mean Closed-set BA | 絕對門檻 | 相對非劣化 |
|---:|---:|---:|---:|---:|---|---|
| 30 | 94.9245% | 96.9341% | 96.7068% | 98.3200% | 通過 | 通過 |
| 50 | 94.7723% | 96.8290% | 96.5958% | 98.2149% | 通過 | 通過 |
| 51 | 94.7506% | 96.7917% | 96.5603% | 98.1690% | 通過 | 基準 |
| 100 | 94.2724% | 96.4113% | 96.1697% | 97.6883% | 通過 | 未通過 |

100 的 Closed-set Accuracy 在 9EVX、6CVM 與 pooled 的降幅超過 0.25 pp。9EVX 與 6CVM 的 Closed-set BA 和 N Recall 也超過預定降幅，6CVM 的 OSCR 降幅為 0.005061。 [各組完整指標、混淆矩陣及失敗門檻](candidates.json)

三組的每個查詢都用 production Geometry search 獨立驗證 Top-120 的指定前綴。每個前綴各自以 production 距離與排序取 Integrated Top-15，再執行正式投票及決策函式。22,637 顆原子的兩組 nonconformity、診斷 compatibility、相容集合與 Unknown／Unavailable membership 對各候選逐位元核對。51 的 raw votes、scores、候選和最終決策另外核對正式 CLI CSV。研究時間與 peak RSS 反映共享運算。 [逐原子輸出指紋和量測](candidates.json)
