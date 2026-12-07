# Geometry candidate count 計畫與基準

以 `develop` 的 `a8d7d1f4f2acb77621c047f8271f777495d316ec` 為基準，開始時與 GitHub 遠端 HEAD 相符。正式模型為 `atom-cno-open-set-v2`，使用 51 個 Geometry candidates、15 個 Integrated voting neighbors、五項等權重特徵、frozen Robust MAD 與既有拒絕政策。 [預先凍結的政策](protocol.json) · [完整基準證據](baseline.json)

| Reconstruction | Targets | CNO 正確／CNO support | CLI CSV |
|---|---:|---:|---|
| 8DQV | 6,795 | 6,594／6,756 | SHA-256 相符 |
| 9EVX | 6,602 | 6,444／6,574 | SHA-256 相符 |
| 6CVM | 9,240 | 8,718／9,201 | SHA-256 相符 |
| Pooled | 22,637 | 21,756／22,531 | 原始計數及混淆矩陣相符 |

三組正式 CLI CSV、查詢特徵、模型與地圖指紋、Joint run UUID 及完整指標比率均與既有資料相符。9EVX 使用獨立認證的 A、B 鏈快照。共享 SQLite 中的同名紀錄涵蓋更多鏈，Joint run 為 `5536ebb3-daa0-4f08-8b90-8d2ceb822270`，共 20,750 顆。認證快照為 `49ecc73a-7b9b-439a-826e-b31bf40db85d`，以唯讀方式執行，SHA-256 與既有認證一致。8TO5 只保留於凍結後驗證。 [正式 v4 驗收](../../developer/element-prediction-acceptance.json)

## 程式碼關聯

- `ElementClassifier` 依固定常數搜尋 Geometry 候選，交由 `RerankKnnCandidates` 選出 Integrated Top-15。候選數只影響重排的輸入。 `OpenSetRejection` 使用完整 reference population。
- `FittedClassificationModel::ValidateIdentities` 同時驗證每一類至少 15 顆與總數足以供應候選。Trainer 與 loader 共用驗證。v4 serializer、loader 與 CLI sidecar 使用同一常數。
- `ClassificationFeatures` 與 `FeatureScaler` 提供共用特徵及數值契約。CLI、C++ 與 Python 走同一指令流程。現有 classifier、command、CLI 和 Python 測試涵蓋模型與輸出；自訂訓練的總數與單類門檻須隨正式採用重新檢查。
- 開發者文件記錄演算法、驗收契約與數值證據。使用者文件記錄推論、相容格式與訓練母群資格。
