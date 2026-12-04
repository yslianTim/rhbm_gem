# P0 基準與資料分割

2026-12-04 於 `develop`、`517cadc8744ba75f3dbf58a2ebea834e87c43a4d` 開始，working tree 乾淨。以本機 checkout 為準。Apple Silicon macOS 的既有 Release Ninja build 啟用 OpenMP、ROOT、UMAP、實驗功能、Python bindings 及測試。使用 `cmake --build build/release --parallel 4`，Ninja 判定已是最新。執行 `ctest --test-dir build/release -j4 --output-on-failure`，28/28 通過，26.36 秒。

## B0 契約與重跑結果

現行命令以 `--assume-cnos` 授權四類預測。使用完整有限非氫模型當作幾何上下文，在已儲存的 Output 內預測。F1 的兩欄是 2 Å 內距離總和及最近距離。Y5 的三欄是相對 Own Signal 積分量、相對 width 及 signed charge fraction，沿用 accepted Output/Buffer 中位數。模型含三個 reference states，以 Geometry top-51 搜尋後，用 Geometry 權重 1、Signal 權重 0.1 的 squared distance 重排 top-15，以 empirical prior 指數 0.5 修正投票。合法缺失 Signal 時用 full Geometry；無有效 Geometry 時回傳 unavailable。完整欄位及 C++／Python 契約見 [developer guide](../../developer/element-prediction.md) 和 [user guide](../../user/command/element_prediction.md)。

凍結 artifact 的 model version 為 `atom-classification-v1`，format v1，12,426 個參考點。類別 C/N/O/S 的數量分別為 7,094／1,987／3,297／48。artifact digest、三個 frozen scaler 与 priors、逐組預測 SHA-256、側車 metadata 與各階段耗時收錄於 [b0.json](b0.json)。現行 training CLI 另重建出 format v2 artifact，且四類 inventory 數量吻合。研究比較的 B0 固定使用內建 v1 bytes。

| Reconstruction | Output | Accuracy | Macro recall | Wall 秒 | Peak RSS GiB |
|---|---:|---:|---:|---:|---:|
| 8DQV | 6,795 | 98.93% | 98.68% | 6.56 | 1.88 |
| 9EVX | 6,602 | 98.91% | 98.70% | 4.15 | 2.63 |
| 6CVM | 9,240 | 98.64% | 97.73% | 5.23 | 2.10 |

三組均 100% integrated，三份 CSV 和前次 bundled 輸出逐位元相同。使用 `element_prediction --assume-cnos --evaluate-labels -j 4 -v 3 -d DATABASE -k KEY -o OUTPUT`。Wall 為外部程序測量，峰值為 macOS `wait4` 的 RSS。上述四類準確率的分母包含真實 S，跨政策比較採共同的 CNO/Other 問題。

## 分割與來源

[分割清單](../../../resources/tools/cno-open-set/split.tsv) 固定八個 reference reconstructions 和三組歷史基準的所有既存 Output chains。6Z9E 與 6Z9F 應使用 EMD-11121 和 EMD-11122。實際 SHA-256 分別與內建 provenance 及原始檔吻合。六個 human/mouse apoferritin reconstruction 群成員可能有接近的序列與形態；八組均屬 apoferritin family，包括同研究的 nested data subsets。統計推論應以 reconstruction 或家族為單位。 [EMD-11121](https://www.ebi.ac.uk/emdb/EMD-11121) [EMD-11122](https://www.ebi.ac.uk/emdb/EMD-11122)

7N8O 的新合格 PSII 快照提供 Integrated 校準，6V21 的既有 apoferritin 快照提供真實 Signal-unavailable 校準。6V21 與 reference 有同家族依賴；7N8O 和歷史 9EVX 同屬 PSII。政策開發預先只用歷史 8DQV（醛縮酶）與 6CVM（β-半乳糖苷酶），9EVX 保留作歷史回歸。這兩個開發資料與歷史 regression 有明示的用途重疊。完整同分布或跨家族的 exchangeability 未建立。最終保留 8TO5（phycobilisome）既存 Output chains A,B,M,N，凍結政策前只盤點 accession、解析度及 selection。 [7N8O](https://www.ebi.ac.uk/emdb/EMD-24239) [6V21](https://www.ebi.ac.uk/emdb/EMD-21024) [8TO5](https://www.ebi.ac.uk/emdb/EMD-41435)

[inventory.json](inventory.json) 保存快照 PDB/EMDB、解析度、Input hashes、run identity、各元素與 signal availability、width-bound 與 Joint 母群。Map processing 根據本機 unsharpened 檔案名稱及既有 provenance 聲明，快照 fingerprint 已與本機檔案比對。原始 map processing 歷史未獨立重建。5K12 的本機 map/model 配對在現行 Q-score 投影時出現取樣超出邊界，未納入。資料清單若和凍結 provenance 不符，以凍結 artifact 與可驗證的檔案為準。

## 重跑特徵與盤點

從 repo 根目錄執行。以下使用 Python 3.11 以上標準函式庫，以及已安裝的現行 C++20 專案依賴與 Ninja Release build。`previous` 指向含既有個別快照的目錄，`shared` 指向既有 `database_test.sqlite`，`new` 指向專用研究目錄。7N8O 以 `potential_analysis -a 7n8o.cif -m emd_24239_unsharpened.map --select-chain A,B -k 7n8o_unsharpened -d NEW/7n8o.sqlite -o NEW -j 4 -v 3` 建立。SQLite 輸入用唯讀 DataRepository 開啟。

```sh
tools=resources/tools/cno-open-set
out=output/cno-open-set-research
python3 "$tools/build_probe.py" build/release "$tools/snapshot.cpp" "$out/snapshot"
python3 "$tools/audit.py" "$out/snapshot" "$data" "$shared" "$previous" "$new" "$out/features" \
  reference regression integrated-calibration fallback-calibration
```
