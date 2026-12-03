# RHBM-GEM 正式分類整合整備度

P5L.9 完成架構盤點與 P7 規劃。固定 benchmark 的研究政策是 **B5（MT-M1-FB／Y5）**。研究整備度來自 22,637 個固定 CNOS targets 的重播與驗收。正式整合的入口條件是先界定非氫 Output scope、可攜式模型及 label-independent API。 [研究驗收](docs/developer/classification-jce-priority/fixed_jce_priority_acceptance_gate.json)

## 現有責任與可重用元件

| 責任 | 現有實作 | P7 接點 |
|---|---|---|
| 估計與資格判定 | `PotentialAnalysisCommand.cpp` 執行既有 estimator workflow、產製 Joint result 與 metadata。固定工具的 `CheckFixedJoint` 驗證資料 bytes、run、選鏈、Output 與 contributor scope | 從既有唯讀 snapshot 取得 qualified result。以一般 runtime identity contract 封裝驗證，保留所有估計階段及正規化 |
| 原子與幾何 | `GeometryStudy.hpp` 的 `CaptureGeometry`／`ComputeGeometry` 使用整個 deposited Model 的有限非氫座標建立樹，依選取的 Output identities 取值。`LocalGeometry.hpp` 從座標算鄰近點 | 共用 `FindLocalGeometry` 與完整非氫幾何邏輯。以 stable serial join 連接選定 Output |
| Joint features | `FixedUnsharpenedEvidence.inl` 呼叫 `DerivedSignalStudy.hpp`、`ApoferritinSignalStudy.hpp`、`BoundedJointResponseStudy.hpp`。固定研究 evidence 將每個 source 的資格、run-local statistics 與 feature rows 相互綁定 | 擷取最小共用 accepted-population 驗證、統計及 Y5 計算。保留原有 map normalization 與 response primitives |
| 十項局部特徵 | `LocalFittingFeatures.cpp` 提供現行十欄及 `EvaluateJointModelResponseFeatures`。`UmapEmbeddingCommand.cpp` 使用既有輸入與兩階段 embedding | 重用 response primitive。保留現行十欄、UMAP 標準化、分箱及輸出 |
| Fitted preprocessing | `FeatureScaler`、`FeatureTransformation` 可重用。`FreezeFixedBaseline` 保存 training-only transformation、MAD、packed metric、priors 和 identity ranges | 提供明確的 fitted-state loader、validator 與按 frozen 值轉換的呼叫方式 |
| Exact prediction | `KnnClassifier` 在 core 已可接受座標與帶標籤的 reference rows。`ConditionalKnnStudy.hpp` 有 `Rerank`。`KnnNeighborhoodStudy.hpp` 有 packed metric 與 training/query adapters | 從 study adapters 擷取最小必要 reranking 與 metric pieces。重用 core exact search、canonical ties 及 prior-adjusted vote |
| Fallback 與輸出 | `FixedUnsharpenedStudy.inl` 組合 MT-M1、`VoteFixedPolicy`、`FixedFallbackAllowed` 與同 k／α 的 full Geometry | 明確傳回可用性、integrity 或 scope 狀態。保留 integrated failure reason 和 B1 參考結果 |
| 儲存與命令 | `DataRepository::LoadModel` 支援 read-only schema v28，`GetAnalysisView().GetJointResult()` 讀取該 model key 的 run。命令由 `CommandCatalog.hpp` 註冊 | 顯式 pin model、run、Output scope 與 model artifact id，先導出帶 provenance 的結果 |

上述元件的路徑與現有呼叫方式見 [classifier core](src/core/classifier/)、[developer tools](resources/tools/developer/)、[命令表](src/core/command/detail/CommandCatalog.hpp) 與 [DataRepository](include/rhbm_gem/data/io/DataRepository.hpp)。

## B5 數值契約

- F1 依序為 2 Å 範圍內其他非氫原子的距離總和及最近非氫鄰居距離。使用已鎖定的幾何擷取與 stored-coordinate identity。
- Y5 依序為相對 integrated magnitude、相對 width、bounded signed integrated fraction。原 response integration 在 1 Å 的 Signal sphere 內取得 `G` 與 `Q`，`M = G + abs(Q)`，三欄為 `M / median(M)`、`τ / median(τ)`、`Q / M`。統計母群為合法 accepted Output 和 Buffer。Fixed Halo 提供既定 context。沿用現有區間、符號、精度、零分母與 underflow 處理。
- 在 Signal-qualified reference 上用該母群凍結的 F1 scaler 取 exact top 51，再以 integrated fitted state 對這 51 筆重排取 15。Relative integrated magnitude 使用 training-only asinh anchor，各欄再按 frozen S0 MAD 轉換。距離為各 active 欄縮放後的平方距離，Geometry weight 為 1、peeling 為 0、Signal 為 0.1。Packed metric 使用平方根權重縮放座標，沿用現有數值運算次序及 active 欄位。CNOS 五個 active columns 的 layout indices 為 0、1、4、5、6。
- 均勻 raw votes 依 empirical class priors 做 log-domain α=0.5 adjustment。距離同分按 PDB identity、serial，類別同分按 C、N、O、S。Adjusted scores 用於決策。自然 availability failure 使用已凍結的 B1 full Geometry，`k=15, α=0.5`，其前處理及 priors 各自載入。
- 目前 B5 的 full、qualified 與 integrated reference inventory 都有 12,426 CNOS rows。實作應把不同角色的 scaler、排序、標籤與 reference identity 驗證為不同 state slots，即使這份 artifact 的 identities 相同。 [v2 凍結](docs/developer/classification-jce-priority/fixed_unsharpened_frozen_policy_v2_manifest.json)

## Label independence 與 closed-set scope

`ClassificationDataset` 同時承載輸入特徵、`ClassificationSample::element` 與 research layouts。`FixedAtoms` 排除 H，`FixedUnsharpenedEvidence.inl` 過濾非 CNOS，`FixedTaskTargets`／`FixedClassTargets` 再以真實類別選擇 CNO 或 CNOS。`PredictFixedPolicies` 把 query truth 用於 `truth_candidate_available`，`WriteFixedPredictions` 匯出 truth。Training label、ground-truth filtering、oracle diagnostic、paired error 和 per-class metrics 應留在訓練與評估邊界。候選搜尋與 vote 只需 query features 和 frozen reference labels。

`CaptureGeometry` 會取得元素作非氫篩選，並攜帶 atom name、component／residue 與 structure provenance。F1 兩欄讀取座標與幾何量。Y5 透過 serial join、qualified Joint 角色及物理量建立。P7 必須指定既定非氫 masks 和 Output targets 如何傳入，保持完整幾何背景、atom order、width bounds 及 accepted contributor population。任意更寫原始元素可能改變 parser、氫排除、Joint fitting 或 qualification。Label invariance 應在保留既定 geometry、scope 和 Joint snapshot 的 adapter 邊界測試。另以整條資料準備路徑驗證 metadata 打碼後的結果。

正式模型是 **closed-set CNOS**，由 caller 明確指定可評估的非氫 targets。金屬、非 CNOS ligands 和未限定 target scope 無法從此性能推論。應決定 caller 是以明確的 target inventory 或經驗證的 scope marker 授權 inference。測試應覆蓋 query labels 缺失、打亂、非氫 placeholder、atom／residue names 變更，逐列核對 F1／Y5、eligibility、identity、neighborhood、votes、scores、branch 與 class。評估 adapter 事後以 identity join truth。 [固定 runner](resources/tools/developer/FixedUnsharpenedStudy.inl)

## Runtime API 與資料契約

建議先建立三個責任清楚的接口。型別及命名在 P7.0 核定。

1. **Evidence adapter／feature preparation** 讀取完整 deposited coordinates、選定 Output/非氫 scope、經驗證 Joint view，以 source/model/run/serial identities 產出排定的 F1/Y5 或自然 unavailable 狀態。查詢若使用已驗證 snapshot，可從 metadata 驗證 Map identity。執行分類時讀取 Map samples 的必要性取決於是否另外需要重做 JCE 或驗證新 Map bytes。
2. **Fitted model loader** 驗證 artifact integrity、feature/version/class compatibility、正確的 row shape、合法的 active columns、凍結數值及 canonical identity order，建立 immutable reference stores 和一組可重用的 exact search structures。
3. **Inference API** 對 scoped query rows 使用固定 preprocessing、search、rerank 和 vote。每列帶 atom identity、predicted element、prediction status、branch、Signal availability、integrated failure、raw vote proportions、adjusted scores、model id 和 Joint run id。讓 diagnostics 選擇性帶鄰居及距離，以供回歸與對帳。

合法自然 unavailable 包括 query Signal 缺失、候選缺失、Signal-qualified 候選不足與 qualified pool 缺訓練類別。若 full Geometry 可用，以上沿用 B1；query Geometry unavailable 時保留 unavailable。Unknown version、invalid model/scaler、非有限的非法數值、Model／Map／Joint identity mismatch 屬 integrity failure。非支援 class/scope 傳回清楚的 scope status。空 reference、零 active Signal dimensions 與 missing class 應依發生位置分類，先辨別 artifact malformed 與符合現有契約的自然 training availability。Zero-weight 合法 endpoint 應保留原語意。

## Portable fitted artifact 與 persistence

v2 研究凍結可核對 state 與逐原子重播。獨立 inference 還需要**各 state 的實際 transformed reference rows、row labels 及 canonical row-to-identity mapping**。便攜 artifact 應包含 feature/format/version、classes、scaler/transform、active/packed 欄、距離與 weighting、`k`、`kg`、`α`、class priors、qualified search 和 full fallback population、tie contract、training provenance、digest 和 compatibility 檢查。定義是否儲存已含 metric scale 的 coordinates 並維持相同的算術路徑。部署檔在使用者端重建搜尋結構，原始 TD-U8 Maps、training SQLite 及整個 benchmark inventory 屬研究輸入。

| 儲存方案 | 優點 | 議題 |
|---|---|---|
| Standalone versioned JSON | 易檢查、可用現有 Boost.JSON、可小規模試行 | 規範 exact binary64 到 decimal 或 hex 的 round-trip、欄序、canonical digest、載入成本 |
| 既有 SQLite 的獨立 sidecar | 易查詢、可按 reference role 分區、支援 transactions | 另訂 sidecar schema、索引、跨檔 model/run 身份與生命週期 |
| 專案自有小型 binary | 可預計大小、載入與 exact bits | 需定義 endianness、版本、alignment、驗證工具及長期遷移 |

初版可先評估 JSON 或簡單 sidecar 的可攜性，以 CSV 結果加 JSON provenance sidecar 做命令端輸出。研究規劃階段維持原 schema v28。是否將分類結果另存資料庫，留待有批次查詢或結果生命週期需求時決定。

## CLI 與依賴

| 路徑 | 應用與代價 |
|---|---|
| 獨立 downstream 命令 | 分類讀取既有 database/model/run 與 artifact，能獨立重跑及驗證。需新增 scope、版本與輸出契約 |
| `potential_analysis` optional downstream | 同一命令可串起 fitting 與 inference。會增加 estimator CLI 與 artifact、分類錯誤、重試策略的耦合 |
| Core API 先行 | 可先以 benchmark harness 查驗 label independence、數值、fallback 與 artifact，CLI 只扮演 adapter |

建議先完成 core API，再依同一接口評估獨立 downstream 命令。現行 `umap_embedding` 從資料庫載入 feature rows 並執行原兩階段流程。`src/CMakeLists.txt` 已把 exact KNN、scaler、response feature core 放在 `rhbm_gem`，UMAP 源碼依開關加入。新接口沿用既有 Eigen、OpenMP、Boost 和 SQLite 依賴邊界，在 Release UMAP／ROOT ON／ON 及 OFF／OFF 都應完成相同分類處理。測試套件需辨識研究工具所需的 Python 與 runtime library 的依賴界線。 [構建定義](src/CMakeLists.txt)

## 效能與研究限制

以 12,426 參考列保留 exact search。分別量測連檔載入、geometry、run-local statistics、feature preparation、candidate search、rerank、voting、fallback、serialization、peak memory 與 cold/warm cache。每個 artifact 重用 transformed training stores、搜尋結構和 per-worker workspace，避免配置全批次 pairwise 矩陣。依序量測 1、2、4 workers，在同 worker count 比對 JCE／UMAP artifacts，跨 workers 比對分類 scientific bytes。

B5 的 pooled Sulfur Recall 是 105／106，Precision 是 105／147（71.43%），有 42 個 false positives。9EVX 的 Signal reranking 相對 matched Geometry 有負向 BA。VD-U3 已暴露並用於選擇，固定驗收是已知 benchmark 的重現。部署端應明確標示這些適用範圍及 scores 的決策用途。 [逐元素與歸因](classification_jce_priority_report.md)

## P7 Roadmap

| 階段 | 預計檔案與責任 | 驗收 |
|---|---|---|
| P7.0 介面 | 在 `docs/developer/` 定義 scope、identity、status、artifact 與 version 契約 | 審定 Output、non-H 與 label-independent boundary |
| P7.1 Features | 可新增 `src/core/classifier/ClassificationFeatures.{hpp,cpp}`，共用 `LocalGeometry.hpp`、`LocalFittingFeatures.*` 及 canonical run-local/Y5 程式。研究工具調整為呼叫共用端 | 逐 target 的 F1/Y5、medians、角色、eligibility 與 identity exact parity |
| P7.2 Artifact | 可新增 `src/core/classifier/FittedClassificationModel.{hpp,cpp}`、開發者匯出器及 reader/validation fixtures，調整 `src/CMakeLists.txt` | 完整 reference matrix、row labels、scalers、priors、ordering 的 round-trip。Tamper/version/nonfinite 拒絕。僅帶 artifact 與合法 query inputs 可推論 |
| P7.3 推論 | 可新增 `src/core/classifier/ElementClassifier.{hpp,cpp}`，評估適用的 `include/rhbm_gem/` 公開介面，提升必要 reranking、packed metric、vote primitives | Labels missing/permuted/placeholders、identity 與 neighbor order invariance、canonical ties |
| P7.4 結果 | 在 inference result 定義 availability、integrity、unsupported scope、integrated 與 fallback handling | B1 same k/α parity、all-integrated/all-fallback、zero-weight、合法 missingness 與 integrity separation |
| P7.5 命令 | 規劃 `src/core/command/ElementClassificationCommand.cpp`，更新 `CommandCatalog.hpp` 及建構表，連接結果 exporter | Read-only snapshot、metadata/run 匹配、sidecar 重跑及可靠錯誤輸出 |
| P7.6 回歸 | 新增 `tests/core/classifier/` 與 `tests/core/command/` 對應測試、fixed benchmark adapter | 逐原子比對 features、完整及候選鄰居和距離、votes、scores、分支、預測、failures，按 frozen 整表重建 acceptance。完整 Release CTest、JCE acceptance/certification、schema v28、舊 CLI 和同 worker UMAP parity |
| P7.7 維護 | 讓 fixed runner 與 benchmark orchestration、grouped evaluation、controls、所有 physical/geometry 模擬、凍結／選擇 auditing 留在 `resources/tools/developer/` | 歷史 v1/v2/v3 與 fixed artifacts 持續可重播，共用 numeric kernels 只維護一份 |

待決定事項包括 scope 認證、portable representation 與 exact encoding、模型公用介面可見度、是否公開 diagnostic neighbors、CLI 命名與 model selection、結果儲存政策、ABI/version 支援範圍。P7.6 應以凍結證據的 canonical PDB/serial ordering 比對 scientific fields，排除執行時間、日誌、環境或 Git metadata；外部新場景仍需獨立定義驗證策略。
