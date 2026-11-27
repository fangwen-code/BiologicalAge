<p align="center">
  <img src="https://img.shields.io/badge/status-production--inspired-blue" alt="Status">
  <img src="https://img.shields.io/badge/python-3.12%2B-blue" alt="Python">
  <img src="https://img.shields.io/badge/license-MIT-green" alt="License">
  <img src="https://img.shields.io/badge/tests-100%2B-passing-brightgreen" alt="Tests">
  <img src="https://img.shields.io/badge/eval-9%2F9-passing-brightgreen" alt="Eval">
</p>

<h1 align="center">🧬 Epigenetic Age — 生物学年龄预测 Agent</h1>

<p align="center">
  <strong>基于 DNA 甲基化数据的生物学年龄预测 + 智能分析 Agent</strong><br>
  从分子层面评估衰老速率，提供个性化干预建议
</p>

---

## 📋 目录

- [项目简介](#项目简介)
- [项目定位与边界](#项目定位与边界)
- [核心能力](#核心能力)
- [系统架构](#系统架构)
- [快速开始](#快速开始)
- [API 文档](#api-文档)
- [测试与评估](#测试与评估)
- [技术栈](#技术栈)
- [面试亮点](#面试亮点)
- [后续规划](#后续规划)

---

## 项目简介

**Epigenetic Age** 是一个端到端的生物学年龄预测系统，利用 DNA 甲基化数据（表观遗传时钟）评估个体的生物学年龄，并通过 Agent 系统生成个性化分析报告。

> 表观遗传时钟（Epigenetic Clock）是目前研究较广泛、证据相对充分的生物学年龄标志物之一。它基于基因组中特定 CpG 位点的甲基化水平，通过机器学习模型预测得出。生物学年龄与实际年龄的差值（Age Acceleration）常被用于衡量衰老速率。

### 为什么是生物学年龄？

| 概念 | 说明 |
|------|------|
| **实际年龄** | 出生年份决定，不可改变 |
| **生物学年龄** | 由分子层面的衰老程度决定，**可被生活方式干预** |
| **年龄加速** | 生物学年龄 − 实际年龄。正值表示衰老快于同龄人 |

---

## 项目定位与边界

本项目是**科研/健康科普 Demo**，用于验证“甲基化数据 → 工程链路 → LLM 解读”的端到端流程，**不是医疗器械，也不用于临床诊断**。

- 当前验证的是：输入校验、人工确认填充、Demo 可复现、grounding、LLM 成本/延迟和错误降级；
- 当前没有真实用户研究数据；
- 风险分层阈值（<0、0–5、>5 年）是产品展示规则，不是临床阈值；
- 生产化前需要：同意与审计、数据保留/删除、医学审稿。

### 目标用户与成功指标

- **目标用户**：已有甲基化检测矩阵的科研人员/健康管理机构，需要快速得到年龄加速与风险分层；
- **工作流**：上传矩阵 → 校验/确认 → 预测 → 解读 → 追问；
- **工程成功指标**：无效输入拦截、报告 grounding 通过率、单次报告延迟/Token、Demo 零准备；
- **非目标**：临床诊断、个体化治疗决策。

### 工具编排

- `app/tools.py` 提供 `ToolSpec` + `ToolRegistry`：预测、知识检索、风险检索、问卷读取统一 Pydantic 契约；
- 每个工具声明超时、幂等、副作用，统一错误类型，调用进 Trace；
- 当前是确定性快路径（DAG），不依赖 FC；工具变多或需要多步规划时，可在 Agent 路径上复用同一 Registry；
- 结构化事实槽位（`SessionFacts`）记录最近分析的样本、预测年龄、风险、问卷摘要，关键数字不经过 LLM 摘要。

### Agent 设计取舍

- 采用确定性模式路由 + 工具步骤（预测/检索/报告），LLM 只负责解读与追问；
- 不做全量 Function Calling：单工具固定域下，多轮工具决策增加延迟/成本，且审计困难；
- 当工具数量增加、需要分支/人工确认/持久化状态时，再引入 LangGraph 或原生 FC；
- 这样保留确定性事实源和可回溯 Trace，适合科研/健康场景。

---

## 核心技术能力

### 🧪 甲基化年龄预测
- **ElasticNet 回归模型** — 基于预训练 CpG 位点集合的 Beta 值（模型特征集不随仓库/接口公开）
- **年龄加速计算** — 生物学年龄与实足年龄的差值
- **三级风险分层** — 低风险 / 中风险 / 高风险，每级附带临床建议

### 🤖 AI Agent 智能分析
- **双模式调度** — 有数据时预测分析，无数据时知识问答
- **LLM 报告生成** — 基于 DeepSeek / OpenAI 兼容 API 生成个性化报告
- **分层记忆系统** — 短期记忆（最近 5 轮）+ 长时压缩记忆
- **知识库检索** — 26 条衰老科学知识条目（存于外部 `knowledge_base.json`，增删条目不改代码），覆盖机制 / 干预 / 风险因素
- **问卷个性化建议** — 用户上传生活方式问卷（`/questionnaire`），报告按个人情况并入对应知识条目，同一个年龄差、不同建议
- **工具执行追踪** — 每一步工具调用可审计、可回溯

### 📊 工程质量保障
- **100+ 个单元测试** — 覆盖文件解析、输入校验、确认填充、Demo 隔离、Tool Registry、结构化事实槽位、知识检索、记忆系统、类型化异常、grounding 校验、LLM 重试/用量、指标后端
- **9 个 Eval 场景** — 覆盖正常流程 / 边界 / 异常恢复 / 记忆边界
- **用户反馈闭环** — 👍👎 评分机制 + 满意度统计
- **延迟监控** — 每次请求耗时追踪 + 聚合指标

---

## 系统架构

```
┌─────────────────────────────────────────────────────────┐
│                    用户界面 (Web)                       │
│  ┌─────────────┐  ┌─────────────┐  ┌─────────────┐    │
│  │  经典预测    │  │  Agent 对话  │  │  历史记录   │    │
│  └──────┬──────┘  └──────┬──────┘  └─────────────┘    │
└─────────┼─────────────────┼────────────────────────────┘
          │                 │
          ▼                 ▼
┌─────────────────────────────────────────────────────────┐
│                  FastAPI 服务层                         │
│  ┌──────────┐  ┌──────────┐  ┌──────────┐  ┌────────┐ │
│  │ /predict │  │  /chat   │  │/feedback│  │/metrics│ │
│  └────┬─────┘  └────┬─────┘  └──────────┘  └────────┘ │
└───────┼──────────────┼──────────────────────────────────┘
        │              │
        ▼              ▼
┌─────────────────────────────────────────────────────────┐
│                  Agent Orchestrator                     │
│  ┌─────────────────────────────────────────────────┐   │
│  │  AgentContext → 模式判定 → 工具调度 → 报告生成  │   │
│  └──────────┬──────────────────────────┬───────────┘   │
│             │                          │               │
│       ┌─────▼─────┐            ┌───────▼───────┐      │
│       │  预测工具  │            │  LLM 报告     │      │
│       │ (本地模型) │            │ (DeepSeek等)  │      │
│       └─────┬─────┘            └───────┬───────┘      │
└─────────────┼──────────────────────────┼───────────────┘
              │                          │
              ▼                          ▼
┌─────────────────┐  ┌──────────────────────────────┐
│  ElasticNet Model  │  │     知识库 (26 entries)       │
│ 预训练 CpG 位点 │  │  ┌─────┐ ┌──────┐ ┌──────┐  │
│  + Scaler       │  │  │机制  │ │干预  │ │风险  │  │
└─────────────────┘  │  └─────┘ └──────┘ └──────┘  │
                     └──────────────────────────────┘
```

### 数据流

```
用户上传 .xlsx/.csv/.tsv ──→ 文件解析 ──→ CpG 位点检测
                                              │
                                              ▼
                                   缺失值填充（训练集均值）
                                              │
                                              ▼
                                   标准化 + ElasticNet 预测
                                              │
                                              ▼
                                   风险分级 + 知识检索
                                              │
                           ┌──────────────────┐
                           ▼                  ▼
                     LLM 报告生成        结构化模板输出
```

---

## 快速开始

### 前置要求

| 依赖 | 版本 |
|------|------|
| Python | 3.12+ |
| pip | 最新版 |
| Docker（可选）| 20.10+ |

### 本地运行

```bash
# 1. 克隆仓库
git clone <repo-url>
cd biological-age-agent

# 2. 安装依赖
pip install -r requirements.txt

# 3. 配置 LLM API（可选，不配也能运行预测）
#     创建 .env 文件：
echo 'LLM_API_KEY=sk-your-key-here' > .env
echo 'LLM_BASE_URL=https://api.deepseek.com/v1' >> .env
echo 'LLM_MODEL=deepseek-chat' >> .env

# 3.5 模型文件（不随仓库分发）
#     将 bio_age_prediction_model.pkl 放到 model/ 目录。
#     仓库与 /download-demo 均不包含模型真实 CpG 位点名。
#     /download-demo 使用合成演示模型，可直接上传体验完整流程。
#     未放置真实模型时服务仍可启动，Demo 可用；真实数据预测返回 503。

# 4. 启动服务
python run.py

# 5. 打开浏览器访问
open http://localhost:8000
```

### Docker 部署

```bash
docker compose up -d
# 访问 http://localhost:8000
```

---

## 输入列要求

| 列 | 是否必需 | 用途 |
|---|---|---|
| `SampleID` | 必需 | 样本编号，结果关联 |
| CpG 位点列（hg38 `chr_pos`） | 必需 | 模型特征 |
| `Gender` | 必需 | 模型特征（当前 pkl 训练时包含 Gender，不能省略） |
| `Chronological_Age` | 可选 | 计算年龄差/风险；缺失时风险为 `N/A` |
| 其他表型列（BMI、吸烟等） | 可选 | 当前不参与模型预测，也不会发送给 LLM；个性化建议走 `/questionnaire` |

> 如果希望 `Gender` 可选，需要重新训练一个不含 Gender 的模型，或引入缺失指示/多重插补；当前 pkl 不支持直接省略。

---

## API 文档

| 方法 | 路径 | 说明 |
|------|------|------|
| **GET** | `/` | Web 界面 |
| **GET** | `/download-demo` | 下载演示数据（合成 CpG + 演示模型，可直接预测） |
| **POST** | `/predict` | 甲基化数据预测（返回 Excel） |
| **POST** | `/chat` | Agent 智能对话分析 |
| **POST** | `/questionnaire` | 上传生活方式问卷（个性化建议） |
| **POST** | `/feedback` | 用户反馈评分 |
| **GET** | `/history/{session_id}` | 对话历史 |
| **GET** | `/metrics` | 服务监控指标 |

### 错误与确认

- 错误统一返回 `{"error": {"code", "message", "details", "request_id"}}`；
- 部分 CpG 未检出时，`/predict` 返回 **409** `CONFIRMATION_REQUIRED`，用户确认后带 `?fill_missing=true` 重试；
- `/chat` 返回 `type=confirmation_required`，页面会出现“确认均值填充并继续”按钮；
- `request_id` 同时写入 `X-Request-ID` 响应头和错误体，便于排查。

### 成本与延迟

- memory 后端的 `/metrics` 的 `llm` 字段返回 `calls / failures / retries / prompt_tokens / completion_tokens / estimated_cost / avg_latency_ms / by_task`；其中 `calls` 是总调用数（含失败），`failures` 是其中失败的部分，`retries` 是额外重试次数，`by_task` 区分 `report` / `chat`；
- 429/5xx 默认指数退避重试 2 次；4xx 不重试；
- `finish_reason=length` 会记录告警，报告校验失败自动降级到模板；
- 成本单价通过 `LLM_INPUT_PRICE_PER_1K` / `LLM_OUTPUT_PRICE_PER_1K` 配置（元/千 token，以供应商价格页为准）。

### 模型分档与输出上限

- `LLM_MODEL_REPORT` / `LLM_MODEL_CHAT`：报告与追问分别用哪个模型；留空回退 `LLM_MODEL`；
- `LLM_REPORT_MAX_TOKENS=1200` / `LLM_CHAT_MAX_TOKENS=800`：按任务限制输出，降低生成延迟和成本；
- 任务级价格 `LLM_REPORT_*` / `LLM_CHAT_*`：留空回退全局价格；
- 降低 `max_tokens` 可能触发 `finish_reason=length`；grounding 校验失败会自动降级模板，调参后看 `/metrics` 的 `finish_reasons`。

### 指标后端

- 默认 `METRICS_BACKEND=memory`：`/metrics` 返回 JSON，适合开发调试；
- 生产设 `METRICS_BACKEND=prometheus`：`/metrics` 返回 Prometheus 文本，使用原生 Counter/Histogram；
- 指标包括 `bio_age_http_requests_total`、`bio_age_llm_calls_total`、`bio_age_llm_tokens_total`、`bio_age_llm_cost_total`、`bio_age_llm_latency_seconds`、`bio_age_errors_total` 等；
- `bio_age_llm_calls_total` 带 `task="report"|"chat"` 标签，可直接区分报告与追问；
- 标签只包含 route/status/model/task/finish_reason/code/rating，不含 SampleID、CpG 或用户数据；
- 多 worker 部署时，Prometheus 默认按进程计数；需要跨 worker 聚合请启用 `prometheus_client` 的 multiprocess mode，或把 `/metrics` 采集到单实例。

---

## 生产设计与已知取舍

### 当前已实现（单实例 Demo）

- **会话**：`app/main.py` 使用进程内 `sessions` 字典，`ConversationMemory` 保留最近 5 轮；超限后做截断压缩。已增加 `SessionFacts` 结构化事实槽位（最近分析、问卷摘要），无 TTL、无多 worker 共享，服务重启会丢失历史。
- **工具编排**：`app/tools.py` 提供 `ToolSpec`/`ToolRegistry`，把预测、知识检索、风险检索、问卷读取封装为 Pydantic 契约工具，带超时/错误类型/Trace。
- **问卷**：`QuestionnaireStore` 为进程内存储，与服务同生命周期；已封装为 `get_questionnaire` 工具，问卷摘要写入事实槽位。
- **模型**：进程内加载 pkl；演示模式使用合成模型与占位 CpG，不暴露真实位点；真实模型缺失时服务仍可启动，真实数据预测返回 503。
- **数据与 Agent**：6 类校验、人工确认均值填充、grounding 校验、Demo 模式隔离、统一错误 envelope、`request_id`、Token/成本/延迟指标、模型分档、按任务 max_tokens、429/5xx 重试、memory/Prometheus 双指标后端。
- **未启用**：Redis、Postgres、多租户、鉴权、限流、异步任务队列、流式输出、语义缓存；精确缓存经过评估后移除，原因是个性化报告/追问的精确命中率低。

### 生产目标架构（设计，未实现）

| 层 | 方案 | 目的 |
|---|---|---|
| 会话状态 | Redis JSON：`sess:{id}:state`（结构化事实）、`sess:{id}:turns`（最近轮次）、`sess:{id}:summary`、`sess:{id}:pending` | 多实例共享、TTL、重启恢复 |
| 持久档案 | Postgres：用户、同意记录、历史分析 ID、偏好 | Redis 不是 system of record |
| 文件 | 对象存储（S3/MinIO）+ 加密 + TTL；Redis 只存 `file_id` | 不把甲基化矩阵放进 Redis |
| 并发控制 | `SET NX PX` 会话锁；上传/分析幂等键 | 防重复分析和重复计费 |
| 流量治理 | Redis 计数器限流、任务状态 hash | 保护 LLM 配额和后端 |
| 会话降级 | Redis 不可用时 readiness 失败或会话接口 503 | 不静默丢历史 |

### 多级记忆设计

| 层 | 内容 | 当前实现 | 生产存储 | 是否事实源 |
|---|---|---|---|---|
| L0 工作记忆 | 本轮解析结果、DataFrame、工具输出 | 进程内、请求级 | 进程内 | 否 |
| L1 短期对话 | 最近 5 轮原文 | 进程内、截断 | Redis List + TTL | 否 |
| L2 结构化事实槽位 | 最近分析 sample_ids、predicted_age、risk、问卷摘要 | **已实现（进程内）** | Redis JSON + Postgres 快照 | **是** |
| L3 滚动摘要 | 对话叙事摘要 | 截断文本 | Redis/Postgres + LLM 摘要 | 否，仅叙事 |
| L4 用户档案 | baseline、历史 analysis_id、偏好、同意记录 | 未实现 | Postgres | 是 |

核心原则：**关键数字只认 L2 槽位，不认 L3 摘要**；压缩按 token 预算触发，保留最近 2 轮原文 + 摘要 + 槽位；摘要失败不阻塞主流程。

### 为什么现在不引入 Redis

当前是单实例 Demo，项目优先验证数据质量、Agent 编排和 LLM 成本治理；单实例下 Redis 的收益不足以抵消部署、监控和面试追问成本。保留进程内实现，同时在本文档中明确生产边界，避免把“规划”写成“已实现”。

面试口径：

> “当前会话在进程内，重启/多 worker 会丢；我知道这个限制，所以把生产方案设计清楚了：Redis 存 session state + TTL，Postgres 存用户档案，预测年龄/风险作为结构化槽位，不经过 LLM 摘要。没有直接上 Redis，是因为单实例 Demo 下优先验证数据和 Agent 链路。”

### 已知限制

- 会话无 TTL、无多实例共享，重启丢失；
- 无鉴权/多租户/限流；CORS 默认只允许 localhost/127.0.0.1，跨域需配置 `ALLOWED_ORIGINS`；
- 上传文件无病毒扫描，仅做大小/格式/编码校验；
- LLM prompt 当前包含 SampleID、预测年龄/风险等结果，不包含原始 Beta 矩阵；生产应做样本 ID 伪名化和用户自由文本的 PII 脱敏；
- 问卷存储为进程内；
- 真实模型 pkl 不随仓库分发，本地 sklearn 版本可能与模型训练版本不一致（会告警）；
- 无流式输出、无语义缓存；
- Eval 需要真实模型文件，CI 只做无模型单测和场景定义检查。

### 迁移顺序

1. `SessionStore` 接口 + 内存实现；
2. Redis 实现（JSON、TTL、`fakeredis` 测试）；
3. 结构化事实槽位写入/读取；
4. Postgres 用户档案与历史；
5. 鉴权、租户隔离、限流、异步任务。

---

## 测试与评估

### 单元测试

```bash
python -m pytest tests/ -v
```

覆盖范围：
- ✅ 文件解析（xlsx / csv / tsv / txt）
- ✅ 演示数据生成（合成 CpG + 演示模型，不暴露真实位点）
- ✅ 知识库检索（关键词 / 风险等级 / age_range 区间打分）
- ✅ 对话记忆（压缩 / 反馈）
- ✅ 类型化异常（格式 / 性别 / 重复样本）
- ✅ Grounding 校验（防 LLM 编造年龄 / 未知样本）

### Agent 行为评估

```bash
python -m eval.evaluator
```

9 个场景覆盖：

| 类别 | 场景 | 说明 |
|------|------|------|
| ✅ Happy Path | `methylation_prediction` | 正常预测流程 |
| ✅ Happy Path | `no_data_guidance` | 无数据时引导上传 |
| ✅ Boundary | `empty_methylation_file` | 空文件处理 |
| ✅ Boundary | `extreme_age_prediction` | 极端年龄健壮性 |
| ✅ Error | `malformed_data_format` | 格式异常恢复（类型化异常路由） |
| ✅ Error | `missing_model_file` | 模型缺失处理 |
| ✅ Memory | `memory_compression` | 长会话压缩 |
| ✅ Memory | `memory_across_sessions` | 跨会话记忆 |
| ✅ Memory | `followup_with_knowledge` | 有历史的追问走知识检索 |

> 这些是**行为/回归场景**，不衡量报告医学质量。

### 工具调用评估

```bash
python -m eval.tool_evaluator
```

验证 5 类意图是否触发预期工具序列（预测、风险检索、问卷、追问检索、无数据引导），防止编排重构后漏调/错调。

---

## 技术栈

| 层 | 技术 |
|----|------|
| **后端框架** | FastAPI + Uvicorn |
| **机器学习** | ElasticNet + scikit-learn |
| **Agent 框架** | 自研（Orchestrator + Tool 模式） |
| **LLM 集成** | OpenAI 兼容 API（DeepSeek / 任意） |
| **前端** | 原生 HTML + CSS + JavaScript |
| **数据** | pandas + numpy + openpyxl |
| **测试** | pytest |
| **部署** | Docker + docker-compose |
| **CI** | GitHub Actions |

---

## 面试亮点

这个项目在面试中可以从以下几个角度展开：

### 1. 技术选型能力
> "我选择 ElasticNet 做回归预测：它是带 L1/L2 正则的线性模型，适合高维小样本的甲基化数据，系数可解释、抗过拟合，也与表观遗传时钟的主流做法一致。模型用 joblib 序列化，API 用 FastAPI 部署。"

### 2. 工程化思维
> "整个系统分层清晰：数据层（模型预测）→ Agent 层（智能调度）→ API 层（路由分发）→ 展示层（Web UI）。每层职责单一，可独立测试。"

### 3. 质量意识
> "我写了 90+ 个单元测试覆盖核心函数，9 个行为/回归 Eval 场景验证 Agent 路由和降级，还接了 CI 自动运行。"

### 4. 产品意识
> "报告底部加了👍👎反馈按钮，/metrics 统计反馈率，作为后续 bad case 复盘的入口；当前只做收集，不做自动训练闭环。"

### 5. 持续学习
> "后续计划加入 FAHR-Face（哈佛最新 PyTorch 模型）做面部生物学年龄估算，与甲基化时钟做多模态交叉验证，进一步提升评估准确性。"

---

## 后续规划

- [ ] **FAHR-Face 集成** — 面部图像生物学年龄估算（哈佛 PyTorch 模型，权重待发布）
- [ ] **多模态融合** — 甲基化 + 面部交叉验证报告
- [ ] **用户系统** — 多用户支持、历史记录持久化
- [ ] **模型在线更新** — 支持增量训练，随着数据积累提升精度
- [ ] **LLM 输出漂移监控** — 统计学检测报告质量变化

---

<p align="center">
  Built with ❤️ for biological age research
</p>
