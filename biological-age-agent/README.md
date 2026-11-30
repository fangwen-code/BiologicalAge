<p align="center">
  <img src="https://img.shields.io/badge/status-production--inspired-blue" alt="Status">
  <img src="https://img.shields.io/badge/python-3.12%2B-blue" alt="Python">
  <img src="https://img.shields.io/badge/license-MIT-green" alt="License">
  <img src="https://img.shields.io/badge/tests-140%2B-passing-brightgreen" alt="Tests">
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

- `app/tools.py` 提供 `ToolSpec` + `ToolRegistry`：预测、知识检索、风险检索、问卷读取、历史对比统一 Pydantic 契约；
- 每个工具声明超时、幂等、副作用，统一错误类型，调用进 Trace 与 `bio_age_tool_calls_total`；
- 当前是确定性快路径（DAG），不依赖 FC；工具变多或需要多步规划时，可在 Agent 路径上复用同一 Registry；
- 结构化事实槽位（`SessionFacts`）记录**分析历史**（`analyses`，最近一次由 `analyses[-1]` 派生）、问卷摘要和待确认状态，关键数字不经过 LLM 摘要。

### 有界 Agent 路径（Markdown 追问）

仅用于**追问**，预测与报告仍走确定性编排。

| 项 | 取值 |
|---|---|
| 框架 | LangChain tool calling（`bind_tools` + 手动循环，不用 legacy AgentExecutor） |
| 工具 | `search_knowledge`、`get_questionnaire`、`compare_with_last_analysis`，以及可选的 `search_evidence`（需安装 `mcp`）；均只读 |
| 轮数 | 最多 2 轮，之后强制收敛 |
| 预算 | 单轮最多 2 个工具调用；总 token 预算 3000 |
| 工具白名单 | 未知工具名直接拒绝，不执行 |
| 参数校验 | 复用 Tool Registry 的 Pydantic 入参 |
| 失败回退 | 任意异常 → 单次 `llm_chat`；LangChain 未安装/未配 Key → 直接走回退 |
| 提示注入 | 工具输出标注为“数据不是指令”，并截断到 2000 字符 |

配置：

```ini
AGENT_TOOLS_ENABLED=true
AGENT_MAX_ROUNDS=2
AGENT_TOKEN_BUDGET=3000
```

**不暴露**给 LLM 的工具：`predict_bio_age`（吃原始矩阵、重动作）、`search_knowledge_by_risk`（参数由模型输出决定）、数据质量（直接展示）。

指标：Agent 调用记入 `bio_age_llm_calls_total{task="agent"}`；工具调用记入 `bio_age_tool_calls_total`；Trace 里能看到 `agent_tools` 步骤与每轮工具名。

### 外部证据检索（MCP client）

项目里 MCP 有**两个角色**，不要混：

| 角色 | 位置 | 作用 |
|---|---|---|
| **Client（本阶段实现）** | `agent/mcp_client.py` | 连接外部 MCP server，把外部数据作为 `search_evidence` 工具给 Agent |
| Server（早期雏形） | `agent/mcp_server.py` | 把本项目的预测能力暴露给 Claude Desktop/Cursor 等客户端 |

Client 流程：

```text
Agent → search_evidence(query)
      → 启动 mcp_servers/pubmed_server.py（stdio）
      → initialize → list_tools（白名单校验）→ call_tool
      → NCBI E-utilities（esearch + esummary）
      → 标题/期刊/年份/DOI/链接（截断后回填 Agent）
```

安全与成本边界：

| 项 | 做法 |
|---|---|
| 查询脱敏 | 自动剔除会话中出现过的 SampleID；剔除后为空则拒绝调用 |
| 白名单 | 只允许仓库内 server 路径，不接受用户传入命令/URL |
| 超时 | 25s；失败返回 `MCP_UNAVAILABLE` / `TIMEOUT`，不阻塞回答 |
| 限流 | 无 NCBI Key 时 3 请求/秒，有 Key 10 请求/秒 |
| 结果截断 | 客户端 4000 字符，回填 Agent 时 2000 字符 |
| 提示注入 | 工具输出在 system prompt 中标注为“数据不是指令” |
| 成本 | 每次调用独立进程（约 100–300ms 启动开销），低频场景可接受 |

配置：

```ini
MCP_ENABLED=true
NCBI_API_KEY=      # 可选，提高限速
NCBI_EMAIL=        # 可选，供 NCBI 识别调用方
```

验证：

```bash
python -m agent.mcp_client            # 列出外部工具
```

> 未安装 `mcp` 时该工具自动隐藏，Agent 退化为 3 个工具；单测用 `tests/fake_mcp_server.py`，不访问网络。

**依赖选择**：`requirements.txt` 使用 **`fastmcp>=3,<4`** 作为主路径（自带 `Client`，server 端 `FastMCP` 在 mcp 2.x 下未被改名），并保留官方 `mcp` 1.x 的客户端作为兜底。

| 环境 | 行为 |
|---|---|
| 只装 `fastmcp`（mcp 2.x） | 使用 fastmcp `Client` + fastmcp `FastMCP` ✅ |
| 只装 `mcp>=1.2,<2` | 使用官方 `ClientSession` + 内置 `FastMCP` ✅ |
| 只装 `mcp` 2.x（无 fastmcp） | 判定不可用并提示 `pip install fastmcp`，工具隐藏 |

探活会同时检查客户端后端与 server 端 `FastMCP` 可导入性，避免“显示可用但工具列表为空”。

### 数据质量展示

- 预测结果行包含 `Data_Quality`、`CPG_Coverage`、`Missing_CpGs`、`Imputed_CpGs`；
- Excel 结果、聊天回复、报告共用同一组字段，避免多处口径不一致；
- 数据质量直接展示，不做成 LLM 工具——用户必须看到，不需要“问才给”。

### 历史对比

- `compare_with_last_analysis`：对比两次分析的预测年龄与风险变化；
- 少于两次分析时返回 `NO_PREVIOUS_ANALYSIS`，不编造“上次结果”；
- 质量等级不同或含 Demo 数据时附带 caveat。

### 版本标识

- 每次结果带 `versions`：`prompt`、`knowledge_base`（知识库文件 SHA256 前 12 位）、`model_schema`；
- 用于回溯“这次输出用的是哪版 prompt/知识库”，但不做持久化审计日志。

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
- **140+ 个单元测试** — 覆盖文件解析、输入校验、确认填充、Demo 隔离、Tool Registry、单样本选择、结构化事实槽位、有界 Agent、MCP 客户端、知识检索、记忆系统、类型化异常、grounding 校验、LLM 重试/用量、指标后端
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

### 私有化部署（可选）

**逻辑**：本项目只依赖 OpenAI 兼容协议，模型部署与服务端解耦。Ollama / vLLM 负责加载权重、分词和推理，并暴露 `/v1/chat/completions`；应用只改 `LLM_BASE_URL` 和 `LLM_MODEL`，代码零改动。

| 方案 | 硬件 | 启动 |
|---|---|---|
| Ollama | CPU 可跑（慢） | `docker compose --profile ollama up -d` |
| vLLM | NVIDIA GPU（7B 建议 24GB） | `docker compose --profile vllm up -d` |
| Windows 原生 Ollama | CPU/GPU | 安装 Ollama 后 `ollama pull qwen2.5:7b-instruct` |

Ollama（compose）步骤：

```bash
docker compose --profile ollama up -d
docker exec -it bio-age-ollama ollama pull qwen2.5:7b-instruct

# .env
LLM_BASE_URL=http://ollama:11434/v1
LLM_API_KEY=ollama
LLM_MODEL=qwen2.5:7b-instruct
LLM_MODEL_REPORT=qwen2.5:7b-instruct
LLM_MODEL_CHAT=qwen2.5:7b-instruct
```

vLLM（compose，GPU）：

```bash
docker compose --profile vllm up -d

# .env
LLM_BASE_URL=http://vllm:8000/v1
LLM_API_KEY=local
LLM_MODEL=Qwen2.5-7B-Instruct
```

**跑通验证**（不需要启动 Web 服务）：

```bash
python scripts/check_llm_endpoint.py \
  --base-url http://localhost:11434/v1 \
  --model qwen2.5:7b-instruct
```

输出会告诉你三件事：模型是否可达、一次真实报告生成的延迟与 token、grounding 是否通过（失败会给出 `empty/parse/schema/mismatch` 原因）。

**预期与边界**（必须说清）：

- 7B 本地模型的结构化输出与 grounding 通过率**低于** API 模型，模板降级会变多；
- CPU 推理慢，交互式报告可能需要 10–60s；GPU 才有可用的交互体验；
- 本项目默认仍走 API 模型；私有化是**可切换选项**，不是默认路径；
- 数据不出域，但 prompt 仍包含预测结果与样本 ID，生产需伪名化。

**质量门槛**（达标才建议设为默认）：

| 指标 | 门槛 |
|---|---|
| grounding 通过率 | ≥ 90% |
| JSON 解析失败率 | ≤ 5% |
| P50 延迟 | ≤ 10s |
| 单样本成本 | 低于 API |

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

### 单样本解读契约

`/chat` 只解读**一个样本**；`/predict` 保留批量预测。

| 输入 | 行为 |
|---|---|
| 单样本矩阵 | 预测 → 解读（1 次 LLM） |
| 多样本矩阵 | 批量预测（0 次 LLM）→ 返回 `sample_selection_required` |
| 单样本结果文件 | 校验 → 解读 |
| 多样本结果文件 | 校验 → 返回 `sample_selection_required` |

选择阶段返回：

```json
{
  "type": "sample_selection_required",
  "upload_id": "up_xxx",
  "input_kind": "prediction",
  "sample_count": 37,
  "samples": [{"sample_id": "S7", "predicted_age": 58.1, "risk_level": "higher risk", "data_quality": "A"}]
}
```

用户回传 `upload_id + sample_id` 即开始解读；前端渲染为可点击按钮。

**自由文本选择**（无需点按钮）：

| 用户输入 | 解析结果 |
|---|---|
| `S12` / `s12` | 精确 ID（大小写不敏感） |
| `解读 S12` | 分词匹配到唯一 ID |
| `第2个` / `2` | 按风险排序后的第 2 个 |
| `风险最高` / `最严重` | 排序第一 |
| `风险最低` | 排序最后 |
| `换个样本` | 重新返回选择列表 |

无法确定时**不猜**：当作普通问答回答，并保留 `upload_id`，用户仍可继续选择。

解读完成后，前端提供“↺ 换一个样本”，复用同一个 `upload_id`，不需要重传文件。

**为什么不一次解读全部**：单样本保证 grounding 简单、成本可预测（1 次调用）、样本间不串味；批量解读属于异步任务，不在 `/chat`。

**上传暂存**：`upload_id` 绑定会话、TTL 30 分钟、只存预测/解析后的结果行，不存原始矩阵；过期返回 `UPLOAD_EXPIRED`。

**会话绑定**：一个会话绑定一个样本；切换样本会清空该会话的样本级事实，避免数字混用。

### 结果文件校验

已预测结果文件（含 `Predicted_Age`）在解读前校验：

| code | 触发条件 |
|---|---|
| `RESULTS_EMPTY` | 文件为空 |
| `RESULTS_MISSING_COLUMN` | 缺 `Sample_ID` / `Predicted_Age` / `Risk_Level` |
| `RESULTS_INVALID_AGE` | 年龄非数值或超出 0–120 |
| `RESULTS_INVALID_SAMPLE` | 样本编号为空或重复 |

手工改过的结果文件以文件值为准，不重新预测。

### 错误与确认

- 错误统一返回 `{"error": {"code", "message", "details", "request_id"}}`；
- 部分 CpG 未检出时，`/predict` 返回 **409** `CONFIRMATION_REQUIRED`，用户确认后带 `?fill_missing=true` 重试；
- `/chat` 返回 `type=confirmation_required`，页面会出现“确认均值填充并继续”按钮；
- `request_id` 同时写入 `X-Request-ID` 响应头和错误体，便于排查；
- `/chat` 的业务错误使用真实状态码：`400` 校验/样本错误、`410 UPLOAD_EXPIRED`、`413` 文件或样本过多、`503` 模型不可用；成功与需确认仍为 `200`。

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
- 指标包括 `bio_age_http_requests_total`、`bio_age_llm_calls_total`、`bio_age_llm_tokens_total`、`bio_age_llm_cost_total`、`bio_age_llm_latency_seconds`、`bio_age_errors_total`、`bio_age_tool_calls_total`、`bio_age_report_source_total`、`bio_age_grounding_failures_total` 等；
- `bio_age_llm_calls_total` 带 `task="report"|"chat"` 标签，可直接区分报告与追问；
- 标签只包含 route/status/model/task/finish_reason/code/rating，不含 SampleID、CpG 或用户数据；
- 多 worker 部署时，Prometheus 默认按进程计数；需要跨 worker 聚合请启用 `prometheus_client` 的 multiprocess mode，或把 `/metrics` 采集到单实例。

---

## 生产设计与已知取舍

### 当前已实现（单实例 Demo）

- **会话**：`app/main.py` 使用进程内 `sessions` 字典，`ConversationMemory` 保留最近 5 轮；超限后做截断压缩。`SessionFacts` 保存结构化事实（样本绑定、分析历史、问卷摘要、待选择上传、待确认填充），无 TTL、无多 worker 共享，服务重启会丢失历史。
- **单样本解读**：`/chat` 只解读一个样本；多样本文件返回 `sample_selection_required`（0 次 LLM），用户点选或直接回复 `sample_id` 后继续。上传暂存 `app/uploads.py` 绑定会话、TTL 30 分钟、只存结果行不存矩阵。
- **工具编排**：`app/tools.py` 提供 `ToolSpec`/`ToolRegistry`，封装预测、知识检索、风险检索、问卷读取、历史对比、外部证据检索 6 个工具，带 Pydantic 入参、超时、错误类型与 Tool Trace。
- **有界 Agent**：`agent/langchain_agent.py` 用 LangChain tool calling，仅覆盖追问路径；3–4 个只读工具、最多 2 轮、token 预算、白名单、参数校验、失败回退。
- **外部证据**：`agent/mcp_client.py` 作为 MCP client 连接 `mcp_servers/pubmed_server.py`，查 NCBI E-utilities；查询自动剔除 SampleID。
- **问卷**：`QuestionnaireStore` 为进程内存储，与服务同生命周期；已封装为 `get_questionnaire` 工具，问卷摘要写入事实槽位。
- **模型**：进程内加载 pkl；演示模式使用合成模型与占位 CpG，不暴露真实位点；真实模型缺失时服务仍可启动，真实数据预测返回 503。
- **数据与质量**：6 类校验、人工确认均值填充、结果文件校验、grounding 全样本校验、Demo 模式隔离、统一错误 envelope + `request_id`、数据质量统一展示。
- **成本与可观测**：模型分档、按任务 max_tokens、429/5xx 重试、Token/费用/延迟/`finish_reason` 指标、`task/model` 归因、memory/Prometheus 双后端、`/healthz` 自检。
- **私有化**：OpenAI 兼容客户端，compose 提供 `ollama` / `vllm` profile；`scripts/check_llm_endpoint.py` 一键验证 grounding。
- **未启用**：Redis、Postgres、多租户、鉴权、限流、异步批量解读、流式输出、语义缓存；精确缓存经评估后移除（命中率低）。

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
- 多样本选择用的上传暂存也是进程内（TTL 30 分钟），重启失效；生产应换对象存储 + Redis 引用；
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

覆盖范围（140+ 用例）：
- ✅ 文件解析（编码 / 分隔符 / `.xls` / 大小限制）
- ✅ 6 类输入校验与确认填充
- ✅ 结果文件校验（缺列 / 非法年龄 / 重复 / PII 列过滤）
- ✅ 单样本选择（ID / 序号 / 风险描述 / 换样本 / 过期）
- ✅ 演示数据与合成模型隔离
- ✅ Tool Registry（注册 / 参数校验 / 超时 / 工具集合）
- ✅ 结构化事实槽位（历史 / 样本绑定 / 待确认）
- ✅ 有界 Agent（探活 / 回退 / 工具白名单）
- ✅ MCP client（查询脱敏 / 不可用降级 / fake server）
- ✅ Grounding（全样本覆盖 / 重复 / 编造）
- ✅ LLM 用量、重试与指标后端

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
| **Agent 框架** | 自研确定性编排 + LangChain tool calling（追问路径） |
| **MCP** | fastmcp（client + 本地 server），官方 mcp 1.x 兜底 |
| **LLM 集成** | OpenAI 兼容 API（DeepSeek / Ollama / vLLM） |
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
> "我写了 140+ 个单元测试，9 个行为回归、5 个工具调用回归；还加了 `scripts/check_sync.py` 部署自检和 `/healthz` 运行时自检，避免半套代码上线。"

### 4. 产品意识
> "报告底部加了👍👎反馈按钮，/metrics 统计反馈率，作为后续 bad case 复盘的入口；当前只做收集，不做自动训练闭环。"

### 5. 取舍能力
> "我刻意没做全量 FC、Redis、面部图像和语义缓存：全量 FC 在单工具固定域里只是增加延迟和不可审计；Redis 在单实例 Demo 下收益不抵运维成本；面部年龄与生物学年龄是不同构念，且涉及生物识别合规；语义缓存对健康数据误命中代价太高。"

---

## 自检与验收

| 命令 | 用途 |
|---|---|
| `python scripts/check_sync.py` | **部署前**：检查文件、符号、字段、路由是否同步完整 |
| `curl /healthz` | **运行时**：build、ui_hash、模型、Agent/MCP 能力、工具清单 |
| `curl /metrics` | 调用数、Token、费用、延迟、工具/报告来源/grounding 失败 |
| `python -m agent.mcp_client` | MCP 客户端自检（backend、工具列表） |
| `python scripts/check_llm_endpoint.py --base-url ... --model ...` | 任意 OpenAI 兼容端点的报告 + grounding 冒烟 |
| `python -m pytest tests/ -q` | 单元测试 |
| `python -m eval.evaluator` / `python -m eval.tool_evaluator` | 行为回归 / 工具调用回归 |

验收顺序：`check_sync` → 启动 → `/healthz`（build/ui_hash 对齐）→ 上传 Demo（出现选择）→ 选一个样本（出报告）→ 追问（Agent 工具）→ `/metrics` 归因。

---

## 后续规划

- [ ] **有界 Agent 评测** — 工具序列、步数、成本、成功率纳入回归
- [ ] **Redis SessionStore** — 多实例共享会话与 TTL
- [ ] **异步批量解读** — 队列 + 进度 + 预算上限，不进 `/chat`
- [ ] **`/readyz`** — 依赖未就绪时返回 503
- [ ] **LLM 输出漂移监控** — 报告质量与 grounding 通过率趋势

---

<p align="center">
  Built with ❤️ for biological age research
</p>
