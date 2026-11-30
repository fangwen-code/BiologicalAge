"""
Agent Orchestrator —— 智能调度核心。

职责：理解用户意图 → 决定调用哪些工具 → 调度执行 → 输出结果。
采用单 Agent 架构，仅在最必要时调用 LLM。

设计要点：
- 结论归规则、事实归模型、文字归 LLM：数值与风险档来自本地模型，
  LLM 只负责润色文案且必须通过 grounding 校验。
- 类型化异常路由：所有数据/模型错误在 app.errors 中分类，
  这里按 isinstance 翻译为用户可操作的中文指引，不再靠字符串匹配。
- 审计追踪：每一步工具调用（预测/检索/LLM）都经 TraceRecorder 记录。
"""

import asyncio
import uuid
from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, List, Optional

import pandas as pd

from app.errors import (
    CgPrefixError,
    ConfirmationRequiredError,
    CpgFormatError,
    DuplicateSampleError,
    EncodingError,
    GroundingError,
    FileParseError,
    FileTooLargeError,
    GenderError,
    InputValidationError,
    MissingCpgsError,
    ModelCompatibilityError,
    ModelLoadError,
)
from app.metrics import get_metrics
from app.questionnaire import build_personal_query
from app.tools import ToolContext, build_default_registry
from app.versions import get_versions
from agent.knowledge_tool import KnowledgeEntry, format_knowledge_reply
from agent.llm_client import get_llm_client
from agent.trace import TraceRecorder


# ──────────────────────────────────────────────────────────────────────
# 错误分类 —— 将类型化异常翻译为用户可操作的中文指引
# ──────────────────────────────────────────────────────────────────────

def _classify_prediction_error(exc: Exception) -> str:
    """分析预测异常，返回面向用户的中文修正建议。

    路由依据是异常类型（app.errors），而非异常消息文本，
    保证在错误文案调整时分类依然稳定。
    """
    if isinstance(exc, ModelLoadError):
        return "⚠️ 模型文件缺失，请联系管理员恢复 model/bio_age_prediction_model.pkl。"

    if isinstance(exc, ModelCompatibilityError):
        return (
            "⚠️ 模型初始化失败，依赖版本可能不兼容。\n"
            "尝试：pip install scikit-learn==1.7.2"
        )

    if isinstance(exc, InputValidationError):
        report = getattr(exc, "report", None)
        issues = getattr(report, "issues", []) if report is not None else []
        lines = ["⚠️ **数据校验未通过**", ""]
        for issue in issues[:5]:
            hint = getattr(issue, "hint", None)
            suffix = f"（{hint}）" if hint else ""
            lines.append(
                f"- `{getattr(issue, 'code', 'ISSUE')}`："
                f"{getattr(issue, 'message', '')}{suffix}"
            )
        if not issues:
            lines.append(str(exc))
        return "\n".join(lines)

    if isinstance(exc, ConfirmationRequiredError):
        report = getattr(exc, "report", None)
        confirmation = getattr(report, "confirmation", None)
        missing = getattr(confirmation, "missing_cpg_count", 0)
        coverage = getattr(confirmation, "coverage", 0.0)
        imputed = getattr(confirmation, "imputed_count", 0)
        return (
            "⚠️ **检测到缺失 CpG 位点**\n\n"
            f"未检出 {missing} 个模型所需位点（覆盖率 {coverage:.1%}），"
            f"预计需要填充 {imputed} 个单元格。\n\n"
            "是否使用训练集均值填充后继续？\n"
            "- 确认后请带 `fill_missing=true` 重新提交\n"
            "- 或上传更完整的数据后重试"
        )

    if isinstance(exc, FileTooLargeError):
        return (
            "⚠️ **文件超过 20 MB 上限**\n\n"
            "请拆分文件后重试。"
        )

    if isinstance(exc, EncodingError):
        return (
            "⚠️ **无法识别文件编码**\n\n"
            "请将文件另存为 UTF-8 或 GBK 后重试。"
        )

    if isinstance(exc, FileParseError):
        return (
            "⚠️ **文件解析失败**\n\n"
            f"{exc}\n\n"
            "请检查文件格式，或下载演示文件参考（合成位点 + 演示模型）。"
        )

    if isinstance(exc, CpgFormatError):
        return (
            "⚠️ **未检测到有效的 CpG 位点列**\n\n"
            "文件需要包含 hg38 chr_pos 格式的位点（如 chr1_123456）。\n\n"
            "请先下载演示文件参考（合成位点 + 演示模型）："
            "首页 → 第一步 → 下载演示文件"
        )

    if isinstance(exc, CgPrefixError):
        return (
            "⚠️ **检测到 cg 开头的探针**\n\n"
            "需要先转换为 hg38 chr_pos 格式再上传。\n"
            "可使用 UCSC Genome Browser 或 R 包（ChAMP / minfi）进行转换。"
        )

    if isinstance(exc, GenderError):
        return (
            "⚠️ **性别列格式有误**\n\n"
            "支持的格式：女/男、0/1、Female/Male、F/M。\n"
            "请检查文件中 Gender 列的值。"
        )

    if isinstance(exc, DuplicateSampleError):
        return (
            "⚠️ **发现重复的样本编号**\n\n"
            "请确保每个 SampleID 唯一，删除重复行后重试。"
        )

    if isinstance(exc, MissingCpgsError):
        return "⚠️ 数据缺失大量 CpG 位点，请补充后重试。"

    # 通用兜底
    return f"⚠️ 分析异常：{exc}"


def _merge_entries(*lists: List[KnowledgeEntry]) -> List[KnowledgeEntry]:
    """按 id 合并多个知识条目列表，去重且保持顺序。

    风险档位条目（search_knowledge_by_risk）与问卷个性化条目
    （search_knowledge）可能命中同一条，合并时以 id 去重。
    """
    seen = set()
    merged: List[KnowledgeEntry] = []
    for lst in lists:
        for entry in lst:
            if entry.id not in seen:
                seen.add(entry.id)
                merged.append(entry)
    return merged


class AnalysisMode(Enum):
    """分析模式，由输入数据决定。"""
    PREDICTION_INTERPRETATION = "prediction_interpretation"  # 有甲基化数据：预测 + 解读
    KNOWLEDGE = "knowledge"     # 无数据，纯知识问答




@dataclass
class ToolResult:
    """单个工具的执行结果。"""
    tool_name: str
    success: bool
    data: Any = None
    error: Optional[str] = None
    duration_ms: float = 0.0


@dataclass
class AgentContext:
    """Agent 执行上下文。"""
    mode: AnalysisMode
    user_input: str
    has_methylation: bool = False
    tool_results: Dict[str, ToolResult] = field(default_factory=dict)
    memory: Optional[Any] = None


class AgentOrchestrator:
    """Agent 主调度器。"""

    def __init__(self):
        self.llm = None  # 仅在需要时初始化
        self.tools = build_default_registry()

    async def run(
        self,
        user_input: str,
        methylation_data: Optional[pd.DataFrame] = None,
        memory: Optional[Any] = None,
        existing_results: Optional[list] = None,
        questionnaire_store: Optional[Any] = None,
        fill_missing: Optional[bool] = None,
        mode_hint: Optional[str] = None,
    ) -> Dict[str, Any]:
        """执行一次完整的 Agent 分析流程。

        Args:
            existing_results: 经典版预测结果（带 Predicted_Age 列），
                              跳过模型预测直接进入解读。
        """
        # 审计追踪：本次运行全程记录工具调用
        recorder = TraceRecorder()

        if existing_results:
            return await self._interpret_existing_results(
                user_input,
                existing_results,
                recorder,
                questionnaire_store,
                memory,
                mode_hint=mode_hint,
            )

        # 1. 确定模式
        ctx = AgentContext(
            mode=self._determine_mode(user_input, methylation_data),
            user_input=user_input,
            has_methylation=methylation_data is not None,
            memory=memory,
        )

        # 2. 根据模式执行
        try:
            if ctx.mode == AnalysisMode.PREDICTION_INTERPRETATION:
                return await self._run_methylation_pipeline(
                    ctx,
                    methylation_data,
                    recorder,
                    questionnaire_store,
                    fill_missing=fill_missing,
                )
            else:
                return await self._run_knowledge_pipeline(ctx, recorder)
        except Exception as e:
            friendly = _classify_prediction_error(e)
            return {
                "type": "prediction_error",
                "mode": ctx.mode.value,
                "error": str(e),
                "message": friendly,
                "trace": recorder.to_dict(),
            }

    async def _interpret_existing_results(
        self,
        user_input: str,
        results: list,
        recorder: TraceRecorder,
        questionnaire_store: Optional[Any] = None,
        memory: Optional[Any] = None,
        mode_hint: Optional[str] = None,
    ) -> Dict[str, Any]:
        """解读已有预测结果，跳过模型预测直接到知识检索+报告生成。"""
        analysis_data = {
            "mode": mode_hint or "result_interpretation",
            "tool_results": {"methylation_clock": results},
            "has_methylation": True,
        }
        if memory is not None:
            memory.update_analysis(
                results, analysis_id=uuid.uuid4().hex[:12]
            )
            memory.clear_pending_confirmation()
        tool_ctx = ToolContext(
            questionnaire_store=questionnaire_store,
            memory=memory,
            analysis_data=analysis_data,
        )
        return await self._generate_report_from_data(
            analysis_data,
            user_input,
            recorder,
            questionnaire_store,
            memory,
            tool_ctx,
        )

    async def _generate_report_from_data(
        self,
        analysis_data: dict,
        user_input: str,
        recorder: TraceRecorder,
        questionnaire_store: Optional[Any] = None,
        memory: Optional[Any] = None,
        tool_ctx: Optional[ToolContext] = None,
    ) -> Dict[str, Any]:
        """基于已有的分析数据生成报告（供解读模式使用）。"""
        tool_ctx = tool_ctx or ToolContext(
            questionnaire_store=questionnaire_store,
            memory=memory,
            analysis_data=analysis_data,
        )
        await self._enrich_with_knowledge(
            analysis_data, recorder, questionnaire_store, tool_ctx
        )
        self._update_questionnaire_facts(
            memory, analysis_data, questionnaire_store
        )

        await self._generate_llm_report(analysis_data, user_input, recorder)
        analysis_data["type"] = "prediction_result"
        analysis_data["versions"] = get_versions()
        analysis_data["trace"] = recorder.to_dict()
        return analysis_data

    def _determine_mode(
        self,
        user_input: str,
        methylation_data: Optional[pd.DataFrame],
    ) -> AnalysisMode:
        """根据输入数据确定分析模式。"""
        has_meth = methylation_data is not None and len(methylation_data) > 0
        return (
            AnalysisMode.PREDICTION_INTERPRETATION
            if has_meth
            else AnalysisMode.KNOWLEDGE
        )

    async def _run_methylation_pipeline(
        self,
        ctx: AgentContext,
        methylation_data: pd.DataFrame,
        recorder: TraceRecorder,
        questionnaire_store: Optional[Any] = None,
        fill_missing: Optional[bool] = None,
    ) -> Dict[str, Any]:
        """甲基化数据的分析流程。"""
        try:
            tool_ctx = ToolContext(
                methylation_data=methylation_data,
                questionnaire_store=questionnaire_store,
                memory=ctx.memory,
            )
            with recorder.step(tool_name="predict_bio_age"):
                meth_result = await self.tools.execute(
                    "predict_bio_age",
                    {"fill_missing": fill_missing},
                    tool_ctx,
                )
            ctx.tool_results["methylation_clock"] = ToolResult(
                tool_name="methylation_clock", success=True, data=meth_result
            )
            if ctx.memory is not None:
                ctx.memory.update_analysis(
                    meth_result.to_dict(orient="records"),
                    analysis_id=uuid.uuid4().hex[:12],
                )
                ctx.memory.clear_pending_confirmation()
            return await self._generate_report(ctx, recorder, questionnaire_store)
        except ConfirmationRequiredError as e:
            report = getattr(e, "report", None)
            confirmation = getattr(report, "confirmation", None)
            if ctx.memory is not None and confirmation is not None:
                ctx.memory.set_pending_confirmation(
                    confirmation.model_dump()
                )
            return {
                "type": "confirmation_required",
                "mode": "prediction_interpretation",
                "message": _classify_prediction_error(e),
                "confirmation": (
                    confirmation.model_dump()
                    if confirmation is not None
                    else None
                ),
                "trace": recorder.to_dict(),
            }
        except Exception as e:
            friendly = _classify_prediction_error(e)
            return {
                "type": "prediction_error",
                "mode": "prediction_interpretation",
                "error": str(e),
                "message": friendly,
                "trace": recorder.to_dict(),
            }

    async def _run_knowledge_pipeline(
        self,
        ctx: AgentContext,
        recorder: TraceRecorder,
    ) -> Dict[str, Any]:
        """无数据时的处理：有历史则追问解读，无历史则引导。"""
        # 检查 memory 中是否有历史预测结果
        if ctx.memory and (ctx.memory.turn_count > 0 or ctx.memory.is_compressed):
            # 追问场景：先尝试有界 agent（只读工具、最多 2 轮），失败再走确定性路径
            agent_result = await self._run_agent_path(ctx, recorder)
            if agent_result is not None:
                return agent_result

            tool_ctx = ToolContext(memory=ctx.memory)
            with recorder.step(tool_name="search_knowledge"):
                entries = await self.tools.execute(
                    "search_knowledge",
                    {"query": ctx.user_input, "max_results": 3},
                    tool_ctx,
                )
            knowledge_text = format_knowledge_reply(entries) if entries else ""

            llm = get_llm_client()
            if llm.is_available():
                try:
                    context = ctx.memory.get_context()
                    system_prompt = (
                        "你是生物学年龄分析助手。用户正在就之前的分析结果提问。"
                        "基于以下对话历史和参考资料回答用户的问题，回答要简洁准确。"
                        "回答控制在 3–6 句话（约 200 字）以内，只回答当前问题，"
                        "不要重复上一次报告全文，也不要罗列全部样本。"
                    )
                    if knowledge_text:
                        system_prompt += (
                            "优先使用参考资料中的结论，需要时标注引用 [1][2] 等，"
                            "不要编造参考文献。"
                        )
                    messages = [{"role": "system", "content": system_prompt}]
                    messages += [m for m in context if isinstance(m, dict)]
                    if knowledge_text:
                        messages.append(
                            {"role": "system", "content": f"参考资料：\n{knowledge_text}"}
                        )
                    messages.append({"role": "user", "content": ctx.user_input})

                    with recorder.step(tool_name="llm_chat"):
                        response = await llm.chat(
                            messages,
                            model=llm.config.chat_model,
                            max_tokens=llm.config.chat_max_tokens,
                            input_price_per_1k=(
                                llm.config.chat_input_price_per_1k
                            ),
                            output_price_per_1k=(
                                llm.config.chat_output_price_per_1k
                            ),
                            task="chat",
                        )
                    result = {
                        "type": "follow_up",
                        "llm_answer": response.content,
                        "llm_usage": response.usage_dict(),
                        "mode": "knowledge",
                    }
                    result["trace"] = recorder.to_dict()
                    return result
                except Exception:
                    pass

            # LLM 不可用或失败时：若检索到了知识，直接给出知识资料
            if knowledge_text:
                fallback = (
                    "以下是与你的问题相关的知识资料：\n\n"
                    + "\n\n".join(e.content for e in entries)
                )
                return {
                    "type": "follow_up",
                    "message": fallback,
                    "mode": "knowledge",
                    "trace": recorder.to_dict(),
                }

            return {
                "type": "follow_up",
                "message": "请具体描述你想了解的内容，比如："
                           "'解释一下样本A的风险' 或 '有什么干预建议'。",
                "mode": "knowledge",
                "trace": recorder.to_dict(),
            }

        # 无历史，首次咨询 → 引导上传
        return {
            "type": "guidance",
            "message": "请上传甲基化数据以开始分析。",
            "options": [
                {
                    "type": "methylation",
                    "description": "上传甲基化数据 → 精确的生物学年龄预测",
                },
            ],
            "mode": "knowledge",
            "trace": recorder.to_dict(),
        }

    async def _run_agent_path(
        self,
        ctx: AgentContext,
        recorder: TraceRecorder,
    ) -> Optional[Dict[str, Any]]:
        """有界 LangChain agent；不可用或失败返回 None，由调用方回退。"""
        try:
            from agent.langchain_agent import is_agent_available, run_agent
        except Exception:
            return None

        if not is_agent_available():
            return None

        try:
            with recorder.step(tool_name="agent_tools"):
                result = await run_agent(
                    user_input=ctx.user_input,
                    memory=ctx.memory,
                    tool_ctx=ToolContext(memory=ctx.memory),
                    registry=self.tools,
                    recorder=recorder,
                )
        except Exception as e:
            print(f"Agent path failed ({type(e).__name__}), using fallback")
            return None

        if not result or not result.get("answer"):
            return None

        return {
            "type": "follow_up",
            "llm_answer": result["answer"],
            "llm_usage": {
                "task": "agent",
                "rounds": result.get("rounds", 0),
                "total_tokens": result.get("tokens", 0),
            },
            "agent": {
                "rounds": result.get("rounds", 0),
                "tool_calls": result.get("tool_calls", []),
                "forced": result.get("forced", False),
            },
            "mode": "knowledge",
            "trace": recorder.to_dict(),
        }

    def _build_analysis_data(self, ctx: AgentContext) -> dict:
        """构建供 LLM 使用的结构化分析数据。"""
        data = {
            "mode": ctx.mode.value,
            "has_methylation": ctx.has_methylation,
            "tool_results": {},
        }

        for name, tr in ctx.tool_results.items():
            if isinstance(tr.data, pd.DataFrame):
                data["tool_results"][name] = tr.data.to_dict(orient="records")
            else:
                data["tool_results"][name] = tr.data

        return data

    async def _enrich_with_knowledge(
        self,
        analysis_data: dict,
        recorder: TraceRecorder,
        questionnaire_store: Optional[Any] = None,
        tool_ctx: Optional[ToolContext] = None,
        row: Optional[dict] = None,
    ) -> None:
        """检索知识条目并写入 analysis_data：风险档位条目 + 问卷画像条目。

        传入 row 时按该样本检索；否则退化到第一个样本（保持旧行为）。
        """
        if row is None:
            meth_data = analysis_data.get("tool_results", {}).get(
                "methylation_clock"
            )
            rows = [meth_data] if isinstance(meth_data, dict) else (meth_data or [])
            if not rows or not isinstance(rows[0], dict):
                return
            row = rows[0]

        tool_ctx = tool_ctx or ToolContext(
            questionnaire_store=questionnaire_store,
            analysis_data=analysis_data,
        )
        risk = row.get("Risk_Level", "")
        gap_str = row.get("Age_Gap", "")
        gap = float(gap_str) if isinstance(gap_str, (int, float)) else 0.0

        with recorder.step(tool_name="search_knowledge_by_risk"):
            entries = await self.tools.execute(
                "search_knowledge_by_risk",
                {"age_gap": gap, "risk_level": risk},
                tool_ctx,
            )

        # 问卷画像：同一年龄差，按个人情况差异化
        sample_id = (
            row.get("Sample_ID") or row.get("SampleID") or row.get("sample_id") or ""
        )
        if questionnaire_store is not None and sample_id:
            with recorder.step(tool_name="get_questionnaire"):
                q = await self.tools.execute(
                    "get_questionnaire",
                    {"sample_id": str(sample_id)},
                    tool_ctx,
                )
            if q is not None:
                personal_query = build_personal_query(q)
                if personal_query:
                    with recorder.step(tool_name="search_knowledge"):
                        personal = await self.tools.execute(
                            "search_knowledge",
                            {
                                "query": personal_query,
                                "max_results": 2,
                            },
                            tool_ctx,
                        )
                    entries = _merge_entries(entries, personal)

        if entries:
            analysis_data["knowledge_entries"] = entries
            analysis_data["knowledge_text"] = format_knowledge_reply(entries)

    def _update_questionnaire_facts(
        self,
        memory: Optional[Any],
        analysis_data: dict,
        questionnaire_store: Optional[Any],
    ) -> None:
        if memory is None or questionnaire_store is None:
            return
        meth_data = analysis_data.get("tool_results", {}).get(
            "methylation_clock"
        )
        if isinstance(meth_data, dict):
            rows = [meth_data]
        elif isinstance(meth_data, list):
            rows = meth_data
        else:
            rows = []
        if not rows:
            return
        row = rows[0]
        sample_id = (
            row.get("Sample_ID")
            or row.get("SampleID")
            or row.get("sample_id")
        )
        if not sample_id:
            return
        q = questionnaire_store.get(str(sample_id))
        if q is not None:
            memory.update_questionnaire(
                q.model_dump(exclude_none=True, exclude={"sample_id"})
            )

    async def _generate_report(
        self,
        ctx: AgentContext,
        recorder: TraceRecorder,
        questionnaire_store: Optional[Any] = None,
    ) -> Dict[str, Any]:
        """生成最终报告。

        流程：构建数据 → 检索知识库（含问卷个性化）→ LLM报告（可选）→ 返回。
        """
        analysis_data = self._build_analysis_data(ctx)
        tool_ctx = ToolContext(
            questionnaire_store=questionnaire_store,
            memory=ctx.memory,
            analysis_data=analysis_data,
        )

        # 1. 从预测结果提取年龄加速和风险等级，检索知识库（含问卷个性化）
        await self._enrich_with_knowledge(
            analysis_data, recorder, questionnaire_store, tool_ctx
        )
        self._update_questionnaire_facts(
            ctx.memory, analysis_data, questionnaire_store
        )

        # 2. 尝试 LLM 报告（含 grounding 校验，失败自动降级模板）
        await self._generate_llm_report(analysis_data, ctx.user_input, recorder)

        analysis_data["type"] = "prediction_result"
        analysis_data["versions"] = get_versions()
        analysis_data["trace"] = recorder.to_dict()
        return analysis_data

    async def _generate_llm_report(
        self,
        analysis_data: dict,
        user_input: str,
        recorder: TraceRecorder,
    ) -> None:
        """尝试生成 LLM 报告；任何失败（含 grounding 校验不过）都降级到模板。"""
        llm = get_llm_client()
        if not llm.is_available():
            analysis_data["report_source"] = "template"
            get_metrics().record_report_source("template")
            return
        usage: Dict[str, Any] = {}
        try:
            with recorder.step(tool_name="llm_report"):
                llm_report = await llm.generate_report(
                    analysis_data=analysis_data,
                    user_input=user_input,
                    usage_sink=usage,
                )
            analysis_data["llm_report"] = llm_report
            analysis_data["report_source"] = "llm"
            get_metrics().record_report_source("llm")
        except Exception as e:
            # 不打印异常详情，避免用户数据进入日志
            print(
                f"LLM report failed ({type(e).__name__}), using template"
            )
            if isinstance(e, GroundingError):
                get_metrics().record_grounding_failure(
                    getattr(e, "reason", "mismatch")
                )
            analysis_data["report_source"] = "template"
            get_metrics().record_report_source("template")
        finally:
            if usage:
                analysis_data["llm_usage"] = usage
