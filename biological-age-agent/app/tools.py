"""
类型化工具层（Tool Registry）。

目标：
- 把现有预测/检索/问卷等能力封装成统一 ToolSpec；
- Pydantic 校验入参，统一超时与错误类型；
- 编排层只依赖 Registry，不直接绑定具体函数；
- 不引入自由代码执行，也不依赖 FC；后续可在 Agent 路径上复用。

工具参数只接受业务 ID/查询词，不接受原始甲基化矩阵。
"""

import asyncio
import json
from dataclasses import dataclass
from typing import Any, Awaitable, Callable, Dict, List, Optional

from pydantic import BaseModel, ValidationError

from agent.knowledge_tool import search_knowledge, search_knowledge_by_risk
from app.metrics import get_metrics
from app.model import predict_bio_age


class ToolError(Exception):
    """工具层异常基类。"""


class ToolNotFoundError(ToolError):
    def __init__(self, name: str):
        super().__init__(f"Unknown tool: {name}")


class ToolInputError(ToolError):
    def __init__(self, name: str, detail: str):
        super().__init__(f"Invalid input for {name}: {detail}")


class ToolTimeoutError(ToolError):
    def __init__(self, name: str, timeout_sec: float):
        super().__init__(f"Tool {name} timed out after {timeout_sec}s")


@dataclass
class ToolContext:
    """一次编排内的上下文；不序列化、不传给 LLM。"""

    methylation_data: Any = None
    questionnaire_store: Any = None
    memory: Any = None
    analysis_data: Optional[Dict[str, Any]] = None


class PredictInput(BaseModel):
    fill_missing: Optional[bool] = None


class KnowledgeInput(BaseModel):
    query: str
    max_results: int = 3


class RiskKnowledgeInput(BaseModel):
    age_gap: float
    risk_level: str
    max_results: int = 2


class QuestionnaireInput(BaseModel):
    sample_id: str


class CompareInput(BaseModel):
    """留空表示使用最近两次分析。"""

    analysis_id_a: str = ""
    analysis_id_b: str = ""


class EvidenceInput(BaseModel):
    """外部文献检索；query 必须是通用检索词。"""

    query: str
    max_results: int = 3


@dataclass
class ToolSpec:
    name: str
    description: str
    input_model: type[BaseModel]
    handler: Callable[[BaseModel, ToolContext], Awaitable[Any]]
    timeout_sec: float = 30.0
    idempotent: bool = True
    side_effects: bool = False


class ToolRegistry:
    """工具注册与执行。"""

    def __init__(self) -> None:
        self._tools: Dict[str, ToolSpec] = {}

    def register(self, spec: ToolSpec) -> None:
        if spec.name in self._tools:
            raise ValueError(f"Tool already registered: {spec.name}")
        self._tools[spec.name] = spec

    def get(self, name: str) -> ToolSpec:
        spec = self._tools.get(name)
        if spec is None:
            raise ToolNotFoundError(name)
        return spec

    def list_specs(self) -> List[ToolSpec]:
        return list(self._tools.values())

    def names(self) -> List[str]:
        return list(self._tools.keys())

    async def execute(
        self,
        name: str,
        payload: Dict[str, Any],
        context: Optional[ToolContext] = None,
    ) -> Any:
        spec = self.get(name)
        try:
            args = spec.input_model(**payload)
        except ValidationError as e:
            # 只暴露字段级信息，不回显整段原始 payload
            detail = "; ".join(
                f"{'.'.join(str(x) for x in err['loc'])}: {err['msg']}"
                for err in e.errors()
            )
            get_metrics().record_tool_call(name, "error")
            raise ToolInputError(name, detail) from e

        try:
            result = await asyncio.wait_for(
                spec.handler(args, context or ToolContext()),
                timeout=spec.timeout_sec,
            )
        except asyncio.TimeoutError as e:
            get_metrics().record_tool_call(name, "error")
            raise ToolTimeoutError(name, spec.timeout_sec) from e
        except Exception:
            get_metrics().record_tool_call(name, "error")
            raise
        get_metrics().record_tool_call(name, "success")
        return result


async def _predict_bio_age(payload: PredictInput, ctx: ToolContext) -> Any:
    if ctx.methylation_data is None:
        raise ToolInputError("predict_bio_age", "methylation_data is missing")
    return await asyncio.to_thread(
        predict_bio_age, ctx.methylation_data, payload.fill_missing
    )


async def _search_knowledge(payload: KnowledgeInput, ctx: ToolContext) -> Any:
    return search_knowledge(payload.query, max_results=payload.max_results)


async def _search_knowledge_by_risk(
    payload: RiskKnowledgeInput, ctx: ToolContext
) -> Any:
    return search_knowledge_by_risk(
        payload.age_gap,
        payload.risk_level,
        max_results=payload.max_results,
    )


async def _get_questionnaire(
    payload: QuestionnaireInput, ctx: ToolContext
) -> Any:
    if ctx.questionnaire_store is None:
        return None
    return ctx.questionnaire_store.get(payload.sample_id)


def sanitize_evidence_query(query: str, memory: Any) -> str:
    """外部检索只保留通用词：剔除会话里出现过的样本编号。"""
    text = " ".join(str(query or "").split())
    if memory is not None:
        facts = getattr(memory, "facts", None)
        known = set()
        bound = getattr(facts, "sample_id", "") if facts else ""
        if bound:
            known.add(str(bound))
        for item in list(getattr(facts, "analyses", []) or []):
            known.update(str(sid) for sid in item.sample_ids)
        for sid in sorted(known, key=len, reverse=True):
            if sid and sid in text:
                text = text.replace(sid, " ")
    return " ".join(text.split())


async def _search_evidence(payload: EvidenceInput, ctx: ToolContext) -> Any:
    from agent.mcp_client import search_pubmed

    query = sanitize_evidence_query(payload.query, ctx.memory)
    if not query:
        return {
            "ok": False,
            "error": "QUERY_EMPTY",
            "message": "请提供通用检索词（不要包含样本编号）。",
        }
    raw = await search_pubmed(
        query, max_results=payload.max_results
    )
    try:
        parsed = json.loads(raw)
    except json.JSONDecodeError:
        return {"ok": False, "error": "BAD_PAYLOAD"}
    if isinstance(parsed, dict) and parsed.get("error"):
        return {"ok": False, **parsed}
    return {"ok": True, "query": query, "results": parsed.get("results", [])}


async def _compare_analyses(
    payload: CompareInput, ctx: ToolContext
) -> Any:
    """对比两次分析；无历史时返回结构化错误，不编造。"""
    facts = getattr(ctx.memory, "facts", None) if ctx.memory else None
    analyses = list(getattr(facts, "analyses", []) or [])
    if len(analyses) < 2:
        return {
            "ok": False,
            "error": "NO_PREVIOUS_ANALYSIS",
            "message": "当前会话少于两次分析，无法对比。请先完成两次分析。",
        }

    def resolve(analysis_id: str, fallback: Any) -> Any:
        if not analysis_id:
            return fallback
        for item in analyses:
            if item.analysis_id == analysis_id:
                return item
        return fallback

    a = resolve(payload.analysis_id_a, analyses[-2])
    b = resolve(payload.analysis_id_b, analyses[-1])
    if a.analysis_id == b.analysis_id:
        return {
            "ok": False,
            "error": "SAME_ANALYSIS",
            "message": "两次分析指同一条记录，无法对比。",
        }
    if set(a.sample_ids) != set(b.sample_ids):
        return {
            "ok": False,
            "error": "SAMPLE_MISMATCH",
            "message": "两次分析不是同一个样本，不可直接比较。",
            "samples_a": a.sample_ids,
            "samples_b": b.sample_ids,
        }

    common = [s for s in a.predicted_ages if s in b.predicted_ages]
    per_sample = {
        s: {
            "before": a.predicted_ages[s],
            "after": b.predicted_ages[s],
            "delta": round(b.predicted_ages[s] - a.predicted_ages[s], 1),
        }
        for s in common
    }
    risk_changes = [
        {
            "sample_id": s,
            "before": a.risk_levels.get(s, ""),
            "after": b.risk_levels.get(s, ""),
        }
        for s in common
        if a.risk_levels.get(s)
        and b.risk_levels.get(s)
        and a.risk_levels[s] != b.risk_levels[s]
    ]

    mean_a = a.mean_predicted_age
    mean_b = b.mean_predicted_age
    caveats: List[str] = []
    if a.is_demo or b.is_demo:
        caveats.append("包含演示模式数据，数值不可用于真实比较。")
    if (
        a.quality_grade
        and b.quality_grade
        and a.quality_grade != b.quality_grade
    ):
        caveats.append(
            f"两次数据质量不同（{a.quality_grade} vs {b.quality_grade}），"
            "差值仅供参考。"
        )
    if not common:
        caveats.append("两次分析没有共同样本，仅比较整体均值。")

    return {
        "ok": True,
        "a": {
            "analysis_id": a.analysis_id,
            "created_at": a.created_at,
            "mean_predicted_age": mean_a,
            "quality_grade": a.quality_grade,
        },
        "b": {
            "analysis_id": b.analysis_id,
            "created_at": b.created_at,
            "mean_predicted_age": mean_b,
            "quality_grade": b.quality_grade,
        },
        "delta": {
            "mean_predicted_age": (
                round(mean_b - mean_a, 1)
                if mean_a is not None and mean_b is not None
                else None
            )
        },
        "per_sample": per_sample,
        "risk_changes": risk_changes,
        "caveats": caveats,
    }


def build_default_registry() -> ToolRegistry:
    registry = ToolRegistry()
    registry.register(ToolSpec(
        name="predict_bio_age",
        description="基于甲基化矩阵预测生物学年龄；输入 fill_missing 确认策略。",
        input_model=PredictInput,
        handler=_predict_bio_age,
        timeout_sec=60.0,
        idempotent=True,
        side_effects=False,
    ))
    registry.register(ToolSpec(
        name="search_knowledge",
        description="按关键词检索衰老科学知识条目。",
        input_model=KnowledgeInput,
        handler=_search_knowledge,
        timeout_sec=5.0,
        idempotent=True,
        side_effects=False,
    ))
    registry.register(ToolSpec(
        name="search_knowledge_by_risk",
        description="按年龄加速值和风险等级检索知识条目。",
        input_model=RiskKnowledgeInput,
        handler=_search_knowledge_by_risk,
        timeout_sec=5.0,
        idempotent=True,
        side_effects=False,
    ))
    registry.register(ToolSpec(
        name="get_questionnaire",
        description=(
            "按 sample_id 读取生活方式问卷摘要。"
            "仅在问卷摘要不在会话事实中、或用户指向其他样本时调用。"
        ),
        input_model=QuestionnaireInput,
        handler=_get_questionnaire,
        timeout_sec=2.0,
        idempotent=True,
        side_effects=False,
    ))
    registry.register(ToolSpec(
        name="compare_with_last_analysis",
        description=(
            "对比两次分析的预测年龄与风险变化。"
            "当用户询问“比上次有没有变化/进展”且会话中至少两次分析时使用；"
            "没有历史分析时不要调用。"
        ),
        input_model=CompareInput,
        handler=_compare_analyses,
        timeout_sec=2.0,
        idempotent=True,
        side_effects=False,
    ))
    registry.register(ToolSpec(
        name="search_evidence",
        description=(
            "检索 PubMed 外部文献证据，返回标题/期刊/年份/DOI。"
            "query 必须是通用英文检索词，禁止包含样本编号、姓名或年龄。"
        ),
        input_model=EvidenceInput,
        handler=_search_evidence,
        timeout_sec=25.0,
        idempotent=True,
        side_effects=False,
    ))
    return registry
