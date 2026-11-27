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
from dataclasses import dataclass
from typing import Any, Awaitable, Callable, Dict, List, Optional

from pydantic import BaseModel, ValidationError

from agent.knowledge_tool import search_knowledge, search_knowledge_by_risk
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
            raise ToolInputError(name, detail) from e

        try:
            return await asyncio.wait_for(
                spec.handler(args, context or ToolContext()),
                timeout=spec.timeout_sec,
            )
        except asyncio.TimeoutError as e:
            raise ToolTimeoutError(name, spec.timeout_sec) from e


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
        description="按 sample_id 读取生活方式问卷摘要。",
        input_model=QuestionnaireInput,
        handler=_get_questionnaire,
        timeout_sec=2.0,
        idempotent=True,
        side_effects=False,
    ))
    return registry
