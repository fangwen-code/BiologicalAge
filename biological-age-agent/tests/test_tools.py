"""Tool Registry：注册、校验、未知工具、超时。"""

import asyncio

import pytest
from pydantic import BaseModel

from app.tools import (
    ToolContext,
    ToolInputError,
    ToolNotFoundError,
    ToolRegistry,
    ToolSpec,
    ToolTimeoutError,
    build_default_registry,
)


class EchoInput(BaseModel):
    value: int


class EmptyInput(BaseModel):
    pass


async def echo(payload: EchoInput, ctx: ToolContext):
    return payload.value


async def slow(payload: BaseModel, ctx: ToolContext):
    await asyncio.sleep(0.05)
    return "late"


def test_default_registry_contains_expected_tools():
    registry = build_default_registry()
    assert set(registry.names()) == {
        "predict_bio_age",
        "search_knowledge",
        "search_knowledge_by_risk",
        "get_questionnaire",
        "compare_with_last_analysis",
    }


def test_unknown_tool_raises():
    registry = ToolRegistry()
    with pytest.raises(ToolNotFoundError):
        asyncio.run(registry.execute("missing", {}))


def test_invalid_input_raises_tool_input_error():
    registry = ToolRegistry()
    registry.register(ToolSpec(
        name="echo",
        description="echo",
        input_model=EchoInput,
        handler=echo,
    ))
    with pytest.raises(ToolInputError):
        asyncio.run(registry.execute("echo", {"value": "not-an-int"}))


def test_tool_timeout():
    registry = ToolRegistry()
    registry.register(ToolSpec(
        name="slow",
        description="slow",
        input_model=EmptyInput,
        handler=slow,
        timeout_sec=0.01,
    ))
    with pytest.raises(ToolTimeoutError):
        asyncio.run(registry.execute("slow", {}))


def test_compare_requires_two_analyses():
    from agent.memory import ConversationMemory

    registry = build_default_registry()
    memory = ConversationMemory()
    memory.update_analysis([
        {"Sample_ID": "S1", "Predicted_Age": 41.0, "Risk_Level": "lower risk"}
    ])
    result = asyncio.run(registry.execute(
        "compare_with_last_analysis", {}, ToolContext(memory=memory)
    ))
    assert result["ok"] is False
    assert result["error"] == "NO_PREVIOUS_ANALYSIS"


def test_compare_returns_delta_and_caveats():
    from agent.memory import ConversationMemory

    registry = build_default_registry()
    memory = ConversationMemory()
    memory.update_analysis([
        {
            "Sample_ID": "S1",
            "Predicted_Age": 41.0,
            "Risk_Level": "lower risk",
            "Data_Quality": "A",
        }
    ])
    memory.update_analysis([
        {
            "Sample_ID": "S1",
            "Predicted_Age": 44.0,
            "Risk_Level": "medium risk",
            "Data_Quality": "C",
        }
    ])

    result = asyncio.run(registry.execute(
        "compare_with_last_analysis", {}, ToolContext(memory=memory)
    ))
    assert result["ok"] is True
    assert result["delta"]["mean_predicted_age"] == 3.0
    assert result["per_sample"]["S1"]["delta"] == 3.0
    assert result["risk_changes"][0]["after"] == "medium risk"
    assert any("数据质量不同" in c for c in result["caveats"])


def test_tool_executes_with_context():
    registry = ToolRegistry()
    registry.register(ToolSpec(
        name="echo",
        description="echo",
        input_model=EchoInput,
        handler=echo,
    ))
    assert asyncio.run(
        registry.execute("echo", {"value": 7}, ToolContext())
    ) == 7
