"""
工具调用回归评估。

验证不同意图是否触发预期的工具序列，防止编排重构后工具漏调/错调。
不需要 API Key：LLM 不可用时报告自动走模板，工具链仍然执行。

用法:
    python -m eval.tool_evaluator
"""

import asyncio
import os
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional

_root = Path(__file__).resolve().parent.parent
if str(_root) not in sys.path:
    sys.path.insert(0, str(_root))

# 评估强制走模板，避免依赖外部 LLM
os.environ["LLM_API_KEY"] = ""

from agent.memory import ConversationMemory
from agent.orchestrator import AgentOrchestrator
from app.questionnaire import Questionnaire, QuestionnaireStore
from app.utils import generate_demo, read_input_file


@dataclass
class ToolScenario:
    name: str
    user_input: str
    data_kind: str  # demo / existing / none
    expected_tools: List[str]
    with_questionnaire: bool = False
    memory_turns: int = 0


SCENARIOS = [
    ToolScenario(
        name="demo_prediction",
        user_input="分析我的数据",
        data_kind="demo",
        expected_tools=["predict_bio_age", "search_knowledge_by_risk"],
    ),
    ToolScenario(
        name="demo_with_questionnaire",
        user_input="结合我的生活方式分析",
        data_kind="demo",
        expected_tools=[
            "predict_bio_age",
            "search_knowledge_by_risk",
            "get_questionnaire",
            "search_knowledge",
        ],
        with_questionnaire=True,
    ),
    ToolScenario(
        name="existing_results_interpretation",
        user_input="解读这个结果",
        data_kind="existing",
        expected_tools=["search_knowledge_by_risk"],
    ),
    ToolScenario(
        name="followup_knowledge",
        user_input="吸烟会影响生物学年龄吗",
        data_kind="none",
        expected_tools=["search_knowledge"],
        memory_turns=2,
    ),
    ToolScenario(
        name="no_data_guidance",
        user_input="你好",
        data_kind="none",
        expected_tools=[],
    ),
]


def _build_data(kind: str):
    if kind == "demo":
        buf = generate_demo()
        return read_input_file(buf.getvalue(), "demo.xlsx"), None
    if kind == "existing":
        return None, [{
            "Sample_ID": "S1",
            "Chronological_Age": 45,
            "Predicted_Age": 47.5,
            "Age_Gap": 2.5,
            "Risk_Level": "medium risk",
        }]
    return None, None


def _build_memory(turns: int) -> Optional[ConversationMemory]:
    if turns <= 0:
        return None
    memory = ConversationMemory()
    for i in range(turns):
        memory.add_turn(f"问题{i + 1}", f"回答{i + 1}")
    return memory


async def run_scenario(agent: AgentOrchestrator, scenario: ToolScenario) -> Dict[str, Any]:
    methylation, existing = _build_data(scenario.data_kind)
    memory = _build_memory(scenario.memory_turns)
    store = QuestionnaireStore()
    if scenario.with_questionnaire:
        store.save(Questionnaire(
            sample_id="Demo_Sample_01",
            smoking="current",
            sleep="poor",
        ))

    result = await agent.run(
        user_input=scenario.user_input,
        methylation_data=methylation,
        memory=memory,
        existing_results=existing,
        questionnaire_store=store,
    )
    actual = set(result.get("trace", {}).get("tool_usage", {}).keys())
    expected = set(scenario.expected_tools)
    missing = expected - actual
    return {
        "name": scenario.name,
        "passed": not missing,
        "expected": sorted(expected),
        "actual": sorted(actual),
        "missing": sorted(missing),
    }


def main() -> None:
    agent = AgentOrchestrator()
    results = [asyncio.run(run_scenario(agent, s)) for s in SCENARIOS]
    passed = sum(1 for r in results if r["passed"])
    for r in results:
        status = "PASS" if r["passed"] else "FAIL"
        print(f"[{status}] {r['name']} expected={r['expected']} actual={r['actual']}")
    print(f"\nTool eval: {passed}/{len(results)} passed")
    sys.exit(0 if passed == len(results) else 1)


if __name__ == "__main__":
    main()
