"""
分层记忆系统。

- 短期记忆：保留最近 5 轮原始对话
- 压缩记忆：超过 5 轮后压缩为摘要
- 用户档案：持久化存储，不因压缩丢失
"""

import json
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional

from pydantic import BaseModel, Field


class LastAnalysis(BaseModel):
    """最近一次分析的确定性事实；关键数字只认这里。"""

    analysis_id: str = ""
    sample_ids: List[str] = Field(default_factory=list)
    predicted_ages: Dict[str, float] = Field(default_factory=dict)
    risk_levels: Dict[str, str] = Field(default_factory=dict)
    imputed_count: int = 0
    is_demo: bool = False


class SessionFacts(BaseModel):
    """结构化会话事实槽位，不参与 LLM 摘要压缩。"""

    last_analysis: Optional[LastAnalysis] = None
    questionnaire_summary: Dict[str, str] = Field(default_factory=dict)
    pending_confirmation: Dict[str, Any] = Field(default_factory=dict)


@dataclass
class UserProfile:
    """用户持久化档案。"""
    user_id: str
    baseline_age: Optional[float] = None
    history_analyses: List[Dict[str, Any]] = field(default_factory=list)
    preferences: Dict[str, Any] = field(default_factory=dict)


@dataclass
class ConversationTurn:
    """单轮对话记录。"""
    user_input: str
    agent_output: str
    timestamp: float
    analysis_type: Optional[str] = None
    feedback: Optional[str] = None  # "positive" / "negative" / None


class ConversationMemory:
    """分层对话记忆。

    使用方式:
        memory = ConversationMemory(max_raw_rounds=5)
        memory.add_turn(user_msg, agent_msg)

        # 获取提供给 LLM 的上下文
        context = memory.get_context()
    """

    def __init__(self, max_raw_rounds: int = 5):
        self.max_raw_rounds = max_raw_rounds
        self._raw_turns: List[ConversationTurn] = []
        self._summary: str = ""
        self.profile: Optional[UserProfile] = None
        self.facts = SessionFacts()

    def update_analysis(
        self,
        rows: List[Dict[str, Any]],
        analysis_id: str = "",
    ) -> None:
        """从预测结果中确定性抽取 L2 事实槽位。"""
        if not rows:
            return
        sample_ids: List[str] = []
        ages: Dict[str, float] = {}
        risks: Dict[str, str] = {}
        imputed = 0
        is_demo = False

        for row in rows:
            sid = str(
                row.get("Sample_ID")
                or row.get("SampleID")
                or row.get("sample_id")
                or ""
            ).strip()
            if not sid:
                continue
            sample_ids.append(sid)
            age = row.get("Predicted_Age")
            if isinstance(age, (int, float)):
                ages[sid] = float(age)
            risk = row.get("Risk_Level")
            if risk:
                risks[sid] = str(risk)
            imputed += int(row.get("Imputed_CpGs", 0) or 0)
            is_demo = is_demo or bool(row.get("Is_Demo"))

        self.facts.last_analysis = LastAnalysis(
            analysis_id=analysis_id,
            sample_ids=sample_ids,
            predicted_ages=ages,
            risk_levels=risks,
            imputed_count=imputed,
            is_demo=is_demo,
        )

    def update_questionnaire(self, summary: Dict[str, Any]) -> None:
        clean = {
            str(k): str(v)
            for k, v in (summary or {}).items()
            if v is not None and str(v).strip()
        }
        self.facts.questionnaire_summary = clean

    def facts_text(self) -> str:
        if (
            self.facts.last_analysis is None
            and not self.facts.questionnaire_summary
        ):
            return ""
        return json.dumps(
            self.facts.model_dump(mode="json"),
            ensure_ascii=False,
        )

    def add_turn(
        self,
        user_input: str,
        agent_output: str,
        analysis_type: Optional[str] = None,
    ) -> None:
        """添加一轮对话，超限时自动压缩。"""
        import time

        self._raw_turns.append(ConversationTurn(
            user_input=user_input,
            agent_output=agent_output,
            timestamp=time.time(),
            analysis_type=analysis_type,
        ))

        if len(self._raw_turns) >= self.max_raw_rounds:
            self._compress()

    def _compress(self) -> None:
        """将原始对话压缩为摘要。"""
        # 当前用简单截断策略，后续可接入 LLM 压缩
        compressed = []
        for turn in self._raw_turns:
            compressed.append(
                f"User: {turn.user_input[:100]} | "
                f"Agent: {turn.agent_output[:200]}"
            )

        new_summary = "\n".join(compressed)

        if self._summary:
            self._summary = f"{self._summary}\n{new_summary}"
        else:
            self._summary = new_summary

        self._raw_turns.clear()

    def get_context(self) -> List[Dict[str, str]]:
        """获取供 LLM 使用的上下文消息列表。

        优先级：结构化事实 > 摘要 > 最近原文。
        """
        context = []

        facts = self.facts_text()
        if facts:
            context.append({
                "role": "system",
                "content": f"结构化事实（以此为准）：\n{facts}",
            })

        if self._summary:
            context.append({
                "role": "system",
                "content": f"History summary:\n{self._summary}",
            })

        for turn in self._raw_turns:
            context.append({"role": "user", "content": turn.user_input})
            context.append({"role": "assistant", "content": turn.agent_output})

        return context

    @property
    def turn_count(self) -> int:
        """当前原始对话轮数。"""
        return len(self._raw_turns)

    @property
    def is_compressed(self) -> bool:
        """是否已发生压缩。"""
        return bool(self._summary)

    def get_last_turn(self) -> Optional[ConversationTurn]:
        """获取最后一轮原始对话（用于反馈绑定）。"""
        if self._raw_turns:
            return self._raw_turns[-1]
        return None

    def set_feedback(self, rating: str) -> bool:
        """给最后一轮对话打反馈标记。"""
        turn = self.get_last_turn()
        if turn is None:
            return False
        if rating not in ("positive", "negative"):
            return False
        turn.feedback = rating
        return True
