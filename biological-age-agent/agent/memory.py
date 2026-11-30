"""
分层记忆系统。

- 短期记忆：保留最近 5 轮原始对话
- 压缩记忆：超过 5 轮后压缩为摘要
- 用户档案：持久化存储，不因压缩丢失
"""

import json
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional

from pydantic import BaseModel, Field

MAX_ANALYSES = 10


def _now_iso() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


class AnalysisSummary(BaseModel):
    """一次分析的确定性事实；关键数字只认这里。"""

    analysis_id: str = ""
    created_at: str = ""
    sample_ids: List[str] = Field(default_factory=list)
    predicted_ages: Dict[str, float] = Field(default_factory=dict)
    risk_levels: Dict[str, str] = Field(default_factory=dict)
    imputed_count: int = 0
    quality_grade: str = ""
    is_demo: bool = False

    @property
    def mean_predicted_age(self) -> Optional[float]:
        if not self.predicted_ages:
            return None
        return round(
            sum(self.predicted_ages.values()) / len(self.predicted_ages), 1
        )


# 兼容旧引用
LastAnalysis = AnalysisSummary


class SessionFacts(BaseModel):
    """结构化会话事实槽位，不参与 LLM 摘要压缩。

    一个会话只绑定一个样本；切换样本会清空样本级事实。
    """

    sample_id: str = ""
    # 服务端记录待选择的 upload_id，不依赖前端回传
    pending_upload_id: str = ""
    analyses: List[AnalysisSummary] = Field(default_factory=list)
    questionnaire_summary: Dict[str, str] = Field(default_factory=dict)
    pending_confirmation: Dict[str, Any] = Field(default_factory=dict)

    @property
    def last_analysis(self) -> Optional[AnalysisSummary]:
        """唯一事实源：analyses 的最后一条。"""
        return self.analyses[-1] if self.analyses else None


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

    def bind_sample(self, sample_id: str) -> bool:
        """绑定会话样本；切换样本时清空样本级事实。

        Returns:
            True 表示发生了样本切换（事实已清空）。
        """
        sample_id = str(sample_id or "").strip()
        if not sample_id:
            return False
        if self.facts.sample_id == sample_id:
            return False
        switched = bool(self.facts.sample_id)
        self.facts.sample_id = sample_id
        if switched:
            self.facts.analyses = []
            self.facts.pending_confirmation = {}
            self.facts.questionnaire_summary = {}
        return switched

    def update_analysis(
        self,
        rows: List[Dict[str, Any]],
        analysis_id: str = "",
        quality_grade: str = "",
    ) -> None:
        """从预测结果中确定性抽取 L2 事实槽位（追加到历史）。"""
        if not rows:
            return
        sample_ids: List[str] = []
        ages: Dict[str, float] = {}
        risks: Dict[str, str] = {}
        imputed = 0
        is_demo = False
        grade = quality_grade

        for row in rows:
            sid = str(
                row.get("Sample_ID")
                or row.get("SampleID")
                or row.get("sample_id")
                or ""
            ).strip()
            if not sid:
                continue
            # 会话已绑定样本时，忽略其他样本的行，避免事实混用
            if self.facts.sample_id and sid != self.facts.sample_id:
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
            if not grade:
                grade = str(row.get("Data_Quality") or "")

        if not sample_ids:
            return
        # sample_id 只由 bind_sample 显式设置；这里不自动绑定，
        # 否则第二次分析会被守卫逻辑误判为“其他样本”而丢弃。

        self.facts.analyses.append(AnalysisSummary(
            analysis_id=analysis_id or f"an_{len(self.facts.analyses) + 1}",
            created_at=_now_iso(),
            sample_ids=sample_ids,
            predicted_ages=ages,
            risk_levels=risks,
            imputed_count=imputed,
            quality_grade=grade,
            is_demo=is_demo,
        ))
        if len(self.facts.analyses) > MAX_ANALYSES:
            self.facts.analyses = self.facts.analyses[-MAX_ANALYSES:]

    def set_pending_confirmation(self, payload: Dict[str, Any]) -> None:
        """记录待用户确认的填充请求，供下一轮续接。"""
        self.facts.pending_confirmation = {
            **(payload or {}),
            "created_at": _now_iso(),
        }

    def clear_pending_confirmation(self) -> None:
        self.facts.pending_confirmation = {}

    def update_questionnaire(self, summary: Dict[str, Any]) -> None:
        clean = {
            str(k): str(v)
            for k, v in (summary or {}).items()
            if v is not None and str(v).strip()
        }
        self.facts.questionnaire_summary = clean

    def facts_text(self, max_analyses: int = 2) -> str:
        """注入 LLM 的结构化事实。

        只带最近 max_analyses 条分析，控制 token；对比工具读的是完整列表。
        """
        if (
            not self.facts.analyses
            and not self.facts.questionnaire_summary
        ):
            return ""
        payload = {
            "sample_id": self.facts.sample_id,
            "last_analysis": (
                self.facts.analyses[-1].model_dump(mode="json")
                if self.facts.analyses
                else None
            ),
            "recent_analyses": [
                a.model_dump(mode="json")
                for a in self.facts.analyses[-max_analyses:]
            ],
            "questionnaire_summary": self.facts.questionnaire_summary,
            "pending_confirmation": self.facts.pending_confirmation,
        }
        return json.dumps(payload, ensure_ascii=False)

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
