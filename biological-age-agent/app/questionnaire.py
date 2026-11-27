"""
生活方式问卷 —— 结构化收集用户个人情况，用于个性化建议。

设计动机：同一个年龄加速值的人，实际情况可能不同（吸烟/压力/睡眠等），
建议应该差异化。问卷按 sample_id 关联具体样本，答案映射为知识库检索关键词，
Agent 生成报告时把命中条目并入建议，实现确定性的个性化——
不依赖 LLM 猜测，全部是知识库里的真实条目。

问卷答案用受控枚举（pattern 校验），避免自由文本产生脏数据。
"""

from typing import Dict, Optional

from pydantic import BaseModel, Field


class Questionnaire(BaseModel):
    """结构化生活方式问卷（字段均可选，未填项不影响结果）。"""

    sample_id: str = Field(
        ..., description="关联的样本编号，须与甲基化数据中的 SampleID 一致"
    )
    smoking: Optional[str] = Field(
        None, description="吸烟情况", pattern="^(current|former|never)$"
    )
    exercise: Optional[str] = Field(
        None, description="运动水平", pattern="^(high|medium|low)$"
    )
    sleep: Optional[str] = Field(None, description="睡眠质量", pattern="^(good|poor)$")
    stress: Optional[str] = Field(
        None, description="压力水平", pattern="^(low|medium|high)$"
    )
    diet: Optional[str] = Field(
        None, description="饮食结构", pattern="^(healthy|unhealthy)$"
    )
    alcohol: Optional[str] = Field(
        None, description="饮酒频率", pattern="^(rare|frequent)$"
    )


# 答案 -> 知识检索关键词（命中后把对应知识条目并入建议）
_ANSWER_TO_KEYWORD: Dict[tuple, str] = {
    ("smoking", "current"): "吸烟",
    ("smoking", "former"): "吸烟",
    ("exercise", "low"): "运动",
    ("sleep", "poor"): "睡眠",
    ("stress", "high"): "压力",
    ("stress", "medium"): "压力",
    ("diet", "unhealthy"): "饮食",
    ("alcohol", "frequent"): "饮酒",
}


def build_personal_query(q: Questionnaire) -> str:
    """把问卷答案映射为知识检索关键词。

    例如"current 吸烟 + 高压力" -> "吸烟 压力"，交给 search_knowledge
    命中 K013（吸烟）和 K011（压力）两条，建议随之个性化。
    """
    keywords = []
    for (field_name, value), keyword in _ANSWER_TO_KEYWORD.items():
        if getattr(q, field_name) == value:
            keywords.append(keyword)
    return " ".join(keywords)


class QuestionnaireStore:
    """问卷内存存储（演示阶段，与服务重启同生命周期）。"""

    def __init__(self) -> None:
        self._items: Dict[str, Questionnaire] = {}

    def save(self, q: Questionnaire) -> None:
        self._items[q.sample_id] = q

    def get(self, sample_id: str) -> Optional[Questionnaire]:
        return self._items.get(sample_id)
