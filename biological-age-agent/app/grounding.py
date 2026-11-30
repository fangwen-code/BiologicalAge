"""
Grounding 校验模块 —— 防止 LLM 编造医学报告中的关键数字。

设计：LLM 报告改为"两段式"——
1. LLM 先输出结构化 JSON（结论 + 每个样本的预测年龄 / 风险等级）；
2. 本模块用 pydantic 解析，并与模型预测值逐项比对；
3. 任何不一致（如报告了与基准不符的年龄、编造样本、风险档错位）
   直接抛 GroundingError，由编排层降级到确定性模板，绝不返回编造内容。
"""

import json
import re
from typing import Any, Dict, List

from pydantic import BaseModel, Field

from app.errors import GroundingError

# 预测年龄允许的偏差（模型输出保留 1 位小数，这里容忍四舍五入差异）
AGE_TOLERANCE = 0.5


# --------------------------------------------------------------------------
# pydantic Schema —— LLM 结构化报告的契约
# --------------------------------------------------------------------------

class SampleFinding(BaseModel):
    """LLM 报告中对单个样本的结论，必须与模型输出一致。"""
    sample_id: str
    predicted_age: float
    risk_level: str


class StructuredReport(BaseModel):
    """LLM 输出的结构化报告。"""
    report_date: str
    conclusion: str
    samples: List[SampleFinding] = Field(default_factory=list)
    sections: List[str] = Field(default_factory=list)
    recommendations: List[str] = Field(default_factory=list)


# --------------------------------------------------------------------------
# 基准值提取
# --------------------------------------------------------------------------

def extract_ground_truth(analysis_data: Dict[str, Any]) -> List[Dict[str, Any]]:
    """从分析数据中提取每个样本的基准值（预测年龄 + 风险档）。

    模型预测值是唯一的事实来源，LLM 报告必须与之对齐。
    """
    tool_data = analysis_data.get("tool_results", {})
    meth = tool_data.get("methylation_clock")
    rows = meth if isinstance(meth, list) else []
    truth = []
    for row in rows:
        truth.append({
            "sample_id": row.get("Sample_ID") or row.get("SampleID") or "",
            "predicted_age": _to_float(row.get("Predicted_Age")),
            "risk_level": row.get("Risk_Level", "") or "",
        })
    return truth


# --------------------------------------------------------------------------
# 解析与校验
# --------------------------------------------------------------------------

def parse_report_json(text: str) -> StructuredReport:
    """从 LLM 输出中解析结构化报告（容忍代码块包裹与前后杂质文本）。

    Raises:
        GroundingError: 无 JSON、JSON 非法或结构不符合 Schema。
    """
    if not text or not text.strip():
        raise GroundingError("LLM 报告为空，降级到模板", reason="empty")

    content = text.strip()
    fence = re.search(r"```(?:json)?\s*(.*?)```", content, re.DOTALL)
    if fence:
        content = fence.group(1)

    start = content.find("{")
    end = content.rfind("}")
    if start == -1 or end == -1 or end <= start:
        raise GroundingError("LLM 报告未包含 JSON，降级到模板", reason="parse")

    try:
        data = json.loads(content[start:end + 1])
    except json.JSONDecodeError as e:
        raise GroundingError(
            f"LLM 报告 JSON 解析失败: {e}", reason="parse"
        )

    try:
        return StructuredReport(**data)
    except Exception as e:
        raise GroundingError(
            f"LLM 报告结构不合法: {e}", reason="schema"
        )


def validate_report(
    report: StructuredReport,
    ground_truth: List[Dict[str, Any]],
) -> List[str]:
    """比对报告与基准值，返回不一致项列表（空列表 = 通过）。

    校验项：
    - 报告必须覆盖基准值中的全部样本（防漏报/只挑有利样本）；
    - 报告中出现的样本必须在基准值中存在（防编造样本）；
    - 同一样本不得重复出现；
    - 预测年龄与基准值的偏差不得超过 AGE_TOLERANCE；
    - 风险等级必须与基准完全一致。
    """
    errors = []
    by_id = {t["sample_id"]: t for t in ground_truth if t["sample_id"]}
    seen: set[str] = set()

    for finding in report.samples:
        if finding.sample_id in seen:
            errors.append(f"报告重复样本: {finding.sample_id}")
        seen.add(finding.sample_id)

        truth = by_id.get(finding.sample_id)
        if truth is None:
            errors.append(f"报告出现未知样本: {finding.sample_id}")
            continue
        if truth["predicted_age"] is not None and abs(
            finding.predicted_age - truth["predicted_age"]
        ) > AGE_TOLERANCE:
            errors.append(
                f"样本 {finding.sample_id} 预测年龄 {finding.predicted_age} "
                f"与基准 {truth['predicted_age']} 不符"
            )
        if truth["risk_level"] and finding.risk_level != truth["risk_level"]:
            errors.append(
                f"样本 {finding.sample_id} 风险等级 {finding.risk_level} "
                f"与基准 {truth['risk_level']} 不符"
            )

    # 报告必须覆盖全部模型输出样本；漏报比错报更需要拦截
    missing = [sid for sid in by_id if sid not in seen]
    if missing:
        errors.append(f"报告缺少样本: {', '.join(missing)}")
    return errors


# --------------------------------------------------------------------------
# 渲染
# --------------------------------------------------------------------------

def render_report(report: StructuredReport, today: str) -> str:
    """将校验通过的结构化报告渲染为中文文本。"""
    parts = [f"📊 **生物学年龄评估报告（{today}）**", ""]
    parts.append(f"**核心结论**：{report.conclusion}")
    parts.append("")
    for section in report.sections:
        parts.append(section)
        parts.append("")
    if report.samples:
        parts.append("**样本结果**：")
        for sample in report.samples:
            parts.append(
                f"- `{sample.sample_id}`：预测 {sample.predicted_age:.1f} 岁，"
                f"风险 {sample.risk_level}"
            )
        parts.append("")
    if report.recommendations:
        parts.append("**建议**：")
        parts.extend(f"- {r}" for r in report.recommendations)
    parts.append("")
    parts.append(
        "> 本报告仅用于科研/健康科普，不构成医疗诊断；"
        "预测值为点估计，未提供置信区间。"
    )
    return "\n".join(parts).strip()


def _to_float(value: Any) -> float:
    """安全转换数值，失败返回 None。"""
    try:
        if value is None:
            return None
        if isinstance(value, str) and value in ("N/A", "", "nan"):
            return None
        return float(value)
    except (TypeError, ValueError):
        return None
