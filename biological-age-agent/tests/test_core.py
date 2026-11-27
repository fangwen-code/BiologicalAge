"""
单元测试 —— 覆盖核心模块，不依赖模型文件。
"""

import io
import sys
from pathlib import Path

import pandas as pd
import pytest

# 确保项目根目录在 path 中
_root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(_root))

from app.errors import (
    CgPrefixError,
    CpgFormatError,
    GenderError,
)
from app.grounding import (
    StructuredReport,
    SampleFinding,
    extract_ground_truth,
    parse_report_json,
    render_report,
    validate_report,
)
from app.model import _detect_cpg_columns, _validate_gender
from app.utils import read_input_file, generate_demo
from app.questionnaire import Questionnaire, QuestionnaireStore, build_personal_query
from agent.knowledge_tool import (
    search_knowledge,
    search_knowledge_by_risk,
    format_knowledge_reply,
)
from agent.memory import ConversationMemory


# ======================================================================
# Utils — 文件解析
# ======================================================================

class TestReadInputFile:
    def test_xlsx(self):
        """解析 xlsx 文件。"""
        df = pd.DataFrame({"SampleID": ["S1"], "Gender": ["女"]})
        buf = io.BytesIO()
        df.to_excel(buf, index=False, engine="openpyxl")
        result = read_input_file(buf.getvalue(), "test.xlsx")
        assert result["SampleID"].iloc[0] == "S1"

    def test_csv(self):
        """解析 csv 文件。"""
        content = "SampleID,Gender\nS1,女\n".encode("utf-8")
        result = read_input_file(content, "test.csv")
        assert result["SampleID"].iloc[0] == "S1"

    def test_tsv(self):
        """解析 tsv 文件。"""
        content = "SampleID\tGender\nS1\t女\n".encode("utf-8")
        result = read_input_file(content, "test.tsv")
        assert result["SampleID"].iloc[0] == "S1"

    def test_txt(self):
        """解析 txt（制表符分隔）文件。"""
        content = "SampleID\tGender\nS1\t女\n".encode("utf-8")
        result = read_input_file(content, "test.txt")
        assert result["SampleID"].iloc[0] == "S1"

    def test_unsupported_format(self):
        """不支持的格式应抛 ValueError。"""
        with pytest.raises(ValueError, match="Unsupported"):
            read_input_file(b"", "test.pdf")


class TestGenerateDemo:
    def test_generates_valid_excel(self):
        """Demo 文件应生成有效的 Excel 字节流。"""
        cpgs = ["chr1_100", "chr2_200", "chr3_300"]
        buf = generate_demo(cpgs, n_samples=2)
        df = pd.read_excel(buf, engine="openpyxl")
        assert len(df) == 2
        assert "SampleID" in df.columns
        assert "Gender" in df.columns
        assert "Note" in df.columns

    def test_includes_cpg_columns(self):
        """Demo 文件应包含传入的 CpG 位点列。"""
        cpgs = ["chr1_100", "chr2_200"]
        buf = generate_demo(cpgs, n_samples=1)
        df = pd.read_excel(buf, engine="openpyxl")
        for cpg in cpgs:
            assert cpg in df.columns


# ======================================================================
# Knowledge Tool — 知识检索
# ======================================================================

class TestKnowledgeSearch:
    def test_search_by_keyword(self):
        """关键词检索应返回匹配条目。"""
        results = search_knowledge("吸烟", max_results=3)
        assert len(results) > 0
        assert any("吸烟" in str(r.content) for r in results)

    def test_search_empty_query(self):
        """空查询应返回空列表。"""
        results = search_knowledge("")
        assert len(results) == 0

    def test_search_by_risk_lower(self):
        """低风险应返回生活方式相关条目。"""
        results = search_knowledge_by_risk(-2.0, "lower risk", max_results=2)
        assert len(results) > 0

    def test_search_by_risk_higher(self):
        """高风险应返回风险因素条目。"""
        results = search_knowledge_by_risk(6.0, "higher risk", max_results=2)
        assert len(results) > 0

    def test_format_reply(self):
        """格式化函数应返回带引用的文本。"""
        entries = search_knowledge("吸烟", max_results=1)
        formatted = format_knowledge_reply(entries)
        assert "吸烟" in formatted or "Smoking" in formatted or formatted == ""

    def test_format_empty(self):
        """空条目应返回空字符串。"""
        assert format_knowledge_reply([]) == ""


# ======================================================================
# Memory — 对话记忆
# ======================================================================

class TestConversationMemory:
    def test_add_turn(self):
        """添加一轮对话后 turn_count 应增加。"""
        mem = ConversationMemory()
        mem.add_turn("你好", "你好！")
        assert mem.turn_count == 1

    def test_compression(self):
        """超过 max_raw_rounds 后应触发压缩。"""
        mem = ConversationMemory(max_raw_rounds=3)
        for i in range(4):
            mem.add_turn(f"问题{i}", f"回答{i}")
        assert mem.is_compressed

    def test_context_includes_summary_after_compression(self):
        """压缩后 context 应包含摘要。"""
        mem = ConversationMemory(max_raw_rounds=2)
        mem.add_turn("问题1", "回答1")
        mem.add_turn("问题2", "回答2")
        mem.add_turn("问题3", "回答3")  # 触发压缩
        ctx = mem.get_context()
        assert any("History summary" in str(m.get("content", "")) for m in ctx)

    def test_feedback(self):
        """反馈标记应更新最后一轮。"""
        mem = ConversationMemory()
        mem.add_turn("你好", "你好！")
        assert mem.set_feedback("positive") is True
        assert mem.get_last_turn().feedback == "positive"

    def test_feedback_no_turns(self):
        """无对话时设置反馈应失败。"""
        mem = ConversationMemory()
        assert mem.set_feedback("positive") is False

    def test_feedback_invalid_rating(self):
        """无效反馈值应失败。"""
        mem = ConversationMemory()
        mem.add_turn("你好", "你好！")
        assert mem.set_feedback("invalid") is False


# ======================================================================
# Typed Errors — 类型化异常（不依赖模型文件）
# ======================================================================

class TestTypedErrors:
    def test_cpg_format_error(self):
        """无有效 CpG 列应抛 CpgFormatError。"""
        with pytest.raises(CpgFormatError):
            _detect_cpg_columns(pd.DataFrame({"Foo": [1]}))

    def test_cg_prefix_error(self):
        """cg 前缀列应抛 CgPrefixError。"""
        with pytest.raises(CgPrefixError):
            _detect_cpg_columns(pd.DataFrame({"cg00000001": [0.5]}))

    def test_gender_error(self):
        """无法识别的性别应抛 GenderError。"""
        with pytest.raises(GenderError):
            _validate_gender(pd.DataFrame({"Gender": ["未知"]}))

    def test_typed_errors_are_valueerror(self):
        """校验类异常必须是 ValueError 子类（/predict 返回 400）。"""
        assert issubclass(CpgFormatError, ValueError)
        assert issubclass(GenderError, ValueError)


# ======================================================================
# Gap Scoring — age_range 区间打分
# ======================================================================

class TestGapScoring:
    def test_low_gap_prefers_mild_entries(self):
        """age_gap=0.5 时应优先返回 0-5 岁轻中度条目的 K006。"""
        rows = [e.id for e in search_knowledge_by_risk(0.5, "medium risk", max_results=2)]
        assert "K006" in rows

    def test_gap_near_5_surfaces_k004(self):
        """age_gap=4.9 接近 5 时，应把 >5 年显著加速的 K004 顶上来。"""
        rows = [e.id for e in search_knowledge_by_risk(4.9, "medium risk", max_results=2)]
        assert "K004" in rows

    def test_negative_gap_prefers_k005(self):
        """age_gap=-2 时负向加速条目 K005 应排第一。"""
        rows = [e.id for e in search_knowledge_by_risk(-2.0, "lower risk", max_results=2)]
        assert rows[0] == "K005"

    def test_gap_none_no_crash(self):
        """age_gap 缺失时不应崩溃，正常返回结果。"""
        results = search_knowledge_by_risk(float("nan"), "medium risk", max_results=2)
        assert len(results) > 0


# ======================================================================
# Questionnaire — 生活方式问卷个性化
# ======================================================================

class TestQuestionnaire:
    """问卷答案 -> 个性化关键词 -> 知识条目命中。"""

    def test_build_personal_query_maps_answers(self):
        """吸烟/压力/睡眠等答案应映射为对应检索关键词。"""
        q = Questionnaire(
            sample_id="S001",
            smoking="current",
            exercise="low",
            sleep="poor",
            stress="high",
            diet="unhealthy",
            alcohol="frequent",
        )
        query = build_personal_query(q)
        assert "吸烟" in query
        assert "压力" in query
        assert "睡眠" in query

    def test_build_personal_query_empty_when_no_answers(self):
        """没有作答时应返回空字符串，检索不受影响。"""
        assert build_personal_query(Questionnaire(sample_id="S001")) == ""

    def test_personal_keywords_hit_knowledge_entries(self):
        """吸烟+压力应命中 K013（吸烟）和 K011（压力）。"""
        q = Questionnaire(sample_id="S001", smoking="current", stress="high")
        query = build_personal_query(q)
        ids = [e.id for e in search_knowledge(query, max_results=5)]
        assert "K013" in ids
        assert "K011" in ids

    def test_store_save_and_get(self):
        """问卷应按 sample_id 存取，未上传的样本返回 None。"""
        store = QuestionnaireStore()
        store.save(Questionnaire(sample_id="S001", smoking="current"))
        assert store.get("S001").smoking == "current"
        assert store.get("missing") is None


# ======================================================================
# Grounding — LLM 报告校验
# ======================================================================

class TestGrounding:
    def test_validate_detects_fabricated_age(self):
        """LLM 报告编造年龄应被拦截。"""
        truth = [{"sample_id": "S1", "predicted_age": 41.2, "risk_level": "medium risk"}]
        report = StructuredReport(
            report_date="2026-08-09",
            conclusion="测试",
            samples=[SampleFinding(sample_id="S1", predicted_age=35.0, risk_level="medium risk")],
        )
        errors = validate_report(report, truth)
        assert len(errors) == 1
        assert "41.2" in errors[0]

    def test_validate_detects_unknown_sample(self):
        """报告出现未知样本应被拦截。"""
        truth = [{"sample_id": "S1", "predicted_age": 41.2, "risk_level": "medium risk"}]
        report = StructuredReport(
            report_date="2026-08-09",
            conclusion="测试",
            samples=[SampleFinding(sample_id="S999", predicted_age=41.2, risk_level="medium risk")],
        )
        errors = validate_report(report, truth)
        assert any("S999" in e for e in errors)

    def test_validate_ok_on_matching(self):
        """报告与基准一致时应通过校验。"""
        truth = [{"sample_id": "S1", "predicted_age": 41.2, "risk_level": "medium risk"}]
        report = StructuredReport(
            report_date="2026-08-09",
            conclusion="测试",
            samples=[SampleFinding(sample_id="S1", predicted_age=41.2, risk_level="medium risk")],
        )
        assert validate_report(report, truth) == []

    def test_validate_requires_all_ground_truth_samples(self):
        """报告漏掉模型输出样本应被拦截，避免只挑有利样本。"""
        truth = [
            {"sample_id": "S1", "predicted_age": 41.2, "risk_level": "medium risk"},
            {"sample_id": "S2", "predicted_age": 50.0, "risk_level": "higher risk"},
        ]
        report = StructuredReport(
            report_date="2026-08-09",
            conclusion="测试",
            samples=[
                SampleFinding(
                    sample_id="S1",
                    predicted_age=41.2,
                    risk_level="medium risk",
                )
            ],
        )
        errors = validate_report(report, truth)
        assert any("缺少样本" in e and "S2" in e for e in errors)

    def test_validate_detects_duplicate_samples(self):
        """同一样本重复出现应被拦截。"""
        truth = [
            {"sample_id": "S1", "predicted_age": 41.2, "risk_level": "medium risk"}
        ]
        report = StructuredReport(
            report_date="2026-08-09",
            conclusion="测试",
            samples=[
                SampleFinding(
                    sample_id="S1",
                    predicted_age=41.2,
                    risk_level="medium risk",
                ),
                SampleFinding(
                    sample_id="S1",
                    predicted_age=41.2,
                    risk_level="medium risk",
                ),
            ],
        )
        errors = validate_report(report, truth)
        assert any("重复样本" in e for e in errors)

    def test_render_report_includes_validated_samples(self):
        """最终文本必须展示经过 grounding 的样本结果。"""
        report = StructuredReport(
            report_date="2026-08-09",
            conclusion="结论",
            samples=[
                SampleFinding(
                    sample_id="S1",
                    predicted_age=41.2,
                    risk_level="medium risk",
                )
            ],
        )
        text = render_report(report, "2026-08-09")
        assert "S1" in text
        assert "41.2" in text
        assert "medium risk" in text

    def test_parse_json_with_fence(self):
        """应容忍 ```json 代码块包裹。"""
        raw = '```json\n{"report_date": "2026-08-09", "conclusion": "ok", "samples": []}\n```'
        report = parse_report_json(raw)
        assert report.conclusion == "ok"

    def test_render_report(self):
        """渲染结果应包含日期与建议。"""
        report = StructuredReport(
            report_date="2026-08-09",
            conclusion="结论",
            sections=["数据说明"],
            recommendations=["建议一"],
        )
        text = render_report(report, "2026-08-09")
        assert "2026-08-09" in text
        assert "数据说明" in text
        assert "建议一" in text

    def test_extract_ground_truth(self):
        """从分析数据中提取基准值。"""
        data = {
            "tool_results": {
                "methylation_clock": [
                    {"Sample_ID": "S1", "Predicted_Age": 41.2, "Risk_Level": "medium risk"}
                ]
            }
        }
        truth = extract_ground_truth(data)
        assert truth[0]["predicted_age"] == 41.2
        assert truth[0]["risk_level"] == "medium risk"
