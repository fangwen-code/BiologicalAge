"""结构化事实槽位：更新、压缩保留、上下文注入。"""

from agent.memory import ConversationMemory


def test_update_analysis_extracts_facts():
    memory = ConversationMemory()
    memory.update_analysis([
        {
            "Sample_ID": "S1",
            "Predicted_Age": 41.2,
            "Risk_Level": "medium risk",
            "Imputed_CpGs": 2,
            "Is_Demo": False,
        },
        {
            "Sample_ID": "S2",
            "Predicted_Age": 50.0,
            "Risk_Level": "higher risk",
            "Imputed_CpGs": 1,
            "Is_Demo": True,
        },
    ], analysis_id="an_1")

    facts = memory.facts.last_analysis
    assert facts.analysis_id == "an_1"
    assert facts.sample_ids == ["S1", "S2"]
    assert facts.predicted_ages["S1"] == 41.2
    assert facts.risk_levels["S2"] == "higher risk"
    assert facts.imputed_count == 3
    assert facts.is_demo is True


def test_compression_does_not_clear_facts():
    memory = ConversationMemory(max_raw_rounds=2)
    memory.update_analysis([
        {
            "Sample_ID": "S1",
            "Predicted_Age": 41.2,
            "Risk_Level": "medium risk",
        }
    ])

    memory.add_turn("问题1", "回答1")
    memory.add_turn("问题2", "回答2")
    memory.add_turn("问题3", "回答3")  # 触发压缩

    assert memory.is_compressed
    assert memory.facts.last_analysis.sample_ids == ["S1"]


def test_analysis_history_appends_and_caps():
    from agent.memory import MAX_ANALYSES

    memory = ConversationMemory()
    for i in range(MAX_ANALYSES + 3):
        memory.update_analysis([
            {
                "Sample_ID": f"S{i}",
                "Predicted_Age": 40.0 + i,
                "Risk_Level": "medium risk",
            }
        ])

    assert len(memory.facts.analyses) == MAX_ANALYSES
    # last_analysis 由 analyses 派生，不是独立字段
    assert memory.facts.last_analysis.sample_ids == [
        f"S{MAX_ANALYSES + 2}"
    ]


def test_pending_confirmation_set_and_clear():
    memory = ConversationMemory()
    memory.set_pending_confirmation({
        "missing_cpg_count": 3,
        "coverage": 0.9,
        "imputed_count": 6,
    })
    assert memory.facts.pending_confirmation["missing_cpg_count"] == 3
    assert "created_at" in memory.facts.pending_confirmation

    memory.clear_pending_confirmation()
    assert memory.facts.pending_confirmation == {}


def test_context_contains_structured_facts():
    memory = ConversationMemory()
    memory.update_analysis([
        {
            "Sample_ID": "S1",
            "Predicted_Age": 41.2,
            "Risk_Level": "medium risk",
        }
    ])
    memory.update_questionnaire({"smoking": "current", "sleep": "poor"})

    context = memory.get_context()
    facts_messages = [
        m for m in context
        if m.get("role") == "system" and "结构化事实" in m.get("content", "")
    ]
    assert len(facts_messages) == 1
    content = facts_messages[0]["content"]
    assert "S1" in content
    assert "41.2" in content
    assert "current" in content
