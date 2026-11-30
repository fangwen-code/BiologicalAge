"""指标抽象：内存实现与 Prometheus 开关。"""

import json

import pytest

from app.metrics import (
    InMemoryMetrics,
    PrometheusMetrics,
    get_metrics,
    reset_metrics,
)


def test_memory_metrics_snapshot_and_render():
    m = InMemoryMetrics()
    m.record_http_request("predict", "200", 100.0)
    m.record_llm_call(
        model="test-model",
        prompt_tokens=10,
        completion_tokens=5,
        latency_ms=200.0,
        estimated_cost=0.01,
        attempts=2,
        finish_reason="stop",
        success=True,
    )
    m.record_feedback("positive")
    m.record_error("predict", "CONFIRMATION_REQUIRED")

    snap = m.snapshot()
    assert snap["total_requests"] == 1
    assert snap["avg_duration_ms"] == 100.0
    assert snap["feedback_rate"] == 1.0
    assert snap["errors"]["CONFIRMATION_REQUIRED"] == 1
    assert snap["llm"]["calls"] == 1
    assert snap["llm"]["retries"] == 1
    assert snap["llm"]["prompt_tokens"] == 10
    assert snap["llm"]["completion_tokens"] == 5
    assert snap["llm"]["estimated_cost"] == 0.01

    body, content_type = m.render()
    assert content_type == "application/json"
    assert json.loads(body)["llm"]["calls"] == 1


def test_memory_metrics_tracks_tools_sources_and_grounding():
    m = InMemoryMetrics()
    m.record_tool_call("search_knowledge", "success")
    m.record_tool_call("search_knowledge", "success")
    m.record_tool_call("compare_with_last_analysis", "error")
    m.record_report_source("llm")
    m.record_report_source("template")
    m.record_grounding_failure("mismatch")

    snap = m.snapshot()
    assert snap["tools"]["search_knowledge"] == {"success": 2, "error": 0}
    assert snap["tools"]["compare_with_last_analysis"]["error"] == 1
    assert snap["report_sources"] == {"llm": 1, "template": 1}
    assert snap["grounding_failures"] == {"mismatch": 1}


def test_factory_defaults_to_memory(monkeypatch):
    monkeypatch.setenv("METRICS_BACKEND", "memory")
    reset_metrics()
    assert isinstance(get_metrics(), InMemoryMetrics)
    reset_metrics()


def test_prometheus_backend_renders_native_text(monkeypatch):
    pytest.importorskip("prometheus_client")
    monkeypatch.setenv("METRICS_BACKEND", "prometheus")
    reset_metrics()

    m = get_metrics()
    assert isinstance(m, PrometheusMetrics)
    m.record_http_request("predict", "200", 10.0)
    m.record_llm_call(
        model="test-model",
        prompt_tokens=10,
        completion_tokens=5,
        latency_ms=20.0,
        estimated_cost=0.01,
        attempts=2,
        finish_reason="stop",
        success=True,
    )

    body, content_type = m.render()
    assert "bio_age_llm_calls_total" in body
    assert "bio_age_llm_tokens_total" in body
    assert "text/plain" in content_type
    reset_metrics()
