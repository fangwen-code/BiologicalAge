"""LLM 客户端：usage、成本、重试与失败统计（不发起真实网络请求）。"""

import asyncio
import datetime
import json

import pytest

from app.metrics import reset_metrics
from agent.llm_client import LLMClient, LLMConfig, get_llm_stats


class FakeResponse:
    def __init__(self, status_code, payload=None, text=""):
        self.status_code = status_code
        self._payload = payload or {}
        self.text = text

    def json(self):
        return self._payload


class FakeClient:
    def __init__(self, responses):
        self._responses = list(responses)
        self.calls = 0
        self.payloads = []

    async def post(self, *args, **kwargs):
        self.calls += 1
        self.payloads.append(kwargs.get("json"))
        return self._responses.pop(0)


def make_client(responses, **config_kwargs):
    config = LLMConfig(
        api_key="test-key",
        max_retries=2,
        retry_base_delay=0,
        **config_kwargs,
    )
    client = LLMClient(config)
    fake = FakeClient(responses)
    client._client = fake
    return client, fake


def ok_response(content="ok", prompt=100, completion=20, finish="stop"):
    return FakeResponse(200, {
        "choices": [{
            "message": {"content": content},
            "finish_reason": finish,
        }],
        "usage": {
            "prompt_tokens": prompt,
            "completion_tokens": completion,
        },
    })


@pytest.fixture(autouse=True)
def clean_stats(monkeypatch):
    # 单元测试固定用 memory 后端，避免受环境变量影响
    monkeypatch.setenv("METRICS_BACKEND", "memory")
    reset_metrics()
    yield
    reset_metrics()


def test_chat_records_usage_and_cost():
    client, _ = make_client(
        [ok_response()],
        input_price_per_1k=1.0,
        output_price_per_1k=2.0,
    )
    resp = asyncio.run(
        client.chat([{"role": "user", "content": "hi"}])
    )
    assert resp.content == "ok"
    assert resp.prompt_tokens == 100
    assert resp.completion_tokens == 20
    assert resp.total_tokens == 120
    assert resp.finish_reason == "stop"
    assert resp.attempts == 1

    stats = get_llm_stats()
    assert stats["calls"] == 1
    assert stats["prompt_tokens"] == 100
    assert stats["completion_tokens"] == 20
    assert stats["estimated_cost"] == pytest.approx(0.14)


def test_chat_retries_429_then_succeeds():
    client, fake = make_client([
        FakeResponse(429, text="rate limit"),
        ok_response(),
    ])
    resp = asyncio.run(
        client.chat([{"role": "user", "content": "hi"}])
    )
    assert resp.content == "ok"
    assert resp.attempts == 2
    assert fake.calls == 2

    stats = get_llm_stats()
    assert stats["calls"] == 1
    assert stats["retries"] == 1
    assert stats["failures"] == 0


def test_chat_400_does_not_retry():
    client, fake = make_client([FakeResponse(400, text="bad request")])
    with pytest.raises(ConnectionError):
        asyncio.run(client.chat([{"role": "user", "content": "hi"}]))
    assert fake.calls == 1
    stats = get_llm_stats()
    assert stats["retries"] == 0
    assert stats["failures"] == 1


def test_chat_retries_exhausted():
    client, fake = make_client([
        FakeResponse(503),
        FakeResponse(503),
        FakeResponse(503),
    ])
    with pytest.raises(ConnectionError):
        asyncio.run(client.chat([{"role": "user", "content": "hi"}]))
    assert fake.calls == 3
    stats = get_llm_stats()
    assert stats["retries"] == 2
    assert stats["failures"] == 1
    # calls 是总调用数（含失败），failures 是其中失败的部分
    assert stats["calls"] == 1


def test_finish_reason_length_is_preserved():
    client, _ = make_client([
        ok_response(finish="length"),
    ])
    resp = asyncio.run(
        client.chat([{"role": "user", "content": "hi"}])
    )
    assert resp.finish_reason == "length"


def test_task_models_fallback_to_main(monkeypatch):
    monkeypatch.delenv("LLM_MODEL", raising=False)
    monkeypatch.delenv("LLM_MODEL_REPORT", raising=False)
    monkeypatch.delenv("LLM_MODEL_CHAT", raising=False)
    cfg = LLMConfig(api_key="x", model="main-model")
    assert cfg.report_model == "main-model"
    assert cfg.chat_model == "main-model"


def test_generate_report_uses_task_model_and_max_tokens(monkeypatch):
    monkeypatch.delenv("LLM_MODEL", raising=False)
    monkeypatch.delenv("LLM_MODEL_REPORT", raising=False)
    today = datetime.date.today().strftime("%Y-%m-%d")
    content = json.dumps({
        "report_date": today,
        "conclusion": "ok",
        "samples": [{
            "sample_id": "S1",
            "predicted_age": 40.0,
            "risk_level": "medium risk",
        }],
        "sections": [],
        "recommendations": [],
    }, ensure_ascii=False)

    client, fake = make_client(
        [FakeResponse(200, {
            "choices": [{
                "message": {"content": content},
                "finish_reason": "stop",
            }],
            "usage": {"prompt_tokens": 50, "completion_tokens": 10},
        })],
        report_model="report-model",
        report_max_tokens=1234,
        report_input_price_per_1k=1.0,
        report_output_price_per_1k=2.0,
    )
    usage = {}
    text = asyncio.run(client.generate_report(
        {"tool_results": {"methylation_clock": [{
            "Sample_ID": "S1",
            "Predicted_Age": 40.0,
            "Risk_Level": "medium risk",
        }]}},
        user_input="q",
        usage_sink=usage,
    ))
    assert text
    sent = fake.payloads[-1]
    assert sent["model"] == "report-model"
    assert sent["max_tokens"] == 1234
    assert usage["model"] == "report-model"
    assert usage["estimated_cost"] == pytest.approx(0.07)
