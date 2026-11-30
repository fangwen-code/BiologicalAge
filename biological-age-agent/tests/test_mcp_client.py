"""MCP client：查询脱敏、不可用降级、协议连通（需 mcp 包）。"""

import asyncio
import json
from pathlib import Path

import pytest

import agent.mcp_client as mcp_client
from agent.memory import ConversationMemory
from app.tools import ToolContext, build_default_registry, sanitize_evidence_query

FAKE_SERVER = Path(__file__).with_name("fake_mcp_server.py")


def test_sanitize_removes_known_sample_ids():
    memory = ConversationMemory()
    memory.bind_sample("S1")
    memory.update_analysis([
        {"Sample_ID": "S1", "Predicted_Age": 47.0, "Risk_Level": "medium risk"}
    ])
    assert (
        sanitize_evidence_query("S1 smoking epigenetic age", memory)
        == "smoking epigenetic age"
    )
    assert sanitize_evidence_query("S9 unrelated", memory) == "S9 unrelated"


def test_sanitize_without_memory_keeps_query():
    assert sanitize_evidence_query("  smoking   aging ", None) == "smoking aging"


def test_registry_contains_evidence_tool():
    names = build_default_registry().names()
    assert "search_evidence" in names


def test_evidence_tool_rejects_empty_query_after_sanitize():
    memory = ConversationMemory()
    memory.bind_sample("S1")
    registry = build_default_registry()
    result = asyncio.run(registry.execute(
        "search_evidence",
        {"query": "S1"},
        ToolContext(memory=memory),
    ))
    assert result["ok"] is False
    assert result["error"] == "QUERY_EMPTY"


def test_mcp_unavailable_degrades(monkeypatch):
    monkeypatch.setenv("MCP_ENABLED", "false")
    payload = json.loads(asyncio.run(mcp_client.search_pubmed("smoking")))
    assert payload["error"] == "MCP_UNAVAILABLE"


@pytest.mark.skipif(
    mcp_client.client_backend() is None,
    reason="no MCP client backend (fastmcp or mcp 1.x)",
)
def test_mcp_client_calls_fake_server(monkeypatch):
    monkeypatch.setenv("MCP_ENABLED", "true")
    monkeypatch.setattr(mcp_client, "PUBMED_SERVER", FAKE_SERVER)

    payload = json.loads(
        asyncio.run(mcp_client.search_pubmed("smoking aging", 2))
    )
    assert payload["query"] == "smoking aging"
    assert payload["results"][0]["pmid"] == "fake1"
