"""
PubMed 证据检索 MCP server（stdio）。

外部数据源：NCBI E-utilities（esearch + esummary）。
- 免费；无 Key 限 3 请求/秒，有 Key 限 10 请求/秒；
- 只返回标题/期刊/年份/DOI/链接，不返回全文；
- 查询词来自调用方，服务本身不读本地数据。

运行：
    python mcp_servers/pubmed_server.py

环境变量（可选）：
    NCBI_API_KEY   提高限速
    NCBI_EMAIL     供 NCBI 识别调用方
"""

import asyncio
import os
import time
from typing import Any, Dict, List

import httpx

try:
    # 推荐：独立 fastmcp 包，兼容 mcp 2.x（FastMCP 未被改名）
    from fastmcp import FastMCP
except ImportError:
    try:
        # 兜底：mcp 1.x 内置的 FastMCP
        from mcp.server.fastmcp import FastMCP
    except ImportError as exc:  # pragma: no cover
        raise SystemExit(
            "需要 fastmcp 或 mcp<2：pip install fastmcp"
        ) from exc

try:
    mcp = FastMCP("pubmed-evidence", show_banner=False)
except TypeError:
    # mcp 1.x 内置的 FastMCP 不接受 show_banner
    mcp = FastMCP("pubmed-evidence")

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
MAX_RESULTS_LIMIT = 5
MIN_INTERVAL = 0.34 if not os.getenv("NCBI_API_KEY") else 0.11

_last_call = 0.0
_lock = asyncio.Lock()


def _base_params() -> Dict[str, str]:
    params = {
        "tool": "biological-age-agent",
        "retmode": "json",
    }
    email = os.getenv("NCBI_EMAIL", "").strip()
    if email:
        params["email"] = email
    api_key = os.getenv("NCBI_API_KEY", "").strip()
    if api_key:
        params["api_key"] = api_key
    return params


async def _rate_limit() -> None:
    global _last_call
    async with _lock:
        now = time.monotonic()
        wait = MIN_INTERVAL - (now - _last_call)
        if wait > 0:
            await asyncio.sleep(wait)
        _last_call = time.monotonic()


def _parse_summary(result: Dict[str, Any], pmid: str) -> Dict[str, Any]:
    item = result.get(pmid) or {}
    doi = ""
    for ident in item.get("articleids", []) or []:
        if ident.get("idtype") == "doi":
            doi = ident.get("value", "")
            break
    return {
        "pmid": pmid,
        "title": (item.get("title") or "").strip(),
        "journal": (item.get("fulljournalname") or "").strip(),
        "year": (item.get("pubdate") or "").split(" ")[0],
        "doi": doi,
        "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
    }


@mcp.tool()
async def search_pubmed(query: str, max_results: int = 3) -> str:
    """检索 PubMed 文献，返回标题/期刊/年份/DOI。

    Args:
        query: 英文检索词，例如 "smoking epigenetic age acceleration"。
            不要放入样本编号、姓名或年龄等个人信息。
        max_results: 返回条数，1–5。
    """
    import json

    query = " ".join(str(query or "").split())
    if not query:
        return json.dumps({"error": "EMPTY_QUERY"}, ensure_ascii=False)
    limit = max(1, min(int(max_results or 3), MAX_RESULTS_LIMIT))

    try:
        await _rate_limit()
        async with httpx.AsyncClient(timeout=10) as client:
            search = await client.get(
                f"{EUTILS}/esearch.fcgi",
                params={
                    **_base_params(),
                    "db": "pubmed",
                    "term": query,
                    "retmax": limit,
                    "sort": "relevance",
                },
            )
            search.raise_for_status()
            payload = search.json()
            idlist: List[str] = (
                payload.get("esearchresult", {}).get("idlist", []) or []
            )
            if not idlist:
                return json.dumps({"query": query, "results": []}, ensure_ascii=False)

            await _rate_limit()
            summary = await client.get(
                f"{EUTILS}/esummary.fcgi",
                params={
                    **_base_params(),
                    "db": "pubmed",
                    "id": ",".join(idlist),
                },
            )
            summary.raise_for_status()
            result = summary.json().get("result", {})
    except Exception as e:
        return json.dumps(
            {"query": query, "error": type(e).__name__},
            ensure_ascii=False,
        )

    return json.dumps(
        {
            "query": query,
            "results": [_parse_summary(result, pmid) for pmid in idlist],
        },
        ensure_ascii=False,
    )


if __name__ == "__main__":
    try:
        # fastmcp 3.x：banner 开关在 run()
        mcp.run(show_banner=False)
    except TypeError:
        # mcp 1.x 内置 FastMCP 不接受该参数
        mcp.run()
