"""测试用 MCP server：不访问网络，返回固定证据。"""

import json

try:
    from fastmcp import FastMCP
except ImportError:
    from mcp.server.fastmcp import FastMCP

try:
    mcp = FastMCP("fake-evidence", show_banner=False)
except TypeError:
    mcp = FastMCP("fake-evidence")


@mcp.tool()
async def search_pubmed(query: str, max_results: int = 3) -> str:
    """返回固定文献，用于验证 MCP client 协议。"""
    return json.dumps({
        "query": query,
        "results": [{
            "pmid": "fake1",
            "title": "Fake evidence for testing",
            "journal": "Test Journal",
            "year": "2026",
            "doi": "10.0000/fake",
            "url": "https://pubmed.ncbi.nlm.nih.gov/fake1/",
        }][: max(1, int(max_results or 1))],
    }, ensure_ascii=False)


if __name__ == "__main__":
    try:
        mcp.run(show_banner=False)
    except TypeError:
        mcp.run()
