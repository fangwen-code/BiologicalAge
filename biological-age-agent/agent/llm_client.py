"""
自定义 LLM 客户端 —— 支持任意 OpenAI 兼容 API。

通过环境变量配置：
    LLM_API_KEY      你的 API Key（默认从环境变量读取）
    LLM_BASE_URL     API 地址（默认 https://api.deepseek.com/v1）
    LLM_MODEL        模型名（默认 deepseek-chat）

用法:
    client = LLMClient()
    report = await client.generate_report(analysis_data)
"""

import asyncio
import json
import logging
import os
import random
import time
from dataclasses import dataclass
from typing import Any, Dict, List, Optional

import httpx

from app.errors import GroundingError
from app.metrics import get_metrics

logger = logging.getLogger(__name__)

# 429 / 5xx 才重试；4xx（除 429）通常是请求问题，重试无意义
_RETRY_STATUS = {429, 500, 502, 503, 504}


def _env_float(name: str, default: float) -> float:
    raw = os.getenv(name)
    if raw in (None, ""):
        return default
    try:
        return float(raw)
    except (TypeError, ValueError):
        return default


def _env_int(name: str, default: int) -> int:
    raw = os.getenv(name)
    if raw in (None, ""):
        return default
    try:
        return int(raw)
    except (TypeError, ValueError):
        return default


@dataclass
class LLMConfig:
    """LLM 客户端配置。

    优先级：构造函数参数 > 环境变量 > 默认值
    """
    api_key: str = ""
    base_url: str = "https://api.deepseek.com/v1"
    model: str = "deepseek-chat"
    temperature: float = 0.0
    max_tokens: int = 2048
    timeout_sec: int = 30
    max_retries: int = 2
    retry_base_delay: float = 0.5
    input_price_per_1k: float = 0.0
    output_price_per_1k: float = 0.0

    # 任务分档：留空回退到 model
    report_model: str = ""
    chat_model: str = ""
    report_max_tokens: int = 1200
    chat_max_tokens: int = 800

    # 任务级价格：留空回退到全局价格
    report_input_price_per_1k: float = 0.0
    report_output_price_per_1k: float = 0.0
    chat_input_price_per_1k: float = 0.0
    chat_output_price_per_1k: float = 0.0

    def __post_init__(self):
        if not self.api_key:
            self.api_key = os.getenv("LLM_API_KEY", "")
        self.base_url = os.getenv("LLM_BASE_URL", self.base_url)
        self.model = os.getenv("LLM_MODEL", self.model)
        self.max_retries = _env_int("LLM_MAX_RETRIES", self.max_retries)
        self.retry_base_delay = _env_float(
            "LLM_RETRY_BASE_DELAY", self.retry_base_delay
        )
        self.input_price_per_1k = _env_float(
            "LLM_INPUT_PRICE_PER_1K", self.input_price_per_1k
        )
        self.output_price_per_1k = _env_float(
            "LLM_OUTPUT_PRICE_PER_1K", self.output_price_per_1k
        )

        env_report_model = os.getenv("LLM_MODEL_REPORT", "").strip()
        if env_report_model:
            self.report_model = env_report_model
        elif not self.report_model:
            self.report_model = self.model

        env_chat_model = os.getenv("LLM_MODEL_CHAT", "").strip()
        if env_chat_model:
            self.chat_model = env_chat_model
        elif not self.chat_model:
            self.chat_model = self.model

        self.report_max_tokens = max(
            1,
            _env_int("LLM_REPORT_MAX_TOKENS", self.report_max_tokens),
        )
        self.chat_max_tokens = max(
            1,
            _env_int("LLM_CHAT_MAX_TOKENS", self.chat_max_tokens),
        )
        self.report_input_price_per_1k = _env_float(
            "LLM_REPORT_INPUT_PRICE_PER_1K",
            self.report_input_price_per_1k or self.input_price_per_1k,
        )
        self.report_output_price_per_1k = _env_float(
            "LLM_REPORT_OUTPUT_PRICE_PER_1K",
            self.report_output_price_per_1k or self.output_price_per_1k,
        )
        self.chat_input_price_per_1k = _env_float(
            "LLM_CHAT_INPUT_PRICE_PER_1K",
            self.chat_input_price_per_1k or self.input_price_per_1k,
        )
        self.chat_output_price_per_1k = _env_float(
            "LLM_CHAT_OUTPUT_PRICE_PER_1K",
            self.chat_output_price_per_1k or self.output_price_per_1k,
        )


@dataclass
class LLMResponse:
    """一次 LLM 调用的结果与用量。"""

    content: str
    model: str
    prompt_tokens: int = 0
    completion_tokens: int = 0
    finish_reason: Optional[str] = None
    latency_ms: float = 0.0
    attempts: int = 1
    estimated_cost: float = 0.0
    task: str = "generic"

    @property
    def total_tokens(self) -> int:
        return self.prompt_tokens + self.completion_tokens

    def usage_dict(self) -> Dict[str, Any]:
        return {
            "model": self.model,
            "prompt_tokens": self.prompt_tokens,
            "completion_tokens": self.completion_tokens,
            "total_tokens": self.total_tokens,
            "finish_reason": self.finish_reason,
            "latency_ms": round(self.latency_ms, 1),
            "attempts": self.attempts,
            "estimated_cost": round(self.estimated_cost, 6),
            "task": self.task,
        }


def get_llm_stats() -> Dict[str, Any]:
    """兼容旧接口：从指标后端读取 llm 快照。"""
    return get_metrics().snapshot().get("llm", {})


def reset_llm_stats() -> None:
    """兼容旧接口：重置指标（测试用）。"""
    get_metrics().reset()


def _record_llm_failure(
    model: str,
    attempts: int,
    request_started: float,
    task: str = "generic",
) -> None:
    get_metrics().record_llm_call(
        model=model,
        task=task,
        prompt_tokens=0,
        completion_tokens=0,
        latency_ms=(time.perf_counter() - request_started) * 1000,
        estimated_cost=0.0,
        attempts=attempts,
        finish_reason=None,
        success=False,
    )


class LLMClient:
    """通用 LLM 客户端（OpenAI 兼容接口）。"""

    def __init__(self, config: Optional[LLMConfig] = None):
        self.config = config or LLMConfig()
        self._client: Optional[httpx.AsyncClient] = None

    @property
    def client(self) -> httpx.AsyncClient:
        if self._client is None:
            self._client = httpx.AsyncClient(
                base_url=self.config.base_url,
                timeout=self.config.timeout_sec,
                headers={
                    "Authorization": f"Bearer {self.config.api_key}",
                    "Content-Type": "application/json",
                },
            )
        return self._client

    def is_available(self) -> bool:
        """检查是否配置了 API Key。"""
        return bool(self.config.api_key)

    async def chat(
        self,
        messages: List[Dict[str, str]],
        **kwargs,
    ) -> LLMResponse:
        """通用聊天补全。

        Args:
            messages: 消息列表，如 [{"role": "user", "content": "..."}]
            **kwargs: 覆盖 config 的参数（temperature, max_tokens, timeout,
                      max_retries, retry_base_delay 等）

        Returns:
            LLMResponse（content + usage + finish_reason + latency）。

        Raises:
            ConnectionError: API 调用失败或重试耗尽。
        """
        payload = {
            "model": kwargs.get("model", self.config.model),
            "messages": messages,
            "temperature": kwargs.get("temperature", self.config.temperature),
            "max_tokens": kwargs.get("max_tokens", self.config.max_tokens),
            "stream": False,
        }
        timeout = kwargs.get("timeout", self.config.timeout_sec)
        max_retries = max(
            0, int(kwargs.get("max_retries", self.config.max_retries))
        )
        base_delay = max(
            0.0,
            float(kwargs.get("retry_base_delay", self.config.retry_base_delay)),
        )
        input_price = float(
            kwargs.get("input_price_per_1k", self.config.input_price_per_1k)
        )
        output_price = float(
            kwargs.get("output_price_per_1k", self.config.output_price_per_1k)
        )
        task = str(kwargs.get("task", "generic"))

        request_started = time.perf_counter()
        for attempt in range(max_retries + 1):
            try:
                resp = await self.client.post(
                    "/chat/completions",
                    json=payload,
                    timeout=timeout,
                )
            except httpx.RequestError as e:
                if attempt < max_retries:
                    delay = base_delay * (2 ** attempt) + random.uniform(0, 0.2)
                    logger.warning(
                        "LLM request error (%s), retry %s/%s in %.2fs",
                        type(e).__name__,
                        attempt + 1,
                        max_retries,
                        delay,
                    )
                    await asyncio.sleep(delay)
                    continue
                _record_llm_failure(
                    payload["model"], attempt + 1, request_started, task
                )
                raise ConnectionError(
                    f"LLM request failed: {type(e).__name__}"
                ) from e

            # 429 / 5xx：指数退避 + 抖动后重试
            if resp.status_code in _RETRY_STATUS and attempt < max_retries:
                delay = base_delay * (2 ** attempt) + random.uniform(0, 0.2)
                logger.warning(
                    "LLM HTTP %s, retry %s/%s in %.2fs",
                    resp.status_code,
                    attempt + 1,
                    max_retries,
                    delay,
                )
                await asyncio.sleep(delay)
                continue

            if resp.status_code >= 400:
                _record_llm_failure(
                    payload["model"], attempt + 1, request_started, task
                )
                raise ConnectionError(
                    f"LLM API error ({resp.status_code})"
                )

            latency_ms = (time.perf_counter() - request_started) * 1000
            try:
                data = resp.json()
                content = (
                    data["choices"][0]["message"]["content"]
                    or ""
                )
            except Exception as e:
                _record_llm_failure(
                    payload["model"], attempt + 1, request_started, task
                )
                raise ConnectionError(
                    f"LLM response parse failed: {type(e).__name__}"
                ) from e

            usage = data.get("usage") or {}
            prompt_tokens = int(usage.get("prompt_tokens") or 0)
            completion_tokens = int(usage.get("completion_tokens") or 0)
            finish_reason = (
                (data.get("choices") or [{}])[0].get("finish_reason")
            )
            if finish_reason == "length":
                logger.warning(
                    "LLM output truncated (finish_reason=length), model=%s",
                    payload["model"],
                )

            estimated_cost = (
                prompt_tokens / 1000.0 * input_price
                + completion_tokens / 1000.0 * output_price
            )
            response = LLMResponse(
                content=content,
                model=payload["model"],
                prompt_tokens=prompt_tokens,
                completion_tokens=completion_tokens,
                finish_reason=finish_reason,
                latency_ms=latency_ms,
                attempts=attempt + 1,
                estimated_cost=estimated_cost,
                task=task,
            )
            get_metrics().record_llm_call(
                model=response.model,
                task=response.task,
                prompt_tokens=response.prompt_tokens,
                completion_tokens=response.completion_tokens,
                latency_ms=response.latency_ms,
                estimated_cost=response.estimated_cost,
                attempts=response.attempts,
                finish_reason=response.finish_reason,
                success=True,
            )
            return response

        # 理论上不可达；显式兜底
        _record_llm_failure(
            payload["model"], max_retries + 1, request_started, task
        )
        raise ConnectionError("LLM request failed after retries")

    async def generate_report(
        self,
        analysis_data: Dict[str, Any],
        user_input: str = "",
        usage_sink: Optional[Dict[str, Any]] = None,
    ) -> str:
        """两段式生成报告：LLM 输出结构化 JSON → grounding 校验 → 渲染中文文本。

        任何校验失败（编造年龄、未知样本、风险档错位、JSON 非法）都会抛
        GroundingError，由编排层降级到确定性模板，绝不返回未经校验的 LLM 内容。

        Args:
            analysis_data: Agent 分析结果（含预测数据、模式、上下文）。
            user_input: 用户的原始输入。
            usage_sink: 可选 dict；调用成功后写入本次调用的 usage。

        Returns:
            校验通过后渲染的自然语言报告。

        Raises:
            GroundingError: LLM 输出未通过 grounding 校验。
        """
        from app.grounding import (
            extract_ground_truth,
            parse_report_json,
            render_report,
            validate_report,
        )

        system_prompt = """你是专业的衰老科学分析助手。你的任务是根据用户的甲基化数据预测结果，生成一份结构化报告。

要求：
1. 只输出一个 JSON 对象，不要输出任何解释文字，不要用代码块包裹。
2. 报告中的预测年龄（predicted_age）和风险等级（risk_level）必须严格等于输入数据中的值，禁止编造或改写数字。
3. report_date 必须使用输入给定的报告日期。
4. samples 里的 sample_id 必须使用数据中的原始 Sample_ID，不能简化为"样本1、样本2"等。
5. conclusion / sections / recommendations 用中文书写，科学严谨，长度适中。
6. 如果输入提供了「参考资料」，可在 conclusion 或 recommendations 中引用其结论，但不得编造参考文献。

输出 JSON 格式：
{"report_date": "YYYY-MM-DD", "conclusion": "一句话核心结论", "samples": [{"sample_id": "...", "predicted_age": 0.0, "risk_level": "..."}], "sections": ["分节标题：内容"], "recommendations": ["建议一", "建议二"]}"""

        import datetime
        today = datetime.date.today().strftime("%Y-%m-%d")

        data_summary = json.dumps(
            {k: v for k, v in analysis_data.items() if k != "knowledge_entries"},
            ensure_ascii=False, indent=2,
        )

        knowledge_text = analysis_data.get("knowledge_text", "")
        ref_section = f"\n\n参考资料：\n{knowledge_text}" if knowledge_text else ""

        user_prompt = f"""用户输入：{user_input or '（无）'}
报告日期：{today}

分析数据：
{data_summary}{ref_section}

请输出上述 JSON 格式的报告。"""

        response = await self.chat(
            [
                {"role": "system", "content": system_prompt},
                {"role": "user", "content": user_prompt},
            ],
            model=self.config.report_model,
            max_tokens=self.config.report_max_tokens,
            input_price_per_1k=self.config.report_input_price_per_1k,
            output_price_per_1k=self.config.report_output_price_per_1k,
            task="report",
        )
        if usage_sink is not None:
            usage_sink.update(response.usage_dict())

        raw = response.content
        report = parse_report_json(raw)
        errors = validate_report(report, extract_ground_truth(analysis_data))
        if errors:
            raise GroundingError("; ".join(errors))
        return render_report(report, today)

    async def close(self):
        if self._client:
            await self._client.aclose()
            self._client = None


# --------------------------------------------------------------------------
# 全局单例（懒加载）
# --------------------------------------------------------------------------

_global_client: Optional[LLMClient] = None


def get_llm_client() -> LLMClient:
    """获取全局 LLM 客户端（懒加载）。"""
    global _global_client
    if _global_client is None:
        _global_client = LLMClient()
    return _global_client
