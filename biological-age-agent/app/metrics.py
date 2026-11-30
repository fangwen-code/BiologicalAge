"""
指标抽象层。

设计：
- 业务代码只依赖 Metrics 接口，不直接写全局 dict；
- 默认 memory 实现：/metrics 返回 JSON，开发调试友好；
- METRICS_BACKEND=prometheus 时切换原生 Counter/Histogram，
  /metrics 返回 Prometheus 文本格式；
- prometheus-client 未安装时自动回退 memory，不阻塞服务启动。

指标只使用有限标签（route/status/model/finish_reason/code/rating），
不包含用户 ID、SampleID、CpG 位点等敏感信息。
"""

import json
import logging
import os
import threading
from abc import ABC, abstractmethod
from typing import Any, Dict, Optional, Tuple

logger = logging.getLogger(__name__)


class Metrics(ABC):
    """业务指标接口。"""

    @abstractmethod
    def record_http_request(
        self, route: str, status: str, duration_ms: float
    ) -> None:
        ...

    @abstractmethod
    def record_llm_call(
        self,
        *,
        model: str,
        task: str = "generic",
        prompt_tokens: int,
        completion_tokens: int,
        latency_ms: float,
        estimated_cost: float,
        attempts: int,
        finish_reason: Optional[str],
        success: bool,
    ) -> None:
        ...

    @abstractmethod
    def record_tool_call(self, tool: str, status: str) -> None:
        ...

    @abstractmethod
    def record_report_source(self, source: str) -> None:
        ...

    @abstractmethod
    def record_grounding_failure(self, reason: str) -> None:
        ...

    @abstractmethod
    def record_feedback(self, rating: str) -> None:
        ...

    @abstractmethod
    def record_error(self, route: str, code: str) -> None:
        ...

    @abstractmethod
    def snapshot(self) -> Dict[str, Any]:
        ...

    @abstractmethod
    def render(self) -> Tuple[str, str]:
        """返回 (body, content_type)。"""

    @abstractmethod
    def reset(self) -> None:
        ...


class InMemoryMetrics(Metrics):
    """开发/单实例默认实现：线程安全的内存计数器。"""

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self.reset()

    def reset(self) -> None:
        with self._lock:
            self._total_requests = 0
            self._total_duration_ms = 0.0
            self._routes: Dict[str, Dict[str, float]] = {}
            self._status: Dict[str, int] = {}
            self._feedback = {"positive": 0, "negative": 0}
            self._errors: Dict[str, int] = {}
            self._tools: Dict[str, Dict[str, int]] = {}
            self._report_sources: Dict[str, int] = {}
            self._grounding_failures: Dict[str, int] = {}
            self._llm = {
                "calls": 0,
                "failures": 0,
                "retries": 0,
                "prompt_tokens": 0,
                "completion_tokens": 0,
                "estimated_cost": 0.0,
                "total_latency_ms": 0.0,
            }
            self._finish_reasons: Dict[str, int] = {}
            self._llm_tasks: Dict[str, int] = {}

    def record_http_request(
        self, route: str, status: str, duration_ms: float
    ) -> None:
        with self._lock:
            self._total_requests += 1
            self._total_duration_ms += duration_ms
            route_stats = self._routes.setdefault(
                route, {"count": 0, "duration_ms": 0.0}
            )
            route_stats["count"] += 1
            route_stats["duration_ms"] += duration_ms
            self._status[status] = self._status.get(status, 0) + 1

    def record_llm_call(
        self,
        *,
        model: str,
        task: str = "generic",
        prompt_tokens: int,
        completion_tokens: int,
        latency_ms: float,
        estimated_cost: float,
        attempts: int,
        finish_reason: Optional[str],
        success: bool,
    ) -> None:
        with self._lock:
            self._llm["calls"] += 1
            self._llm_tasks[task] = self._llm_tasks.get(task, 0) + 1
            if not success:
                self._llm["failures"] += 1
            self._llm["retries"] += max(0, attempts - 1)
            self._llm["prompt_tokens"] += prompt_tokens
            self._llm["completion_tokens"] += completion_tokens
            self._llm["estimated_cost"] += estimated_cost
            self._llm["total_latency_ms"] += latency_ms
            reason = finish_reason or "none"
            self._finish_reasons[reason] = (
                self._finish_reasons.get(reason, 0) + 1
            )

    def record_tool_call(self, tool: str, status: str) -> None:
        with self._lock:
            stats = self._tools.setdefault(tool, {"success": 0, "error": 0})
            stats[status] = stats.get(status, 0) + 1

    def record_report_source(self, source: str) -> None:
        with self._lock:
            self._report_sources[source] = (
                self._report_sources.get(source, 0) + 1
            )

    def record_grounding_failure(self, reason: str) -> None:
        with self._lock:
            self._grounding_failures[reason] = (
                self._grounding_failures.get(reason, 0) + 1
            )

    def record_feedback(self, rating: str) -> None:
        with self._lock:
            self._feedback[rating] = self._feedback.get(rating, 0) + 1

    def record_error(self, route: str, code: str) -> None:
        with self._lock:
            self._errors[code] = self._errors.get(code, 0) + 1

    def snapshot(self) -> Dict[str, Any]:
        with self._lock:
            total = self._total_requests
            avg_ms = self._total_duration_ms / total if total else 0.0
            positive = self._feedback.get("positive", 0)
            negative = self._feedback.get("negative", 0)
            feedback_total = positive + negative

            llm = dict(self._llm)
            calls = llm["calls"]
            llm["avg_latency_ms"] = (
                round(llm["total_latency_ms"] / calls, 1) if calls else 0.0
            )
            llm["estimated_cost"] = round(llm["estimated_cost"], 6)
            llm["finish_reasons"] = dict(self._finish_reasons)
            llm["by_task"] = dict(self._llm_tasks)

            return {
                "total_requests": total,
                "total_duration_ms": round(self._total_duration_ms, 1),
                "avg_duration_ms": round(avg_ms, 1),
                "feedback_positive": positive,
                "feedback_negative": negative,
                "feedback_rate": (
                    round(positive / feedback_total, 2)
                    if feedback_total
                    else 0
                ),
                "routes": {
                    route: {
                        "count": int(stats["count"]),
                        "avg_duration_ms": round(
                            stats["duration_ms"] / stats["count"], 1
                        ) if stats["count"] else 0.0,
                    }
                    for route, stats in self._routes.items()
                },
                "status": dict(self._status),
                "errors": dict(self._errors),
                "tools": {name: dict(s) for name, s in self._tools.items()},
                "report_sources": dict(self._report_sources),
                "grounding_failures": dict(self._grounding_failures),
                "llm": llm,
            }

    def render(self) -> Tuple[str, str]:
        return json.dumps(self.snapshot(), ensure_ascii=False), "application/json"


class PrometheusMetrics(Metrics):
    """生产实现：原生 Counter/Histogram，/metrics 输出 Prometheus 文本。"""

    def __init__(self) -> None:
        from prometheus_client import CollectorRegistry, Counter, Histogram

        self._registry = CollectorRegistry()
        self._http_requests = Counter(
            "bio_age_http_requests_total",
            "HTTP requests",
            ["route", "status"],
            registry=self._registry,
        )
        self._http_duration = Histogram(
            "bio_age_http_request_duration_seconds",
            "HTTP request duration",
            ["route"],
            # /chat 可能包含 LLM，桶覆盖 10–30s
            buckets=(
                0.01, 0.05, 0.1, 0.25, 0.5,
                1.0, 2.0, 5.0, 10.0, 20.0, 30.0,
            ),
            registry=self._registry,
        )
        self._llm_calls = Counter(
            "bio_age_llm_calls_total",
            "LLM calls",
            ["model", "task", "status", "finish_reason"],
            registry=self._registry,
        )
        self._llm_retries = Counter(
            "bio_age_llm_retries_total",
            "LLM retries",
            ["model"],
            registry=self._registry,
        )
        self._llm_tokens = Counter(
            "bio_age_llm_tokens_total",
            "LLM tokens",
            ["model", "kind"],
            registry=self._registry,
        )
        self._llm_cost = Counter(
            "bio_age_llm_cost_total",
            "Estimated LLM cost",
            ["model"],
            registry=self._registry,
        )
        self._llm_latency = Histogram(
            "bio_age_llm_latency_seconds",
            "LLM call latency",
            ["model"],
            # LLM 常见 1–15s，避免默认桶在 5–10s 区间过粗
            buckets=(
                0.25, 0.5, 1.0, 2.0, 3.0,
                5.0, 8.0, 13.0, 21.0, 30.0,
            ),
            registry=self._registry,
        )
        self._tools = Counter(
            "bio_age_tool_calls_total",
            "Tool calls by status",
            ["tool", "status"],
            registry=self._registry,
        )
        self._report_source = Counter(
            "bio_age_report_source_total",
            "Report source (llm or template)",
            ["source"],
            registry=self._registry,
        )
        self._grounding_failures = Counter(
            "bio_age_grounding_failures_total",
            "Grounding validation failures",
            ["reason"],
            registry=self._registry,
        )
        self._feedback = Counter(
            "bio_age_feedback_total",
            "User feedback",
            ["rating"],
            registry=self._registry,
        )
        self._errors = Counter(
            "bio_age_errors_total",
            "Business errors",
            ["route", "code"],
            registry=self._registry,
        )

    def record_http_request(
        self, route: str, status: str, duration_ms: float
    ) -> None:
        self._http_requests.labels(route=route, status=status).inc()
        self._http_duration.labels(route=route).observe(duration_ms / 1000.0)

    def record_llm_call(
        self,
        *,
        model: str,
        task: str = "generic",
        prompt_tokens: int,
        completion_tokens: int,
        latency_ms: float,
        estimated_cost: float,
        attempts: int,
        finish_reason: Optional[str],
        success: bool,
    ) -> None:
        status = "success" if success else "failure"
        reason = finish_reason or "none"
        self._llm_calls.labels(
            model=model,
            task=task,
            status=status,
            finish_reason=reason,
        ).inc()
        if attempts > 1:
            self._llm_retries.labels(model=model).inc(attempts - 1)
        self._llm_tokens.labels(model=model, kind="prompt").inc(prompt_tokens)
        self._llm_tokens.labels(model=model, kind="completion").inc(
            completion_tokens
        )
        self._llm_cost.labels(model=model).inc(estimated_cost)
        self._llm_latency.labels(model=model).observe(latency_ms / 1000.0)

    def record_tool_call(self, tool: str, status: str) -> None:
        self._tools.labels(tool=tool, status=status).inc()

    def record_report_source(self, source: str) -> None:
        self._report_source.labels(source=source).inc()

    def record_grounding_failure(self, reason: str) -> None:
        self._grounding_failures.labels(reason=reason).inc()

    def record_feedback(self, rating: str) -> None:
        self._feedback.labels(rating=rating).inc()

    def record_error(self, route: str, code: str) -> None:
        self._errors.labels(route=route, code=code).inc()

    def snapshot(self) -> Dict[str, Any]:
        # Prometheus 后端通过 render() 输出原生文本；如需 JSON 请用 memory 后端。
        return {}

    def render(self) -> Tuple[str, str]:
        from prometheus_client import CONTENT_TYPE_LATEST, generate_latest

        body = generate_latest(self._registry).decode("utf-8")
        return body, CONTENT_TYPE_LATEST

    def reset(self) -> None:
        # 仅用于测试/运维；重建独立 registry，避免重复注册
        self.__init__()


_metrics: Optional[Metrics] = None
_metrics_lock = threading.Lock()


def get_metrics() -> Metrics:
    """按 METRICS_BACKEND 获取单例；Prometheus 不可用时回退 memory。"""
    global _metrics
    if _metrics is None:
        with _metrics_lock:
            if _metrics is None:
                backend = os.getenv(
                    "METRICS_BACKEND", "memory"
                ).strip().lower()
                if backend == "prometheus":
                    try:
                        _metrics = PrometheusMetrics()
                    except Exception as e:
                        logger.warning(
                            "Prometheus metrics unavailable (%s); "
                            "falling back to memory.",
                            type(e).__name__,
                        )
                        _metrics = InMemoryMetrics()
                else:
                    _metrics = InMemoryMetrics()
    return _metrics


def reset_metrics() -> None:
    """测试/切换配置时重置单例。"""
    global _metrics
    with _metrics_lock:
        _metrics = None
