"""
上传暂存：多样本文件在“选择样本”阶段需要跨请求复用。

设计：
- upload_id 不可猜（uuid4），且只对创建它的 session 有效；
- TTL 默认 30 分钟，过期返回 UPLOAD_EXPIRED；
- 只存已经预测/解析好的结果行（小 JSON），不存原始矩阵；
- 生产应换成对象存储 + Redis 引用，本实现是单实例 Demo。
"""

import threading
import time
import uuid
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional

from app.errors import TooManySamplesError

DEFAULT_TTL_SEC = 1800
MAX_ROWS = 2000


@dataclass
class UploadEntry:
    upload_id: str
    session_id: str
    source: str  # "prediction" | "result"
    rows: List[Dict[str, Any]] = field(default_factory=list)
    created_at: float = 0.0

    def expired(self, ttl_sec: float) -> bool:
        return (time.time() - self.created_at) > ttl_sec


class UploadStore:
    """进程内 TTL 存储；只存结果行，不存原始矩阵。"""

    def __init__(self, ttl_sec: float = DEFAULT_TTL_SEC) -> None:
        self.ttl_sec = max(60.0, float(ttl_sec))
        self._items: Dict[str, UploadEntry] = {}
        self._lock = threading.Lock()

    def put(
        self,
        session_id: str,
        source: str,
        rows: List[Dict[str, Any]],
    ) -> str:
        # 不静默截断：超出上限直接报错，避免“部分样本消失”
        if len(rows) > MAX_ROWS:
            raise TooManySamplesError(len(rows), MAX_ROWS)

        upload_id = f"up_{uuid.uuid4().hex}"
        entry = UploadEntry(
            upload_id=upload_id,
            session_id=session_id,
            source=source,
            rows=list(rows),
            created_at=time.time(),
        )
        with self._lock:
            self._cleanup_locked()
            self._items[upload_id] = entry
        return upload_id

    def get(self, upload_id: str, session_id: str) -> Optional[UploadEntry]:
        with self._lock:
            entry = self._items.get(upload_id)
            if entry is None:
                return None
            if entry.expired(self.ttl_sec):
                self._items.pop(upload_id, None)
                return None
            # 只允许创建它的会话读取
            if entry.session_id != session_id:
                return None
            return entry

    def latest_for_session(self, session_id: str) -> Optional[UploadEntry]:
        """返回该会话最近一次上传（未过期）。"""
        with self._lock:
            self._cleanup_locked()
            candidates = [
                entry for entry in self._items.values()
                if entry.session_id == session_id
            ]
            if not candidates:
                return None
            return max(candidates, key=lambda entry: entry.created_at)

    def drop(self, upload_id: str) -> None:
        with self._lock:
            self._items.pop(upload_id, None)

    def _cleanup_locked(self) -> None:
        now = time.time()
        stale = [
            key for key, entry in self._items.items()
            if (now - entry.created_at) > self.ttl_sec
        ]
        for key in stale:
            self._items.pop(key, None)

    def size(self) -> int:
        with self._lock:
            return len(self._items)


_store: Optional[UploadStore] = None


def get_upload_store() -> UploadStore:
    global _store
    if _store is None:
        _store = UploadStore()
    return _store


def reset_upload_store() -> None:
    global _store
    _store = None
