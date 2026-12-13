"""Per-host rate limiting, shared HTTP 429 cooldowns, and Retry-After parsing."""

from __future__ import annotations

import datetime
import email.utils
import math
import threading
import time
from collections.abc import Callable

_MAX_ADAPTIVE_INTERVAL = 2.0
_INITIAL_ADAPTIVE_INTERVAL = 0.35
_ADAPTIVE_GROWTH = 1.8
_DECAY_AFTER_SUCCESSES = 25
_DECAY_FACTOR = 0.85


class _RateLimitDetectedError(RuntimeError):
    """Raised by an external download backend when HTTP 429 is detected."""

    def __init__(
        self, wait_seconds: float = 30.0, message: str = "HTTP 429 Too Many Requests"
    ) -> None:
        super().__init__(message)
        self.wait_seconds = max(0.0, wait_seconds)


def parse_retry_after(
    raw: str | None, *, now_epoch: float | None = None
) -> float | None:
    """Parse an HTTP ``Retry-After`` header (seconds or RFC 7231 HTTP-date)."""
    if raw is None:
        return None
    text = raw.strip()
    if not text:
        return None
    try:
        seconds = float(text)
    except ValueError:
        seconds = math.nan
    if math.isfinite(seconds) and seconds >= 0.0:
        return seconds
    try:
        parsed = email.utils.parsedate_to_datetime(text)
    except (TypeError, ValueError, IndexError):
        return None
    if parsed is None:
        return None
    if parsed.tzinfo is None:
        parsed = parsed.replace(tzinfo=datetime.UTC)
    now_ts = time.time() if now_epoch is None else now_epoch
    return max(0.0, parsed.timestamp() - now_ts)


def is_rate_limit_exception(exc: BaseException) -> bool:
    """Return True for HTTP 429 or HTTP 503 responses carrying Retry-After."""
    if isinstance(exc, _RateLimitDetectedError):
        return True
    response = getattr(exc, "response", None)
    status = getattr(response, "status_code", None)
    if status == 429:
        return True
    if status == 503:
        headers = getattr(response, "headers", None) or {}
        return headers.get("Retry-After") is not None
    return False


class HostRateGate:
    """Thread-safe per-hostname spacing and shared HTTP 429 cooldown gate."""

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self.cooldown_until: float = 0.0
        self.next_allowed_at: float = 0.0
        self.adaptive_interval: float = 0.0
        self.consecutive_429: int = 0
        self.success_streak: int = 0
        self.ever_rate_limited: bool = False
        self.last_cooldown_logged_until: float = 0.0

    def wait_turn(
        self,
        min_interval: float = 0.0,
        *,
        sleep_fn: Callable[[float], None] = time.sleep,
        now_fn: Callable[[], float] = time.monotonic,
    ) -> float:
        """Wait for any shared host cooldown and reserve a staggered request slot."""
        with self._lock:
            effective_interval = max(max(0.0, min_interval), self.adaptive_interval)
            now = now_fn()
            if effective_interval <= 0.0 and self.cooldown_until <= now:
                return 0.0
            earliest = max(now, self.cooldown_until, self.next_allowed_at)
            wait = max(0.0, earliest - now)
            self.next_allowed_at = earliest + effective_interval
        if wait > 0.0:
            sleep_fn(wait)
            after = now_fn()
            if after + 0.05 < earliest:
                # sleep_fn was a mocked non-blocking stub in tests; clamp
                # virtual deadlines so subsequent retries/tests do not double-sleep.
                with self._lock:
                    self.cooldown_until = min(self.cooldown_until, after)
                    self.next_allowed_at = min(
                        self.next_allowed_at, after + effective_interval
                    )
        return wait

    def report_rate_limit(
        self,
        suggested_wait: float,
        *,
        min_cooldown: float = 30.0,
        max_cooldown: float = 120.0,
        now_fn: Callable[[], float] = time.monotonic,
    ) -> tuple[float, float, bool]:
        """Extend the shared cooldown window and slow future request spacing."""
        with self._lock:
            now = now_fn()
            self.ever_rate_limited = True
            self.success_streak = 0
            self.consecutive_429 += 1
            if suggested_wait <= 0.0:
                cooldown = 0.0
            else:
                streak_floor = min_cooldown * (2 ** min(self.consecutive_429 - 1, 2))
                cooldown = min(max_cooldown, max(suggested_wait, streak_floor))
                next_pace = (
                    self.adaptive_interval * _ADAPTIVE_GROWTH
                    if self.adaptive_interval > 0.0
                    else _INITIAL_ADAPTIVE_INTERVAL
                )
                self.adaptive_interval = min(
                    _MAX_ADAPTIVE_INTERVAL,
                    max(_INITIAL_ADAPTIVE_INTERVAL, next_pace),
                )
            target_until = max(self.cooldown_until, now + cooldown)
            actual_wait = max(0.0, target_until - now)
            self.cooldown_until = target_until
            self.next_allowed_at = max(self.next_allowed_at, target_until)
            should_log = target_until > self.last_cooldown_logged_until + 1.0
            if should_log:
                self.last_cooldown_logged_until = target_until
            return actual_wait, self.adaptive_interval, should_log

    def acknowledge_sleep(
        self,
        target_until: float,
        *,
        now_fn: Callable[[], float] = time.monotonic,
    ) -> None:
        """Clamp virtual cooldown deadlines when sleep_fn is mocked in tests."""
        after = now_fn()
        if after + 0.05 < target_until:
            with self._lock:
                self.cooldown_until = min(self.cooldown_until, after)
                self.next_allowed_at = min(self.next_allowed_at, after)

    def report_success(self) -> None:
        """Reset 429 streak and gently relax adaptive pacing after sustained health."""
        with self._lock:
            self.consecutive_429 = 0
            self.success_streak += 1
            if (
                self.adaptive_interval > 0.0
                and self.success_streak % _DECAY_AFTER_SUCCESSES == 0
            ):
                decayed = self.adaptive_interval * _DECAY_FACTOR
                self.adaptive_interval = decayed if decayed >= 0.1 else 0.0


_GATES_LOCK = threading.Lock()
_GATES: dict[str, HostRateGate] = {}


def get_host_gate(host: str) -> HostRateGate:
    """Return the shared :class:`HostRateGate` for *host*."""
    key = host.strip().lower()
    with _GATES_LOCK:
        gate = _GATES.get(key)
        if gate is None:
            gate = HostRateGate()
            _GATES[key] = gate
        return gate


def host_was_rate_limited(host: str) -> bool:
    """Return True if *host* has previously returned HTTP 429 in this process."""
    key = host.strip().lower()
    with _GATES_LOCK:
        gate = _GATES.get(key)
        return gate is not None and gate.ever_rate_limited


def reset_rate_gates() -> None:
    """Clear all per-host rate gates (for test isolation)."""
    with _GATES_LOCK:
        _GATES.clear()
