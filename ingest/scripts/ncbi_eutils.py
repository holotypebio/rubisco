#!/usr/bin/env python3
"""
Minimal NCBI E-utilities client shared by the search and fetch stages.

Bio.Entrez is deliberately not used: it retries 429/5xx with no sleep, its throttle is
an unlocked global, it never retries a failure while reading the body, and it calls
urlopen with no timeout (a stalled connection hangs forever).

This client:
- reads NCBI_API_KEY and NCBI_EMAIL from the environment (never hardcoded),
- paces requests with a lock-protected limiter shared across threads, just under
  NCBI's limits of 3/s without an API key and 10/s with one (exactly 3/s drew 429s),
- POSTs every request (long ID lists do not fit in a URL) with explicit timeouts,
- retries 429, 5xx, timeouts and broken connections with exponential backoff and
  jitter, honouring Retry-After,
- never writes the API key to logs.
"""

import os
import random
import sys
import threading
import time

import requests

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "rubisco-ingest"


class TransientError(Exception):
    """A failure worth retrying (rate limit, server error, broken transfer)."""

    def __init__(self, message, retry_after=None):
        super().__init__(message)
        self.retry_after = retry_after


class RateLimiter:
    """Space requests at least 1/rate seconds apart, across threads."""

    def __init__(self, rate: float, clock=time.monotonic, sleep=time.sleep):
        self.interval = 1.0 / rate
        self.clock = clock
        self.sleep = sleep
        self.lock = threading.Lock()
        self.next_slot = 0.0

    def wait(self):
        with self.lock:
            now = self.clock()
            slot = max(now, self.next_slot)
            self.next_slot = slot + self.interval
        if slot > now:
            self.sleep(slot - now)


def log(message: str):
    print(message, file=sys.stderr, flush=True)


class EutilsClient:
    def __init__(self, rate: float = 0, timeout: float = 300, max_tries: int = 6,
                 backoff_base: float = 2.0, backoff_max: float = 120.0,
                 api_key: str = None, email: str = None, session=None,
                 sleep=time.sleep):
        self.api_key = api_key if api_key is not None else (os.environ.get("NCBI_API_KEY") or None)
        self.email = email if email is not None else (os.environ.get("NCBI_EMAIL") or None)
        if not rate:
            rate = 9 if self.api_key else 2.7
        self.rate = rate
        self.limiter = RateLimiter(rate, sleep=sleep)
        # (connect, read) timeouts; the read timeout bounds a stalled transfer
        self.timeout = (30, timeout)
        self.max_tries = max_tries
        self.backoff_base = backoff_base
        self.backoff_max = backoff_max
        self.session = session or requests.Session()
        self.sleep = sleep
        if not self.email:
            log("Warning: NCBI_EMAIL is not set; NCBI asks heavy E-utilities users to identify themselves")

    @property
    def api_key_used(self) -> bool:
        return bool(self.api_key)

    def redact(self, text: str) -> str:
        if self.api_key:
            text = text.replace(self.api_key, "<redacted>")
        return text

    def _backoff(self, attempt: int, retry_after=None) -> float:
        if retry_after is not None:
            return min(float(retry_after), self.backoff_max)
        delay = min(self.backoff_max, self.backoff_base * 2 ** (attempt - 1))
        return delay * (0.5 + random.random() / 2)

    def request(self, endpoint: str, params: dict) -> bytes:
        """POST to an E-utility and return the raw response body.

        Raises TransientError (or a requests exception) once retries are exhausted,
        and requests.HTTPError immediately for a non-retryable 4xx.
        """
        data = dict(params)
        data["tool"] = TOOL
        if self.email:
            data["email"] = self.email
        if self.api_key:
            data["api_key"] = self.api_key
        url = EUTILS_BASE + endpoint

        for attempt in range(1, self.max_tries + 1):
            self.limiter.wait()
            try:
                response = self.session.post(url, data=data, timeout=self.timeout)
                status = response.status_code
                if status == 429 or status >= 500:
                    retry_after = response.headers.get("Retry-After")
                    try:
                        retry_after = float(retry_after) if retry_after else None
                    except ValueError:
                        retry_after = None
                    raise TransientError(f"HTTP {status} from {endpoint}", retry_after)
                if status != 200:
                    raise requests.HTTPError(f"HTTP {status} from {endpoint}: "
                                             f"{self.redact(response.text[:300])}")
                return response.content
            except (TransientError, requests.Timeout, requests.ConnectionError,
                    requests.exceptions.ChunkedEncodingError) as error:
                if attempt == self.max_tries:
                    raise
                delay = self._backoff(attempt, getattr(error, "retry_after", None))
                log(f"  {endpoint}: {self.redact(str(error))} "
                    f"(attempt {attempt}/{self.max_tries}); retrying in {delay:.1f}s")
                self.sleep(delay)
        raise AssertionError("unreachable")
