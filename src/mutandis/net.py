"""HTTP with a disk cache.

Every source is fetched at runtime rather than vendored, which is a licensing
decision as much as a practical one: the person running the tool is the licensee of
what they retrieve, and this repository redistributes nothing. See NOTICE.md.

The cache exists so that a repeated assessment does not hammer EBI, and so that a
report can be regenerated offline. It is keyed on the full URL and expires, so a
stale annotation is not pinned for ever.
"""

from __future__ import annotations

import hashlib
import json
import os
import time
from pathlib import Path
from typing import Any

import requests

__all__ = ["Fetcher", "FetchError", "NotFound", "default_cache_dir"]

#: EBI asks automated clients to identify themselves and to give a contact address.
#: The repository URL is that contact: an issue there reaches the author. No personal
#: address is hard-coded, deliberately, because this string is sent to every service
#: the tool touches. Put one here if you would rather be reachable directly.
USER_AGENT = (
    "mutandis/0.1.0 (research tool; https://github.com/foshenghsu/mutandis)"
)


class FetchError(RuntimeError):
    """A request failed in a way the caller should surface, not swallow."""


class NotFound(FetchError):
    """The resource does not hold this record.

    Distinguished from other failures because an absent record is often a real
    answer (no predicted structure, no curated mechanism) rather than an error.
    """


def default_cache_dir() -> Path:
    base = os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache"
    return Path(base) / "mutandis"


class Fetcher:
    """A small cached HTTP client.

    ``ttl`` is in seconds; the default of seven days suits annotation databases
    that release monthly. Pass ``offline=True`` to use only what is already cached,
    which is what makes a report reproducible after the fact.
    """

    def __init__(
        self,
        cache_dir: Path | None = None,
        ttl: float = 7 * 24 * 3600,
        offline: bool = False,
        timeout: float = 30.0,
    ) -> None:
        self.cache_dir = cache_dir or default_cache_dir()
        self.ttl = ttl
        self.offline = offline
        self.timeout = timeout
        self._session = requests.Session()
        self._session.headers["User-Agent"] = USER_AGENT
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        #: Source keys that actually answered, for the citation list in the report.
        self.used: set[str] = set()

    def _path(self, url: str, suffix: str) -> Path:
        digest = hashlib.sha256(url.encode()).hexdigest()[:32]
        return self.cache_dir / f"{digest}{suffix}"

    def _read_cache(self, path: Path) -> str | None:
        if not path.exists():
            return None
        if not self.offline and time.time() - path.stat().st_mtime > self.ttl:
            return None
        return path.read_text()

    def text(self, url: str, source: str | None = None, accept: str | None = None) -> str:
        """Fetch ``url`` as text, through the cache."""
        path = self._path(url, ".txt")
        cached = self._read_cache(path)
        if cached is not None:
            if source:
                self.used.add(source)
            return cached

        if self.offline:
            raise FetchError(f"offline and nothing cached for {url}")

        headers = {"Accept": accept} if accept else {}
        try:
            response = self._session.get(url, timeout=self.timeout, headers=headers)
        except requests.RequestException as exc:
            raise FetchError(f"could not reach {url}: {exc}") from exc

        if response.status_code == 404:
            raise NotFound(f"no record at {url}")
        if response.status_code == 429:
            raise FetchError(
                f"{url} is rate-limiting this client. Wait, or run with --offline "
                "against the cache"
            )
        if not response.ok:
            raise FetchError(f"{url} returned HTTP {response.status_code}")

        path.write_text(response.text)
        if source:
            self.used.add(source)
        return response.text

    def json(self, url: str, source: str | None = None) -> Any:
        raw = self.text(url, source=source, accept="application/json")
        try:
            return json.loads(raw)
        except json.JSONDecodeError as exc:
            # A cached truncated body would otherwise fail for ever.
            self._path(url, ".txt").unlink(missing_ok=True)
            raise FetchError(f"{url} did not return valid JSON: {exc}") from exc

    def forget(self, url: str) -> None:
        """Drop one cached response, so the next fetch of it reaches the source.

        The watch needs exactly this. It has to see the UniProt entry as the source
        serves it now, or it detects nothing; it has no reason to re-download the
        AlphaFold model or the homologue cluster, which change rarely and cost the
        most to fetch. Setting the cache lifetime to zero would do both.
        """
        self._path(url, ".txt").unlink(missing_ok=True)

    def clear(self) -> int:
        removed = 0
        for path in self.cache_dir.glob("*"):
            if path.is_file():
                path.unlink()
                removed += 1
        return removed
