
from __future__ import annotations

import re
from functools import lru_cache
from typing import Any

_TOKEN_RE = re.compile(r"([^.\[]+)(?:\[(\d+)\])?")


@lru_cache
def path_tokens(path: str) -> tuple[str | int, ...]:
    """Resolve a path to its keys and numeric indices."""

    tokens: list[str | int] = []
    for chunk in path.split("."):
        m = _TOKEN_RE.fullmatch(chunk)
        if not m:
            raise ValueError(f"Invalid path token: {chunk}")
        key, idx = m.group(1), m.group(2)
        tokens.append(key)
        if idx is not None:
            tokens.append(int(idx))
    return tuple(tokens)


def get_path(data: Any, path: str) -> Any:
    obj = data
    for tok in path_tokens(path):
        obj = obj[tok]
    return obj


def set_path(data: Any, path: str, value: Any) -> Any:
    obj = data
    tokens = path_tokens(path)
    for tok in tokens[:-1]:
        obj = obj[tok]
    obj[tokens[-1]] = value
    return data
