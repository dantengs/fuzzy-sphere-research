#!/usr/bin/env python3
"""Minimal fail-closed parser for the TOML emitted by the N=6/7 tools.

The cluster system Python is 3.9 and has neither ``tomllib`` nor ``tomli``.
This parser deliberately supports only the generated subset used by projection
artifacts: table headers, bare keys, strings, Booleans, integers, finite floats,
and one-dimensional arrays of those primitives.  Unsupported TOML fails closed.
"""

from __future__ import annotations

import ast
import math
import re
from typing import Any


KEY = re.compile(r"^[A-Za-z0-9_-]+$")
INTEGER = re.compile(r"^[+-]?\d+$")


def _value(raw: str) -> Any:
    raw = raw.strip()
    if not raw:
        raise ValueError("empty TOML value")
    if raw in ("true", "false"):
        return raw == "true"
    if raw.startswith('"'):
        value = ast.literal_eval(raw)
        if not isinstance(value, str):
            raise ValueError("invalid TOML string")
        return value
    if raw.startswith("["):
        value = ast.literal_eval(raw)
        if not isinstance(value, list) or any(isinstance(item, (list, dict)) for item in value):
            raise ValueError("only one-dimensional TOML arrays are supported")
        return value
    if INTEGER.fullmatch(raw):
        return int(raw)
    try:
        value = float(raw)
    except ValueError as exc:
        raise ValueError(f"unsupported TOML value: {raw!r}") from exc
    if not math.isfinite(value):
        raise ValueError("nonfinite TOML float")
    return value


def loads(text: str) -> dict[str, Any]:
    root: dict[str, Any] = {}
    current = root
    for number, original in enumerate(text.splitlines(), 1):
        line = original.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("[["):
            raise ValueError(f"array-of-tables is unsupported at line {number}")
        if line.startswith("["):
            if not line.endswith("]"):
                raise ValueError(f"malformed table header at line {number}")
            parts = line[1:-1].split(".")
            if not parts or any(not KEY.fullmatch(part) for part in parts):
                raise ValueError(f"unsupported table name at line {number}")
            current = root
            for part in parts:
                value = current.setdefault(part, {})
                if not isinstance(value, dict):
                    raise ValueError(f"table conflicts with value at line {number}")
                current = value
            continue
        if "=" not in line:
            raise ValueError(f"unsupported TOML syntax at line {number}")
        key, raw = (piece.strip() for piece in line.split("=", 1))
        if not KEY.fullmatch(key) or key in current:
            raise ValueError(f"invalid or duplicate key at line {number}")
        current[key] = _value(raw)
    return root


def top_level(text: str) -> dict[str, Any]:
    """Parse only assignments before the first table header."""
    prefix = []
    for line in text.splitlines():
        if line.strip().startswith("["):
            break
        prefix.append(line)
    return loads("\n".join(prefix))
