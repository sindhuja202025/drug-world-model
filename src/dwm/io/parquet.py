from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import Any, TypeVar

import polars as pl
from pydantic import BaseModel

T = TypeVar("T", bound=BaseModel)


def write_models(rows: Sequence[BaseModel], path: Path | str) -> Path:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        pl.DataFrame().write_parquet(p)
        return p
    records = [r.model_dump() for r in rows]
    df = pl.from_dicts(records)
    df.write_parquet(p)
    return p


def read_models[T](path: Path | str, model: type[T]) -> list[T]:
    df = pl.read_parquet(path)
    callable_model: Any = model
    return [callable_model.model_validate(row) for row in df.to_dicts()]
