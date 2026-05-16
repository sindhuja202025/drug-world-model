from __future__ import annotations

from pathlib import Path

import pytest
import vcr as vcrpy


@pytest.fixture(scope="session")
def cassette_dir() -> Path:
    return Path(__file__).parent / "cassettes"


@pytest.fixture
def vcr(cassette_dir: Path) -> vcrpy.VCR:
    """VCR instance for recording/replaying HTTP interactions."""
    return vcrpy.VCR(
        cassette_library_dir=str(cassette_dir),
        record_mode="once",  # Record once, replay if cassette exists
        match_on=["method", "scheme", "host", "port", "path", "query"],
        decode_compressed_response=True,
    )
