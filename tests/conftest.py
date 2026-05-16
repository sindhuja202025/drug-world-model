from __future__ import annotations

from pathlib import Path

import pytest
import vcr as vcrpy


@pytest.fixture(scope="session")
def cassette_dir() -> Path:
    return Path(__file__).parent / "cassettes"


def _vcr_before_record_response(response):
    """Filter out large/unnecessary headers before recording."""
    # Keep only essential response headers
    response["headers"] = {
        k: v
        for k, v in response["headers"].items()
        if k.lower()
        not in [
            "set-cookie",
            "server",
            "date",
            "expires",
            "cache-control",
            "age",
            "vary",
        ]
    }
    return response


@pytest.fixture
def vcr(cassette_dir: Path) -> vcrpy.VCR:
    """VCR instance for recording/replaying HTTP interactions."""
    return vcrpy.VCR(
        cassette_library_dir=str(cassette_dir),
        record_mode="once",
        match_on=["method", "scheme", "host", "port", "path", "query"],
        decode_compressed_response=True,
        before_record_response=_vcr_before_record_response,
    )
