from __future__ import annotations

import math
from collections.abc import Iterator
from typing import Any

import httpx
from tenacity import retry, stop_after_attempt, wait_exponential

try:
    from vcr.errors import CannotOverwriteExistingCassetteException
except ImportError:
    # Fallback if vcr not installed (for non-test code paths)
    CannotOverwriteExistingCassetteException = Exception  # type: ignore

from dwm.schemas import Assay

CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"
USER_AGENT = "drug-world-model/0.1 (https://github.com/ravimeduri76/drug-world-model)"

_BINDING_TYPES = {"IC50", "Ki", "Kd", "EC50"}
_NM_UNITS = {"nM"}


@retry(stop=stop_after_attempt(4), wait=wait_exponential(multiplier=1, min=2, max=20))
def _get_page(client: httpx.Client, url: str, params: dict[str, Any]) -> dict[str, Any]:
    try:
        r = client.get(url, params=params, timeout=60.0)
        r.raise_for_status()
        data: dict[str, Any] = r.json()
        return data

    except CannotOverwriteExistingCassetteException:
        # VCR cassette error: fail fast, don't retry (this is not a network error)
        raise


def iter_activities_by_target(
    target_chembl_id: str,
    *,
    limit_per_page: int = 1000,
    max_pages: int | None = None,
    client: httpx.Client | None = None,
) -> Iterator[dict[str, Any]]:
    owned = client is None
    if client is None:
        client = httpx.Client(headers={"User-Agent": USER_AGENT})
    try:
        url = f"{CHEMBL_BASE}/activity.json"
        params: dict[str, Any] = {
            "target_chembl_id": target_chembl_id,
            "limit": limit_per_page,
            "offset": 0,
        }
        page = 0
        while True:
            data = _get_page(client, url, params)
            activities = data.get("activities", [])
            if not activities:
                return
            yield from activities
            page += 1
            if max_pages is not None and page >= max_pages:
                return
            page_meta = data.get("page_meta", {})
            next_url = page_meta.get("next")
            if not next_url:
                return
            params["offset"] = params["offset"] + limit_per_page
    finally:
        if owned:
            client.close()


def _to_p_value(value_nm: float | None) -> float | None:
    if value_nm is None or value_nm <= 0:
        return None
    molar = value_nm * 1e-9
    return -math.log10(molar)


def activity_to_assay(raw: dict[str, Any], target_uniprot_id: str | None) -> Assay | None:
    s_type = raw.get("standard_type")
    s_value = raw.get("standard_value")
    s_units = raw.get("standard_units")
    if s_type not in _BINDING_TYPES or s_value is None:
        return None
    try:
        value = float(s_value)
    except (TypeError, ValueError):
        return None

    p_value = _to_p_value(value) if s_units in _NM_UNITS else None

    return Assay(
        source="ChEMBL",
        source_assay_id=raw.get("assay_chembl_id"),
        target_uniprot_id=target_uniprot_id,
        target_chembl_id=raw.get("target_chembl_id"),
        ligand_chembl_id=raw.get("molecule_chembl_id"),
        ligand_smiles=raw.get("canonical_smiles"),
        standard_type=s_type,
        standard_value=value,
        standard_units=s_units,
        standard_relation=raw.get("standard_relation"),
        p_value=p_value,
        assay_type=raw.get("assay_type"),
        confidence_score=raw.get("confidence_score"),
        document_id=raw.get("document_chembl_id"),
    )


def collect_assays(
    target_chembl_id: str,
    *,
    target_uniprot_id: str | None = None,
    max_pages: int | None = None,
    client: httpx.Client | None = None,
) -> list[Assay]:
    out: list[Assay] = []
    for raw in iter_activities_by_target(target_chembl_id, max_pages=max_pages, client=client):
        a = activity_to_assay(raw, target_uniprot_id=target_uniprot_id)
        if a is not None:
            out.append(a)
    return out
