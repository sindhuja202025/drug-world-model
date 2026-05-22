from __future__ import annotations

from typing import Any

from dwm.ingest.chembl import activity_to_assay, iter_activities_by_target


def test_iter_activities_with_cassette(vcr: Any) -> None:
    """Test iter_activities_by_target replays from VCR cassette."""
    with vcr.use_cassette("chembl_CHEMBL2842_activities.yaml"):
        activities = list(iter_activities_by_target("CHEMBL2842", max_pages=1, limit_per_page=50))
        assert len(activities) > 0, "Expected at least one activity from CHEMBL2842"
        for raw_activity in activities:
            assay = activity_to_assay(raw_activity, target_uniprot_id="P00533")
            assert assay is None or assay.source == "ChEMBL"
