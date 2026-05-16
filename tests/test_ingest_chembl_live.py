from __future__ import annotations

from dwm.ingest.chembl import activity_to_assay, iter_activities_by_target


def test_iter_activities_with_cassette(vcr):
    """Test iter_activities_by_target replays from VCR cassette.

    This test exercises the live HTTP path without network access by replaying
    a recorded cassette. It validates that:
    1. The API returns activities
    2. Each activity can be converted to an Assay (or None) without exceptions
    """
    with vcr.use_cassette("chembl_CHEMBL2842_activities.yaml"):
        activities = list(iter_activities_by_target("CHEMBL2842", max_pages=1, limit_per_page=50))

        # Assert we got at least some activities
        assert len(activities) > 0, "Expected at least one activity from CHEMBL2842"

        # Validate each activity passes through activity_to_assay without exception
        for raw_activity in activities:
            # This should never raise an exception, even if it returns None
            assay = activity_to_assay(raw_activity, target_uniprot_id="P00533")
            # assay can be Assay or None, both are valid
            assert assay is None or assay.source == "ChEMBL"
