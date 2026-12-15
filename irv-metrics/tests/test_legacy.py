from contextlib import nullcontext
from types import SimpleNamespace

import pytest
from fastapi import HTTPException, Request

from irv_metrics import queries
from irv_metrics.adapters.legacy import create_router
from irv_metrics.specs import CURVES


@pytest.fixture
def legacy(monkeypatch):
    router, catalog = create_router(SimpleNamespace(connection=nullcontext))
    monkeypatch.setattr(catalog, "ensure_fresh", lambda: None)
    catalog.countries = [{"iso3": "KEN"}]
    catalog.areas = {(queries.CGAZ, "KEN"): ("KEN", 0, "Kenya")}
    catalog.order = {}
    catalog.series = {}
    catalog.units = {}
    return {route.name: route.endpoint for route in router.routes}, catalog


def test_concentration_uses_the_national_index_for_each_curve_slice(
    legacy, monkeypatch
):
    routes, catalog = legacy
    baseline_dims = {"scenario": "baseline_protected"}
    adapted_dims = {
        "urbanisation_threshold": "urban_centre",
        "design_return_period_years": "50",
    }
    for series_id, dims in [
        (1, baseline_dims),
        (2, {**adapted_dims, "scenario": "flood_protection"}),
    ]:
        catalog.series[
            (CURVES.id, "cumulative_exposure_share", frozenset(dims.items()))
        ] = series_id
    points = {1: [(0.5, 0.7)], 2: [(0.5, 0.6)]}
    monkeypatch.setattr(
        queries, "curve_points", lambda conn, series_id, area: points[series_id]
    )
    observations = {
        "adaptation-outcomes/dry-proofing": [
            ("concentration_index", {"adaptation_state": "baseline"}, -0.2)
        ],
        "adaptation-outcomes/flood-protection": [
            (
                "concentration_index",
                {**adapted_dims, "adaptation_state": "adapted"},
                -0.1,
            ),
            (
                "concentration_index",
                {**adapted_dims, "adaptation_state": "change"},
                0.09,
            ),
            (
                "concentration_index",
                {
                    **adapted_dims,
                    "design_return_period_years": "20",
                    "adaptation_state": "adapted",
                },
                0.4,
            ),
        ],
    }

    def area_observations(conn, dataset, area):
        assert area == "KEN"
        return observations[dataset][:]

    monkeypatch.setattr(queries, "area_observations", area_observations)
    concentration = routes["concentration"]
    args = ("ken", "flood", "jrc", "baseline_protected")
    baseline = {
        "points": [{"cumulative_population_share": 0.5, "value": 0.7}],
        "concentration_index": {"value": -0.2},
    }
    assert concentration(*args) == {"baseline": baseline, "adapted": None}
    assert concentration(*args, "flood_protection", "30", 50) == {
        "baseline": baseline,
        "adapted": {
            "points": [{"cumulative_population_share": 0.5, "value": 0.6}],
            "concentration_index": {"value": -0.1},
            "change": {"value": 0.09},
        },
    }
    with pytest.raises(HTTPException) as exc:
        concentration(*args, "flood_protection", "30")
    assert exc.value.status_code == 422


def test_profiles_return_complete_fact_bags(legacy, monkeypatch):
    routes, catalog = legacy
    accessibility = "vulnerability/accessibility"
    facilities = "exposure/healthcare-facilities"
    catalog.units = {
        (accessibility, "travel_time_avg"): "minutes",
        (accessibility, "pop_within_threshold"): "people",
        (facilities, "count"): "facilities",
        (facilities, "per_100k"): "facilities_per_100k_people",
        ("adaptation-outcomes/dry-proofing", "area_dry_proofed"): "m2",
    }
    observations = {
        accessibility: [
            (
                "travel_time_avg",
                {
                    "facility_type": "schools",
                    "travel_mode": "motorised",
                    "demographic_group": "female",
                },
                0,
            )
        ],
        facilities: [
            ("count", {}, 5),
            ("per_100k", {"demographic_group": "elderly"}, 17),
        ],
        "adaptation-outcomes/dry-proofing": [
            ("area_dry_proofed", {}, 3),
            ("concentration_index", {"adaptation_state": "baseline"}, -0.2),
        ],
    }
    monkeypatch.setattr(
        queries,
        "area_observations",
        lambda conn, dataset, area: observations[dataset][:],
    )
    request = Request({"type": "http", "query_string": b"demographic_group=total"})
    profile = routes["profile"]
    access = profile(request, "vulnerability", "accessibility", "ken", "KEN")
    facilities = profile(request, "exposure", "healthcare-facilities", "ken", "KEN")
    outcomes = profile(
        Request({"type": "http", "query_string": b""}),
        "adaptation-outcomes",
        "dry-proofing",
        "ken",
        "KEN",
    )
    groups = {
        "total",
        "female",
        "male",
        "infant",
        "schoolage",
        "working",
        "childbearing",
        "elderly",
    }
    assert set(access["hospitals"]["walking"]) == groups
    assert access["schools"]["motorised"]["female"]["travel_time_avg"]["value"] == 0
    assert access["hospitals"]["walking"]["male"]["pop_within_120min"]["value"] is None
    assert set(facilities["per_100k"]) == groups
    assert facilities["per_100k"]["elderly"]["value"] == 17
    assert facilities["per_100k"]["total"]["value"] is None
    assert facilities["count"]["value"] == 5
    assert outcomes["cost_quantity"]["value"] == 3
    assert "concentration_index" not in outcomes
