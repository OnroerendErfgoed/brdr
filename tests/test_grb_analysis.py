"""Tests for the false-positive GRB parcel analysis (brdr.be.grb.analysis).

All tests run offline: the GRB loader is replaced by a DictLoader and the
PostGIS database by a fake DB-API connection.
"""

import pytest
from shapely import box

from brdr.be.grb import analysis
from brdr.be.grb.analysis import (
    FALSE_POSITIVE_WKT,
    FP_ESTIMATION_COLUMN_NAME,
    _build_reference_intersect_query,
    _load_postgis_reference_dict,
    get_false_positive_grb_parcels_dataframe,
)
from brdr.loader import DictLoader

# Three adjacent reference parcels; the thematic feature covers parcel A and
# B completely and overlaps parcel C by a small sliver (a false positive).
REFERENCE = {
    "A": box(0, 0, 50, 50),
    "B": box(50, 0, 100, 50),
    "C": box(0, 50, 100, 100),
}
THEMATIC_GEOM = box(0, 0, 100, 50.3)

DATA = {
    "type": "FeatureCollection",
    "features": [
        {
            "type": "Feature",
            "properties": {"id": "theme_1"},
            "geometry": THEMATIC_GEOM.__geo_interface__,
        }
    ],
}

INJECTION_IDENTIFIERS = [
    "adp; DROP TABLE adp",
    "adp--",
    'adp" OR 1=1',
    "adp'",
    "a b",
    "1adp",
    "",
    "a.b.c",
    "a" * 64,
    None,
    42,
]


class _FakeCursor:
    def __init__(self, connection):
        self.connection = connection
        self.description = None
        self._rows = []

    def execute(self, sql, params=None):
        self.connection.executed.append((sql, params))
        self.description = [("capakey",), ("geom",)]
        self._rows = [(k, g.wkb_hex) for k, g in self.connection.rows.items()]

    def fetchall(self):
        return list(self._rows)

    def close(self):
        pass


class FakeConnection:
    """Minimal DB-API connection that records the executed queries."""

    def __init__(self, rows):
        self.rows = rows
        self.executed = []

    def cursor(self):
        return _FakeCursor(self)

    def commit(self):
        pass

    def rollback(self):
        pass


def test_build_reference_intersect_query():
    sql = _build_reference_intersect_query("adp", "capakey", "geom")
    assert sql == (
        "SELECT capakey, geom FROM adp WHERE ST_Intersects(geom, "
        "ST_SetSRID(ST_GeomFromText(%(wkt)s), %(srid)s))"
    )


def test_build_reference_intersect_query_schema_qualified_table():
    sql = _build_reference_intersect_query("grb.adp_20260401", "CaPaKey", "geom")
    assert "FROM grb.adp_20260401 " in sql
    assert sql.startswith("SELECT CaPaKey, geom ")


@pytest.mark.parametrize("bad", INJECTION_IDENTIFIERS)
@pytest.mark.parametrize("argument", ["tablename", "ref_id_name", "geometry_name"])
def test_build_reference_intersect_query_rejects_unsafe_identifiers(argument, bad):
    kwargs = {"tablename": "adp", "ref_id_name": "capakey", "geometry_name": "geom"}
    kwargs[argument] = bad
    with pytest.raises(ValueError, match=argument):
        _build_reference_intersect_query(**kwargs)


@pytest.mark.parametrize("bad", ["public.adp", "adp.geom"])
def test_schema_only_allowed_for_tablename(bad):
    with pytest.raises(ValueError):
        _build_reference_intersect_query("adp", bad, "geom")
    with pytest.raises(ValueError):
        _build_reference_intersect_query("adp", "capakey", bad)


def test_load_postgis_reference_dict_passes_values_as_parameters():
    conn = FakeConnection(REFERENCE)
    # The geometry and SRID must not end up in the query text
    search_geom = box(0, 0, 10, 10)

    result = _load_postgis_reference_dict(
        conn, search_geom, 3812, "adp", "capakey", "geom"
    )

    assert len(conn.executed) == 1
    sql, params = conn.executed[0]
    assert sql == _build_reference_intersect_query("adp", "capakey", "geom")
    assert params == {"wkt": search_geom.wkt, "srid": 3812}
    assert "POLYGON" not in sql and "3812" not in sql
    assert set(result) == set(REFERENCE)
    for key, geom in REFERENCE.items():
        assert result[key].equals(geom)


def _check_result(df, metrics):
    assert metrics["total_count"] == 1
    assert metrics["success_ids"] == ["theme_1"]
    assert metrics["failed_ids"] == []
    assert list(df["id"]) == ["theme_1"]
    row = df.iloc[0]
    assert row["brdr_state"] is not None
    assert row[FP_ESTIMATION_COLUMN_NAME] == len(row["fp_parcels"])
    assert set(row["fp_parcels"]) <= set(REFERENCE)
    assert isinstance(row[FALSE_POSITIVE_WKT], str)


def test_false_positive_analysis_with_mocked_grb_loader(monkeypatch):
    created = []

    def fake_grb_loader(*args, **kwargs):
        created.append(kwargs)
        return DictLoader(data_dict=dict(REFERENCE))

    monkeypatch.setattr(analysis, "GRBActualLoader", fake_grb_loader)

    df, metrics = get_false_positive_grb_parcels_dataframe(data=DATA, id_name="id")

    assert len(created) == 1
    _check_result(df, metrics)
    # Parcel C is only touched by a 0.3 m sliver: it is a false positive
    assert df.iloc[0]["fp_parcels"] == ["C"]


def test_false_positive_analysis_with_postgis_connection(monkeypatch):
    def no_grb_loader(*args, **kwargs):  # pragma: no cover - must not be called
        raise AssertionError("GRB loader must not be used with conn_str")

    monkeypatch.setattr(analysis, "GRBActualLoader", no_grb_loader)
    conn = FakeConnection(REFERENCE)

    df, metrics = get_false_positive_grb_parcels_dataframe(
        data=DATA,
        id_name="id",
        conn_str=conn,
        tablename="adp_20260401",
        ref_id_name="capakey",
        geometry_name="geom",
    )

    _check_result(df, metrics)
    assert df.iloc[0]["fp_parcels"] == ["C"]
    assert len(conn.executed) == 1
    sql, params = conn.executed[0]
    assert sql == _build_reference_intersect_query("adp_20260401", "capakey", "geom")
    assert params["srid"] == 3812
    assert params["wkt"].startswith("POLYGON")


def test_false_positive_analysis_rejects_unsafe_tablename_before_processing():
    conn = FakeConnection(REFERENCE)
    with pytest.raises(ValueError, match="tablename"):
        get_false_positive_grb_parcels_dataframe(
            data=DATA,
            id_name="id",
            conn_str=conn,
            tablename="adp; DROP TABLE adp",
        )
    assert conn.executed == []
