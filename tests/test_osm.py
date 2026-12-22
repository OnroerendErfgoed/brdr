import geopandas as gpd
import pandas as pd
from shapely.affinity import translate

from brdr.aligner import Aligner
from brdr.geometry_utils import geom_from_wkt
from brdr.loader import DictLoader
from brdr.osm.loader import OSMLoader

THEMATIC_WKT = (
    "POLYGON ((172355.21254837638116442 171905.62395133438985795, "
    "172365.70286233740625903 171900.59734256137744524, "
    "172359.91133483810699545 171887.48445011011790484, "
    "172357.17948224407155067 171887.70299831763259135, "
    "172355.86819299895432778 171884.42477520479587838, "
    "172346.90771649059024639 171888.14009473266196437, "
    "172355.21254837638116442 171905.62395133438985795))"
)


def _osm_buildings_gdf():
    """GeoDataFrame shaped like the output of ``osmnx.features_from_bbox``.

    osmnx returns WGS84 features indexed by (element, id).
    """
    building = geom_from_wkt(THEMATIC_WKT)
    neighbour = translate(building, xoff=15)
    gdf = gpd.GeoDataFrame(
        {"building": ["yes", "house"], "name": [None, "neighbour"]},
        geometry=[building, neighbour],
        crs="EPSG:31370",
        index=pd.MultiIndex.from_tuples(
            [("way", 1001), ("way", 1002)], names=["element", "id"]
        ),
    )
    return gdf.to_crs("EPSG:4326")


def test_osmloader(monkeypatch, tmp_path):
    calls = []

    def fake_features_from_bbox(bbox, tags):
        calls.append((bbox, tags))
        return _osm_buildings_gdf()

    monkeypatch.setattr(
        "brdr.osm.loader.ox.features_from_bbox", fake_features_from_bbox
    )
    # osmnx writes its cache to ./cache when it does real requests.
    monkeypatch.chdir(tmp_path)

    aligner = Aligner(crs="EPSG:31370")
    aligner.load_thematic_data(
        DictLoader(data_dict={"my_building_id": geom_from_wkt(THEMATIC_WKT)})
    )
    loader = OSMLoader(osm_tags={"building": True}, aligner=aligner)
    aligner.load_reference_data(loader)

    # The query is done once, in WGS84, with the requested tags.
    assert len(calls) == 1
    (west, south, east, north), tags = calls[0]
    assert tags == {"building": True}
    assert 2 < west < east < 7 and 49 < south < north < 52

    # Features are reprojected back to the aligner CRS.
    assert len(aligner.reference_data.features) == 2
    assert aligner.reference_data.crs == aligner.crs
    assert set(aligner.reference_data.features) == {1001, 1002}
    ref_geom = aligner.reference_data.features[1001].geometry
    assert ref_geom.centroid.distance(geom_from_wkt(THEMATIC_WKT).centroid) < 0.01

    aligner_result = aligner.process(relevant_distances=[1])
    assert "my_building_id" in aligner_result.get_results(aligner=aligner)

    assert not (tmp_path / "cache").exists()
