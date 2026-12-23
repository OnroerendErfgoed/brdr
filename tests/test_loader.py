import geopandas as gpd
import pytest
from shapely import from_wkt
from shapely.geometry import shape

from brdr.aligner import Aligner
from brdr.be.grb.enums import GRBType
from brdr.be.grb.loader import GRBActualLoader
from brdr.be.oe.loader import OnroerendErfgoedLoader
from brdr.loader import DictLoader
from brdr.loader import (
    GeoJsonUrlLoader,
    GeoDataFrameLoader,
)
from brdr.typings import FeatureCollection
from tests.testdata.overlap import (
    GRB_MOCK_FEATURE_COUNT,
    overlapping_feature_collection,
)
from tests.testdata.responses import grb_responses, mercator_responses


class TestExamples:

    @pytest.mark.usefixtures("callback_grb_response")
    def test_load_data(self, requests_mock):
        """Thematic (OE) and reference (GRB ADP) loaders fill the aligner.

        Regression #430: this used to assert `is not None` on data that never
        overlapped the mock. The end-to-end alignment itself is covered by
        test_examples.py.
        """
        response = overlapping_feature_collection(mercator_responses.response1)
        requests_mock.add(
            requests_mock.GET,
            "https://www.mercator.vlaanderen.be/raadpleegdienstenmercatorpubliek/wfs?SERVICE=WFS&VERSION=2.0.0&REQUEST=GetFeature&TYPENAMES=ps:ps_aandobj&SRSNAME=http://www.opengis.net/def/crs/EPSG/0/31370&outputFormat=application/json&limit=10000&CQL_FILTER=uri+IN+('https://id.erfgoed.net/aanduidingsobjecten/131635')",
            json=response,
            status=200,
        )
        aligner = Aligner(crs="EPSG:31370")
        thematic_loader = OnroerendErfgoedLoader(
            crs="EPSG:31370",
            objectids=["https://id.erfgoed.net/aanduidingsobjecten/131635"],
        )
        reference_loader = GRBActualLoader(
            grb_type=GRBType.ADP, aligner=aligner, partition=1000
        )

        aligner.thematic_data = thematic_loader.load_data()
        aligner.reference_data = reference_loader.load_data()

        assert len(aligner.thematic_data.features) == 1
        thematic = next(iter(aligner.thematic_data.features.values())).geometry
        assert thematic.equals(shape(response["features"][0]["geometry"]))
        # one reference feature per mocked parcel, keyed by its CAPAKEY
        expected_keys = {
            f["properties"]["CAPAKEY"] for f in grb_responses.grb_response["features"]
        }
        assert len(expected_keys) == GRB_MOCK_FEATURE_COUNT
        assert set(aligner.reference_data.features) == expected_keys
        # the thematic geometry lies over the loaded parcels
        assert any(
            f.geometry.intersects(thematic)
            for f in aligner.reference_data.features.values()
        )

    def test__prepare_thematic_data(self):
        geojson: FeatureCollection = {
            "type": "FeatureCollection",
            "name": "theme",
            "crs": {
                "type": "name",
                "properties": {"name": "urn:ogc:def:crs:EPSG::31370"},
            },
            "features": [
                {
                    "type": "Feature",
                    "properties": {"fid": 4, "id": 4, "theme_identifier": "4"},
                    "geometry": {
                        "type": "MultiPolygon",
                        "coordinates": [
                            [
                                [
                                    [174647.924166895216331, 170964.980246312363306],
                                    [174693.204879119351972, 170943.531487890402786],
                                    [174696.382472959638108, 170930.82111252922914],
                                    [174678.905706838035258, 170901.428369506524177],
                                    [174660.634542256389977, 170861.708446502889274],
                                    [174641.56897921464406, 170820.399726579111302],
                                    [174593.905071610264713, 170839.46528962085722],
                                    [174614.559431572153699, 170881.568408004706725],
                                    [174628.064205393398879, 170926.054721768799936],
                                    [174647.924166895216331, 170964.980246312363306],
                                ]
                            ]
                        ],
                    },
                }
            ],
        }

        gdf = gpd.GeoDataFrame.from_features(geojson["features"])
        gdf.set_crs(epsg=31370, inplace=True)

        thematic_loader = GeoDataFrameLoader(data=gdf, id_property="theme_identifier")

        aligner = Aligner(crs="EPSG:31370")
        aligner.thematic_data = thematic_loader.load_data()
        assert aligner.thematic_data.features["4"].geometry == shape(
            geojson["features"][0]["geometry"]
        )


def test_load_thematic_data_by_url(requests_mock, haspengouw_geojson):
    requests_mock.add(
        requests_mock.GET,
        "https://mock.com/haspengouw.geojson",
        json=haspengouw_geojson,
        status=200,
    )
    aligner = Aligner(crs="EPSG:31370")
    aligner.load_thematic_data(
        GeoJsonUrlLoader("https://mock.com/haspengouw.geojson", "Id")
    )
    # the fixture holds one feature, identified by its "Id" property
    assert list(aligner.thematic_data.features) == [
        f["properties"]["Id"] for f in haspengouw_geojson["features"]
    ]
    assert aligner.thematic_data.features[0].geometry.equals(
        shape(haspengouw_geojson["features"][0]["geometry"])
    )


def test_load_reference_data_url(requests_mock, haspengouw_geojson):
    requests_mock.add(
        requests_mock.GET,
        "https://mock.com/haspengouw.geojson",
        json=haspengouw_geojson,
        status=200,
    )
    aligner = Aligner(crs="EPSG:31370")

    aligner.load_reference_data(
        GeoJsonUrlLoader("https://mock.com/haspengouw.geojson", "Id")
    )

    assert list(aligner.reference_data.features) == [
        f["properties"]["Id"] for f in haspengouw_geojson["features"]
    ]
    assert aligner.reference_data.features[0].geometry.equals(
        shape(haspengouw_geojson["features"][0]["geometry"])
    )


def test_feature_collection_geodataframe_roundtrip():
    source_dict = {
        "a": from_wkt("LINESTRING (0 0, 1 1)"),
        "b": from_wkt("POINT (2 3)"),
    }
    source_props = {
        "a": {"name": "alpha", "weight": 1},
        "b": {"name": "beta", "weight": 2},
    }

    original = DictLoader(
        data_dict=source_dict,
        data_dict_properties=source_props,
        is_reference=False,
    ).load_data()

    gdf = original.to_gdf()
    reconstructed = type(original).from_geodataframe(
        gdf,
        id_fieldname=original.id_fieldname,
        is_reference=False,
    )

    assert set(reconstructed.features.keys()) == set(original.features.keys())
    for key in original.features.keys():
        assert reconstructed.features[key].geometry.equals(
            original.features[key].geometry
        )
        assert (
            reconstructed.features[key].properties == original.features[key].properties
        )


def test_geodataframeloader_equivalent_to_dictloader():
    data_dict = {
        "id1": from_wkt("POINT (0 0)"),
        "id2": from_wkt("LINESTRING (0 0, 2 0)"),
    }
    data_props = {
        "id1": {"category": "p", "value": 10},
        "id2": {"category": "l", "value": 20},
    }

    dict_loaded = DictLoader(
        data_dict=data_dict,
        data_dict_properties=data_props,
        is_reference=True,
    ).load_data()

    gdf_rows = []
    for key, geom in data_dict.items():
        row = dict(data_props[key])
        row["my_id"] = key
        row["geometry"] = geom
        gdf_rows.append(row)
    gdf = gpd.GeoDataFrame(gdf_rows, geometry="geometry", crs="EPSG:31370")
    gdf_loaded = GeoDataFrameLoader(
        data=gdf,
        id_property="my_id",
        is_reference=True,
    ).load_data()

    assert set(dict_loaded.features.keys()) == set(gdf_loaded.features.keys())
    for key in dict_loaded.features.keys():
        assert gdf_loaded.features[key].geometry.equals(
            dict_loaded.features[key].geometry
        )
        assert (
            gdf_loaded.features[key].properties == dict_loaded.features[key].properties
        )


def _fc(features):
    return {"type": "FeatureCollection", "features": features}


def _feat(fid, wkt_box):
    from shapely.geometry import box, mapping

    return {
        "type": "Feature",
        "properties": {"id": fid},
        "geometry": mapping(box(*wkt_box)),
    }


def test_geojson_duplicate_ids_with_different_geometries_raise():
    from brdr.aligner import Aligner
    from brdr.loader import GeoJsonLoader

    fc = _fc([_feat("a", (0, 0, 1, 1)), _feat("a", (0, 0, 2, 2))])
    aligner = Aligner(crs="EPSG:3812")
    with pytest.raises(ValueError, match="Duplicate feature id 'a'"):
        aligner.load_thematic_data(GeoJsonLoader(id_property="id", data=fc))


def test_geojson_identical_duplicates_are_kept_once():
    from brdr.aligner import Aligner
    from brdr.loader import GeoJsonLoader

    fc = _fc([_feat("a", (0, 0, 1, 1)), _feat("a", (0, 0, 1, 1))])
    aligner = Aligner(crs="EPSG:3812")
    aligner.load_thematic_data(GeoJsonLoader(id_property="id", data=fc))
    assert list(aligner.thematic_data.features) == ["a"]


def test_geodataframe_duplicate_ids_raise_with_relevant_distance_hint():
    import geopandas as gpd
    from shapely.geometry import box

    from brdr.aligner import Aligner
    from brdr.loader import GeoDataFrameLoader

    gdf = gpd.GeoDataFrame(
        {"id": ["a", "a"], "relevant_distance": [1, 2]},
        geometry=[box(0, 0, 1, 1), box(0, 0, 2, 2)],
    )
    aligner = Aligner(crs="EPSG:3812")
    with pytest.raises(ValueError, match="relevant_distance"):
        aligner.load_thematic_data(GeoDataFrameLoader(id_property="id", data=gdf))


def test_input_keyword_is_removed():
    """The `_input=` alias of `data=` was removed in 0.20.0 (#476)."""
    from brdr.loader import GeoDataFrameLoader
    from brdr.loader import GeoJsonLoader

    fc = _fc([_feat("a", (0, 0, 1, 1))])
    with pytest.raises(TypeError):
        GeoJsonLoader(id_property="id", _input=fc)
    with pytest.raises(TypeError):
        GeoDataFrameLoader(id_property="id", _input=None)
    loader = GeoJsonLoader(id_property="id", data=fc)
    assert list(loader.load_data().features) == ["a"]


def test_thematic_data_is_never_marked_as_reference():
    from shapely.geometry import box

    from brdr.aligner import Aligner
    from brdr.loader import DictLoader

    aligner = Aligner(crs="EPSG:3812")
    aligner.load_thematic_data(DictLoader({"a": box(0, 0, 1, 1)}, is_reference=True))
    assert aligner.thematic_data.is_reference is False


def test_oe_loader_takes_aligner_crs_and_rejects_a_different_one():
    from brdr.aligner import Aligner
    from brdr.be.oe.loader import OnroerendErfgoedLoader

    aligner = Aligner(crs="EPSG:31370")
    loader = OnroerendErfgoedLoader(objectids=[1])
    assert loader.crs is None
    aligner._check_loader_crs(loader)
    assert loader.crs == aligner.crs

    mismatch = OnroerendErfgoedLoader(objectids=[1], crs="EPSG:3812")
    with pytest.raises(ValueError, match="CRS mismatch"):
        aligner.load_thematic_data(mismatch)
