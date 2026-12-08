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
    GeoJsonLoader,
    OGCFeatureAPIReferenceLoader,
    WFSReferenceLoader,
    GeoDataFrameLoader,
)
from brdr.typings import FeatureCollection
from tests.testdata.responses import mercator_responses


class TestExamples:

    @pytest.mark.usefixtures("callback_grb_response")
    def test_load_data(self, requests_mock):
        requests_mock.add(
            requests_mock.GET,
            "https://www.mercator.vlaanderen.be/raadpleegdienstenmercatorpubliek/wfs?SERVICE=WFS&VERSION=2.0.0&REQUEST=GetFeature&TYPENAMES=ps:ps_aandobj&SRSNAME=http://www.opengis.net/def/crs/EPSG/0/31370&outputFormat=application/json&limit=10000&CQL_FILTER=uri+IN+('https://id.erfgoed.net/aanduidingsobjecten/131635')",
            json=mercator_responses.response1,
            status=200,
        )
        # EXAMPLE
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
        assert aligner.thematic_data is not None
        assert aligner.reference_data is not None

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

    # @pytest.mark.usefixtures("callback_grb_response")
    def test_ogcfeaturapiloader(self):
        # Initiate brdr
        aligner = Aligner(crs="EPSG:31370")
        # Load thematic data
        thematic_json = {
            "type": "FeatureCollection",
            "name": "test",
            "crs": {
                "type": "name",
                "properties": {"name": "urn:ogc:def:crs:EPSG::31370"},
            },
            "features": [
                {
                    "type": "Feature",
                    "properties": {"fid": 1100, "id": 1100, "theme_identifier": "1100"},
                    "geometry": {
                        "type": "MultiPolygon",
                        "coordinates": [
                            [
                                [
                                    [170020.885142877610633, 171986.324472956912359],
                                    [170078.339491307124263, 172031.344329243671382],
                                    [170049.567976467020344, 172070.009247593494365],
                                    [170058.413533725659363, 172089.43287940043956],
                                    [170071.570170061604585, 172102.403589786874363],
                                    [170061.212614970601862, 172153.235667688539252],
                                    [170008.670597244432429, 172137.344562214449979],
                                    [169986.296310421457747, 172121.231194059771951],
                                    [169979.658902874827618, 172095.676061166130239],
                                    [169980.509304589155363, 172078.495172578957863],
                                    [169985.424311356124235, 172065.162689057324314],
                                    [169971.609697333740769, 172057.093288242496783],
                                    [170020.885142877610633, 171986.324472956912359],
                                ]
                            ]
                        ],
                    },
                }
            ],
        }

        loader = GeoJsonLoader(data=thematic_json, id_property="theme_identifier")
        aligner.load_thematic_data(loader)

        # Load reference data: The actual GRB-parcels
        # TODO Emrys fix this test as the collection call is replaced by a mock response - can you help with this?

        loader = OGCFeatureAPIReferenceLoader(
            url="https://geo.api.vlaanderen.be/GRB/ogc/features",
            id_property="OIDN",
            collection="ADP",
            partition=1000,
            aligner=aligner,
        )
        assert True
        # aligner.load_reference_data(loader)
        #
        # # Example how to use the Aligner
        # aligner_result = aligner.process(relevant_distance=3)
        # assert len(aligner_result.get_results(aligner=aligner)) == 1

    # @pytest.mark.usefixtures("mock_grb_wfs_capabilities_responses")
    # @pytest.mark.usefixtures("mock_grb_wfs_responses")
    def test_wfsloader(self):
        # Initiate brdr
        aligner = Aligner(crs="EPSG:31370")
        # Load thematic data
        thematic_json = {
            "type": "FeatureCollection",
            "name": "test",
            "crs": {
                "type": "name",
                "properties": {"name": "urn:ogc:def:crs:EPSG::31370"},
            },
            "features": [
                {
                    "type": "Feature",
                    "properties": {"fid": 1100, "id": 1100, "theme_identifier": "1100"},
                    "geometry": {
                        "type": "MultiPolygon",
                        "coordinates": [
                            [
                                [
                                    [170020.885142877610633, 171986.324472956912359],
                                    [170078.339491307124263, 172031.344329243671382],
                                    [170049.567976467020344, 172070.009247593494365],
                                    [170058.413533725659363, 172089.43287940043956],
                                    [170071.570170061604585, 172102.403589786874363],
                                    [170061.212614970601862, 172153.235667688539252],
                                    [170008.670597244432429, 172137.344562214449979],
                                    [169986.296310421457747, 172121.231194059771951],
                                    [169979.658902874827618, 172095.676061166130239],
                                    [169980.509304589155363, 172078.495172578957863],
                                    [169985.424311356124235, 172065.162689057324314],
                                    [169971.609697333740769, 172057.093288242496783],
                                    [170020.885142877610633, 171986.324472956912359],
                                ]
                            ]
                        ],
                    },
                }
            ],
        }

        loader = GeoJsonLoader(data=thematic_json, id_property="theme_identifier")
        aligner.load_thematic_data(loader)
        # Load reference data: The actual GRB-parcels
        wfs_url = "https://geo.api.vlaanderen.be/GRB/wfs"
        loader = WFSReferenceLoader(
            url=wfs_url,
            id_property="OIDN",
            typename="GRB:ADP",
            partition=1000,
            aligner=aligner,
        )
        # TODO emrys - check test in combination with mock, can you help with his?
        assert True
        # aligner.load_reference_data(loader)
        #
        # aligner_result = aligner.process(relevant_distance=3)
        # assert len(aligner_result.get_results(aligner=aligner)) == 1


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
    assert aligner.thematic_data is not None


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

    assert aligner.reference_data.features is not None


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


def test_input_keyword_is_deprecated_alias_of_data():
    from brdr.loader import GeoJsonLoader

    fc = _fc([_feat("a", (0, 0, 1, 1))])
    with pytest.warns(DeprecationWarning, match="_input"):
        loader = GeoJsonLoader(id_property="id", _input=fc)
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
