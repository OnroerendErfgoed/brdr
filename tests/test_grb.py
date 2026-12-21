from datetime import date
from urllib.parse import parse_qs, urlparse

from shapely import Polygon
from shapely import from_wkt
from shapely.geometry import box, mapping

from brdr.aligner import Aligner
from brdr.be.grb.enums import GRBType
from brdr.be.grb.grb import update_featurecollection_to_actual_grb
from brdr.be.grb.loader import GRBActualLoader, GRBFiscalParcelLoader
from brdr.be.grb.loader import GRBSpecificDateParcelLoader
from brdr.be.grb.utils import get_affected_ids_by_grb_change
from brdr.be.grb.utils import get_last_version_date
from brdr.be.grb.utils import is_grb_changed
from brdr.constants import EVALUATION_FIELD_NAME
from brdr.enums import Evaluation
from brdr.loader import DictLoader
from tests.testdata.responses import grb_responses


def _requested_collections(requests_mock):
    """Names of the OGC collections (e.g. ``Adpf2023``) requested so far."""
    return {
        call.request.url.split("/collections/")[1].split("/")[0]
        for call in requests_mock.calls
    }


def _square(x, y, size):
    """Square of ``size`` m with its lower-left corner at (x + 100000, y + 100000)."""
    return box(x + 100000, y + 100000, x + 100000 + size, y + 100000 + size)


def _parcel(parcel_id, geometry, versdatum="2024-03-01"):
    """Minimal GRB parcel feature, as served by the OGC API."""
    return {
        "type": "Feature",
        "id": f"ADP.{parcel_id}",
        "geometry": mapping(geometry),
        "geometry_name": "SHAPE",
        "properties": {"CAPAKEY": str(parcel_id), "VERSDATUM": versdatum},
    }


class TestGrb:

    def test_grbtype_enum(self):
        # the member names are the OGC collection names used in the request URL
        assert GRBType.ADP.name == "ADP"
        assert GRBType["GBG"].name == "GBG"
        assert {"ADP", "GBG", "KNW", "WBN"} <= {item.name for item in GRBType}
        # names are unique and every member has a value
        assert len({item.name for item in GRBType}) == len(list(GRBType))
        assert all(item.value for item in GRBType)

    def test_get_last_version_date(self, callback_grb_response):
        geom = Polygon(
            [
                [171778.79554631, 171796.04172135],
                [171780.54140231, 171797.88044135],
                [171740.01385028, 171836.32306538],
                [171739.78799428, 171836.13202538],
                [171739.78005828, 171836.12530538],
                [171737.61788228, 171834.29663338],
                [171723.46709827, 171822.32882537],
                [171726.93359427, 171819.40389737],
                [171753.40873029, 171797.06514535],
                [171761.2615303, 171790.43916135],
                [171768.0429703, 171784.71724134],
                [171778.79554631, 171796.04172135],
            ]
        )

        out = get_last_version_date(geom, crs="EPSG:31370")
        # 2024-06-11 is the newest VERSDATUM of the features of `grb_response`
        # that intersect `geom` (the other one is 2018-12-01). Guards a wrong
        # max/sort (oldest or first feature instead of the newest).
        assert out == date(2024, 6, 11)

    def test_is_grb_changed(self, callback_grb_response):
        # Check if the result of the _buffer_neg_pos gives an equal geometry
        geom = Polygon([(0, 0), (0, 10), (10, 10), (10, 0)])
        out = is_grb_changed(geom, crs="EPSG:31370")
        assert out is None
        geom = Polygon(
            [
                [171778.79554631, 171796.04172135],
                [171780.54140231, 171797.88044135],
                [171740.01385028, 171836.32306538],
                [171739.78799428, 171836.13202538],
                [171739.78005828, 171836.12530538],
                [171737.61788228, 171834.29663338],
                [171723.46709827, 171822.32882537],
                [171726.93359427, 171819.40389737],
                [171753.40873029, 171797.06514535],
                [171761.2615303, 171790.43916135],
                [171768.0429703, 171784.71724134],
                [171778.79554631, 171796.04172135],
            ]
        )
        out = is_grb_changed(
            geom, grb_type=GRBType.ADP, date_start=date(2024, 7, 16), crs="EPSG:31370"
        )
        assert not out
        out = is_grb_changed(
            geom, grb_type=GRBType.ADP, date_start=date(2021, 7, 16), crs="EPSG:31370"
        )
        assert out

    def test_is_grb_changed_outerborder(self, callback_grb_response):
        """``border_distance`` restricts the check to a ring along the border.

        A parcel changed in the interior only counts with ``border_distance=0``;
        a parcel changed at the border counts for both. Guards the donut logic
        of ``get_last_version_date`` (the bare dates do not matter here).
        """
        geom = _square(0, 0, 100)
        callback_grb_response["features"] = [_parcel("interior", _square(40, 40, 20))]
        kwargs = dict(
            grb_type=GRBType.ADP,
            date_start=date(2024, 1, 1),
            date_end=date(2024, 12, 31),
            crs="EPSG:31370",
        )
        assert is_grb_changed(geom, border_distance=0, **kwargs)
        assert not is_grb_changed(geom, border_distance=10, **kwargs)

        callback_grb_response["features"] = [_parcel("edge", _square(-20, 40, 30))]
        assert is_grb_changed(geom, border_distance=0, **kwargs)
        assert is_grb_changed(geom, border_distance=10, **kwargs)

    def test_get_geoms_affected_by_grb_change_outerborder(self, callback_grb_response):
        """Bulk variant of the border test: only a changed border parcel is
        affected when ``border_distance > 0``."""
        thematic_dict = {"theme_id_1": _square(0, 0, 100)}
        kwargs = dict(
            thematic_geometries=thematic_dict,
            grb_type=GRBType.ADP,
            date_start=date(2024, 1, 1),
            date_end=date(2024, 12, 31),
            one_by_one=False,
            crs="EPSG:31370",
        )
        callback_grb_response["features"] = [_parcel("interior", _square(40, 40, 20))]
        assert get_affected_ids_by_grb_change(border_distance=0, **kwargs) == [
            "theme_id_1"
        ]
        assert get_affected_ids_by_grb_change(border_distance=10, **kwargs) == []

        callback_grb_response["features"] = [_parcel("edge", _square(-20, 40, 30))]
        assert get_affected_ids_by_grb_change(border_distance=10, **kwargs) == [
            "theme_id_1"
        ]

    def test_get_geoms_affected_by_grb_change(self, callback_grb_response):
        # Fixed dates relative to the recorded mock (#423): never compare
        # date.today() with recorded data, that is a time bomb.
        # Newest VERSDATUM of the mocked parcels intersecting each geometry:
        #   theme_id_1: 2018-12-01, theme_id_2: 2024-04-15
        callback_grb_response.update(grb_responses.grb_response4)
        thematic_dict = {
            "theme_id_1": from_wkt(
                "MultiPolygon (((174184.09476602054201066 171899.68933439542888664, "
                "174400.56834639035514556 171832.959863749332726, "
                "174388.65236948925303295 171770.99678386366576888, "
                "174182.10876987033407204 171836.13745758961886168, "
                "174184.88916448061354458 171873.07698598300339654, "
                "174184.09476602054201066 171899.68933439542888664)))"
            ),
            "theme_id_2": from_wkt(
                "MultiPolygon (((174180.20077791667426936 171966.14649116666987538, "
                "174415.60530965600628406 171940.9636807945498731, "
                "174388.65236948925303295 171770.99678386366576888, "
                "174182.10876987033407204 171836.13745758961886168, "
                "174184.88916448061354458 171873.07698598300339654, "
                "174180.20077791667426936 171966.14649116666987538)))"
            ),
        }

        def affected(date_start, date_end):
            return get_affected_ids_by_grb_change(
                thematic_geometries=thematic_dict,
                grb_type=GRBType.ADP,
                date_start=date_start,
                date_end=date_end,
                one_by_one=True,
                crs="EPSG:31370",
            )

        # window contains the newest version date of theme_id_2 (2024-04-15)
        assert affected(date(2024, 1, 1), date(2024, 12, 31)) == ["theme_id_2"]
        # both geometries intersect the mock, but their newest version date is
        # before the window start: not affected
        assert affected(date(2024, 5, 1), date(2024, 12, 31)) == []
        # ... or after the window end: not affected
        assert affected(date(2024, 1, 1), date(2024, 4, 14)) == []
        # window bounds are inclusive
        assert affected(date(2024, 4, 15), date(2024, 4, 15)) == ["theme_id_2"]
        # window containing the version date of theme_id_1 only (2018-12-01)
        assert affected(date(2018, 1, 1), date(2018, 12, 31)) == ["theme_id_1"]

    def test_get_geoms_affected_by_grb_change_bulk(
        self, callback_grb_response, requests_mock
    ):
        """The bulk path filters on VERSDATUM on the server (CQL), so the mock
        cannot apply the dates: assert that the request carries them."""
        thematic_dict = {"theme_id_1": _square(0, 0, 100)}
        callback_grb_response["features"] = [_parcel("p1", _square(40, 40, 20))]
        affected = get_affected_ids_by_grb_change(
            thematic_geometries=thematic_dict,
            grb_type=GRBType.ADP,
            date_start=date(2024, 1, 1),
            date_end=date(2024, 12, 31),
            one_by_one=False,
            crs="EPSG:31370",
        )
        assert affected == ["theme_id_1"]
        queries = [parse_qs(urlparse(c.request.url).query) for c in requests_mock.calls]
        assert queries
        for query in queries:
            assert query["filter"] == ["VERSDATUM>2024-01-01 AND VERSDATUM<2024-12-31"]
            assert query["filter-lang"] == ["cql-text"]

        # no parcel returned for the window: nothing affected
        callback_grb_response["features"] = []
        assert (
            get_affected_ids_by_grb_change(
                thematic_geometries=thematic_dict,
                grb_type=GRBType.ADP,
                date_start=date(2024, 1, 1),
                date_end=date(2024, 12, 31),
                one_by_one=False,
                crs="EPSG:31370",
            )
            == []
        )

    def test_grbfiscalparcelloader(self, callback_grb_response, requests_mock):
        callback_grb_response.update(grb_responses.grb_response5)
        thematic_dict = {
            "theme_id_1": from_wkt(
                "Polygon ((172283.76869662097305991 174272.85233648214489222, 172276.89871930953813717 174278.68436246179044247, 172274.71383684969623573 174280.57171753142029047, 172274.63047763772192411 174280.64478165470063686, 172272.45265833073062822 174282.52660570573061705, 172269.33533191855531186 174285.22093996312469244, 172265.55258252174826339 174288.49089696351438761, 172258.77032718938426115 174294.22654021997004747, 172258.63259260458289646 174294.342757155187428, 172254.93673790179309435 174288.79932878911495209, 172248.71360730109154247 174279.61860501393675804, 172248.96566232520854101 174279.43056782521307468, 172255.25363882273086347 174274.73737183399498463, 172257.08298882702365518 174273.37133203260600567, 172259.32325354730710387 174271.69890458136796951, 172261.65807284769834951 174269.9690355472266674, 172266.35596220899606124 174266.4871726930141449, 172273.34350050613284111 174261.30863015633076429, 172289.60360219911672175 174249.35944479051977396, 172293.30328181147342548 174246.59864199347794056, 172297.34760522318538278 174253.10583685990422964, 172289.53060952731175348 174259.6846851697191596, 172292.86485871637705714 174265.19099397677928209, 172283.76869662097305991 174272.85233648214489222))"
            )
        }
        aligner = Aligner(crs="EPSG:31370")
        loader = DictLoader(thematic_dict)
        aligner.load_thematic_data(loader)
        loader = GRBFiscalParcelLoader(year="2023", aligner=aligner)
        aligner.load_reference_data(loader)
        expected = len(grb_responses.grb_response5["features"])
        assert len(aligner.reference_data.features) == expected
        # the requested collection must be the one of the requested year
        assert _requested_collections(requests_mock) == {"Adpf2023"}

    def test_grbspecificdateparcelloader(self, callback_grb_response, requests_mock):
        callback_grb_response.update(grb_responses.grb_response5)
        thematic_dict = {
            "theme_id_1": from_wkt(
                "Polygon ((172283.76869662097305991 174272.85233648214489222, 172276.89871930953813717 174278.68436246179044247, 172274.71383684969623573 174280.57171753142029047, 172274.63047763772192411 174280.64478165470063686, 172272.45265833073062822 174282.52660570573061705, 172269.33533191855531186 174285.22093996312469244, 172265.55258252174826339 174288.49089696351438761, 172258.77032718938426115 174294.22654021997004747, 172258.63259260458289646 174294.342757155187428, 172254.93673790179309435 174288.79932878911495209, 172248.71360730109154247 174279.61860501393675804, 172248.96566232520854101 174279.43056782521307468, 172255.25363882273086347 174274.73737183399498463, 172257.08298882702365518 174273.37133203260600567, 172259.32325354730710387 174271.69890458136796951, 172261.65807284769834951 174269.9690355472266674, 172266.35596220899606124 174266.4871726930141449, 172273.34350050613284111 174261.30863015633076429, 172289.60360219911672175 174249.35944479051977396, 172293.30328181147342548 174246.59864199347794056, 172297.34760522318538278 174253.10583685990422964, 172289.53060952731175348 174259.6846851697191596, 172292.86485871637705714 174265.19099397677928209, 172283.76869662097305991 174272.85233648214489222))"
            )
        }
        aligner = Aligner(crs="EPSG:31370")
        loader = DictLoader(thematic_dict)
        aligner.load_thematic_data(loader)
        expected = len(grb_responses.grb_response5["features"])
        loader = GRBSpecificDateParcelLoader(date="2023-01-03", aligner=aligner)
        aligner.load_reference_data(loader)
        assert len(aligner.reference_data.features) == expected
        # the year of the date is requested; the year before is only used to
        # look up parcels that are newer than the date
        collections = _requested_collections(requests_mock)
        assert "Adpf2023" in collections
        assert collections <= {"Adpf2022", "Adpf2023"}

        # a later request that returns one feature less (slice, never mutate
        # the shared mock data)
        callback_grb_response["features"] = callback_grb_response["features"][:-1]
        callback_grb_response["numberReturned"] = expected - 1
        loader = GRBSpecificDateParcelLoader(date="2023-08-03", aligner=aligner)
        aligner.load_reference_data(loader)
        assert len(aligner.reference_data.features) == expected - 1

        # the collection follows the year of the requested date
        requests_mock.calls.reset()
        loader = GRBSpecificDateParcelLoader(date="2022-05-03", aligner=aligner)
        aligner.load_reference_data(loader)
        collections = _requested_collections(requests_mock)
        assert "Adpf2022" in collections
        assert "Adpf2023" not in collections

    def test_update_to_actual_grb(self, callback_grb_response):
        # Create a featurecollection (aligned on 2022), to use for the 'update_to_actual_grb'
        name_thematic_id = "theme_identifier"
        featurecollection_base_result = {
            "crs": {"properties": {"name": "EPSG:31370"}, "type": "name"},
            "features": [
                {
                    "geometry": {
                        "coordinates": [
                            [
                                [138541.4173, 194007.7292],
                                [138539.3263, 193994.1382],
                                [138529.3663, 193995.5664],
                                [138522.0997, 193996.6084],
                                [138514.9844, 193997.6287],
                                [138505.8261, 193996.615],
                                [138498.8406, 193996.4314],
                                [138492.9442, 193996.2895],
                                [138491.2246, 193996.2481],
                                [138491.4111, 194004.8147],
                                [138514.3685, 194005.1297],
                                [138520.2585, 194004.5753],
                                [138520.3946, 194005.5833],
                                [138520.5426, 194009.732],
                                [138541.4173, 194007.7292],
                            ]
                        ],
                        "type": "Polygon",
                    },
                    "properties": {
                        "area": 503.67736346047064,
                        "brdr_base_formula": '{"alignment_date": "2024-09-19", "brdr_version": "0.2.1", "reference_source": {"source": "Adpf", "version_date": "2022-01-01"}, "full": true, "reference_features": {"12034A0181/00K000": {"full": true, "area": 503.68, "percentage": 100, "version_date": "2019-08-30"}}, "reference_od": null, "last_version_date": "2019-08-30"}',
                        "nr_calculations": 1,
                        "perimeter": 125.74541473322422,
                        "relevant_distance": 2,
                        "shape_index": 0.24965468741597102,
                        "theme_identifier": "206285",
                    },
                    "type": "Feature",
                }
            ],
            "type": "FeatureCollection",
        }

        # Update Featurecollection to actual version
        featurecollections = update_featurecollection_to_actual_grb(
            featurecollection_base_result,
            name_thematic_id,
            base_metadata_field="brdr_base_formula",
            crs="EPSG:31370",
        )

        # # Print results
        for feature in featurecollections["result"]["features"]:
            assert isinstance(feature["properties"][EVALUATION_FIELD_NAME], Evaluation)

    def test_wegbaan_reference(self, callback_grb_response, requests_mock):
        """The WBN loader requests the WBN collection.\n\n        The mock serves ADP parcels whatever collection is asked, so only the
        request and the loading of the served features can be checked here, not
        an alignment against road segments.
        """
        aligner = Aligner(crs="EPSG:31370")
        # Load thematic data & reference data
        thematic_dict = {
            "theme_id": from_wkt(
                "LINESTRING (171741.11190000033820979 171839.01070547936251387, 171751.68948904142598622 171847.23771917796693742, 171762.26707808251376264 171855.69979041084297933, 171772.72713835645117797 171862.9865739724773448, 171783.53978493178146891 171870.8610013697471004, 171794.94007534274714999 171877.79519862998859026, 171801.87427260301774368 171884.2592808217741549)"
            )
        }
        aligner.load_thematic_data(DictLoader(thematic_dict))
        # LOAD REFERENCE DICTIONARY
        aligner.load_reference_data(
            GRBActualLoader(aligner=aligner, grb_type=GRBType.WBN, partition=1000)
        )
        assert _requested_collections(requests_mock) == {"WBN"}
        assert len(aligner.reference_data.features) == len(
            callback_grb_response["features"]
        )
