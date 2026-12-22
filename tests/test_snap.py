import pytest
from shapely import GeometryCollection, Point, Polygon, box, get_coordinates, segmentize

from brdr.enums import SnapStrategy
from brdr.geometry_utils import (
    geom_from_wkt,
    snap_geometry_to_reference,
    safe_unary_union,
    geometric_equality,
)


class TestSnap:
    """
    Testcases for snapping geometries based on snap_geometry_to_reference.
    Testdata is defined here
    """

    point_thematic = geom_from_wkt(
        "POINT (174043.75093678693519905 179298.98393741055042483)"
    )
    point_reference = geom_from_wkt(
        "POINT (174079.35689694649772719 179283.04217797549790703)"
    )
    line_thematic = geom_from_wkt(
        "LINESTRING (174021.41628905048128217 179291.53905483175185509, 174081.29904022792470641 179294.45226975387777202)"
    )
    line_reference = geom_from_wkt(
        "LINESTRING (174039.13834649353520945 179282.79941006531589665, 174038.16727485283627175 179272.92684838469722308, 174052.65242682682583109 179273.33146156833390705, 174093.43743573685060255 179285.46985707725980319)"
    )
    polygon_thematic = geom_from_wkt(
        "POLYGON ((174029.67039799655321985 179306.67158789956010878, 174048.44444971703342162 179306.18605207919608802, 174048.92998553739744239 179258.92723223107168451, 174030.15593381691724062 179259.41276805143570527, 174029.67039799655321985 179306.67158789956010878))"
    )
    polygon_reference = geom_from_wkt(
        "POLYGON ((174054.91826065513305366 179305.53867098540649749, 174056.37486811622511595 179258.76538695761701092, 174072.72124073491431773 179260.38383969213464297, 174070.61725218003266491 179306.99527844646945596, 174054.91826065513305366 179305.53867098540649749))"
    )

    point_t1 = geom_from_wkt(
        "POINT (174043.75093678693519905 179298.98393741055042483)"
    )
    point_t2 = geom_from_wkt(
        "POINT (174079.35689694649772719 179283.04217797549790703)"
    )
    line_t1 = geom_from_wkt(
        "LINESTRING (174021.41628905048128217 179291.53905483175185509, 174081.29904022792470641 179294.45226975387777202)"
    )
    line_t2 = geom_from_wkt(
        "LINESTRING (174039.13834649353520945 179282.79941006531589665, 174038.16727485283627175 179272.92684838469722308, 174052.65242682682583109 179273.33146156833390705, 174093.43743573685060255 179285.46985707725980319)"
    )
    polygon_t1 = geom_from_wkt(
        "POLYGON ((174029.67039799655321985 179306.67158789956010878, 174048.44444971703342162 179306.18605207919608802, 174048.92998553739744239 179258.92723223107168451, 174030.15593381691724062 179259.41276805143570527, 174029.67039799655321985 179306.67158789956010878))"
    )
    polygon_t2 = geom_from_wkt(
        "POLYGON ((174054.91826065513305366 179305.53867098540649749, 174056.37486811622511595 179258.76538695761701092, 174072.72124073491431773 179260.38383969213464297, 174070.61725218003266491 179306.99527844646945596, 174054.91826065513305366 179305.53867098540649749))"
    )
    geometries_thematic = [point_t1, point_t2, line_t1, line_t2, polygon_t1, polygon_t2]
    geometrycollection_thematic = GeometryCollection(geometries_thematic)

    point_r1 = geom_from_wkt(
        "POINT (174043.75093678693519905 179298.98393741055042483)"
    )
    point_r2 = geom_from_wkt(
        "POINT (174079.35689694649772719 179283.04217797549790703)"
    )
    line_r1 = geom_from_wkt(
        "LINESTRING (174021.41628905048128217 179291.53905483175185509, 174081.29904022792470641 179294.45226975387777202)"
    )
    line_r2 = geom_from_wkt(
        "LINESTRING (174039.13834649353520945 179282.79941006531589665, 174038.16727485283627175 179272.92684838469722308, 174052.65242682682583109 179273.33146156833390705, 174093.43743573685060255 179285.46985707725980319)"
    )
    polygon_r1 = geom_from_wkt(
        "POLYGON ((174029.67039799655321985 179306.67158789956010878, 174048.44444971703342162 179306.18605207919608802, 174048.92998553739744239 179258.92723223107168451, 174030.15593381691724062 179259.41276805143570527, 174029.67039799655321985 179306.67158789956010878))"
    )
    polygon_r2 = geom_from_wkt(
        "POLYGON ((174054.91826065513305366 179305.53867098540649749, 174056.37486811622511595 179258.76538695761701092, 174072.72124073491431773 179260.38383969213464297, 174070.61725218003266491 179306.99527844646945596, 174054.91826065513305366 179305.53867098540649749))"
    )
    geometries_reference = [
        point_r1,
        point_r2,
        line_r1,
        line_r2,
        polygon_r1,
        polygon_r2,
    ]

    geometrycollection_reference = GeometryCollection(geometries_reference)

    # reference geometries per kind. The reference "line" is the union of the two
    # thematic/reference lines, "point" the point reference.
    @classmethod
    def _reference(cls, kind, thematic_kind):
        if kind == "polygon":
            return cls.polygon_reference
        if kind == "line":
            if thematic_kind == "geometrycollection":
                return cls.line_reference
            return safe_unary_union([cls.line_thematic, cls.line_reference])
        if kind == "point":
            if thematic_kind == "geometrycollection":
                return geom_from_wkt(
                    "POINT (174028.67039799655321985 179306.67158789956010878)"
                )
            return cls.point_reference
        return cls.geometrycollection_reference

    @staticmethod
    def _deviation(geom_a, geom_b, step=0.25):
        """Largest distance between two geometries, both directions (Hausdorff).

        Shapely's discrete Hausdorff only compares vertices, which gives
        misleading values when snapping adds vertices (max_segment_length).
        """

        def directed(a, b):
            return max(
                b.distance(Point(c)) for c in get_coordinates(segmentize(a, step))
            )

        return max(directed(geom_a, geom_b), directed(geom_b, geom_a))

    @pytest.mark.parametrize(
        "thematic_kind, reference_kind, tolerance",
        [
            (
                thematic,
                reference,
                40 if (thematic, reference) == ("polygon", "point") else 5,
            )
            for thematic in ("point", "line", "polygon", "geometrycollection")
            for reference in ("polygon", "line", "point", "geometrycollection")
        ],
    )
    def test_snap_keeps_type_moves_less_than_tolerance_and_lands_on_reference(
        self, thematic_kind, reference_kind, tolerance
    ):
        """
        Snapping keeps the geometry type, never moves the geometry further than
        the tolerance and puts every vertex that is within tolerance of the
        reference on that reference.
        """
        geom_thematic = getattr(self, f"{thematic_kind}_thematic", None)
        if thematic_kind == "geometrycollection":
            geom_thematic = self.geometrycollection_thematic
        geom_reference = self._reference(reference_kind, thematic_kind)
        geom_snapped = snap_geometry_to_reference(
            geom_thematic,
            geom_reference,
            snap_strategy=SnapStrategy.PREFER_VERTICES,
            max_segment_length=2,
            tolerance=tolerance,
        )
        assert geom_snapped.geom_type == geom_thematic.geom_type
        assert geom_snapped.is_valid and not geom_snapped.is_empty
        assert self._deviation(geom_snapped, geom_thematic) <= tolerance + 1e-6
        if thematic_kind == "geometrycollection":
            # a collection is noded as a whole, so single vertices can be merged
            return
        snapped_vertices = [Point(c) for c in get_coordinates(geom_snapped)]
        for coord in get_coordinates(geom_thematic):
            vertex = Point(coord)
            if geom_reference.distance(vertex) > tolerance:
                continue
            assert any(
                geom_reference.distance(q) < 1e-6
                and q.distance(vertex) <= tolerance + 1e-6
                for q in snapped_vertices
            ), f"vertex {coord} within tolerance is not snapped onto the reference"

    def test_snap_moves_vertices_onto_polygon_reference(self):
        """A vertex 0.5 m from the reference corner ends up exactly on it."""
        reference = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
        thematic = Polygon([(0.5, 0.5), (10.5, 0), (10, 10.5), (0, 10)])
        snapped = snap_geometry_to_reference(
            thematic,
            reference,
            snap_strategy=SnapStrategy.PREFER_VERTICES,
            max_segment_length=2,
            tolerance=1,
        )
        assert snapped.is_valid
        assert snapped.symmetric_difference(reference).area < 1e-6
        assert not snapped.equals(thematic)

    def test_snap_point_to_nearest_reference_vertex(self):
        reference = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
        snapped = snap_geometry_to_reference(
            Point(10.4, 0.3),
            reference,
            snap_strategy=SnapStrategy.PREFER_VERTICES,
            max_segment_length=2,
            tolerance=1,
        )
        assert snapped.distance(Point(10, 0)) < 1e-6

    def test_snap_does_not_move_geometry_outside_tolerance(self):
        """Nothing within the tolerance: the geometry is returned unchanged."""
        reference = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
        thematic = Polygon([(3, 12), (7, 12), (7, 15), (3, 15)])
        snapped = snap_geometry_to_reference(
            thematic,
            reference,
            snap_strategy=SnapStrategy.PREFER_VERTICES,
            max_segment_length=2,
            tolerance=1,
        )
        assert snapped.equals(thematic)

    def test_snap_polygon_to_point_no_preference(self):
        """
        Test to snap polygon to polygon reference
        :return:
        """
        polygon_1 = geom_from_wkt(
            "MULTIPOLYGON (((171795.71618631482124329 171817.88460136577486992, 171784.53532230854034424 171806.1688893586397171, 171746.73993028700351715 171841.20300138369202614, 171746.28380228579044342 171841.62578538432717323, 171767.35881029814481735 171856.89906539395451546, 171767.47471430152654648 171856.76376939192414284, 171798.38581831753253937 171820.68191336840391159, 171798.01820231974124908 171820.29669736698269844, 171795.71618631482124329 171817.88460136577486992)))"
        )
        geom_reference = geom_from_wkt(
            "MULTIPOINT ((171756.52506366037414409 171850.34457502837176435),(171766.12778689494007267 171857.04121096828021109),(171777.13617191879893653 171865.19089055553195067),(171745.72200002145837061 171841.94219219812657684),(171770.11351679253857583 171840.12903735807049088))"
        )
        geom_snapped = snap_geometry_to_reference(
            polygon_1,
            geom_reference,
            snap_strategy=SnapStrategy.NO_PREFERENCE,
            max_segment_length=2,
            tolerance=5,
        )
        assert not geometric_equality(polygon_1, geom_snapped, 0.01, mitre_limit=5)

    def test_snap_geometrycollection_to_point(self):
        """
        Test to snap geometrycollection to point reference
        :return:
        """
        geom_thematic = self.geometrycollection_thematic
        geom_reference = geom_from_wkt(
            "POINT (174028.67039799655321985 179306.67158789956010878)"
        )
        geom_snapped = snap_geometry_to_reference(
            geom_thematic,
            geom_reference,
            snap_strategy=SnapStrategy.PREFER_VERTICES,
            max_segment_length=2,
            tolerance=5,
        )
        assert geom_snapped.geom_type == geom_thematic.geom_type


def _snap_with_aligner(thematic, reference, relevant_distance, **aligner_kwargs):
    from brdr.aligner import Aligner
    from brdr.configs import AlignerConfig, ProcessorConfig
    from brdr.loader import DictLoader
    from brdr.processor import SnapGeometryProcessor

    aligner = Aligner(
        crs="EPSG:31370",
        processor=SnapGeometryProcessor(config=ProcessorConfig()),
        config=AlignerConfig(**aligner_kwargs),
    )
    aligner.load_thematic_data(DictLoader({"t": thematic}))
    aligner.load_reference_data(DictLoader({"r": reference}))
    return aligner.process([relevant_distance]).results["t"][relevant_distance][
        "result"
    ]


class TestSnapHolesLinesCorrectionDistance:
    """Regression #468: holes, repeated vertices in lines, correction_distance."""

    def test_hole_is_snapped_to_reference_hole(self):
        """Regression #468: an interior ring within rd of a reference hole is
        snapped onto it (as Dieussaert does), it is not kept as drawn."""
        reference = Polygon(
            box(0, 0, 20, 20).exterior.coords, [box(5, 5, 15, 15).exterior.coords]
        )
        thematic = Polygon(
            box(0, 0, 20, 20).exterior.coords,
            [box(5.3, 5.3, 15.3, 14.7).exterior.coords],
        )
        result = _snap_with_aligner(thematic, reference, 1)
        assert result.is_valid
        assert len(result.interiors) == 1
        # the hole lies on the reference hole, not on the drawn one
        assert (
            Polygon(result.interiors[0]).symmetric_difference(box(5, 5, 15, 15)).area
            < 0.01
        )
        assert result.symmetric_difference(reference).area < 0.1

    def test_hole_out_of_reach_stays(self):
        reference = Polygon(
            box(0, 0, 20, 20).exterior.coords, [box(5, 5, 15, 15).exterior.coords]
        )
        hole = box(7, 7, 13, 13)
        thematic = Polygon(box(0, 0, 20, 20).exterior.coords, [hole.exterior.coords])
        result = snap_geometry_to_reference(thematic, reference, tolerance=1)
        assert len(result.interiors) == 1
        assert Polygon(result.interiors[0]).symmetric_difference(hole).area < 0.01

    def test_snapped_line_has_no_repeated_vertices(self):
        """Regression #468: lines are cleaned of repeated vertices."""
        line = geom_from_wkt("LINESTRING (0.4 0.5, 5 0.4, 10 0.3, 19.6 0.5)")
        reference = geom_from_wkt("LINESTRING (0 0, 10 0, 20 0)")
        result = snap_geometry_to_reference(
            line, reference, tolerance=1, max_segment_length=2
        )
        coords = [tuple(c) for c in get_coordinates(result)]
        assert result.geom_type == "LineString"
        assert all(a != b for a, b in zip(coords, coords[1:]))
        # snapped onto the reference line
        assert (
            result.hausdorff_distance(reference.intersection(result.buffer(0.01))) < 1
        )
        assert all(abs(y) < 1e-9 for _, y in coords)

    def test_snapped_line_via_aligner(self):
        line = geom_from_wkt("LINESTRING (0.4 0.5, 5 0.4, 10 0.3, 19.6 0.5)")
        reference = geom_from_wkt("LINESTRING (0 0, 10 0, 20 0)")
        result = _snap_with_aligner(line, reference, 1)
        coords = [tuple(c) for c in get_coordinates(result)]
        assert all(a != b for a, b in zip(coords, coords[1:]))

    def test_correction_distance_drives_polygon_cleanup(self):
        """Regression #468: the clean-up tolerance of the polygon snap is the
        given correction_distance (was fixed at 0.01 m)."""
        reference = box(0, 0, 20, 20)
        # a 0.6 m wide spike far outside the reach of the reference
        thematic = Polygon(
            [
                (0, 0),
                (20, 0),
                (20, 10),
                (30, 10),
                (30, 10.6),
                (20, 10.6),
                (20, 20),
                (0, 20),
            ]
        )
        default = snap_geometry_to_reference(thematic, reference, tolerance=0.5)
        wide = snap_geometry_to_reference(
            thematic, reference, tolerance=0.5, correction_distance=0.4
        )
        assert default.area > 405  # spike (6 m2) kept
        assert wide.area < default.area - 5  # spike narrower than 2 * 0.4 m removed

    def test_processor_passes_aligner_correction_distance(self, monkeypatch):
        import brdr.processor.snap as snap_module

        seen = []
        original = snap_module.snap_geometry_to_reference

        def spy(*args, **kwargs):
            seen.append(kwargs.get("correction_distance"))
            return original(*args, **kwargs)

        monkeypatch.setattr(snap_module, "snap_geometry_to_reference", spy)
        _snap_with_aligner(
            box(0.3, 0.3, 20.2, 20.2), box(0, 0, 20, 20), 1, correction_distance=0.37
        )
        assert seen and set(seen) == {0.37}
