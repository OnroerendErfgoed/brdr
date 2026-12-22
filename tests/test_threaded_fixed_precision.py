"""Threaded processing with fixed-precision input (#407).

A geometry with a fixed precision model (e.g. from ``shapely.set_precision``)
belongs to its own GEOS geometry factory, as does every geometry GEOS derives
from it. GEOS counts the geometries of a factory with a counter that is not
thread-safe, so the worker threads of `Aligner.process` / `predict` (sharing
the reference geometries) corrupted it: the factory was deleted while still in
use (access violation, or ``TopologyException`` and ``empty geometry
returned``). brdr loads such geometries with floating precision.
"""

import logging

import numpy as np
import pytest
import shapely
import shapely.affinity
from shapely import box

from brdr.aligner import Aligner
from brdr.configs import AlignerConfig, ProcessorConfig
from brdr.geometry_utils import drop_fixed_precision
from brdr.geometry_utils import is_valid_cached
from brdr.loader import DictLoader
from brdr.processor import DieussaertGeometryProcessor


def _fixed(geometry, grid_size=0.001):
    return shapely.set_precision(geometry, grid_size)


def _parcels(n, seed=0, spacing=20.0):
    """A jittered Voronoi parcel grid with a fixed precision model, and
    thematic unions of 1-2 parcels with noise (floating precision)."""
    rng = np.random.default_rng(seed)
    xs, ys = np.meshgrid(np.arange(n) * spacing, np.arange(n) * spacing)
    points = np.c_[xs.ravel(), ys.ravel()]
    points = points + rng.uniform(-0.3, 0.3, points.shape) * spacing
    frame = box(0, 0, (n - 1) * spacing, (n - 1) * spacing)
    cells = shapely.get_parts(
        shapely.voronoi_polygons(shapely.multipoints(points), extend_to=frame)
    )
    cells = shapely.segmentize(shapely.intersection(cells, frame), 4.0)
    cells = shapely.set_precision(cells, 0.001)
    reference = {f"r{i}": c for i, c in enumerate(cells) if c.geom_type == "Polygon"}
    geometries = list(reference.values())
    thematic = {}
    for k, i in enumerate(range(0, len(geometries) - 1, 3)):
        union = shapely.union(geometries[i], geometries[i + 1])
        if union.geom_type != "Polygon":
            union = geometries[i]
        # "digitised" copy: shifted and grown or shrunk a little
        shifted = shapely.affinity.translate(union, *rng.uniform(-0.5, 0.5, 2))
        thematic[f"t{k}"] = shapely.buffer(
            shapely.from_wkb(shifted.wkb), rng.uniform(-0.6, 0.6), join_style="mitre"
        )
    return thematic, reference


def test_drop_fixed_precision():
    floating = box(0, 0, 1, 1)
    fixed = _fixed(box(0, 0, 10.0004, 10))
    assert shapely.get_precision(fixed) > 0

    assert drop_fixed_precision(None) is None
    assert drop_fixed_precision(floating) is floating

    copy_ = drop_fixed_precision(fixed)
    assert shapely.get_precision(copy_) == 0
    assert shapely.equals_exact(copy_, fixed, tolerance=0)
    assert is_valid_cached(copy_)

    array = drop_fixed_precision([floating, None, fixed])
    assert array[0] is floating
    assert array[1] is None
    assert shapely.get_precision(array[2]) == 0
    assert shapely.equals_exact(array[2], fixed, tolerance=0)


def test_loaded_geometries_have_floating_precision(caplog):
    reference = {f"r{i}": _fixed(box(i * 10, 0, i * 10 + 10, 10)) for i in range(3)}
    thematic = {"t": box(0.4, 0.2, 19.6, 9.9)}
    aligner = Aligner(crs="EPSG:31370")
    with caplog.at_level(logging.INFO):
        aligner.load_thematic_data(DictLoader(thematic))
        aligner.load_reference_data(DictLoader(reference))
    assert "3 of 3 geometries had a fixed precision model" in caplog.text
    for key, feature in aligner.reference_data.features.items():
        assert shapely.get_precision(feature.geometry) == 0
        assert shapely.equals_exact(feature.geometry, reference[key], tolerance=0)
    # floating input is kept as is
    assert aligner.thematic_data.features["t"].geometry is thematic["t"]


def test_fixed_precision_processing_area():
    reference = {f"r{i}": box(i * 10, 0, i * 10 + 10, 10) for i in range(4)}
    thematic = {"t": box(0.4, 0.2, 39.6, 9.9)}
    area = box(5, -5, 25, 15)
    results = []
    for processing_area in (area, _fixed(area)):
        aligner = Aligner(crs="EPSG:31370")
        aligner.load_thematic_data(DictLoader(thematic))
        aligner.load_reference_data(DictLoader(reference))
        result = aligner.process(
            relevant_distances=[0.5, 1], processing_area=processing_area
        )
        geometry = result.results["t"][1]["result"]
        assert shapely.get_precision(geometry) == 0
        results.append(geometry.wkb)
    assert results[0] == results[1]


def _predict(thematic, reference, max_workers, reuse_equal_results, distances=None):
    aligner = Aligner(
        crs="EPSG:31370",
        processor=DieussaertGeometryProcessor(ProcessorConfig()),
        config=AlignerConfig(
            max_workers=max_workers, reuse_equal_results=reuse_equal_results
        ),
    )
    aligner.load_thematic_data(DictLoader(thematic))
    aligner.load_reference_data(DictLoader(reference))
    result = aligner.predict(relevant_distances=distances)
    return {
        (key, rd): (
            None
            if process_result is None
            else {
                name: shapely.normalize(value).wkb
                for name, value in process_result.items()
                if isinstance(value, shapely.Geometry)
            }
        )
        for key, per_rd in result.results.items()
        for rd, process_result in per_rd.items()
    }


@pytest.mark.parametrize("reuse_equal_results", [True, False])
def test_threaded_predict_equals_serial_with_fixed_precision_reference(
    reuse_equal_results, caplog
):
    thematic, reference = _parcels(5)
    distances = [0, 0.5, 1, 1.5, 2, 2.5, 3]
    with caplog.at_level(logging.ERROR):
        serial = _predict(thematic, reference, -1, reuse_equal_results, distances)
        threaded = _predict(thematic, reference, 4, reuse_equal_results, distances)
    assert serial
    assert threaded == serial
    assert "empty geometry returned" not in caplog.text


@pytest.mark.slow
@pytest.mark.parametrize("max_workers", [4, 8])
@pytest.mark.parametrize("reuse_equal_results", [True, False])
def test_threaded_predict_stress_with_fixed_precision_reference(
    max_workers, reuse_equal_results, caplog
):
    """Before the fix this crashed the process (or logged `empty geometry
    returned`) in most runs (regression #407).

    Kept as a stress test on purpose: it is slow (about a minute per case, most
    of the full-suite time), so it is only run in the slow lane. Dropping a
    parametrization would be an option if the suite time becomes a problem.
    """
    thematic, reference = _parcels(14, seed=1)
    with caplog.at_level(logging.ERROR):
        serial = _predict(thematic, reference, -1, reuse_equal_results)
        for _ in range(3):
            threaded = _predict(thematic, reference, max_workers, reuse_equal_results)
            assert threaded == serial
    assert "empty geometry returned" not in caplog.text
