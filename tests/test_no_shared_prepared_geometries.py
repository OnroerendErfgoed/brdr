"""brdr never prepares a shared geometry in place (shapely.prepared.prep does):
the threads of the other relevant distances use the same objects, and GEOS
crashes (access violation) on a geometry prepared while another thread uses
it (seen in QGIS with shapely 2.1)."""

import pytest
import shapely
from shapely import box

from brdr.aligner import Aligner
from brdr.configs import AlignerConfig, ProcessorConfig
from brdr.geometry_utils import get_partitions
from brdr.loader import DictLoader
from brdr.processor import (
    AlignerGeometryProcessor,
    DieussaertGeometryProcessor,
    NetworkGeometryProcessor,
    SnapGeometryProcessor,
)


@pytest.mark.parametrize(
    "processor_cls",
    [
        AlignerGeometryProcessor,
        DieussaertGeometryProcessor,
        SnapGeometryProcessor,
        NetworkGeometryProcessor,
    ],
)
def test_process_leaves_no_geometry_prepared(processor_cls):
    thematic = {f"t{i}": box(i * 10, 0, i * 10 + 10.3, 9.8) for i in range(4)}
    reference = {f"r{i}": box(i * 10, 0, i * 10 + 10, 10) for i in range(5)}
    config = AlignerConfig(log_metadata=True, add_observations=True)
    aligner = Aligner(
        crs="EPSG:31370", config=config, processor=processor_cls(ProcessorConfig())
    )
    aligner.load_thematic_data(DictLoader(thematic))
    aligner.load_reference_data(DictLoader(reference))

    result = aligner.process(relevant_distances=[0, 0.5, 1, 2], max_workers=4)
    aligner.evaluate(relevant_distances=[0, 0.5, 1, 2])

    shared = [f.geometry for f in aligner.thematic_data.features.values()]
    shared += [f.geometry for f in aligner.reference_data.features.values()]
    shared += [
        value
        for per_rd in result.results.values()
        for process_result in per_rd.values()
        for value in process_result.values()
        if isinstance(value, shapely.Geometry)
    ]
    assert not any(shapely.is_prepared(g) for g in shared)


def test_get_partitions_does_not_prepare_the_geometry():
    geometry = shapely.buffer(shapely.Point(0, 0), 500)
    partitions = get_partitions(geometry, 200)
    assert not shapely.is_prepared(geometry)
    assert partitions
    assert all(p.intersects(geometry) for p in partitions)
