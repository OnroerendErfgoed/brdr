"""Remark when ``od_strategy=EXCLUDE`` drops geometry outside the reference."""

import pytest
from shapely.wkt import loads as from_wkt

from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import OpenDomainStrategy
from brdr.enums import ProcessRemark
from brdr.loader import DictLoader
from brdr.processor import AlignerGeometryProcessor

REFERENCE = {"ref": from_wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))")}


def _process(wkt, rd, od_strategy=OpenDomainStrategy.EXCLUDE):
    aligner = Aligner(
        crs="EPSG:31370",
        processor=AlignerGeometryProcessor(ProcessorConfig(od_strategy=od_strategy)),
    )
    aligner.load_thematic_data(DictLoader({"t": from_wkt(wkt)}))
    aligner.load_reference_data(DictLoader(REFERENCE))
    return aligner.process([rd]).results["t"][rd]


@pytest.mark.parametrize("rd", [0, 2])
def test_point_outside_reference_is_empty_with_remark(rd):
    """Regression #442: the empty result is explained by a remark."""
    res = _process("POINT (30 30)", rd)
    remarks = res["properties"][REMARK_FIELD_NAME]
    assert res["result"].is_empty
    assert ProcessRemark.OD_EXCLUDED_OUTSIDE_REFERENCE in remarks
    # not reported as a failure of the processing
    assert ProcessRemark.INVALID_EMPTY_RETURNED not in remarks


@pytest.mark.parametrize("rd", [0, 2])
def test_multipoint_part_outside_reference_is_dropped_with_remark(rd):
    res = _process("MULTIPOINT ((5 5), (30 30))", rd)
    assert res["result"].geom_type == "Point"
    assert res["result"].distance(from_wkt("POINT (5 5)")) < 0.01
    assert ProcessRemark.OD_EXCLUDED_OUTSIDE_REFERENCE in (
        res["properties"][REMARK_FIELD_NAME]
    )


@pytest.mark.parametrize("rd", [0, 2])
def test_point_inside_reference_has_no_remark(rd):
    res = _process("POINT (5 5)", rd)
    assert not res["result"].is_empty
    assert ProcessRemark.OD_EXCLUDED_OUTSIDE_REFERENCE not in (
        res["properties"][REMARK_FIELD_NAME]
    )


def test_line_partly_outside_reference_is_clipped_with_remark():
    res = _process("LINESTRING (5 5, 30 30)", 2)
    assert not res["result"].is_empty
    assert ProcessRemark.OD_EXCLUDED_OUTSIDE_REFERENCE in (
        res["properties"][REMARK_FIELD_NAME]
    )


def test_point_outside_reference_without_exclude_has_no_remark():
    res = _process("POINT (30 30)", 2, OpenDomainStrategy.SNAP_ALL_SIDE)
    assert ProcessRemark.OD_EXCLUDED_OUTSIDE_REFERENCE not in (
        res["properties"][REMARK_FIELD_NAME]
    )
