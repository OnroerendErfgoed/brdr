"""Shared helpers and the processor base class.

A package since #506: `brdr.processor.base` re-exports what used to live in the
single module `base.py`, so every old import path keeps working.
"""

# ruff: noqa: F401

import hashlib
import threading
from abc import ABC
from collections import OrderedDict
from typing import List
from typing import Any

import numpy as np
from shapely import GeometryCollection
from shapely import LinearRing
from shapely import STRtree
from shapely import MultiLineString
from shapely import MultiPolygon
from shapely import Point
from shapely import Polygon
from shapely import buffer as shapely_buffer
from shapely import get_dimensions
from shapely import get_parts
from shapely import line_merge
from shapely import normalize
from shapely import remove_repeated_points
from shapely.geometry.base import BaseGeometry
from shapely.geometry.linestring import LineString

from brdr.configs import ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import OpenDomainStrategy
from brdr.enums import ProcessRemark
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry.operations import buffer_neg
from brdr.geometry.operations import buffer_neg_pos
from brdr.geometry.operations import buffer_pos
from brdr.geometry.validity import ensure_valid
from brdr.geometry.shapes import extract_points_lines_from_geometry
from brdr.geometry.shapes import fill_and_remove_gaps
from brdr.geometry.shapes import geometric_equality
from brdr.geometry.shapes import get_shape_index
from brdr.geometry.operations import safe_difference
from brdr.geometry.operations import safe_intersection
from brdr.geometry.operations import safe_intersects
from brdr.geometry.operations import safe_symmetric_difference
from brdr.geometry.operations import safe_unary_union
from brdr.geometry.operations import safe_union
from brdr.geometry.convert import to_multi
from brdr.graph.edges import _build_reference_segment_index
from brdr.logger import Logger
from brdr.typings import NO_REFERENCE_CONTEXT
from brdr.typings import ProcessResult
from brdr.typings import ReferenceContext
from brdr.utils.common import union_process_result

from brdr.processor.base.processor import BaseProcessor
from brdr.processor.base._helpers import _ring_as_line
from brdr.processor.base._helpers import _to_multi_network_fast
from brdr.processor.base._helpers import _buffer_parts
from brdr.processor.base._helpers import _EqualityCache
from brdr.processor.base._helpers import _EQUALITY_CACHE
from brdr.processor.base._helpers import _difference_with_part_buffers
from brdr.processor.base._helpers import RELEVANT_RESULT_KEYS
from brdr.processor.base._helpers import _context
