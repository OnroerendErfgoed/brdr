"""Dieussaert processor: overlay-based alignment of polygons.

A package since #506: `brdr.processor.dieussaert` re-exports what used to live in
the single module `dieussaert.py`, so every old import path keeps working.
"""

# ruff: noqa: F401

import copy
import threading
import time
from collections import OrderedDict
from typing import Any

import numpy as np
import shapely
from shapely import GeometryCollection
from shapely import MultiPolygon
from shapely import Polygon
from shapely import normalize
from shapely.geometry.base import BaseGeometry

from brdr.configs import ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import OpenDomainStrategy
from brdr.enums import ProcessRemark
from brdr.enums import ProcessorID
from brdr.enums import SnapStrategy
from brdr.errors import BrdrReferenceTypeError
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry.normalize import LocalClipper
from brdr.geometry.operations import buffer_neg
from brdr.geometry.operations import buffer_neg_pos
from brdr.geometry.operations import buffer_pos
from brdr.geometry.validity import ensure_valid
from brdr.geometry.operations import safe_difference
from brdr.geometry.operations import safe_intersection
from brdr.geometry.operations import safe_intersects
from brdr.geometry.operations import safe_symmetric_difference
from brdr.geometry.operations import safe_unary_union
from brdr.geometry.operations import safe_union
from brdr.geometry.snap import snap_geometry_to_reference
from brdr.geometry.convert import to_multi
from brdr.processor.base import RELEVANT_RESULT_KEYS
from brdr.processor.base import BaseProcessor
from brdr.processor.base import _context
from brdr.typings import InputId
from brdr.typings import ProcessResult
from brdr.typings import ReferenceContext
from brdr.utils.common import get_relevant_polygons_from_geom
from brdr.utils.common import union_process_result

from brdr.processor.dieussaert.processor import DieussaertGeometryProcessor
from brdr.processor.dieussaert.planning import _SNAPPING_OD_STRATEGIES
