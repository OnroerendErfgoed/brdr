"""Pins the defaults of `ProcessorConfig` and `AlignerConfig` (issue #375).

A changed default changes the results of every user that relies on it, so it
must be a deliberate change: update these tests, the docstring and CHANGES.md
together.
"""

import ast
import dataclasses
import inspect
import re

import pytest

from brdr.geometry import convert, normalize, operations, shapes, snap, validity
from brdr.graph import build as graph_build
from brdr.graph import connect as graph_connect
from brdr.graph import edges as graph_edges
from brdr.graph import nodes as graph_nodes
from brdr.graph import paths as graph_paths
from brdr.graph import snapping as graph_snapping
from brdr.config_schema import _parse_parameters_section
from brdr.configs import AlignerConfig
from brdr.configs import ProcessorConfig
from brdr.constants import DEFAULT_ANGLE_THRESHOLD_DEGREES
from brdr.enums import DiffMetric
from brdr.enums import OpenDomainStrategy
from brdr.enums import SnapStrategy

EXPECTED_PROCESSOR_DEFAULTS = {
    "multi_as_single_modus": True,
    "max_outer_buffer": 50,
    "od_strategy": OpenDomainStrategy.SNAP_ALL_SIDE,
    "threshold_overlap_percentage": 50,
    "threshold_exclusion_area": 0,
    "threshold_exclusion_percentage": 0,
    "threshold_inclusion_percentage": 100,
    "buffer_multiplication_factor": 1.01,
    "threshold_circle_ratio": 0.98,
    "snap_strategy": SnapStrategy.PREFER_VERTICES,
    "snap_max_segment_length": 2,
    "angle_threshold_degrees": 120.0,
    "max_anchor_distance": 100.0,
    "network_use_directed_graph": False,
    "network_graph_backend": "auto",
    "network_oneway_field": "oneway",
    "network_oneway_forward_values": ("yes", "1", "true", "forward"),
    "network_oneway_reverse_values": ("-1", "reverse", "backward"),
    "network_allow_connector_edges_when_directed": True,
    "network_directed_connector_penalty_factor": 10.0,
    # Path search of the Network processors (#275), new in 0.20.0.
    "network_max_paths": 50,
    "network_corridor_factor": 2.0,
    # Path scoring of the Network processors (#335), new in 0.20.0.
    "network_path_scoring": "distance",
    "partial_snapping": False,
    "partial_snap_strategy": SnapStrategy.PREFER_VERTICES,
    "partial_snap_max_segment_length": 2,
    "area_limit": None,
}

EXPECTED_ALIGNER_DEFAULTS = {
    "correction_distance": 0.01,
    "diff_metric": DiffMetric.SYMMETRICAL_AREA_CHANGE,
    "mitre_limit": 10,
    "max_workers": None,
    "log_metadata": False,
    "add_observations": False,
    "profile_performance": False,
    "line_stability_tolerance": 0.5,
    "reuse_equal_results": True,
}


def _defaults(config):
    return {f.name: getattr(config, f.name) for f in dataclasses.fields(config)}


@pytest.mark.parametrize(
    "config, expected",
    [
        (ProcessorConfig(), EXPECTED_PROCESSOR_DEFAULTS),
        (AlignerConfig(), EXPECTED_ALIGNER_DEFAULTS),
    ],
    ids=["ProcessorConfig", "AlignerConfig"],
)
def test_config_defaults_are_pinned(config, expected):
    actual = _defaults(config)
    # Same field set: a new field must get a pinned default here as well.
    assert set(actual) == set(expected)
    for name, value in expected.items():
        assert actual[name] == value, name
        assert type(actual[name]) is type(value), name


_ENUMS = {
    "OpenDomainStrategy": OpenDomainStrategy,
    "SnapStrategy": SnapStrategy,
    "DiffMetric": DiffMetric,
}


def _parse_doc_default(type_line):
    """The value after "default" on a numpydoc type line; None for "optional"."""
    match = re.search(r",\s*default\s+(?P<value>.+)$", type_line)
    if match is None:
        assert type_line.endswith("optional"), type_line
        return None
    value = match.group("value").strip()
    enum_match = re.fullmatch(r"(\w+)\.(\w+)", value)
    if enum_match and enum_match.group(1) in _ENUMS:
        return _ENUMS[enum_match.group(1)][enum_match.group(2)]
    return ast.literal_eval(value)


@pytest.mark.parametrize(
    "cls", [ProcessorConfig, AlignerConfig], ids=lambda c: c.__name__
)
def test_docstring_defaults_match_field_defaults(cls):
    documented = _parse_parameters_section(cls.__doc__)
    fields = {f.name: f for f in dataclasses.fields(cls)}
    assert set(documented) == set(fields)
    for name, field in fields.items():
        doc_default = _parse_doc_default(documented[name]["type"])
        assert doc_default == field.default, name


def test_processor_config_angle_threshold_is_the_shared_constant():
    assert ProcessorConfig().angle_threshold_degrees == DEFAULT_ANGLE_THRESHOLD_DEGREES


GRAPH_MODULES = [
    graph_build,
    graph_connect,
    graph_edges,
    graph_nodes,
    graph_paths,
    graph_snapping,
]


@pytest.mark.parametrize(
    "modules",
    [
        GRAPH_MODULES,
        [convert, normalize, operations, shapes, snap, validity],
    ],
)
def test_no_other_helper_has_a_literal_angle_threshold_default(modules):
    # Every function in the module(s) with an `angle_threshold_degrees` default
    # uses the shared constant (found by inspection, so a renamed or new helper
    # needs no change here).
    checked = 0
    for module in modules:
        for _, func in inspect.getmembers(module, inspect.isfunction):
            if func.__module__ != module.__name__:
                continue
            param = inspect.signature(func).parameters.get("angle_threshold_degrees")
            if param is None or param.default is inspect.Parameter.empty:
                continue
            assert param.default == DEFAULT_ANGLE_THRESHOLD_DEGREES, func.__name__
            checked += 1
    assert checked, "no helper with an angle_threshold_degrees default found"
