"""The deprecation schedule: every deprecated API names when it goes away."""

import ast
import pathlib
import warnings

import pytest
from shapely import box

import brdr
from brdr.configs import ProcessorConfig
from brdr.loader import DictLoader
from brdr.processor import DieussaertGeometryProcessor
from brdr.utils.common import DEPRECATIONS

BRDR_DIR = pathlib.Path(brdr.__file__).parent


def _version(text):
    return tuple(int(part) for part in text.split(".")[:3])


def _warn_deprecated_keys():
    keys = []
    for path in BRDR_DIR.rglob("*.py"):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if (
                isinstance(node, ast.Call)
                and getattr(node.func, "id", None) == "_warn_deprecated"
            ):
                key = node.args[0]
                keys.append((path.name, ast.literal_eval(key)))
    return keys


def test_every_deprecation_is_scheduled():
    keys = _warn_deprecated_keys()
    assert keys, "no _warn_deprecated calls found"
    unknown = [(f, k) for f, k in keys if k not in DEPRECATIONS]
    assert not unknown, f"add these to DEPRECATIONS: {unknown}"
    unused = set(DEPRECATIONS) - {k for _, k in keys}
    assert not unused, f"no longer deprecated anywhere: {unused}"


@pytest.mark.parametrize("old", sorted(DEPRECATIONS))
def test_no_removal_is_overdue(old):
    since, removed_in = DEPRECATIONS[old]
    assert _version(since) < _version(removed_in)
    assert _version(brdr.__version__) < _version(removed_in), (
        f"{old} was scheduled for removal in brdr {removed_in}: remove it "
        "(and its entry in DEPRECATIONS) before releasing this version"
    )


def test_warning_names_the_removal_version_and_points_at_the_caller():
    from brdr.aligner import Aligner

    aligner = Aligner(crs="EPSG:31370")
    aligner.load_thematic_data(DictLoader({"t": box(0, 0, 10, 10)}))
    aligner.load_reference_data(DictLoader({"r": box(0, 0, 10, 10)}))
    processor = DieussaertGeometryProcessor(ProcessorConfig())
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        processor.process(
            correction_distance=0.01,
            reference_data=aligner.reference_data,
            input_geometry=box(0, 0, 10, 10),
            mitre_limit=5,
            relevant_distance=1,
            reference_candidates=["r"],
        )
    (warning,) = [w for w in caught if issubclass(w.category, DeprecationWarning)]
    assert "since brdr 0.18.2" in str(warning.message)
    assert "removed in brdr 0.20.0" in str(warning.message)
    assert pathlib.Path(warning.filename).name == "test_deprecations.py"
