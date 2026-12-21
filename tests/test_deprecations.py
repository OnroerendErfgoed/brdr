"""The deprecation schedule: every deprecated API names when it goes away."""

import ast
import pathlib
import warnings

import pytest

import brdr
from brdr.utils.common import DEPRECATIONS, _warn_deprecated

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
    # The schedule is legitimately empty once every deprecation is removed.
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


def test_warning_names_the_removal_version_and_points_at_the_caller(monkeypatch):
    # A temporary entry, so this keeps working when DEPRECATIONS is empty.
    monkeypatch.setitem(DEPRECATIONS, "old_api()", ("1.2.3", "4.5.6"))
    # The deprecated function lives in another "file": a wrong stacklevel
    # would then point at it instead of at this test.
    namespace = {"_warn_deprecated": _warn_deprecated}
    exec(
        compile(
            "def old_api():\n    _warn_deprecated('old_api()', 'new_api()')\n",
            "fake_library_module.py",
            "exec",
        ),
        namespace,
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        namespace["old_api"]()
    (warning,) = [w for w in caught if issubclass(w.category, DeprecationWarning)]
    assert str(warning.message) == (
        "old_api() is deprecated since brdr 1.2.3 and will be removed in brdr "
        "4.5.6; use new_api() instead."
    )
    assert pathlib.Path(warning.filename).name == "test_deprecations.py"


def test_unscheduled_deprecation_raises(monkeypatch):
    monkeypatch.delitem(DEPRECATIONS, "not-scheduled()", raising=False)
    with pytest.raises(KeyError):
        _warn_deprecated("not-scheduled()", "x")
