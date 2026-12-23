"""JSON serialization of attribute values, shared by every brdr JSON export.

Attribute values are user data and come in many Python types (dates,
pandas/numpy scalars, decimals, ...). Every JSON writer in brdr (GeoJSON
files, JSON columns in tabular exports, CLI output) converts them with the
rules below, so all export paths give the same result:

- ``date``, ``datetime``, ``time``, ``pandas.Timestamp`` and
  ``numpy.datetime64`` become ISO 8601 strings *as received*: a naive value
  stays naive, an aware value keeps its UTC offset. brdr never converts or
  assumes a timezone for attribute values.
- numpy scalars become the matching Python value (``.item()``).
- ``Decimal`` becomes ``float``; ``UUID`` becomes ``str``; an ``Enum``
  becomes its ``.value``; a ``set``/``frozenset`` becomes a sorted list;
  a ``tuple`` becomes a list.
- ``bytes``, ``bytearray`` and ``memoryview`` (e.g. a QGIS blob field) become
  a base64 string (RFC 4648 standard alphabet, with padding, ASCII). The
  string carries no marker: a reader must know which fields are binary. It
  is never the Python repr (``"b.."``).
- NaN, infinity, ``NaT`` and ``pandas.NA`` become ``null``, so the output is
  strict JSON (RFC 8259).
- Any other type is written as ``str(value)``, with one ``BRDR`` logger
  warning per (attribute name, type) per export.

brdr is Qt-agnostic: callers such as the QGIS plugin convert Qt types
(``QDate``, ``QDateTime``, ``QVariant``, ...) to Python types before handing
data to brdr; otherwise they end up as ``str(value)``.
"""

from __future__ import annotations

import base64
import json
import math
from datetime import date
from datetime import datetime
from datetime import time
from decimal import Decimal
from enum import Enum
from typing import Any
from typing import IO
from uuid import UUID

import numpy as np
import pandas as pd

from brdr.logger import LOGGER

__all__ = ["json_default", "to_json_compatible", "dumps_json", "dump_json"]

_NATIVE = (str, int, bool, type(None))


def _warn_unknown(value: Any, name: str | None, warned: set | None) -> str:
    type_name = f"{type(value).__module__}.{type(value).__qualname__}"
    key = (name, type_name)
    if warned is None or key not in warned:
        if warned is not None:
            warned.add(key)
        LOGGER.warning(
            "Attribute %r has a value of type %s that is not JSON serializable; "
            "it is written as str(value). Convert it to a standard Python type "
            "before export to control its form.",
            name if name is not None else "<unknown>",
            type_name,
        )
    return str(value)


def _sort_key(value: Any):
    return (type(value).__name__, repr(value))


def to_json_compatible(
    value: Any, *, name: str | None = None, warned: set | None = None
) -> Any:
    """Convert a value (recursively) to plain JSON-compatible Python data.

    Parameters
    ----------
    value : Any
        The value to convert: a scalar, or a (nested) dict, list, tuple or set.
    name : str, optional
        Attribute name of ``value``, used in the warning for unknown types.
        Nested dict keys are appended with a ``.``; the properties of a
        GeoJSON Feature are named by their own key.
    warned : set, optional
        Set of (attribute name, type) pairs already warned about. Pass the
        same set for one export to warn only once per pair; it is updated
        in place. ``None`` warns for every unknown value.

    Returns
    -------
    Any
        ``None``, ``bool``, ``int``, ``float`` (finite), ``str``, or a
        ``list``/``dict`` of those. The input is not modified. The
        ``geometry`` member of a GeoJSON Feature is passed through
        unchanged (it is already JSON-compatible).

    See Also
    --------
    brdr.utils.serialization : the conversion rules.
    """
    if isinstance(value, _NATIVE):
        return value
    if isinstance(value, float):
        # also covers numpy.float64, which subclasses float
        return float(value) if math.isfinite(value) else None
    if isinstance(value, dict):
        if value.get("type") == "Feature":
            return _feature_to_json_compatible(value, warned)
        return {
            _key_to_json(k, name, warned): to_json_compatible(
                v, name=_child_name(name, k), warned=warned
            )
            for k, v in value.items()
        }
    if isinstance(value, (list, tuple)):
        return [to_json_compatible(v, name=name, warned=warned) for v in value]
    if isinstance(value, (set, frozenset)):
        return [
            to_json_compatible(v, name=name, warned=warned)
            for v in sorted(value, key=_sort_key)
        ]
    if value is pd.NaT or value is pd.NA:
        return None
    if isinstance(value, (datetime, date, time)):
        # also covers pandas.Timestamp (a datetime subclass)
        return value.isoformat()
    if isinstance(value, np.datetime64):
        if np.isnat(value):
            return None
        return str(np.datetime_as_string(value))
    if isinstance(value, (bytes, bytearray, memoryview)):
        return base64.b64encode(bytes(value)).decode("ascii")
    if isinstance(value, np.generic):
        return to_json_compatible(value.item(), name=name, warned=warned)
    if isinstance(value, Decimal):
        return to_json_compatible(float(value), name=name, warned=warned)
    if isinstance(value, UUID):
        return str(value)
    if isinstance(value, Enum):
        return to_json_compatible(value.value, name=name, warned=warned)
    isoformat = getattr(value, "isoformat", None)
    if callable(isoformat):
        # other date-like objects (e.g. from third-party date libraries)
        return isoformat()
    return _warn_unknown(value, name, warned)


def _child_name(name: str | None, key: Any) -> str:
    return str(key) if name is None else f"{name}.{key}"


def _key_to_json(key: Any, name: str | None, warned: set | None) -> Any:
    if isinstance(key, (str, int, float, bool, type(None))):
        return key
    converted = to_json_compatible(key, name=name, warned=warned)
    return converted if isinstance(converted, str) else str(converted)


def _feature_to_json_compatible(feature: dict, warned: set | None) -> dict:
    output = {}
    for key, member in feature.items():
        if key == "geometry":
            output[key] = member
        elif key == "properties" and isinstance(member, dict):
            output[key] = {
                _key_to_json(k, None, warned): to_json_compatible(
                    v, name=str(k), warned=warned
                )
                for k, v in member.items()
            }
        else:
            output[key] = to_json_compatible(member, name=str(key), warned=warned)
    return output


def json_default(value: Any) -> Any:
    """``default`` hook for ``json.dump(s)`` using brdr's serialization rules.

    ``json`` only calls this hook for values it cannot serialize itself, so
    NaN floats are *not* passed to it; use :func:`dumps_json` /
    :func:`dump_json` for strict JSON output. Unknown types are written as
    ``str(value)`` with a warning (without an attribute name).

    Parameters
    ----------
    value : Any
        The value ``json`` could not serialize.

    Returns
    -------
    Any
        A JSON-compatible replacement for ``value``.
    """
    return to_json_compatible(value)


def dumps_json(obj: Any, *, warned: set | None = None, **kwargs) -> str:
    """Serialize ``obj`` to a strict JSON string with brdr's rules.

    Parameters
    ----------
    obj : Any
        The data to serialize (e.g. a GeoJSON FeatureCollection dict).
    warned : set, optional
        See :func:`to_json_compatible`; by default one set is used for this
        call, so each (attribute name, type) pair is warned about once.
    **kwargs
        Passed to ``json.dumps`` (e.g. ``indent``, ``ensure_ascii``).

    Returns
    -------
    str
        The JSON text.
    """
    if warned is None:
        warned = set()
    data = to_json_compatible(obj, warned=warned)
    kwargs.setdefault("default", json_default)
    return json.dumps(data, **kwargs)


def dump_json(obj: Any, fp: IO[str], *, warned: set | None = None, **kwargs) -> None:
    """Write ``obj`` as strict JSON to the text file ``fp`` with brdr's rules.

    Parameters
    ----------
    obj : Any
        The data to serialize (e.g. a GeoJSON FeatureCollection dict).
    fp : IO[str]
        An open text file.
    warned : set, optional
        See :func:`dumps_json`.
    **kwargs
        Passed to ``json.dump`` (e.g. ``indent``, ``ensure_ascii``).
    """
    if warned is None:
        warned = set()
    data = to_json_compatible(obj, warned=warned)
    kwargs.setdefault("default", json_default)
    json.dump(data, fp, **kwargs)
