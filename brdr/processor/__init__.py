"""
Processors: the algorithms that align one geometry to the reference data.

Import them from here (``from brdr.processor import NetworkGeometryProcessor``);
the submodules hold one processor family each:

- `base`: `BaseProcessor` and the helpers the processors share
- `snap`: `SnapGeometryProcessor`
- `dieussaert`: `DieussaertGeometryProcessor`
- `network`: `NetworkGeometryProcessor`, `DirectedNetworkGeometryProcessor`
- `anchor`: `AnchorGeometryProcessor`, `DirectedAnchorGeometryProcessor`
- `aligner_geometry`: `AlignerGeometryProcessor` (the default)
- `topology`: `TopologyProcessor`
- `registry`: `register_processor` and the processor registry (a new processor is
  one entry there, see ``CLAUDE.md``)
"""

from brdr.processor.aligner_geometry import AlignerGeometryProcessor
from brdr.processor.anchor import AnchorGeometryProcessor
from brdr.processor.anchor import DirectedAnchorGeometryProcessor
from brdr.processor.base import BaseProcessor
from brdr.processor.dieussaert import DieussaertGeometryProcessor
from brdr.processor.network import DirectedNetworkGeometryProcessor
from brdr.processor.network import NetworkGeometryProcessor
from brdr.processor.snap import SnapGeometryProcessor
from brdr.processor.topology import TopologyProcessor

__all__ = [
    "AlignerGeometryProcessor",
    "AnchorGeometryProcessor",
    "BaseProcessor",
    "DieussaertGeometryProcessor",
    "DirectedAnchorGeometryProcessor",
    "DirectedNetworkGeometryProcessor",
    "NetworkGeometryProcessor",
    "SnapGeometryProcessor",
    "TopologyProcessor",
]
