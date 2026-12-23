"""Register a custom processor so `build_processor`, the CLI and MCP find it.

A processor is a `BaseProcessor` subclass with a stable `processor_id`. Here a
tiny subclass of the Snap processor is registered under the CLI name
``my-snap``; run this file to see it work.
"""

from shapely import Polygon
from shapely.geometry import box

from brdr.aligner import Aligner
from brdr.loader import DictLoader
from brdr.ops import build_processor
from brdr.ops import resolve_processor_id
from brdr.processor import SnapGeometryProcessor
from brdr.processor.registry import register_processor


class MySnapProcessor(SnapGeometryProcessor):
    processor_id = "example:mysnap2026a"  # stored in the result metadata


# Register before `brdr.cli.app` is imported to see "my-snap" in `--processor`.
register_processor(MySnapProcessor, cli_name="my-snap")

processor_id = resolve_processor_id("my-snap")
processor = build_processor(processor_id)
print(type(processor).__name__, processor_id)

aligner = Aligner(crs="EPSG:31370", processor=processor)
aligner.load_thematic_data(
    DictLoader({"t": Polygon([(0.2, 0.1), (10.4, 0.3), (10.2, 10.6), (-0.3, 9.8)])})
)
aligner.load_reference_data(DictLoader({"r": box(0, 0, 10, 10)}))
result = aligner.process(relevant_distances=[1])
print(result.results["t"][1]["result"].wkt)
