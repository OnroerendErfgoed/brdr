"""Use case: land-use alignment (the Netherlands, RD New).

Two adjacent zones of a land-use plan must follow the cadastral parcels, and
must keep sharing exactly the same border: no gaps or overlaps between
neighbours. The reference is inline here; see docs/use-cases.qmd for the live
Dutch cadastre (BRK) version.
"""

from shapely import union_all
from shapely.geometry import Polygon, box

from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.loader import DictLoader
from brdr.processor import DieussaertGeometryProcessor, TopologyProcessor

CRS = "EPSG:28992"  # Amersfoort / RD New (the Netherlands)
X0, Y0 = 155000, 463000

# Reference: four parcels in a row, and one large parcel to the north.
parcels = {f"P{i}": box(X0 + i * 30, Y0, X0 + (i + 1) * 30, Y0 + 50) for i in range(4)}
parcels["P9"] = box(X0, Y0 + 50, X0 + 120, Y0 + 90)
block = box(X0, Y0, X0 + 120, Y0 + 90)  # the area the parcels cover

# Thematic: two zones sharing one digitised border; to the north the zone
# border cuts through parcel P9.
border = [
    (X0 + 60.8, Y0 - 1.2),
    (X0 + 59.3, Y0 + 30),
    (X0 + 61.0, Y0 + 50.9),
    (X0 + 60.5, Y0 + 91),
]
zones = {
    "residential": Polygon([(X0 - 0.7, Y0 - 1.2), *border, (X0 - 0.9, Y0 + 91)]),
    "agricultural": Polygon(
        [*reversed(border), (X0 + 121.1, Y0 - 1.2), (X0 + 120.8, Y0 + 91)]
    ),
}

RELEVANT_DISTANCE = 2


def align_zones(processor):
    """Align both zones with `processor`; return {zone: aligned geometry}."""
    aligner = Aligner(crs=CRS, processor=processor)
    aligner.load_thematic_data(DictLoader(zones))
    aligner.load_reference_data(DictLoader(parcels))
    results = aligner.process(relevant_distances=[RELEVANT_DISTANCE]).results
    return {zone: results[zone][RELEVANT_DISTANCE]["result"] for zone in zones}


aligned = {}
for processor in (
    DieussaertGeometryProcessor(ProcessorConfig()),
    TopologyProcessor(ProcessorConfig()),
):
    aligned = align_zones(processor)
    a, b = aligned.values()
    gap = block.difference(union_all([a, b])).area
    overlap = a.intersection(b).area
    print(f"{type(processor).__name__}: gap {gap:.3f} m2, overlap {overlap:.3f} m2")
