"""Use case: asset management (Portugal, PT-TM06 / ETRS89).

A municipality keeps a register of its buildings (drawn from old as-built
plans) and of wall-mounted assets such as meters. Align them to the building
footprints of a reference (OpenStreetMap 'building' or a national building
register) so the register matches the map. The reference is inline here; see
docs/use-cases.qmd for the live OpenStreetMap version.
"""

from shapely import affinity
from shapely.geometry import Point, Polygon, box

from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.enums import AlignerResultType, OpenDomainStrategy
from brdr.loader import DictLoader
from brdr.processor import AlignerGeometryProcessor

CRS = "EPSG:3763"  # ETRS89 / Portugal TM06
X0, Y0 = -88000, -103000

# Reference: building footprints.
buildings = {
    "way/1": Polygon(
        [
            (X0, Y0),
            (X0 + 30, Y0),
            (X0 + 30, Y0 + 12),
            (X0 + 12, Y0 + 12),
            (X0 + 12, Y0 + 25),
            (X0, Y0 + 25),
        ]
    ),
    "way/2": box(X0 + 40, Y0, X0 + 55, Y0 + 20),
    "way/3": box(X0 + 40, Y0 + 22, X0 + 55, Y0 + 30),
}

# Thematic: the asset register.
building_assets = {
    # the school, drawn 1-2 m off and slightly rotated
    "school-A": affinity.translate(affinity.rotate(buildings["way/1"], 1.5), 1.2, 0.8),
    # a sports hall drawn as one block over two buildings and the gap between
    "sports-hall-B": box(X0 + 39, Y0 - 1, X0 + 56, Y0 + 30.5),
}
point_assets = {
    # a meter on the east wall of the school, recorded 1.2 m off the wall
    "meter-7": Point(X0 + 31.2, Y0 + 5.5),
}


def align(assets, od_strategy):
    """Predict the aligned assets over a 0-4 m sweep (drawing errors of 1-2 m)."""
    # The default processor uses Dieussaert for polygons, Network for points.
    processor = AlignerGeometryProcessor(ProcessorConfig(od_strategy=od_strategy))
    aligner = Aligner(crs=CRS, processor=processor)
    aligner.load_thematic_data(DictLoader(assets))
    aligner.load_reference_data(DictLoader(buildings))
    result = aligner.predict(relevant_distances=[d / 2 for d in range(9)])
    return result.get_results(aligner, result_type=AlignerResultType.PREDICTIONS)


# Buildings: EXCLUDE drops what lies outside every reference building (yards,
# the gap between two buildings). Points: keep the default (SNAP_ALL_SIDE);
# with EXCLUDE a point outside every building would be dropped.
predictions = {
    **align(building_assets, OpenDomainStrategy.EXCLUDE),
    **align(point_assets, OpenDomainStrategy.SNAP_ALL_SIDE),
}

for asset_id, candidates in predictions.items():
    for distance, candidate in sorted(candidates.items()):
        aligned = candidate["result"]
        if aligned.geom_type == "Point":
            summary = f"point at x+{aligned.x - X0:.1f}, y+{aligned.y - Y0:.1f}"
        else:
            summary = f"{aligned.geom_type}, area {aligned.area:.0f} m2"
        print(f"{asset_id} @ {distance} m: {summary}")
