"""Use case: utility networks (Germany, ETRS89 / UTM 32N).

A water main was digitised from a scanned network plan and lies a few metres
next to the street centrelines it follows. Align it to the street network so
it can be linked to (and analysed along) the road segments. The reference is
inline here; see docs/use-cases.qmd for the live OpenStreetMap version.
"""

from shapely.geometry import LineString

from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.enums import AlignerResultType
from brdr.loader import DictLoader
from brdr.processor import NetworkGeometryProcessor

CRS = "EPSG:25832"  # ETRS89 / UTM zone 32N (Germany)
X0, Y0 = 405000, 5757000

# Reference: street centrelines (as OSM 'highway' ways would deliver them).
streets = {
    "way-1": LineString([(X0, Y0), (X0 + 150, Y0)]),
    "way-2": LineString([(X0 + 150, Y0), (X0 + 300, Y0)]),
    "way-3": LineString([(X0 + 150, Y0 - 100), (X0 + 150, Y0)]),
    "way-4": LineString([(X0 + 150, Y0), (X0 + 150, Y0 + 150)]),
    "way-5": LineString([(X0 + 150, Y0 + 150), (X0 + 300, Y0 + 150)]),
}

# Thematic: the digitised water main, 2-4 m off the centrelines.
mains = {
    "main-17": LineString(
        [
            (X0 + 10, Y0 + 3),
            (X0 + 80, Y0 + 2.5),
            (X0 + 147, Y0 + 3.5),
            (X0 + 147.5, Y0 + 80),
            (X0 + 147, Y0 + 147),
            (X0 + 220, Y0 + 152.5),
            (X0 + 290, Y0 + 153),
        ]
    )
}

# NetworkGeometryProcessor (also what the default processor uses for lines)
# replaces the main by the best path over the graph of street centrelines.
# AnchorGeometryProcessor would not work here: it matches anchors to reference
# vertices, and these centrelines only have vertices at the junctions.
aligner = Aligner(crs=CRS, processor=NetworkGeometryProcessor(ProcessorConfig()))
aligner.load_thematic_data(DictLoader(mains))
aligner.load_reference_data(DictLoader(streets))

# A digitising offset of a few metres: sweep 0-6 m and let predict() find
# the stable result(s).
result = aligner.predict(relevant_distances=[d / 2 for d in range(13)])
predictions = result.get_results(aligner, result_type=AlignerResultType.PREDICTIONS)

for distance, candidate in sorted(predictions["main-17"].items()):
    aligned = candidate["result"]
    on_streets = aligned.hausdorff_distance(
        LineString(
            [
                (X0 + 10, Y0),
                (X0 + 150, Y0),
                (X0 + 150, Y0 + 150),
                (X0 + 290, Y0 + 150),
            ]
        )
    )
    print(
        f"distance {distance} m: length {aligned.length:.1f} m, "
        f"max. deviation from the street route {on_streets:.2f} m"
    )
