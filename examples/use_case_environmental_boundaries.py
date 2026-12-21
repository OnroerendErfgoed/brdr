"""Use case: environmental boundaries (Ireland, Irish Transverse Mercator).

A protected-area boundary was drawn on a 1:10 000 map and lies 5-10 m off
the river and the hedgerows it is meant to follow. The reference is a set of
lines (as OpenStreetMap 'waterway' and 'barrier=hedge' deliver them), inline
here; see docs/use-cases.qmd for the live OpenStreetMap version.
"""

from shapely.geometry import LineString, Polygon

from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.enums import AlignerResultType
from brdr.loader import DictLoader
from brdr.processor import NetworkGeometryProcessor

CRS = "EPSG:2157"  # IRENET95 / Irish Transverse Mercator
X0, Y0 = 600000, 700000

# Reference lines: a river to the south, hedgerows around (and across) fields.
features = {
    "river": LineString(
        [(X0 - 50, Y0), (X0 + 80, Y0 + 12), (X0 + 160, Y0 - 6), (X0 + 260, Y0 + 4)]
    ),
    "hedge-west": LineString([(X0, Y0 - 5), (X0, Y0 + 150)]),
    "hedge-north": LineString([(X0, Y0 + 150), (X0 + 220, Y0 + 150)]),
    "hedge-east": LineString([(X0 + 220, Y0 + 150), (X0 + 220, Y0 - 5)]),
    "hedge-middle": LineString([(X0 + 110, Y0 + 150), (X0 + 110, Y0 - 5)]),
}

# Thematic: the protected-area polygon, 5-10 m off those lines.
site = {
    "site-IE0001": Polygon(
        [
            (X0 + 6, Y0 + 12),
            (X0 + 80, Y0 + 20),
            (X0 + 160, Y0 + 1),
            (X0 + 214, Y0 + 9),
            (X0 + 213, Y0 + 143),
            (X0 + 7, Y0 + 144),
        ]
    )
}

# Polygons on a *line* reference: NetworkGeometryProcessor follows the lines
# themselves (Dieussaert needs polygons in the reference).
aligner = Aligner(crs=CRS, processor=NetworkGeometryProcessor(ProcessorConfig()))
aligner.load_thematic_data(DictLoader(site))
aligner.load_reference_data(DictLoader(features))

# Map-scale errors: sweep 0-15 m.
result = aligner.predict(relevant_distances=list(range(16)))
predictions = result.get_results(aligner, result_type=AlignerResultType.PREDICTIONS)

original_area = site["site-IE0001"].area
for distance, candidate in sorted(predictions["site-IE0001"].items()):
    aligned = candidate["result"]
    print(
        f"distance {distance} m: area {aligned.area:.0f} m2 "
        f"(input {original_area:.0f} m2), "
        f"score {candidate['properties']['brdr_prediction_score']}"
    )
