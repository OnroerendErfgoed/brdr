"""Use case: cadastral cleaning (France, Lambert-93).

An own plot register (digitised from older maps) no longer matches the
cadastral parcels. Every plot should become an exact set of whole parcels.
The reference is inline here; see docs/use-cases.qmd for the live French
cadastre (WFS) version.
"""

from shapely import affinity
from shapely.geometry import box

from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.enums import AlignerResultType, FullReferenceStrategy, OpenDomainStrategy
from brdr.loader import DictLoader
from brdr.processor import DieussaertGeometryProcessor

CRS = "EPSG:2154"  # RGF93 / Lambert-93 (France)
X0, Y0 = 652000, 6862000

# Reference: a 3 x 2 block of cadastral parcels (40 m x 30 m each).
parcels = {
    f"AB-{col}{row}": box(
        X0 + col * 40, Y0 + row * 30, X0 + (col + 1) * 40, Y0 + (row + 1) * 30
    )
    for col in range(3)
    for row in range(2)
}

# Thematic: own plots, shifted and slightly rotated against the cadastre.
plots = {
    # = parcels AB-00 + AB-10
    "plot-1": affinity.rotate(
        affinity.translate(box(X0, Y0, X0 + 80, Y0 + 30), 0.9, -0.6), 0.4
    ),
    # = parcels AB-20 + AB-21
    "plot-2": affinity.translate(box(X0 + 80, Y0, X0 + 120, Y0 + 60), -0.7, 0.8),
}

# Plots consist of parcels only: drop what falls outside the cadastre
# (in France, public roads are not cadastral parcels).
processor = DieussaertGeometryProcessor(
    ProcessorConfig(od_strategy=OpenDomainStrategy.EXCLUDE)
)
aligner = Aligner(crs=CRS, processor=processor)
aligner.load_thematic_data(DictLoader(plots))
aligner.load_reference_data(DictLoader(parcels))

# Sweep 0-3 m (evaluate needs 0 in the series) and keep the best candidate
# per plot, preferring results made of whole parcels.
result = aligner.evaluate(
    relevant_distances=[d / 10 for d in range(31)],
    full_reference_strategy=FullReferenceStrategy.PREFER_FULL_REFERENCE,
    max_predictions=1,
)
cleaned = result.to_geojson(
    aligner, result_type=AlignerResultType.EVALUATED_PREDICTIONS
)

for feature in cleaned["features"]:
    props = feature["properties"]
    print(
        f"{props['brdr_id']}: distance {props['brdr_relevant_distance']} m, "
        f"whole parcels: {props['brdr_full_actual']}, "
        f"evaluation: {props['brdr_evaluation'].value}"
    )
