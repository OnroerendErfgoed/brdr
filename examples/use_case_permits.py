"""Use case: permits (Spain, ETRS89 / UTM 30N).

Applicants sketch the area of their permit application on a base map and
submit it as GeoJSON. Before the permit is registered, the sketch is aligned
to the cadastral parcels, and evaluate() decides which applications can be
registered automatically and which need a person to look at them. The
reference is inline here; see docs/use-cases.qmd for a live WFS version.
"""

from shapely import affinity
from shapely.geometry import box, mapping

from brdr.aligner import Aligner
from brdr.enums import AlignerResultType, Evaluation, FullReferenceStrategy
from brdr.loader import DictLoader, GeoJsonLoader

CRS = "EPSG:25830"  # ETRS89 / UTM zone 30N (Spain)
X0, Y0 = 440000, 4474000

# Reference: a row of cadastral parcels (25 m x 40 m).
parcels = {
    f"28079A{i:03d}": box(X0 + i * 25, Y0, X0 + (i + 1) * 25, Y0 + 40) for i in range(6)
}

# Thematic: the submitted sketches, as GeoJSON.
sketches = {
    # drawn freehand around parcel 28079A001
    "PRM-001": affinity.rotate(parcels["28079A001"], 2),
    # a rectangle drawn 1 m beside parcel 28079A003
    "PRM-002": affinity.translate(parcels["28079A003"], 1.0, -0.8),
    # parcel 28079A004 plus half of its neighbour: ambiguous
    "PRM-003": box(X0 + 100.4, Y0 + 0.3, X0 + 138, Y0 + 39.6),
}
submitted = {
    "type": "FeatureCollection",
    "features": [
        {
            "type": "Feature",
            "properties": {"permit_id": permit_id},
            "geometry": mapping(geometry),
        }
        for permit_id, geometry in sketches.items()
    ],
}

aligner = Aligner(crs=CRS)
aligner.load_thematic_data(GeoJsonLoader(data=submitted, id_property="permit_id"))
aligner.load_reference_data(DictLoader(parcels))

# Sketches are a few decimetres to metres off: sweep 0-3 m, keep the best
# candidate per application, prefer whole parcels.
result = aligner.evaluate(
    relevant_distances=[d / 10 for d in range(31)],
    full_reference_strategy=FullReferenceStrategy.PREFER_FULL_REFERENCE,
    max_predictions=1,
)
evaluated = result.to_geojson(
    aligner, result_type=AlignerResultType.EVALUATED_PREDICTIONS
)

# Labels that are safe to accept without review (see "Predict & Evaluate").
AUTO_ACCEPT = {
    Evaluation.EQUALITY_BY_ID,
    Evaluation.EQUALITY_BY_ID_AND_FULL_REFERENCE,
    Evaluation.EQUALITY_BY_FULL_REFERENCE,
    Evaluation.PREDICTION_UNIQUE,
    Evaluation.PREDICTION_UNIQUE_AND_FULL_REFERENCE,
    Evaluation.NO_CHANGE,
}

for feature in evaluated["features"]:
    props = feature["properties"]
    evaluation = props["brdr_evaluation"]
    decision = "register" if evaluation in AUTO_ACCEPT else "review"
    print(
        f"{props['brdr_id']}: {evaluation.value} "
        f"(distance {props['brdr_relevant_distance']} m) -> {decision}"
    )
