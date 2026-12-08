from pathlib import Path

import requests

from brdr.aligner import Aligner
from brdr.be.be import BeAdministrativeBoundaryLoader
from brdr.be.enums import VRBGType
from brdr.geometry_utils import geom_from_wkt
from brdr.loader import DictLoader


def _discover_vrbg_collection(preferred: VRBGType = VRBGType.REFGEM) -> str:
    """
    Discover a VRBG collection id.

    Preference:
    1. The requested `preferred` collection id (default: `Refgem`).
    2. The first collection id returned by the API.
    """
    url = "https://geo.api.vlaanderen.be/VRBG/ogc/features/v1/collections"
    response = requests.get(url, params={"f": "json"}, timeout=30)
    response.raise_for_status()
    data = response.json()
    collections = [c.get("id") for c in data.get("collections", []) if c.get("id")]
    if not collections:
        raise ValueError("No VRBG collections found")

    preferred_value = (
        preferred.value if isinstance(preferred, VRBGType) else str(preferred)
    )
    if preferred_value in collections:
        return preferred_value
    return collections[0]


if __name__ == "__main__":
    """
    Example: load Belgian administrative boundaries from VRBG as reference data.
    """
    aligner = Aligner(crs="EPSG:3812")

    thematic_id = "my_contour_id"
    thematic_dict = {
        thematic_id: geom_from_wkt(
            "POLYGON ((172450 172250, 172750 172250, 172750 172550, 172450 172550, 172450 172250))"
        )
    }
    aligner.load_thematic_data(DictLoader(data_dict=thematic_dict))

    # Recommended for municipality boundaries: Refgem
    collection_id = _discover_vrbg_collection(preferred=VRBGType.REFGEM)
    print(f"Using VRBG collection: {collection_id}")

    loader = BeAdministrativeBoundaryLoader(
        aligner=aligner,
        collection=collection_id,
        id_property="OIDN",
        partition=1000,
        limit=10000,
        request_timeout=60,
    )
    aligner.load_reference_data(loader)

    relevant_distance = 5
    aligner_result = aligner.process(relevant_distances=[relevant_distance])
    process_results = aligner_result.get_results(aligner=aligner)
    print("result:", process_results[thematic_id][relevant_distance]["result"].wkt)

    # Example exports
    output_dir = Path(__file__).resolve().parent / "output"
    aligner_result.export(
        aligner=aligner,
        format="geojson",
        path=str(output_dir / "vrbg_processresults.geojson"),
        profile="full",
    )
    aligner_result.export(
        aligner=aligner,
        format="gpkg",
        path=str(output_dir / "vrbg_processresults.gpkg"),
        layer="vrbg_results",
        profile="full",
    )
    print("Exports written to examples/output/")
