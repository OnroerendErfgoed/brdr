import logging

from shapely import box

from brdr.be.constants import BE_DEFAULT_CRS
from brdr.be.oe.enums import OEType
from brdr.constants import DOWNLOAD_LIMIT
from brdr.geometry_utils import to_crs, from_crs
from brdr.utils.http import get_collection_by_partition

log = logging.getLogger(__name__)


def get_collection_oe_objects(
    oetype=OEType.AO,
    objectids=None,
    bbox=None,
    limit=DOWNLOAD_LIMIT,
    partition=-1,
    crs=BE_DEFAULT_CRS,
):
    """
    Fetches GeoJSON data for heritage objects of Onroerend Erfgoed
    (aanduidingsobjecten or erfgoedobjecten), filtered by object ids or by a
    bounding box.

    This function retrieves the objects from the Flemish Mercator public WFS
    service.

    Args:
        oetype (OEType, optional): Type of object: OEType.AO
            (aanduidingsobjecten, default) or OEType.EO (erfgoedobjecten).
        objectids (list, optional): Ids of the objects to retrieve.
        bbox (str, optional): A comma-separated string "xmin,ymin,xmax,ymax"
            in `crs` (e.g., "650000,650000,660000,660000").
        limit (int, optional): The maximum number of features to retrieve per
            request. Defaults to DOWNLOAD_LIMIT.
        partition (int, optional): Grid cell size (m) used to split the
            area into separate requests; < 1 (default -1) disables the
            splitting.
        crs (str, optional): CRS of the bbox and the result. Defaults to
            BE_DEFAULT_CRS (EPSG:3812).

    Returns:
        dict: A dictionary containing the retrieved GeoJSON feature collection. This
              collection might be truncated if the total number of features exceeds
              the specified limit.
    """
    if oetype == OEType.AO:
        typename = "ps:ps_aandobj"
        id_property = "uri"
    elif oetype == OEType.EO:
        typename = "lu:lu_wet_erfgobj_pub"
        id_property = "uri"
    else:
        logging.warning(
            "Undefined OE-type: " + str(oetype) + ": Empty collection returned"
        )
        return {}, None
    crs = to_crs(crs)
    theme_url = (
        "https://www.mercator.vlaanderen.be/raadpleegdienstenmercatorpubliek/wfs?"
    )
    params = {
        "SERVICE": "WFS",
        "VERSION": "2.0.0",
        "REQUEST": "GetFeature",
        "TYPENAMES": typename,
        "SRSNAME": from_crs(crs),
        "outputFormat": "application/json",
        "limit": limit,
    }
    if objectids is not None:
        params["CQL_FILTER"] = (
            id_property
            + " IN "
            + "("
            + ",".join([f"'{str(o)}'" for o in objectids])
            + ")"
        )
    bbox_polygon = None
    if bbox is not None:
        bbox_polygon = box(*tuple(o for o in bbox))
    collection = get_collection_by_partition(
        url=theme_url,
        params=params,
        geometry=bbox_polygon,
        partition=partition,
        crs=crs,
    )
    return (
        collection,
        id_property,
    )
