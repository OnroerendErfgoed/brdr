from datetime import datetime

from brdr.constants import (
    DATE_FORMAT,
    VERSION_DATE,
    DOWNLOAD_LIMIT,
)
from brdr.geometry.convert import to_crs, from_crs
from brdr.loader import ExtentReferenceLoader
from brdr.nl.constants import (
    BRK_VERSION_DATE,
    BRK_FEATURE_URL,
    BRK_CRS,
    BRK_GENERIC_ID,
    BRK_MAX_REFERENCE_BUFFER,
)
from brdr.nl.enums import BRKType
from brdr.utils.http import get_collection_by_partition


def get_collection_brk(
    geometry,
    brk_type=BRKType.perceel,
    partition=1000,
    limit=DOWNLOAD_LIMIT,
    crs=BRK_CRS,
):
    crs = to_crs(crs)
    url = BRK_FEATURE_URL + "/" + brk_type.name + "/items?"

    name_reference_id = BRK_GENERIC_ID
    params = {"limit": limit, "crs": from_crs(crs), "f": "json"}

    collection = get_collection_by_partition(
        url=url,
        params=params,
        geometry=geometry,
        partition=partition,
        crs=from_crs(crs),
    )
    return collection, name_reference_id


class BRKLoader(ExtentReferenceLoader):
    """Reference loader for the Dutch cadastral map (BRK)."""

    reference_buffer = BRK_MAX_REFERENCE_BUFFER

    def __init__(self, brk_type: BRKType, aligner, partition: int = 1000):
        super().__init__(aligner, partition=partition)
        self.brk_type = brk_type
        self.data_dict_source["source"] = brk_type.value
        self.data_dict_source["source_url"] = BRK_FEATURE_URL + "/" + brk_type.name
        self.versiondate_info = {"name": BRK_VERSION_DATE, "format": DATE_FORMAT}

    def _download(self, search_area):
        if self.aligner.crs != to_crs(BRK_CRS):
            raise ValueError(
                f"BRKLoader only supports alignment in CRS '{BRK_CRS}' while CRS '{self.aligner.crs}' is used"
            )
        collection, id_property = get_collection_brk(
            brk_type=self.brk_type,
            geometry=search_area,
            partition=self.part,
            crs=self.aligner.crs,
        )
        self.id_property = id_property
        self.data_dict_source[VERSION_DATE] = datetime.now().strftime(DATE_FORMAT)
        self.aligner.logger.feedback_info(f"BRK downloaded: {self.brk_type}")
        return collection
