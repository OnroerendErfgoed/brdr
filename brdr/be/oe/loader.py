from datetime import datetime

from brdr.logger import get_logger
from brdr.be.constants import BE_DEFAULT_CRS
from brdr.be.oe.enums import OEType
from brdr.be.oe.utils import get_collection_oe_objects
from brdr.constants import DOWNLOAD_LIMIT, DATE_FORMAT, VERSION_DATE
from brdr.geometry.convert import to_crs
from brdr.loader import GeoJsonLoader

log = get_logger(__name__)


class OnroerendErfgoedLoader(GeoJsonLoader):
    def __init__(
        self,
        objectids=None,
        oetype=OEType.AO,
        bbox=None,
        limit=DOWNLOAD_LIMIT,
        partition=-1,
        crs=None,
    ):
        if (objectids is None and bbox is None) or (
            objectids is not None and bbox is not None
        ):
            raise ValueError("Please provide either an ID-filter or a BBOX-filter")

        super().__init__()
        self.objectids = objectids
        self.oetype = oetype
        self.bbox = bbox
        self.limit = limit
        self.part = partition
        # None: use the CRS of the Aligner that loads this loader (or
        # BE_DEFAULT_CRS when load_data() is called directly).
        self.crs = to_crs(crs) if crs is not None else None
        self.data_dict_source["source"] = "Onroerend Erfgoed"
        self.data_dict_source["source_url"] = "https://inventaris.onroerenderfgoed.be/"

    def load_data(self):
        collection, id_property = get_collection_oe_objects(
            oetype=self.oetype,
            objectids=self.objectids,
            bbox=self.bbox,
            partition=self.part,
            limit=self.limit,
            crs=self.crs if self.crs is not None else to_crs(BE_DEFAULT_CRS),
        )
        self.id_property = id_property
        self.input = dict(collection)
        self.data_dict_source[VERSION_DATE] = datetime.now().strftime(DATE_FORMAT)
        log.debug("OnroerendErfgoed-objects downloaded")
        return super().load_data()
