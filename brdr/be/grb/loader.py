from datetime import datetime
from typing import Any

from brdr.logger import get_logger
from brdr.be.grb.constants import (
    GRB_MAX_REFERENCE_BUFFER,
    GRB_SUPPORTED_CRS,
    GRB_FEATURE_URL,
    GRB_PARCEL_ID,
    GRB_VERSION_DATE,
    GRB_FISCAL_PARCELS_URL,
)
from brdr.be.grb.enums import GRBType
from brdr.be.grb.utils import (
    get_available_fiscal_parcel_years,
    get_collection_grb_actual,
    get_collection_grb_fiscal_parcels,
    get_collection_grb_parcels_by_date,
)
from brdr.constants import (
    DATE_FORMAT,
    VERSION_DATE,
)
from brdr.errors import BrdrServiceError
from brdr.geometry.convert import to_crs
from brdr.feature_data import AlignerFeatureCollection
from brdr.loader import ExtentReferenceLoader
from brdr.utils.http import DEFAULT_REQUEST_TIMEOUT

log = get_logger(__name__)

datetime_format_TZ = "%Y-%m-%dT%H:%M:%SZ"


def check_crs(aligner: Any) -> None:
    """
    Validate if the Aligner's Coordinate Reference System is supported by GRB.

    The GRB (Grootschalig Referentie Bestand) service has specific CRS
    requirements for spatial queries.

    Parameters
    ----------
    aligner : Any
        The aligner object containing the CRS property to validate.

    Raises
    ------
    ValueError
        If the CRS used by the aligner is not present in the
        `GRB_SUPPORTED_CRS` list.
    """
    if not aligner.crs in (to_crs(element) for element in GRB_SUPPORTED_CRS):
        raise ValueError(
            f"This GRB Loader only supports alignment in CRS '{GRB_SUPPORTED_CRS}' "
            f"while CRS '{aligner.crs}' is used"
        )


class GRBActualLoader(ExtentReferenceLoader):
    """
    Loader for the most recent version of GRB (Grootschalig Referentie Bestand).

    This loader fetches live thematic reference data (such as buildings,
    parcels, or road edges) based on the spatial extent of the thematic
    data currently held by the aligner.

    Parameters
    ----------
    grb_type : GRBType
        The specific type of GRB data to load (e.g., ADP, Gebouw).
    aligner : Any
        The aligner object providing the spatial context, logger, and CRS.
    partition : int, optional
        Grid cell size (m) used to split the area into separate requests,
        by default 1000. Values < 1 disable the splitting.

    Attributes
    ----------
    aligner : Any
        Reference to the parent aligner.
    grb_type : GRBType
        The requested GRB layer type.
    part : int
        The partitioning size for downloads.
    versiondate_info : dict
        Information about the versioning metadata format.
    """

    reference_buffer = GRB_MAX_REFERENCE_BUFFER

    def __init__(
        self,
        grb_type: GRBType,
        aligner: Any,
        partition: int = 1000,
        request_timeout: int = DEFAULT_REQUEST_TIMEOUT,
    ):
        super().__init__(aligner, partition=partition, request_timeout=request_timeout)
        check_crs(self.aligner)
        self.grb_type = grb_type
        self.data_dict_source["source"] = grb_type.value
        self.data_dict_source["source_url"] = GRB_FEATURE_URL + "/" + grb_type.name
        self.versiondate_info = {"name": GRB_VERSION_DATE, "format": DATE_FORMAT}

    def _download(self, search_area):
        """Download the actual GRB data within the search area."""
        collection, id_property = get_collection_grb_actual(
            grb_type=self.grb_type,
            geometry=search_area,
            partition=self.part,
            crs=self.aligner.crs,
            request_timeout=self.request_timeout,
            session=self._session,
        )
        self.id_property = id_property
        self.data_dict_source[VERSION_DATE] = datetime.now().strftime(DATE_FORMAT)
        self.aligner.logger.feedback_info(f"GRB downloaded: {self.grb_type}")
        return collection

    def load_data(self) -> AlignerFeatureCollection:
        """
        Download the actual GRB data around the thematic data, with a data
        URI per feature.

        Raises
        ------
        ValueError
            If thematic data has not been loaded into the aligner prior
            to calling this method.
        """
        collection = super().load_data()
        for feature in collection.features.values():
            if hasattr(feature, "data_id") and feature.data_id:
                match self.grb_type:
                    case GRBType.ADP:
                        feature.data_uri = f"https://data.vlaanderen.be/id/geometry/capakey/{feature.data_id}"
                    case GRBType.KNW:
                        feature.data_uri = f"https://data.vlaanderen.be/id/grb/kunstwerken/{feature.data_id}"
                    case GRBType.GBG:
                        feature.data_uri = f"https://data.vlaanderen.be/id/grb/gebouwen/{feature.data_id}"
        return collection


class GRBFiscalParcelLoader(ExtentReferenceLoader):
    """
    Loader for fiscal parcel data (Adpf) for a specific year.

    This loader retrieves the cadastral situation as it was registered
    for fiscal purposes at the start of a specific year.

    Parameters
    ----------
    year : str
        The fiscal year to retrieve parcels for (e.g., "2023"). The available
        years are returned by
        :func:`brdr.be.grb.utils.get_available_fiscal_parcel_years`; if the
        download fails for a year the service does not offer, a ``ValueError``
        lists the available years.
    aligner : Any
        The aligner object providing spatial context and CRS.
    partition : int, optional
        Grid cell size (m) used to split the area into separate requests,
        by default 1000. Values < 1 disable the splitting.
    """

    reference_buffer = GRB_MAX_REFERENCE_BUFFER

    def __init__(
        self,
        year: str,
        aligner: Any,
        partition: int = 1000,
        request_timeout: int = DEFAULT_REQUEST_TIMEOUT,
    ):
        super().__init__(
            aligner,
            partition=partition,
            request_timeout=request_timeout,
            id_property=GRB_PARCEL_ID,
        )
        check_crs(self.aligner)
        self.year = year
        self.data_dict_source["source"] = "Adpf"
        self.data_dict_source["source_url"] = (
            GRB_FISCAL_PARCELS_URL + "/Adpf" + str(year)
        )
        self.data_dict_source[VERSION_DATE] = datetime(int(year), 1, 1).strftime(
            DATE_FORMAT
        )
        self.versiondate_info = {"name": GRB_VERSION_DATE, "format": datetime_format_TZ}

    def _download(self, search_area):
        """Download the fiscal parcels of the year within the search area.

        Raises
        ------
        ValueError
            If the download fails and the service does not offer the year;
            the message lists the available years.
        """
        try:
            collection = get_collection_grb_fiscal_parcels(
                year=self.year,
                geometry=search_area,
                partition=self.part,
                crs=self.aligner.crs,
                request_timeout=self.request_timeout,
                session=self._session,
            )
        except Exception as exc:
            self._raise_if_year_unavailable(exc)
            raise
        self.aligner.logger.feedback_info(f"Adpf downloaded for year: {self.year}")
        return collection

    def _raise_if_year_unavailable(self, download_error):
        """Explain a failed download by an unavailable year, if that is the cause.

        Only called after a download failed, so constructing and using the
        loader for an available year costs no extra request. If the list of
        years cannot be retrieved either, the original error is kept.
        """
        try:
            years = get_available_fiscal_parcel_years(
                request_timeout=self.request_timeout, session=self._session
            )
        except BrdrServiceError:
            return
        if years and int(self.year) not in years:
            raise ValueError(
                f"No fiscal parcels (Adpf) available for year {self.year}. "
                f"Available years: {', '.join(str(y) for y in years)}."
            ) from download_error


class GRBSpecificDateParcelLoader(ExtentReferenceLoader):
    """
    Loader for GRB parcel situations on a specific historical date.

    This loader allows for high-precision historical reconstruction of parcel
    boundaries as they existed on a specific day.

    .. warning::
       This loader is experimental and intended for historical research.
       Data availability depends on the historical archives of the GRB provider.

    Parameters
    ----------
    date : str
        The historical date in the format defined by `DATE_FORMAT`.
    aligner : Any
        The aligner object providing spatial context.
    partition : int, optional
        Grid cell size (m) used to split the area into separate requests,
        by default 1000. Values < 1 disable the splitting.

    Raises
    ------
    ValueError
        - If the date format is invalid.
        - If the date refers to the current or a future year.
    """

    reference_buffer = GRB_MAX_REFERENCE_BUFFER

    def __init__(
        self,
        date: str,
        aligner: Any,
        partition: int = 1000,
        request_timeout: int = DEFAULT_REQUEST_TIMEOUT,
    ):
        message = (
            "Loader for GRB parcel-situation on specific date (experimental); "
            "Use it with care!!!"
        )
        aligner_logger = getattr(aligner, "logger", None)
        if aligner_logger is not None:
            aligner_logger.feedback_warning(message)
        else:
            log.warning(message)
        try:
            date_obj = datetime.strptime(date, DATE_FORMAT).date()
            if date_obj.year >= datetime.now().year:
                raise ValueError(
                    "The GRBSpecificDateParcelLoader can only be used for dates "
                    "prior to the current year."
                )
        except Exception as e:
            raise ValueError(
                f"No valid date, please provide a date in the format: {DATE_FORMAT}"
            ) from e

        super().__init__(
            aligner,
            partition=partition,
            request_timeout=request_timeout,
            id_property=GRB_PARCEL_ID,
        )
        check_crs(self.aligner)
        self.date = date_obj
        self.data_dict_source["source"] = "Adp"
        # This is a temporary source_url, that mimics the experimental implementation in
        # `get_collections_grb_parcels_by_date().
        self.data_dict_source["source_url"] = (
            GRB_FISCAL_PARCELS_URL + "/Adpf" + str(date_obj.year)
        )
        self.data_dict_source[VERSION_DATE] = date_obj.strftime(DATE_FORMAT)
        self.versiondate_info = {"name": GRB_VERSION_DATE, "format": datetime_format_TZ}

    def _download(self, search_area):
        """Download the parcels of the date within the search area."""
        collection = get_collection_grb_parcels_by_date(
            date=self.date,
            geometry=search_area,
            partition=self.part,
            crs=self.aligner.crs,
            request_timeout=self.request_timeout,
            session=self._session,
        )
        self.aligner.logger.feedback_info(
            f"Parcels downloaded for specific date: {self.date.strftime(DATE_FORMAT)}"
        )
        return collection
