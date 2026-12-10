"""
Core loading infrastructure for the brdr engine.

This module provides the base `Loader` abstract class and various implementations
for loading spatial data from dictionaries, GeoJSON files, URLs, and OGC services.
"""

import json
import math
import os
import uuid
import xml.etree.ElementTree as ET
from abc import ABC
from datetime import datetime
from typing import Any, Optional, Dict

from geopandas import GeoDataFrame
from shapely.geometry.base import BaseGeometry

from brdr.constants import (
    DATE_FORMAT,
    DOWNLOAD_LIMIT,
    MAX_REFERENCE_BUFFER,
    VERSION_DATE,
)
from brdr.feature_data import AlignerFeature, AlignerFeatureCollection
from brdr.geometry_utils import (
    buffer_pos,
    from_crs,
    normalize_geometries,
    to_crs,
)
from brdr.typings import FeatureCollection, InputId
from brdr.utils.http import DEFAULT_REQUEST_TIMEOUT
from brdr.utils.features import geojson_to_dicts
from brdr.utils.http import get_collection_by_partition
from brdr.utils.http import get_http_session
from brdr.utils.common import _warn_deprecated


class Loader(ABC):
    """
    Abstract base class for all data loaders.

    The Loader handles the conversion of raw spatial data into an
    `AlignerFeatureCollection`, ensuring geometries are valid and 2D.

    Attributes
    ----------
    data_dict : Dict[InputId, BaseGeometry]
        Mapping of unique IDs to their corresponding Shapely geometries.
    data_dict_properties : Dict[InputId, dict]
        Mapping of IDs to attribute dictionaries.
    data_dict_source : Dict[Any, str]
        Metadata regarding the data source (e.g., URL or file path).
    versiondate_info : dict, optional
        Configuration for parsing version dates, containing 'name' (field)
        and 'format' (strptime pattern).
    is_reference : bool
        Whether the loaded data serves as a reference (target) layer.

    Notes
    -----
    All subclasses must implement `load_data` or populate the internal
    data dictionaries before calling the base `load_data` method.
    """

    def __init__(self, is_reference: bool):
        """
        Initializes the base Loader.

        Parameters
        ----------
        is_reference : bool
            Set to True if this data is a reference layer for alignment.
        """
        self.data_dict: dict[InputId, BaseGeometry] = {}
        self.data_dict_properties: dict[InputId, dict] = {}
        self.data_dict_source: dict[Any, str] = {
            "source_url": None,
        }
        self.versiondate_info: Optional[dict[Any, str]] = None
        self.is_reference = is_reference

    def load_data(self) -> AlignerFeatureCollection:
        """
        Processes raw data into a validated AlignerFeatureCollection.

        This method performs geometric validation, version date extraction,
        and wraps the data into AlignerFeature objects.

        Returns
        -------
        AlignerFeatureCollection
            A collection of processed and validated features.

        Notes
        -----
        The processing pipeline follows these steps:



        1. **Geometry Fix**: Forces 2D, applies `make_valid`, and keeps repaired
           components compatible with the source geometry family.
        2. **Metadata Enrichment**: Parses version dates if `versiondate_info` is set.
        3. **Feature Creation**: Generates unique UUIDs and wraps features.
        """
        feature_ids = list(self.data_dict.keys())
        self.data_dict = dict(
            zip(
                feature_ids,
                normalize_geometries(
                    list(self.data_dict.values()),
                    feature_ids=feature_ids,
                    context="loading",
                ),
            )
        )
        if self.versiondate_info is not None:
            for key in self.data_dict_properties.keys():
                try:
                    try:
                        date = datetime.strptime(
                            self.data_dict_properties[key][
                                self.versiondate_info["name"]
                            ],
                            self.versiondate_info["format"],
                        )
                    except Exception:
                        date = datetime.strptime(
                            self.data_dict_properties[key][
                                self.versiondate_info["name"]
                            ][:10],
                            DATE_FORMAT,
                        )

                    self.data_dict_properties[key][VERSION_DATE] = datetime.strftime(
                        date, DATE_FORMAT
                    )
                except Exception:
                    pass

        features = {
            key: AlignerFeature(
                data_id=key,
                brdr_id=uuid.uuid4().urn,
                geometry=self.data_dict[key],
                properties=self.data_dict_properties.get(key, {}),
            )
            for key in self.data_dict
        }
        return AlignerFeatureCollection(
            features=features,
            source=self.data_dict_source,
            is_reference=self.is_reference,
        )


class DictLoader(Loader):
    """
    Loader that accepts data directly from Python dictionaries.

    Useful for integrating with existing in-memory data structures.
    """

    def __init__(
        self,
        data_dict: Dict[str, BaseGeometry],
        data_dict_properties: Optional[Dict[str, dict]] = None,
        data_dict_source: Optional[Dict[str, str]] = None,
        is_reference: bool = False,
    ):
        """
        Parameters
        ----------
        data_dict : Dict[str, BaseGeometry]
            Dictionary mapping IDs to Shapely geometries.
        data_dict_properties : Dict[str, dict], optional
            Metadata properties for each feature.
        data_dict_source : Dict[str, str], optional
            Metadata about the data origin.
        is_reference : bool, optional
            Only relevant when calling ``load_data()`` yourself:
            ``Aligner.load_thematic_data`` and ``Aligner.load_reference_data``
            set it themselves. Defaults to False.
        """
        super().__init__(is_reference=is_reference)
        self.data_dict = data_dict
        self.data_dict_properties = (
            data_dict_properties if data_dict_properties is not None else {}
        )
        if data_dict_source is not None:
            self.data_dict_source = data_dict_source

    def load_data(self) -> AlignerFeatureCollection:
        """Executes the standard loading process."""
        return super().load_data()


class GeoDataFrameLoader(Loader):
    """
    Loader for GeoPandas `GeoDataFrame` input.

    Converts a GeoDataFrame into the internal dictionary representation used by `brdr`.
    """

    def __init__(
        self,
        *,
        id_property: Optional[str] = None,
        data: Optional[GeoDataFrame] = None,
        source: Optional[str] = None,
        source_url: Optional[str] = None,
        is_reference: bool = False,
        _input: Optional[Any] = None,
    ):
        """
        Parameters
        ----------
        id_property : str
            Column with the unique feature identifiers (required).
        data : GeoDataFrame, optional
            Input GeoDataFrame.
        _input : GeoDataFrame, optional
            Deprecated alias of `data`.
        is_reference : bool, optional
            Only relevant when calling ``load_data()`` yourself:
            ``Aligner.load_thematic_data`` and ``Aligner.load_reference_data``
            set it themselves. Defaults to False.
        """
        if id_property is None:
            raise ValueError(
                "GeoDataFrameLoader needs `id_property`: the column with the "
                "unique feature ids."
            )
        super().__init__(is_reference=is_reference)
        self.id_property = id_property
        if _input is not None:
            _warn_deprecated("_input=", "data=")
            if data is None:
                data = _input
        self.input = data
        self.data_dict_source["source"] = source
        self.data_dict_source["source_url"] = source_url

    def load_data(self) -> AlignerFeatureCollection:
        """Parses the GeoDataFrame using the central conversion layer."""
        collection = AlignerFeatureCollection.from_geodataframe(
            self.input,
            id_fieldname=self.id_property,
            is_reference=self.is_reference,
            source=self.data_dict_source,
        )
        self.data_dict = {k: f.geometry for k, f in collection.features.items()}
        self.data_dict_properties = {
            k: f.properties for k, f in collection.features.items()
        }
        return super().load_data()


class GeoJsonLoader(Loader):
    """
    Base class for loaders dealing with GeoJSON-formatted data.

    Processes a GeoJSON FeatureCollection into the internal dictionary format.
    """

    def __init__(
        self,
        *,
        id_property: Optional[str] = None,
        data: Optional[FeatureCollection] = None,
        source: Optional[str] = None,
        source_url: Optional[str] = None,
        is_reference: bool = False,
        _input: Optional[Any] = None,
    ):
        """
        Parameters
        ----------
        id_property : str, optional
            The GeoJSON property key to use as the unique identifier.
        data : FeatureCollection, optional
            A dictionary following the GeoJSON FeatureCollection spec.
        _input : FeatureCollection, optional
            Deprecated alias of `data`.
        is_reference : bool, optional
            Only relevant when calling ``load_data()`` yourself:
            ``Aligner.load_thematic_data`` and ``Aligner.load_reference_data``
            set it themselves. Defaults to False.
        """
        super().__init__(is_reference=is_reference)
        self.id_property = id_property
        if _input is not None:
            _warn_deprecated("_input=", "data=")
            if data is None:
                data = _input
        self.input = data
        self.data_dict_source["source"] = source
        self.data_dict_source["source_url"] = source_url

    def load_data(self) -> AlignerFeatureCollection:
        """Parses the GeoJSON input and returns the feature collection."""
        self._load_geojson_data()
        return super().load_data()

    def _load_geojson_data(self) -> None:
        """Internal method to convert GeoJSON input into internal dictionary formats."""
        self.data_dict, self.data_dict_properties = geojson_to_dicts(
            self.input, self.id_property
        )


class GeoJsonFileLoader(GeoJsonLoader):
    """Loads GeoJSON data from a local file system."""

    def __init__(self, path_to_file: str, id_property: str, is_reference: bool = False):
        """
        Parameters
        ----------
        path_to_file : str
            Full system path to the `.geojson` file.
        id_property : str
            The GeoJSON property key to use as the identifier.
        is_reference : bool, optional
            Only relevant when calling ``load_data()`` yourself:
            ``Aligner.load_thematic_data`` and ``Aligner.load_reference_data``
            set it themselves. Defaults to False.
        """
        with open(path_to_file, "r") as f:
            data = json.load(f)
        super().__init__(
            data=data,
            source=path_to_file,
            source_url=f"file://{os.path.abspath(path_to_file)}",
            id_property=id_property,
            is_reference=is_reference,
        )


class GeoJsonUrlLoader(GeoJsonLoader):
    """Loads GeoJSON data from a remote URL via HTTP GET."""

    def __init__(
        self,
        url: str,
        id_property: str,
        is_reference: bool = False,
        request_timeout: int = DEFAULT_REQUEST_TIMEOUT,
    ):
        """
        Parameters
        ----------
        url : str
            The URL pointing to a GeoJSON resource.
        id_property : str
            The GeoJSON property key to use as the identifier.
        is_reference : bool, optional
            Only relevant when calling ``load_data()`` yourself:
            ``Aligner.load_thematic_data`` and ``Aligner.load_reference_data``
            set it themselves. Defaults to False.
        """
        response = get_http_session().get(url, timeout=request_timeout)
        response.raise_for_status()
        data = response.json()
        super().__init__(
            data=data,
            source=url,
            source_url=url,
            id_property=id_property,
            is_reference=is_reference,
        )


_NO_THEMATIC_EXTENT = "Reference could not be loaded. Please load thematic data first"


class ExtentReferenceLoader(GeoJsonLoader):
    """
    Base class of the reference loaders that download the reference features
    around the thematic data of an aligner (GRB, BRK, OGC API Features, WFS,
    Belgian cadastre, ...).

    `load_data` buffers the union of the thematic data with
    `reference_buffer` (the search area, see `search_area`) and hands it to
    `_download`, which a subclass implements: it fetches the features within
    the search area as a GeoJSON FeatureCollection and may set
    ``id_property`` and source metadata (``data_dict_source``).

    Attributes
    ----------
    aligner : Aligner
        Provides the thematic data, the CRS and the feedback logger.
    part : int
        Grid cell size (m) to split the search area into separate requests;
        values < 1 disable the splitting. Also available as `partition`.
    request_timeout : int
        Timeout in seconds of each HTTP request.
    """

    #: Buffer (m) around the thematic data within which reference features
    #: are loaded.
    reference_buffer: float = MAX_REFERENCE_BUFFER

    def __init__(
        self,
        aligner: Any,
        *,
        partition: int = 1000,
        request_timeout: int = DEFAULT_REQUEST_TIMEOUT,
        id_property: Optional[str] = None,
        is_reference: bool = False,
    ):
        super().__init__(id_property=id_property, is_reference=is_reference)
        self.aligner = aligner
        self.part = partition
        self.request_timeout = request_timeout
        self._session = get_http_session()

    @property
    def partition(self) -> int:
        return self.part

    @partition.setter
    def partition(self, value: int) -> None:
        self.part = value

    def search_area(self) -> BaseGeometry:
        """
        The area within which reference features are loaded: the union of
        the thematic data buffered with `reference_buffer`.

        Raises
        ------
        ValueError
            If the aligner holds no (non-empty) thematic data.
        """
        if not self.aligner.thematic_data:
            raise ValueError(_NO_THEMATIC_EXTENT)
        area = buffer_pos(self.aligner.thematic_data.union, self.reference_buffer)
        if area is None or area.is_empty:
            raise ValueError(_NO_THEMATIC_EXTENT)
        return area

    def _download(self, search_area: BaseGeometry) -> FeatureCollection:
        """
        Download the reference features within `search_area`, in the CRS of
        the aligner, as a GeoJSON FeatureCollection.
        """
        raise NotImplementedError(
            f"{type(self).__name__} must implement _download(search_area)"
        )

    def load_data(self) -> AlignerFeatureCollection:
        """
        Download the reference features around the thematic data.

        Returns
        -------
        AlignerFeatureCollection
            The downloaded reference features.

        Raises
        ------
        ValueError
            If the aligner holds no thematic data yet.
        """
        self.input = dict(self._download(self.search_area()))
        return super().load_data()


class OGCFeatureAPIReferenceLoader(ExtentReferenceLoader):
    """
    Loader for OGC API - Features services.

    Fetches data using spatial filters (BBOX) and handles partitioning
    of large datasets based on the thematic extent.
    """

    def __init__(
        self,
        url: str,
        id_property: str,
        collection: str,
        aligner: Any,
        partition: int = 1000,
        limit: int = DOWNLOAD_LIMIT,
        request_timeout: int = DEFAULT_REQUEST_TIMEOUT,
        is_reference: bool = True,
    ):
        """
        Parameters
        ----------
        url : str
            Base URL of the OGC API service.
        id_property : str
            Property to use as unique identifier.
        collection : str
            The specific collection ID to fetch from the service.
        aligner : Aligner
            The Aligner instance, used for CRS and spatial extent context.
        partition : int, optional
            Grid cell size (m) used to split the area into separate requests.
            Defaults to 1000; values < 1 disable the splitting.
        limit : int, optional
            Maximum total features to download. Defaults to DOWNLOAD_LIMIT.
        is_reference : bool, optional
            Whether this is a reference layer: True.

        """
        super().__init__(
            aligner,
            partition=partition,
            request_timeout=request_timeout,
            id_property=id_property,
            is_reference=is_reference,
        )
        self.url = url
        self.limit = limit
        self.coll = collection
        self.data_dict_source["source"] = url
        self.data_dict_source["source_url"] = url + "/" + collection

    def _download(self, search_area: BaseGeometry) -> FeatureCollection:
        """
        Validates the OGC service and downloads data within the thematic extent.

        Raises
        ------
        ValueError
            If the collection is not found, or the service does not support
            the Aligner's CRS.

        Notes
        -----

        ```mermaid
        graph LR
        Thematic[Thematic Data Extent] --> Buffer[Apply MAX_REFERENCE_BUFFER]
        Buffer --> Partition[Split into BBOX Partitions]
        Partition --> Request[HTTP GetFeature/Items]
        Request --> Merge[Merge Results into Collection]

        subgraph Service[External OGC/WFS Service]
        Request
        end
        ```

        """
        collections_url = self.url.rstrip("/") + "/collections"
        response = self._session.get(collections_url, timeout=self.request_timeout)
        response.raise_for_status()
        data = response.json()
        collections = [c["id"] for c in data.get("collections", [])]

        if self.coll not in collections:
            raise ValueError(f"Collection {self.coll} not found in {self.url}")

        collection_url = f"{collections_url}/{self.coll}"
        response = self._session.get(collection_url, timeout=self.request_timeout)
        response.raise_for_status()
        data = response.json()

        supported_crs = []
        for crs in data.get("crs", []):
            try:
                supported_crs.append(to_crs(crs))
            except (TypeError, ValueError):
                pass
        if self.aligner.crs not in supported_crs:
            raise ValueError(f"Unsupported CRS. Supported: {supported_crs}")

        ogcfeature_url = f"{collection_url}/items?"
        params = {"limit": self.limit, "crs": from_crs(self.aligner.crs), "f": "json"}

        collection = get_collection_by_partition(
            url=ogcfeature_url,
            params=params,
            geometry=search_area,
            partition=self.part,
            crs=self.aligner.crs,
            request_timeout=self.request_timeout,
            session=self._session,
        )
        self.data_dict_source[VERSION_DATE] = datetime.now().strftime(DATE_FORMAT)
        self.aligner.logger.feedback_info(f"Downloaded from OGC API: {collection_url}")
        return collection


class WFSReferenceLoader(ExtentReferenceLoader):
    """
    Loader for OGC Web Feature Service (WFS) version 2.0.0.

    Supports GetCapabilities parsing and GetFeature requests with spatial
    filtering using the Aligner's extent.
    """

    def __init__(
        self,
        url: str,
        id_property: str,
        typename: str,
        aligner: Any,
        partition: int = 1000,
        limit: int = DOWNLOAD_LIMIT,
        output_format: Optional[str] = "application/json",
        max_pages: int | float = math.inf,
        max_workers: Optional[int] = None,
        request_timeout: int = DEFAULT_REQUEST_TIMEOUT,
        is_reference: bool = True,
    ):
        """
        Parameters
        ----------
        url : str
            Base URL of the WFS service.
        id_property : str
            Property to use as unique identifier.
        typename : str
            The layer/feature type name (e.g., 'ns:layer_name').
        aligner : Aligner
            The Aligner instance for spatial context.
        partition : int, optional
            Grid cell size (m) used to split the area into separate requests.
            Defaults to 1000; values < 1 disable the splitting.
        limit : int, optional
            Maximum total features to download. Defaults to DOWNLOAD_LIMIT.
        output_format : str, optional
            Requested WFS output format. Defaults to `application/json`.
            If not supported by the service, the lower-level fetch utility retries
            without this parameter and parses XML/GML responses.
        max_pages : int or float, optional
            Maximum number of paginated pages to request per partition.
            Defaults to `math.inf` (retrieve all available pages).
        max_workers : int, optional
            Maximum number of worker threads for partition requests.
            Defaults to None.
        request_timeout : int, optional
            Request timeout in seconds for HTTP calls. Defaults to 60.
        is_reference : bool, optional
            Whether this is a reference layer: True.
        """
        super().__init__(
            aligner,
            partition=partition,
            request_timeout=request_timeout,
            id_property=id_property,
            is_reference=is_reference,
        )
        self.url = url
        self.typename = typename
        self.data_dict_source["source"] = url
        self.data_dict_source["source_url"] = url
        self.limit = limit
        self.output_format = output_format
        self.max_pages = max_pages
        self.max_workers = max_workers

    def _download(self, search_area: BaseGeometry) -> FeatureCollection:
        """
        Downloads features via GetFeature based on capabilities and extent.

        Raises
        ------
        ValueError
            If the typename is not found, or the service does not support
            the Aligner's CRS.
        """
        self.data_dict_source[VERSION_DATE] = datetime.now().strftime(DATE_FORMAT)
        params = {"service": "WFS", "version": "2.0.0", "request": "GetCapabilities"}
        response = self._session.get(
            self.url, params=params, timeout=self.request_timeout
        )
        response.raise_for_status()
        root = ET.fromstring(response.content)

        typename_exists = False
        supported_crs = []
        for feature_type in root.findall(".//{*}FeatureType"):
            name_node = feature_type.find("{*}Name")
            if name_node is not None and name_node.text == self.typename:
                typename_exists = True
                default_crs = feature_type.find("{*}DefaultCRS")
                if default_crs is not None:
                    try:
                        supported_crs.append(to_crs(default_crs.text))
                    except (TypeError, ValueError):
                        pass
                for ocrs in feature_type.findall("{*}OtherCRS"):
                    try:
                        supported_crs.append(to_crs(ocrs.text))
                    except (TypeError, ValueError):
                        pass
                break

        if not typename_exists:
            raise ValueError(f"Typename {self.typename} not found in {self.url}")

        if self.aligner.crs not in supported_crs:
            raise ValueError(f"Unsupported CRS. Supported: {supported_crs}")

        params = {
            "SERVICE": "WFS",
            "REQUEST": "GetFeature",
            "VERSION": "2.0.0",
            "TYPENAMES": self.typename,
            "SRSNAME": from_crs(self.aligner.crs, format="epsg"),
            "limit": self.limit,
        }
        if self.output_format:
            params["outputFormat"] = self.output_format

        collection = get_collection_by_partition(
            url=self.url,
            params=params,
            geometry=search_area,
            partition=self.part,
            crs=self.aligner.crs,
            max_workers=self.max_workers,
            max_pages=self.max_pages,
            request_timeout=self.request_timeout,
            session=self._session,
        )

        self.aligner.logger.feedback_info(f"Downloaded from OGC WFS: {self.url}")
        return collection
