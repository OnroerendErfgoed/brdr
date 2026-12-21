"""The result of an alignment run: `AlignerResult` and its export helpers."""

import os
from collections import defaultdict
from typing import Any
from typing import Dict
from typing import Optional
from typing import TYPE_CHECKING

import geopandas as gpd
from shapely.geometry.base import BaseGeometry

from brdr.logger import get_logger
from brdr.constants import AREA_CHANGE
from brdr.constants import AREA_PERCENTAGE_CHANGE
from brdr.constants import EVALUATION_FIELD_NAME
from brdr.constants import ID_THEME_FIELD_NAME
from brdr.constants import LENGTH_CHANGE
from brdr.constants import LENGTH_PERCENTAGE_CHANGE
from brdr.constants import METADATA_FIELD_NAME
from brdr.constants import NR_CALCULATION_FIELD_NAME
from brdr.constants import PREDICTION_SCORE
from brdr.constants import RELEVANT_DISTANCE_FIELD_NAME
from brdr.constants import REMARK_FIELD_NAME
from brdr.constants import SYMMETRICAL_AREA_CHANGE
from brdr.constants import SYMMETRICAL_AREA_PERCENTAGE_CHANGE
from brdr.enums import AlignerResultType
from brdr.enums import DiffMetric
from brdr.enums import ProcessRemark
from brdr.typings import InputId
from brdr.typings import ProcessResult
from brdr.utils.common import _require_pyarrow
from brdr.utils.common import _warn_deprecated
from brdr.utils.features import _process_result_geometries
from brdr.utils.features import get_geodataframe_from_process_results
from brdr.utils.features import get_geojsons_from_process_results
from brdr.utils.features import write_featurecollection_to_geojson
from brdr.geometry_utils import _warns_zm_dropped
from brdr.utils.metrics import get_geometry_difference_metrics_from_processresult
from brdr.utils.serialization import dump_json

log = get_logger(__name__)

if TYPE_CHECKING:
    from brdr.aligner import Aligner


def _geometry_columns_as_geoseries(gdf: "gpd.GeoDataFrame") -> "gpd.GeoDataFrame":
    """Turn extra shapely-object columns (result_diff, ...) into GeoSeries.

    Formats like GeoParquet can store several geometry columns, but only when
    they have a geometry dtype; plain object columns make pyarrow fail.
    """
    active = getattr(getattr(gdf, "geometry", None), "name", None)
    converted = None
    for column in gdf.columns:
        if column == active or gdf[column].dtype != object:
            continue
        values = gdf[column].dropna()
        if len(values) and all(isinstance(v, BaseGeometry) for v in values):
            if converted is None:
                converted = gdf.copy()
            converted[column] = gpd.GeoSeries(gdf[column], crs=gdf.crs)
    return gdf if converted is None else converted


# Result geometries of a ProcessResult, selectable with ``to_geojson(geometry=...)``.
RESULT_GEOMETRY_NAMES = (
    "result",
    "result_diff",
    "result_diff_plus",
    "result_diff_min",
    "result_relevant_intersection",
    "result_relevant_diff",
)


def _result_geometries(result, *args, include_geometry=True, **kwargs):
    """The geometries an AlignerResult export writes (of all results)."""
    if not include_geometry:
        return []
    return _process_result_geometries(result.results)


class AlignerResult:
    """
    Stores and processes the results from the alignment operation.

    This class manages the lifecycle of alignment results, including enrichment with
    geometric metrics (like area or length change), filtering by result type,
    and exporting to GeoJSON format.

    Attributes
    ----------
    results : Dict[InputId, Dict[float, Optional[ProcessResult]]]
        A nested dictionary where the outer key is the theme ID and the inner key
        is the relevant distance used during processing.
    metadata : Optional[Any]
        Optional metadata about the overall alignment operation.

    Notes
    -----
    The class acts as a post-processor. It takes the raw output from the geometric
    engines and calculates semantic differences before exporting.

    ```{mermaid}
    graph TD
        Raw[Raw Process Results] --> AR[AlignerResult]
        AR --> |get_results| Enriched[Enriched with Area/Length Metrics]
        Enriched --> |to_gdf / to_geojson| Export[GeoDataFrame / GeoJSON FeatureCollection]
        Export --> |to_geojson_file / to_gpkg / to_parquet| Disk[Files]
    ```

    Examples
    --------
    >>> result = aligner.process(relevant_distances=[1.0])
    >>> gdf = result.to_gdf(aligner)
    >>> result.to_geojson_file(aligner, "output/result.geojson")
    """

    metadata: Optional[Any] = None

    def __init__(
        self,
        process_results: Dict[InputId, Dict[float, Optional[ProcessResult]]],
    ):
        """
        Initializes an AlignerResult instance.

        Parameters
        ----------
        process_results : Dict[InputId, Dict[float, Optional[ProcessResult]]]
            A nested dictionary containing raw results.
            Structure: `{theme_id: {distance: result_object}}`.
        """
        self.results = process_results
        self._geojson_cache: Dict[tuple, Dict[str, Any]] = {}
        self._geodataframe_cache: Dict[tuple, Any] = {}

    def get_results(
        self,
        aligner: "Aligner",
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
    ) -> Dict[InputId, Dict[float, Optional[ProcessResult]]]:
        """
        Retrieves results enriched with geometric metrics and filtered by type.

        This method mutates the stored `ProcessResult` objects by adding calculated
        difference metrics (e.g., symmetrical area change) to their properties.

        Parameters
        ----------
        aligner : Aligner
            The 'Aligner' object used to access thematic data and comparison logic.
        result_type : AlignerResultType
            Filters the results based on status. Defaults to PROCESSRESULTS.

        Returns
        -------
        Dict[InputId, Dict[float, Optional[ProcessResult]]]
            A dictionary of filtered and enriched results.

        Raises
        ------
        ValueError
            If an unsupported `result_type` is provided.
        """
        for theme_id, results_dict in self.results.items():
            original_feature = aligner.thematic_data.features.get(theme_id)
            if original_feature is None:
                continue

            original_geometry = original_feature.geometry
            nr_calculations = len(results_dict)

            try:
                original_geometry_length = len(original_geometry.geoms)
            except (AttributeError, TypeError):
                original_geometry_length = 1

            for relevant_distance, process_result in results_dict.items():
                if process_result is None:
                    continue

                properties = process_result["properties"]
                properties[ID_THEME_FIELD_NAME] = theme_id
                properties[NR_CALCULATION_FIELD_NAME] = nr_calculations
                properties[RELEVANT_DISTANCE_FIELD_NAME] = relevant_distance

                # Add Geometric Difference Metrics
                metrics_to_calc = [
                    (SYMMETRICAL_AREA_CHANGE, DiffMetric.SYMMETRICAL_AREA_CHANGE),
                    (
                        SYMMETRICAL_AREA_PERCENTAGE_CHANGE,
                        DiffMetric.SYMMETRICAL_AREA_PERCENTAGE_CHANGE,
                    ),
                    (AREA_CHANGE, DiffMetric.AREA_CHANGE),
                    (AREA_PERCENTAGE_CHANGE, DiffMetric.AREA_PERCENTAGE_CHANGE),
                    (LENGTH_CHANGE, DiffMetric.LENGTH_CHANGE),
                    (LENGTH_PERCENTAGE_CHANGE, DiffMetric.LENGTH_PERCENTAGE_CHANGE),
                ]
                has_all_metrics = all(
                    metric_key in properties for metric_key, _ in metrics_to_calc
                )
                if has_all_metrics:
                    continue

                for prop_key, metric_enum in metrics_to_calc:
                    if prop_key not in properties:
                        properties[prop_key] = (
                            get_geometry_difference_metrics_from_processresult(
                                process_result, original_geometry, None, metric_enum
                            )
                        )

                # Check for Geometry Count Change
                resulting_geom = process_result["result"]
                try:
                    resulting_geometry_length = len(resulting_geom.geoms)
                except (AttributeError, TypeError):
                    resulting_geometry_length = 1

                if original_geometry_length != resulting_geometry_length:
                    remark = ProcessRemark.CHANGED_AMOUNT_GEOMETRIES
                    remarks = properties.get(REMARK_FIELD_NAME, [])
                    if remark not in remarks:
                        remarks.append(remark)
                    properties[REMARK_FIELD_NAME] = remarks

        if result_type == AlignerResultType.PROCESSRESULTS:
            return self.results
        elif result_type == AlignerResultType.PREDICTIONS:
            return {
                tid: {
                    rd: res
                    for rd, res in rd_dict.items()
                    if res and PREDICTION_SCORE in res["properties"]
                }
                for tid, rd_dict in self.results.items()
            }
        elif result_type == AlignerResultType.EVALUATED_PREDICTIONS:
            return {
                tid: {
                    rd: res
                    for rd, res in rd_dict.items()
                    if res
                    and EVALUATION_FIELD_NAME
                    in res[
                        "properties"
                    ]  # and res["properties"][EVALUATION_FIELD_NAME]!=Evaluation.NOT_EVALUATED
                }
                for tid, rd_dict in self.results.items()
            }
        else:
            raise ValueError(f"Unknown result type: {result_type}")

    @_warns_zm_dropped("GeoJSON export", _result_geometries)
    def get_results_as_geojson(
        self,
        aligner: "Aligner",
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
        add_metadata: bool = False,
        add_original_attributes: bool = False,
    ) -> Dict[str, Any]:
        """
        Deprecated: use ``to_geojson(aligner, geometry=...)``.

        Returns a dict with one GeoJSON FeatureCollection per result geometry
        (``result``, ``result_diff``, ...). ``to_geojson`` returns one
        FeatureCollection; pick the geometry with its ``geometry`` argument.
        """
        _warn_deprecated(
            "AlignerResult.get_results_as_geojson()",
            "AlignerResult.to_geojson(aligner, geometry=...)",
        )
        return self._geojson_collections(
            aligner=aligner,
            result_type=result_type,
            add_metadata=add_metadata,
            add_original_attributes=add_original_attributes,
        )

    def _geojson_collections(
        self,
        aligner: "Aligner",
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
        add_metadata: bool = False,
        add_original_attributes: bool = False,
    ) -> Dict[str, Any]:
        """
        One GeoJSON FeatureCollection per result geometry, keyed by its name.

        Parameters
        ----------
        aligner : Aligner
            The 'Aligner' object providing CRS and thematic metadata.
        result_type : AlignerResultType
            The type of results to export. Defaults to PROCESSRESULTS.
        add_metadata : bool
            If True, includes the descriptive comparison observation in properties.
        add_original_attributes : bool
            If True, includes original thematic attributes in the output.

        Returns
        -------
        Dict[str, Any]
            A dictionary representing a GeoJSON FeatureCollection.

        Raises
        ------
        ValueError
            If `self.results` is empty or None.
        """
        if not self.results:
            raise ValueError("Empty results: No calculated results to export.")
        cache_key = (
            id(aligner),
            result_type.value,
            bool(add_metadata),
            bool(add_original_attributes),
        )
        cached = self._geojson_cache.get(cache_key)
        if cached is not None:
            return cached

        results = self.get_results(aligner=aligner, result_type=result_type)
        prop_dictionary = defaultdict(dict)

        for theme_id, results_dict in results.items():
            for relevant_distance, process_result in results_dict.items():
                if process_result is None:
                    continue

                prop_dictionary[theme_id][relevant_distance] = {}
                feature = aligner.thematic_data.features.get(theme_id)

                if add_original_attributes and feature and feature.properties:
                    prop_dictionary[theme_id][relevant_distance].update(
                        feature.properties
                    )

                if add_metadata:
                    metadata_result = process_result.get("metadata", None)
                    if metadata_result is None:
                        log.debug("metadata not available")
                        continue
                    prop_dictionary[theme_id][relevant_distance][
                        METADATA_FIELD_NAME
                    ] = metadata_result

        output = get_geojsons_from_process_results(
            results,
            crs=aligner.crs,
            id_field=aligner.thematic_data.id_fieldname,
            series_prop_dict=prop_dictionary,
        )
        self._geojson_cache[cache_key] = output
        return output

    @_warns_zm_dropped("GeoDataFrame export", _result_geometries)
    def get_results_as_geodataframe(
        self,
        aligner: "Aligner",
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
        add_metadata: bool = False,
        add_original_attributes: bool = False,
    ):
        """
        Deprecated: use ``to_gdf(aligner, ...)``.
        """
        _warn_deprecated(
            "AlignerResult.get_results_as_geodataframe()",
            "AlignerResult.to_gdf(aligner, ...)",
        )
        return self._results_geodataframe(
            aligner=aligner,
            result_type=result_type,
            add_metadata=add_metadata,
            add_original_attributes=add_original_attributes,
        )

    def _results_geodataframe(
        self,
        aligner: "Aligner",
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
        add_metadata: bool = False,
        add_original_attributes: bool = False,
    ):
        """
        Converts the results into a flat GeoDataFrame.

        The resulting GeoDataFrame contains one row per
        (theme_id, relevant_distance), geometry columns (result, result_diff, ...),
        and flattened dictionary columns (e.g. properties__*).
        """
        if not self.results:
            raise ValueError("Empty results: No calculated results to export.")
        cache_key = (
            id(aligner),
            result_type.value,
            bool(add_metadata),
            bool(add_original_attributes),
        )
        cached = self._geodataframe_cache.get(cache_key)
        if cached is not None:
            return cached.copy()

        results = self.get_results(aligner=aligner, result_type=result_type)
        prop_dictionary = defaultdict(dict)

        for theme_id, results_dict in results.items():
            for relevant_distance, process_result in results_dict.items():
                if process_result is None:
                    continue

                prop_dictionary[theme_id][relevant_distance] = {}
                feature = aligner.thematic_data.features.get(theme_id)

                if add_original_attributes and feature and feature.properties:
                    prop_dictionary[theme_id][relevant_distance].update(
                        feature.properties
                    )

                if add_metadata:
                    metadata_result = process_result.get("metadata", None)
                    if metadata_result is None:
                        log.debug("metadata not available")
                        continue
                    prop_dictionary[theme_id][relevant_distance][
                        METADATA_FIELD_NAME
                    ] = metadata_result

        output = get_geodataframe_from_process_results(
            results,
            crs=aligner.crs,
            id_field=aligner.thematic_data.id_fieldname,
            series_prop_dict=prop_dictionary,
            preferred_geometry_column="result",
        )
        self._geodataframe_cache[cache_key] = output
        return output.copy()

    @staticmethod
    def _apply_profile_to_result_gdf(
        gdf: "gpd.GeoDataFrame", id_fieldname: str, profile: str
    ) -> "gpd.GeoDataFrame":
        profile = (profile or "full").lower()
        if profile == "full":
            return gdf
        if profile == "minimal":
            keep = [
                c
                for c in [id_fieldname, "relevant_distance", "result", "geometry"]
                if c in gdf.columns
            ]
            return gdf[keep].copy()
        if profile == "analysis":
            # Analysis keeps all computed output columns.
            return gdf
        raise ValueError(
            f"Unknown profile '{profile}'. Expected one of: minimal, full, analysis."
        )

    @_warns_zm_dropped("GeoDataFrame export", _result_geometries)
    def to_gdf(
        self,
        aligner: "Aligner",
        *,
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
        profile: str = "full",
        fields: list[str] | None = None,
        include_geometry: bool = True,
        add_metadata: bool = False,
        add_original_attributes: bool = False,
        include_metadata: bool | None = None,
    ) -> "gpd.GeoDataFrame":
        """
        Export processed results as a GeoDataFrame.

        Parameters
        ----------
        aligner : Aligner
            Aligner instance used to resolve thematic id field and CRS.
        result_type : AlignerResultType, optional
            Result subset to export.
        profile : str, optional
            Output profile: ``minimal``, ``full`` or ``analysis``.
        fields : list[str], optional
            Optional whitelist of columns to keep.
        include_geometry : bool, optional
            Whether to keep the active geometry column.
        add_metadata : bool, optional
            Include BRDR metadata columns when available.
        add_original_attributes : bool, optional
            Include original thematic properties.
        include_metadata : bool, optional
            Same as `add_metadata` (the name used by the other exports); when
            given, it takes precedence.
        """
        if include_metadata is not None:
            add_metadata = include_metadata
        gdf = self._results_geodataframe(
            aligner=aligner,
            result_type=result_type,
            add_metadata=add_metadata,
            add_original_attributes=add_original_attributes,
        )
        gdf = self._apply_profile_to_result_gdf(
            gdf, aligner.thematic_data.id_fieldname, profile
        )
        if fields is not None:
            wanted = set(fields) | {
                aligner.thematic_data.id_fieldname,
                "relevant_distance",
            }
            if include_geometry:
                if gdf.geometry.name in gdf.columns:
                    wanted.add(gdf.geometry.name)
                if "result" in gdf.columns:
                    wanted.add("result")
            keep = [c for c in gdf.columns if c in wanted]
            gdf = gdf[keep].copy()
        elif not include_geometry and gdf.geometry.name in gdf.columns:
            gdf = gdf.drop(columns=[gdf.geometry.name])
        return gdf

    @_warns_zm_dropped("GeoJSON export", _result_geometries)
    def to_geojson(
        self,
        aligner: "Aligner",
        *,
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
        geometry: str = "result",
        profile: str = "full",
        fields: list[str] | None = None,
        include_geometry: bool = True,
        include_metadata: bool = True,
        add_original_attributes: bool = False,
    ) -> dict[str, Any]:
        """
        Export processed results as one GeoJSON FeatureCollection (a dict).

        Parameters
        ----------
        aligner : Aligner
            Aligner instance used to resolve thematic id field and CRS.
        result_type : AlignerResultType, optional
            Result subset to export.
        geometry : str, optional
            Which result geometry becomes the feature geometry: ``result``
            (default), ``result_diff``, ``result_diff_plus``,
            ``result_diff_min``, ``result_relevant_intersection`` or
            ``result_relevant_diff``.
        profile : str, optional
            ``full``/``analysis``: all properties; ``minimal``: only the
            thematic id and ``relevant_distance``.
        fields : list[str], optional
            Whitelist of properties to keep (the thematic id and
            ``relevant_distance`` are always kept).
        include_geometry : bool, optional
            If False, features are written with a ``null`` geometry.
        include_metadata : bool, optional
            Include the BRDR metadata property when available.
        add_original_attributes : bool, optional
            Include the original thematic properties.
        """
        profile = (profile or "full").lower()
        if profile not in {"full", "minimal", "analysis"}:
            raise ValueError(
                f"Unknown profile '{profile}'. Expected one of: minimal, full, analysis."
            )
        collections = self._geojson_collections(
            aligner=aligner,
            result_type=result_type,
            add_metadata=include_metadata,
            add_original_attributes=add_original_attributes,
        )
        if geometry not in collections:
            if not collections or geometry in RESULT_GEOMETRY_NAMES:
                return {"type": "FeatureCollection", "features": []}
            available = ", ".join(RESULT_GEOMETRY_NAMES)
            raise ValueError(
                f"Unknown result geometry '{geometry}'. Available: {available}."
            )
        collection = collections[geometry]

        id_field = aligner.thematic_data.id_fieldname
        if profile == "minimal":
            keep = {id_field, "relevant_distance"}
        elif fields is not None:
            # Also accept the flattened column names used by to_gdf().
            keep = {f.removeprefix("properties__") for f in fields}
            keep |= {id_field, "relevant_distance", RELEVANT_DISTANCE_FIELD_NAME}
        else:
            keep = None
        if keep is None and include_geometry:
            return collection

        features = []
        for feature in collection.get("features", []):
            properties = dict(feature.get("properties") or {})
            if "relevant_distance" not in properties:
                properties["relevant_distance"] = properties.get(
                    RELEVANT_DISTANCE_FIELD_NAME
                )
            if keep is not None:
                properties = {k: v for k, v in properties.items() if k in keep}
            new_feature = {
                "type": "Feature",
                "properties": properties,
                "geometry": feature.get("geometry") if include_geometry else None,
            }
            if "id" in feature:
                new_feature["id"] = feature["id"]
            features.append(new_feature)
        output = {key: value for key, value in collection.items() if key != "features"}
        output["features"] = features
        return output

    @_warns_zm_dropped("GeoJSON file export", _result_geometries)
    def to_geojson_file(
        self,
        aligner: "Aligner",
        path: str,
        *,
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
        geometry: str = "result",
        profile: str = "full",
        fields: list[str] | None = None,
        include_geometry: bool = True,
        include_metadata: bool = True,
        add_original_attributes: bool = False,
    ) -> dict:
        """
        Write processed results to a GeoJSON file (one FeatureCollection).

        See ``to_geojson`` for the parameters; ``geometry`` selects which
        result geometry is written.
        """
        payload = self.to_geojson(
            aligner=aligner,
            result_type=result_type,
            geometry=geometry,
            profile=profile,
            fields=fields,
            include_geometry=include_geometry,
            include_metadata=include_metadata,
            add_original_attributes=add_original_attributes,
        )
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        with open(path, "w", encoding="utf-8") as fp:
            dump_json(payload, fp, ensure_ascii=False)
        return {"path": path, "format": "geojson"}

    @_warns_zm_dropped("GeoParquet export", _result_geometries)
    def to_parquet(
        self,
        aligner: "Aligner",
        path: str,
        *,
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
        profile: str = "full",
        fields: list[str] | None = None,
        include_geometry: bool = True,
        include_metadata: bool = True,
        add_original_attributes: bool = False,
    ) -> dict:
        """
        Write processed results to a (Geo)Parquet file.

        Requires ``pyarrow`` (``pip install brdr[parquet]``).
        """
        _require_pyarrow()
        gdf = self.to_gdf(
            aligner=aligner,
            result_type=result_type,
            profile=profile,
            fields=fields,
            include_geometry=include_geometry,
            add_metadata=include_metadata,
            add_original_attributes=add_original_attributes,
        )
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        _geometry_columns_as_geoseries(gdf).to_parquet(path)
        return {"path": path, "format": "parquet", "feature_count": len(gdf)}

    @_warns_zm_dropped("GeoPackage export", _result_geometries)
    def to_gpkg(
        self,
        aligner: "Aligner",
        path: str,
        *,
        layer: str = "results",
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
        profile: str = "full",
        fields: list[str] | None = None,
        include_geometry: bool = True,
        include_metadata: bool = True,
        add_original_attributes: bool = False,
    ) -> dict:
        """
        Write processed results to a GeoPackage file.
        """
        gdf = self.to_gdf(
            aligner=aligner,
            result_type=result_type,
            profile=profile,
            fields=fields,
            include_geometry=include_geometry,
            add_metadata=include_metadata,
            add_original_attributes=add_original_attributes,
        )
        geometry_col = getattr(getattr(gdf, "geometry", None), "name", None)
        if geometry_col is None or geometry_col not in gdf.columns:
            raise ValueError("GeoPackage export requires geometry.")
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        gdf.to_file(path, layer=layer, driver="GPKG")
        return {
            "path": path,
            "format": "gpkg",
            "feature_count": len(gdf),
            "layer": layer,
        }

    def export(
        self,
        aligner: "Aligner",
        format: str,
        path: str | None = None,
        *,
        layer: str | None = None,
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
        geometry: str = "result",
        profile: str = "full",
        crs: str | int | None = None,
        fields: list[str] | None = None,
        include_geometry: bool = True,
        include_metadata: bool = True,
        add_original_attributes: bool = False,
    ):
        """
        Unified export entry point for processed alignment results.

        Supported formats: ``gdf``, ``geojson``, ``json``, ``parquet``, ``gpkg``.
        ``geometry`` selects the result geometry for ``geojson``/``json``
        (see ``to_geojson``). ``crs`` is only supported for ``gdf``: the
        returned GeoDataFrame is reprojected on explicit request (the
        alignment itself never reprojects).
        """
        fmt = (format or "").lower()
        if crs is not None and fmt != "gdf":
            raise ValueError(
                "export(crs=...) is only supported for format='gdf'; brdr "
                "writes files in the CRS of the Aligner."
            )
        if fmt == "gdf":
            gdf = self.to_gdf(
                aligner=aligner,
                result_type=result_type,
                profile=profile,
                fields=fields,
                include_geometry=include_geometry,
                add_metadata=include_metadata,
                add_original_attributes=add_original_attributes,
            )
            if crs is not None and include_geometry and "geometry" in gdf.columns:
                gdf = gdf.to_crs(crs)
            return gdf
        if fmt in {"geojson", "json"}:
            if path:
                return self.to_geojson_file(
                    aligner=aligner,
                    path=path,
                    result_type=result_type,
                    geometry=geometry,
                    profile=profile,
                    fields=fields,
                    include_geometry=include_geometry,
                    include_metadata=include_metadata,
                    add_original_attributes=add_original_attributes,
                )
            payload = self.to_geojson(
                aligner=aligner,
                result_type=result_type,
                geometry=geometry,
                profile=profile,
                fields=fields,
                include_geometry=include_geometry,
                include_metadata=include_metadata,
                add_original_attributes=add_original_attributes,
            )
            return payload
        if fmt == "parquet":
            if not path:
                raise ValueError("Path is required for parquet export.")
            return self.to_parquet(
                aligner=aligner,
                path=path,
                result_type=result_type,
                profile=profile,
                fields=fields,
                include_geometry=include_geometry,
                include_metadata=include_metadata,
                add_original_attributes=add_original_attributes,
            )
        if fmt == "gpkg":
            if not path:
                raise ValueError("Path is required for gpkg export.")
            return self.to_gpkg(
                aligner=aligner,
                path=path,
                layer=layer or "results",
                result_type=result_type,
                profile=profile,
                fields=fields,
                include_geometry=include_geometry,
                include_metadata=include_metadata,
                add_original_attributes=add_original_attributes,
            )
        raise ValueError(
            f"Unknown export format '{format}'. Supported: gdf, geojson, json, parquet, gpkg."
        )

    @_warns_zm_dropped("GeoJSON file export", _result_geometries)
    def save_results(
        self,
        aligner: "Aligner",
        path: str,
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
        add_metadata: bool = False,
        add_original_attributes: bool = False,
    ) -> None:
        """
        Exports the results as multiple GeoJSON files to a directory.

        Creates separate files for original results, differences, and specific
        area changes (added/removed).

        Parameters
        ----------
        aligner : Aligner
            The 'Aligner' object for spatial context.
        path : str
            Target directory path where files will be created.
        result_type : AlignerResultType
            Type of results to export. Defaults to PROCESSRESULTS.
        add_metadata : bool
            Whether to include alignment observations in the output.
        add_original_attributes : bool
            Whether to include original feature attributes.

        Notes
        -----
        The output files follow the naming convention: `{result_type}_{name}.geojson`.

        Deprecated: use ``to_geojson_file(aligner, path, geometry=...)`` (one
        file per call) or ``to_gpkg``.
        """
        _warn_deprecated(
            "AlignerResult.save_results()",
            "AlignerResult.to_geojson_file(aligner, path, geometry=...) or to_gpkg()",
        )
        fcs = self._geojson_collections(
            aligner=aligner,
            result_type=result_type,
            add_metadata=add_metadata,
            add_original_attributes=add_original_attributes,
        )
        for name, fc in fcs.items():
            file_name = f"{result_type.value}_{name}.geojson"
            write_featurecollection_to_geojson(os.path.join(path, file_name), fc)
