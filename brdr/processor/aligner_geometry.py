"""Default processor: picks a processor per geometry type."""

import time

from shapely import GeometryCollection
from shapely import MultiPolygon
from shapely import Polygon
from shapely.geometry.base import BaseGeometry

from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import ProcessRemark
from brdr.errors import BrdrConfigError
from brdr.errors import BrdrReferenceTypeError
from brdr.enums import ProcessorID
from brdr.processor.base import BaseProcessor
from brdr.processor.dieussaert import DieussaertGeometryProcessor
from brdr.processor.network import NetworkGeometryProcessor
from brdr.typings import ProcessResult
from brdr.utils.common import union_process_result


class AlignerGeometryProcessor(BaseProcessor):
    """
    Processor responsible for aligning thematic geometries to reference data.

    This class identifies the geometry type and delegates the alignment logic
    to specialized processors (Dieussaert or Network-based) while handling
    validation and edge cases like area limits and zero-distance processing.

    Attributes
    ----------
    processor_id : ProcessorID
        Unique identifier for the aligner processor.
    """

    processor_id = ProcessorID.ALIGNER

    def uses_reference_elements(self, geometry: BaseGeometry) -> bool:
        # Polygons go to the Dieussaert processor, which does not use them.
        return not isinstance(geometry, (Polygon, MultiPolygon))

    def preselect_reference_union(
        self, reference_data, geometry, max_relevant_distance, correction_distance
    ):
        # Polygons: as the Dieussaert processor; others: Network (polygonal).
        if isinstance(geometry, (Polygon, MultiPolygon)):
            return self._delegate(
                DieussaertGeometryProcessor
            ).preselect_reference_union(
                reference_data, geometry, max_relevant_distance, correction_distance
            )
        return self.local_polygonal_reference_union(
            reference_data,
            geometry,
            max_relevant_distance,
            correction_distance,
            self.config.buffer_multiplication_factor,
        )

    def plan_distance_groups(self, *, input_geometry, **kwargs):
        # Polygons are processed by the Dieussaert processor (distance 0, the
        # unchanged input, is never grouped).
        if isinstance(input_geometry, (Polygon, MultiPolygon)):
            return self._delegate(DieussaertGeometryProcessor).plan_distance_groups(
                input_geometry=input_geometry, **kwargs
            )
        return None

    def derive_process_result(self, base_result, *, input_geometry, **kwargs):
        return self._delegate(DieussaertGeometryProcessor).derive_process_result(
            base_result, input_geometry=input_geometry, **kwargs
        )

    def _process_core(
        self,
        *,
        correction_distance,
        reference_data,
        input_geometry: BaseGeometry,
        mitre_limit,
        relevant_distance: float = 1.0,
        **kwargs,
    ) -> ProcessResult:
        """
        Process and align a single geometry based on reference data.

        The method validates the input geometry, checks against area constraints,
        and selects the appropriate sub-processor (Dieussaert for polygons or
        Network for linear/complex structures).

        Parameters
        ----------
        correction_distance : float
            The maximum distance a vertex can be moved during alignment.
        reference_data : GeoDataFrame or list[BaseGeometry]
            The target geometries to which the input_geometry should align.
        input_geometry : BaseGeometry
            The geometry to be processed. Supports Polygon, MultiPolygon,
            and linear geometries.
        mitre_limit : float
            The limit used for miter joins to prevent sharp spikes in corners.
        relevant_distance : float, default 1.0
            The search radius used to find nearby reference geometries.
            If set to 0, no processing is performed.
        **kwargs : dict
            Additional keyword arguments passed to sub-processors.

        Returns
        -------
        ProcessResult
            An object containing the aligned geometry and processing metadata
            (e.g., remarks or error logs).

        Raises
        ------
        ValueError
            If the input_geometry is a GeometryCollection.
            If the input_geometry exceeds the configured area_limit.
        BrdrConfigError
            If the Dieussaert processor raises it for a reason other than a
            non-polygon reference (which falls back to Network).

        Notes
        -----
        The logic follows this decision flow:

        ```{mermaid}
        graph TD
              A[Start Process] --> B{GeometryCollection?}
              B -- Yes --> C[Raise ValueError]
              B -- No --> D{Polygon/MultiPolygon?}
              D -- No --> E[Network Processor]
              D -- Yes --> F{Area > Limit?}
              F -- Yes --> G[Raise ValueError]
              F -- No --> H{RD == 0?}
              H -- Yes --> I[Return Original]
              H -- No --> J[Dieussaert Processor]
              J -- Success --> K[Return Result]
              J -- BrdrConfigError --> L[Raise]
              J -- Fail --> E
              E --> K
        ```
        """
        perf_collector = kwargs.get("perf_collector")
        fallback_remark = None
        t_total = time.perf_counter()
        if isinstance(input_geometry, GeometryCollection):
            raise ValueError(
                "GeometryCollection as input is not supported. Please use the individual geometries from the GeometryCollection as input."
            )
        elif isinstance(input_geometry, (Polygon, MultiPolygon)):
            # Processing thematic polygons
            self.check_area_limit(input_geometry)
            self.logger.feedback_debug("process geometry")

            # For calculations with RD=0 the original input is returned
            if relevant_distance == 0:
                remark = ProcessRemark.RESULT_UNCHANGED
                self.logger.feedback_debug(remark)
                remarks = [remark]
                process_result = ProcessResult()
                process_result["result"] = input_geometry
                process_result["properties"] = {REMARK_FIELD_NAME: remarks}
                return union_process_result(process_result)

            try:
                processor = self._delegate(DieussaertGeometryProcessor)
                t_dieussaert = time.perf_counter()
                result = processor.process(
                    input_geometry=input_geometry,
                    reference_data=reference_data,
                    relevant_distance=relevant_distance,
                    mitre_limit=mitre_limit,
                    correction_distance=correction_distance,
                    **kwargs,
                )
                if perf_collector is not None:
                    perf_collector.add(
                        "processor.dispatch.dieussaert",
                        time.perf_counter() - t_dieussaert,
                    )
                    perf_collector.add(
                        "processor.dispatch.total", time.perf_counter() - t_total
                    )
                return result
            except BrdrReferenceTypeError as e:
                # Designed fallback: Dieussaert only handles polygon references.
                self.logger.feedback_debug(
                    f"Dieussaert cannot use the references: {str(e)}. Trying Network-based processing."
                )
            except BrdrConfigError:
                # A configuration problem affects every feature: do not hide it
                # behind a Network result.
                raise
            except ValueError as e:
                self.logger.feedback_debug(
                    f"Dieussaert processing failed with error: {str(e)}. Trying Network-based processing."
                )
                fallback_remark = ProcessRemark.DIEUSSAERT_FALLBACK_NETWORK
        processor = self._delegate(NetworkGeometryProcessor)
        t_network = time.perf_counter()
        result = processor.process(
            input_geometry=input_geometry,
            reference_data=reference_data,
            relevant_distance=relevant_distance,
            mitre_limit=mitre_limit,
            correction_distance=correction_distance,
            **kwargs,
        )
        if fallback_remark is not None:
            remarks = result["properties"].setdefault(REMARK_FIELD_NAME, [])
            if fallback_remark not in remarks:
                remarks.append(fallback_remark)
        if perf_collector is not None:
            perf_collector.add(
                "processor.dispatch.network",
                time.perf_counter() - t_network,
            )
            perf_collector.add(
                "processor.dispatch.total", time.perf_counter() - t_total
            )
        return result
