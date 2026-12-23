import json
from datetime import datetime
from typing import Dict, Optional, Any

import numpy as np

from brdr.be.grb.constants import GRB_DEFAULT_CRS
from brdr.aligner import Aligner
from brdr.result import RESULT_GEOMETRY_NAMES
from brdr.be.grb.enums import GRBType
from brdr.be.grb.loader import GRBActualLoader
from brdr.be.grb.utils import get_affected_ids_by_grb_change
from brdr.configs import AlignerConfig
from brdr.constants import (
    LAST_VERSION_DATE,
    DATE_FORMAT,
    METADATA_FIELD_NAME,
    EVALUATION_FIELD_NAME,
    ID_THEME_FIELD_NAME,
    PREDICTION_SCORE,
)
from brdr.enums import FullReferenceStrategy, AlignerResultType, Evaluation
from brdr.loader import GeoJsonLoader
from brdr.logger import Logger
from brdr.processor import BaseProcessor


def _last_version_date(properties, base_metadata_field):
    """The `LAST_VERSION_DATE` of the brdr observation (dict or JSON string,
    the content of `brdr_observations`) in `properties[base_metadata_field]`, or
    None if it is missing or invalid. `brdr_metadata` (actuation/observations)
    never holds this date."""
    if base_metadata_field is None:
        return None
    try:
        base_metadata = properties[base_metadata_field]
        if isinstance(base_metadata, str):
            base_metadata = json.loads(base_metadata)
        str_lvd = base_metadata.get(LAST_VERSION_DATE)
        if not str_lvd:
            return None
        return datetime.strptime(str_lvd, DATE_FORMAT).date()
    except (KeyError, TypeError, AttributeError, ValueError):
        return None


def update_featurecollection_to_actual_grb(
    featurecollection: Dict[str, Any],
    id_theme_fieldname: Optional[str] = None,
    base_metadata_field: str = METADATA_FIELD_NAME,
    grb_type: GRBType = GRBType.ADP,
    max_distance_for_actualisation: float = 2.0,
    max_predictions: int = -1,
    full_reference_strategy: FullReferenceStrategy = FullReferenceStrategy.NO_FULL_REFERENCE,
    multi_to_best_prediction: bool = True,
    feedback: Any = None,
    crs: str = GRB_DEFAULT_CRS,
    attributes: bool = True,
    max_workers: Optional[int] = None,
    processor: Optional[BaseProcessor] = None,
) -> Dict[str, Any]:
    """
    Update a thematic feature collection to the most recent version of the GRB.

    This function automates the alignment process by first identifying which
    features are 'affected' by changes in the GRB reference layer within a
    specific timeframe. It then calculates and evaluates new alignment
    predictions for those affected features.

    Parameters
    ----------
    featurecollection : Dict[str, Any]
        The thematic data as a GeoJSON-like dictionary.
    id_theme_fieldname : str, optional
        The property field name containing the unique ID for each feature.
    base_metadata_field : str, default METADATA_FIELD_NAME
        Name of the attribute field that stores the existing alignment
        observation (dict or JSON string). Its default is `brdr_metadata`, which
        is read for the evaluation but never contains `last_version_date`; that
        date is only in the brdr observation (the `brdr_observations` field).
        Only the features affected by GRB changes since the earliest
        `last_version_date` are re-evaluated; if a feature has no date (for
        example when the field holds `brdr_metadata`), all features are, and a
        warning says so. Metadata written by brdr 0.15.3 or older is not
        supported in this flow.
    grb_type : GRBType, default GRBType.ADP
        The type of GRB reference data to align against.
    max_distance_for_actualisation : float, default 2.0
        Maximum distance (in meters) to search for potential alignments.
        The function checks intervals of 0.1m up to this value.
    max_predictions : int, default -1
        Maximum number of alignment predictions to return. -1 returns all.
    full_reference_strategy : FullReferenceStrategy, default NO_FULL_REFERENCE
        Determines the prediction score when evaluating predictions, so predictions that are based on full-reference-geometries can be preferred.
    multi_to_best_prediction : bool, default True. Only useful when max_predictions=1
        If True, the prediction with the best prediction score is returned when multiple predictions are found
        If False, the original geometry is returned when multiple predictions are found
    feedback : Any, optional
        Feedback object (e.g., QgsFeedback) for progress reporting and logging (in QGIS).
    crs : str, default GRB_DEFAULT_CRS (EPSG:3812, Belgian Lambert 2008)
        The CRS of the featurecollection. No reprojection is done.
    attributes : bool, default True
        Whether to include the original thematic attributes in the result.
    max_workers : int, optional
        The number of parallel threads to use for processing.
    processor : BaseProcessor, optional
        The processor used for the alignment, with its `ProcessorConfig`
        (e.g. `od_strategy`, `snap_strategy`, `threshold_overlap_percentage`).
        If None, the Aligner's default processor (`AlignerGeometryProcessor`
        with the default config) is used.

    Returns
    -------
    Dict[str, Any]
        A GeoJSON-like dictionary containing the evaluated predictions and
        updated alignment observations. Every input feature is included:
        features not affected by a GRB change are labelled
        `Evaluation.NOT_EVALUATED`, affected features without a change
        `Evaluation.NO_CHANGE`. An affected feature whose processing failed
        (no process result) keeps its original geometry and is labelled
        `Evaluation.TO_CHECK_NO_PREDICTION`. An evaluated feature can have
        several rows (one per prediction) with different labels. Use
        `summarize_grb_actualisation` to get counts of the result.

    Notes
    -----
    The function follows a specific lifecycle to optimize performance:

    1. **Initialization**: Loads thematic data and the actual GRB reference data.
    2. **Temporal Analysis**: Extracts the `last_version_date` from the features'
       observations to determine the relevant GRB change-window.
    3. **Spatial Filtering**: Uses `get_affected_by_grb_change` to isolate only
       those geometries where the underlying GRB has actually changed.
    4. **Alignment**: Executes the `Aligner.evaluate` logic only on 'affected'
       features.



    Raises
    ------
    ValueError
        If the CRS is unsupported or if the input feature collection is malformed.
    """
    last_version_date = None
    logger = Logger(feedback)

    # Initiate a Aligner to reference thematic features to the actual borders
    aligner_config = AlignerConfig()
    aligner_config.max_workers = max_workers
    aligner_config.log_metadata = True
    aligner_config.add_observations = True
    aligner = Aligner(
        crs=crs, feedback=feedback, config=aligner_config, processor=processor
    )
    aligner.load_thematic_data(
        GeoJsonLoader(data=featurecollection, id_property=id_theme_fieldname)
    )
    aligner.load_reference_data(
        GRBActualLoader(grb_type=grb_type, partition=1000, aligner=aligner)
    )
    rd_step = 10
    relevant_distances = [
        round(k, 1)
        for k in np.arange(
            0, max_distance_for_actualisation * 100 + rd_step, rd_step, dtype=int
        )
        / 100
    ]

    # The GRB changes since the earliest last_version_date of the features
    # are checked. A feature without a usable date can't be checked, so then
    # every feature counts as affected (independent of the feature order).
    missing_date = []
    for id_theme, feature in aligner.thematic_data.features.items():
        lvd = _last_version_date(feature.properties, base_metadata_field)
        if lvd is None:
            logger.feedback_debug(
                f"No {LAST_VERSION_DATE} in {base_metadata_field} for id {id_theme}"
            )
            missing_date.append(id_theme)
        elif last_version_date is None or lvd < last_version_date:
            last_version_date = lvd
    if missing_date:
        last_version_date = None
        logger.feedback_warning(
            f"No {LAST_VERSION_DATE} in field '{base_metadata_field}' for "
            f"{len(missing_date)} of {len(aligner.thematic_data.features)} features: "
            "all features are checked against the current GRB. brdr_metadata does "
            "not contain this date; use the field with the brdr observation "
            "(brdr_observations) to narrow the check."
        )

    if last_version_date is not None:
        datetime_start = last_version_date
        datetime_end = datetime.now().date()
        thematic_geometries = {
            key: feat.geometry for key, feat in aligner.thematic_data.features.items()
        }

        affected = get_affected_ids_by_grb_change(
            thematic_geometries=thematic_geometries,
            grb_type=grb_type,
            date_start=datetime_start,
            date_end=datetime_end,
            one_by_one=False,
            geometry_thematic_union=aligner.thematic_data.union,
            border_distance=max_distance_for_actualisation,
            crs=aligner.crs,
        )
        logger.feedback_info(
            "Number of possible affected thematic geometries during timespan: "
            + str(len(affected))
        )
        if len(affected) == 0:
            logger.feedback_info(
                "No change detected in referencelayer during timespan. Script is finished"
            )
    else:
        affected = list(aligner.thematic_data.features.keys())

    aligner_result = aligner.process(
        thematic_ids=affected, relevant_distances=[max_distance_for_actualisation]
    )
    process_results = aligner_result.get_results(aligner=aligner)
    affected_and_changeable = []
    affected_and_not_changed = []
    for k, v in process_results.items():
        result = v[max_distance_for_actualisation]
        # A failed result (None) goes to the evaluation, which marks it to check.
        if result is None or not result["result_diff"].is_empty:
            affected_and_changeable.append(k)
        else:
            affected_and_not_changed.append(k)

    # EXECUTE evaluation. It returns a row for every thematic feature: one
    # without a process result keeps its original geometry and is labelled
    # TO_CHECK_NO_PREDICTION (see Evaluator.update_evaluation_with_original).
    aligner_result = aligner.evaluate(
        relevant_distances=relevant_distances,
        thematic_ids=affected_and_changeable,
        metadata_field=base_metadata_field,
        full_reference_strategy=full_reference_strategy,
        max_predictions=max_predictions,
        multi_to_best_prediction=multi_to_best_prediction,
    )
    for k, v in aligner_result.results.items():
        if k in affected_and_not_changed:
            for dist in v.keys():
                v[dist]["properties"][EVALUATION_FIELD_NAME] = Evaluation.NO_CHANGE

    return {
        name: aligner_result.to_geojson(
            aligner,
            result_type=AlignerResultType.EVALUATED_PREDICTIONS,
            geometry=name,
            include_metadata=True,
            add_original_attributes=attributes,
        )
        for name in RESULT_GEOMETRY_NAMES
    }


def _evaluation_label(value: Any) -> str:
    return value.value if hasattr(value, "value") else str(value)


def _prediction_score(properties: Dict[str, Any]) -> float:
    """The prediction score of a result row; -inf if missing or invalid."""
    try:
        return float(properties.get(PREDICTION_SCORE))
    except (TypeError, ValueError):
        return float("-inf")


def summarize_grb_actualisation(
    featurecollections: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Summarize the result of `update_featurecollection_to_actual_grb`.

    Every input feature is present in that result: features not affected by
    a GRB change are labelled `Evaluation.NOT_EVALUATED`, affected features
    whose alignment does not change are labelled `Evaluation.NO_CHANGE`, and
    the other affected features carry the label of their evaluation; an
    affected feature whose processing failed keeps its original geometry and
    is labelled `Evaluation.TO_CHECK_NO_PREDICTION`. A feature can have
    several rows (one per prediction), so the per-input counts use the
    thematic id (`ID_THEME_FIELD_NAME`) of each row.

    The rows of one feature can have different labels: each prediction is
    labelled on its own, e.g. `to_check_prediction_multi` for one candidate
    and `to_check_prediction_multi_full` for a candidate made of full
    reference features. A feature is then counted once, under the label of
    its best row: the row with the highest prediction score
    (`brdr_prediction_score`), the first of those rows on a tie. Rows
    without a label are ignored for the per-input label.

    Parameters
    ----------
    featurecollections : Dict[str, Any]
        The dict returned by `update_featurecollection_to_actual_grb` (a
        GeoJSON FeatureCollection per result geometry; only `result` is
        used).

    Returns
    -------
    Dict[str, Any]
        A JSON-friendly dict with:

        - `feature_count`: number of features (rows) in the result.
        - `evaluations`: count of result rows per `Evaluation` label.
        - `input_count`: number of distinct input features in the result.
        - `not_affected`: input features without a GRB change in their area.
        - `affected_unchanged`: affected input features whose alignment does
          not change (`no_change`).
        - `affected_evaluated`: affected input features that were evaluated
          (all other labels).
        - `input_evaluations`: count of input features per `Evaluation`
          label (the label of a feature's best row, see above).

    Examples
    --------
    >>> fcs = update_featurecollection_to_actual_grb(fc, id_theme_fieldname="id")
    >>> stats = summarize_grb_actualisation(fcs)
    >>> stats["input_count"], stats["not_affected"]
    """
    features = (featurecollections.get("result") or {}).get("features") or []
    evaluations: Dict[str, int] = {}
    # Per input feature: (prediction score, label) of its best labelled row.
    input_labels: Dict[Any, Optional[tuple]] = {}
    for index, feature in enumerate(features):
        properties = feature.get("properties") or {}
        value = properties.get(EVALUATION_FIELD_NAME)
        label = None if value is None else _evaluation_label(value)
        if label is not None:
            evaluations[label] = evaluations.get(label, 0) + 1
        theme_id = properties.get(ID_THEME_FIELD_NAME, ("row", index))
        best = input_labels.get(theme_id)
        if label is None:
            input_labels.setdefault(theme_id, None)
            continue
        score = _prediction_score(properties)
        # Strictly higher: on a tie the first row wins.
        if best is None or score > best[0]:
            input_labels[theme_id] = (score, label)

    input_evaluations: Dict[str, int] = {}
    for best in input_labels.values():
        if best is not None:
            label = best[1]
            input_evaluations[label] = input_evaluations.get(label, 0) + 1
    not_affected = input_evaluations.get(Evaluation.NOT_EVALUATED.value, 0)
    affected_unchanged = input_evaluations.get(Evaluation.NO_CHANGE.value, 0)
    return {
        "feature_count": len(features),
        "evaluations": evaluations,
        "input_count": len(input_labels),
        "not_affected": not_affected,
        "affected_unchanged": affected_unchanged,
        "affected_evaluated": len(input_labels) - not_affected - affected_unchanged,
        "input_evaluations": input_evaluations,
    }
