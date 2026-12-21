from unittest.mock import Mock

from brdr.aligner import Aligner


def test_feedback():
    feedback_mock = Mock()
    Aligner(crs="EPSG:31370", feedback=feedback_mock)
    # brdrQ relies on this message: it shows the QGIS user that the Aligner is
    # ready (feedback.pushInfo on init). Pinned on purpose, not an incidental log.
    feedback_mock.pushInfo.assert_called_with("Aligner initialized")
