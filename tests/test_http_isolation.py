"""The autouse HTTP mock is isolated per test (#424)."""

import pytest
import requests


def test_registry_is_empty_at_start_of_test(requests_mock):
    # Registrations of other tests (catch-all regexes) must not leak in.
    assert requests_mock.registered() == []
    assert len(requests_mock.calls) == 0


def test_unmocked_http_call_fails_in_this_test():
    with pytest.raises(requests.exceptions.ConnectionError):
        requests.get("https://geo.api.vlaanderen.be/GRB/ogc/features/collections")


def test_mock_data_is_not_shared_between_tests(callback_grb_response):
    from tests.testdata.responses import grb_responses

    callback_grb_response["features"].pop()
    callback_grb_response["numberReturned"] = -1
    assert len(callback_grb_response["features"]) == (
        len(grb_responses.grb_response["features"]) - 1
    )
    assert grb_responses.grb_response["numberReturned"] != -1
