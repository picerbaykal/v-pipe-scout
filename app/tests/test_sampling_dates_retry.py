"""The sampling-dates request is tried up to 3 times (2026-12-03). It is the
first request of every task; on 2 Dec one answer later than 30 s ended a
city's deep scan."""
import asyncio

import pytest

from api.exceptions import APIError
from api.wiseloculus import WiseLoculusLapis


def _client(fails, error):
    c = WiseLoculusLapis("http://test-server.com")
    c._DATES_RETRY_WAITS = (0, 0)
    c.tries = 0

    async def once(location, date_range):
        c.tries += 1
        if c.tries <= fails:
            raise error()
        return ["2026-11-01"]
    c._get_sampling_dates_once = once
    return c


def _timeout():
    return WiseLoculusLapis._handle_connection_error(asyncio.TimeoutError(), "fetching sampling dates")


def test_a_timeout_has_a_text():
    assert "did not answer in time (fetching sampling dates)" in str(_timeout())


@pytest.mark.asyncio
async def test_two_timeouts_then_an_answer():
    c = _client(2, _timeout)
    assert await c._get_sampling_dates("Zürich (ZH)", (None, None)) == ["2026-11-01"]
    assert c.tries == 3


@pytest.mark.asyncio
async def test_three_timeouts_fail_with_the_cause():
    c = _client(3, _timeout)
    with pytest.raises(APIError) as e:
        await c._get_sampling_dates("Zürich (ZH)", (None, None))
    assert c.tries == 3 and "did not answer in time" in str(e.value)


@pytest.mark.asyncio
async def test_a_gateway_error_is_tried_again_a_bad_request_is_not():
    c = _client(1, lambda: APIError("API request failed with status 503", status_code=503))
    await c._get_sampling_dates("Zürich (ZH)", (None, None))
    assert c.tries == 2
    c = _client(1, lambda: APIError("API request failed with status 400", status_code=400))
    with pytest.raises(APIError):
        await c._get_sampling_dates("Zürich (ZH)", (None, None))
    assert c.tries == 1
