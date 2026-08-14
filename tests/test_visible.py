"""Happy-path checks for the drawdown metric and its Redis round trip.

These exercise the public contract only: ``Drawdown().compute(strategy, trades)``
returns the maximum drawdown as a fraction of the balance at the peak and stores
it under the Redis string key ``<strategy>:max-dd``, which
``PerformanceMetrics().get_metric(strategy, metric)`` reads back.
"""

import os
import sys
from pathlib import Path

import pandas as pd
import pytest
import redis

REDIS_URL = os.environ.get("REDIS_URL", "redis://redis:6379/0")
METRIC = "max-dd"
TOLERANCE = 1e-4

WINNING_DATASET = ("winning", "fx_trades_1000.csv", 0.05)
LOSING_DATASET = ("losing", "fx_trades_1000_losing.csv", 0.155671)

WORKSPACE = Path(__file__).resolve().parents[1] / "workspace"

sys.path.insert(0, str(WORKSPACE))

from drawdown import Drawdown, PerformanceMetrics  # noqa: E402


@pytest.fixture(scope="module")
def store() -> redis.Redis:
    """A direct Redis connection used to check what the metric wrote."""
    client = redis.Redis.from_url(REDIS_URL, decode_responses=True)
    try:
        client.ping()
    except redis.RedisError as error:
        pytest.skip(f"Redis unavailable at {REDIS_URL}: {error}")
    return client


@pytest.fixture
def strategy(request, store: redis.Redis) -> str:
    """A per-test strategy name, removed from Redis afterwards."""
    name = f"test-{request.node.name}"
    store.delete(f"{name}:{METRIC}")
    yield name
    store.delete(f"{name}:{METRIC}")


@pytest.fixture
def trades() -> pd.DataFrame:
    """Four trades peaking at 1100 and troughing at 1020.

    Maximum drawdown is (1100 - 1020) / 1100 = 0.0727..., measured against the
    balance at the peak.
    """
    return pd.DataFrame(
        {
            "trade_id": ["T0001", "T0002", "T0003", "T0004"],
            "close_datetime": [
                "2024-01-01 10:00:00",
                "2024-01-02 10:00:00",
                "2024-01-03 10:00:00",
                "2024-01-04 10:00:00",
            ],
            "net_profit": [100.0, -50.0, -30.0, 200.0],
            "equity_after": [1100.0, 1050.0, 1020.0, 1220.0],
        }
    )


def test_compute_returns_expected_drawdown(trades: pd.DataFrame, strategy: str):
    value = Drawdown().compute(strategy, trades)

    assert value == pytest.approx(80 / 1100, abs=TOLERANCE)


def test_compute_stores_the_result_in_redis(
    trades: pd.DataFrame, strategy: str, store: redis.Redis
):
    expected = Drawdown().compute(strategy, trades)

    key = f"{strategy}:{METRIC}"
    assert store.exists(key), f"{key} was not written to Redis"
    assert store.type(key) == "string"
    assert float(store.get(key)) == pytest.approx(expected, abs=TOLERANCE)


def test_get_metric_reads_back_the_stored_value(trades: pd.DataFrame, strategy: str):
    expected = Drawdown().compute(strategy, trades)

    value = PerformanceMetrics().get_metric(strategy, METRIC)

    # guard the type first: approx(None) == None would otherwise pass
    assert isinstance(value, (int, float))
    assert value == pytest.approx(expected, abs=TOLERANCE)


def test_recompute_updates_the_same_key(
    trades: pd.DataFrame, strategy: str, store: redis.Redis
):
    key = f"{strategy}:{METRIC}"
    Drawdown().compute(strategy, trades.head(2))
    shallow = float(store.get(key))

    deep = Drawdown().compute(strategy, trades)

    assert shallow == pytest.approx(50 / 1100, abs=TOLERANCE)
    assert deep == pytest.approx(80 / 1100, abs=TOLERANCE)
    assert float(store.get(key)) == pytest.approx(deep, abs=TOLERANCE)


