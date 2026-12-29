import json
from datetime import datetime

import pandas as pd
import pytest
import requests

from steadymix.config import CN, Problem
from steadymix.feeds import (
    collect,
    corporate_actions,
    daily_bars,
    fund,
    iso,
    report,
    variable,
)
from steadymix.market import Market

TABLE = """<table><tr><th>除息日</th><th>每10份分红</th></tr>
<tr><td>2020年</td><td>2020-01-02</td><td>2020-01-03</td>
<td>每10份派现金1.0000元</td><td>2020-01-10</td></tr></table>
<table><tr><th>拆分折算日</th></tr>
<tr><td>2020年</td><td>2020-01-06</td><td>份额分拆</td>
<td>1:2.0000</td></tr></table>"""
BAR = {
    "day": "2020-01-02",
    "open": "3.9",
    "high": "4.1",
    "low": "3.8",
    "close": "4.0",
    "volume": "10000",
}


def test_js_is_never_executed():
    assert variable("var name = [10,20]; bad();", "name") == [10, 20]
    with pytest.raises(ValueError):
        variable("var name = console.log('unexpected');", "name")
    with pytest.raises(Problem):
        variable("var nameAlternative = 'foo';", "name")
    assert iso(1577894400000) == "2020-01-02"


def test_dates_actions_and_partial_day():
    div, split = corporate_actions(TABLE, "2020-01-02", "2020-01-05")
    assert div == {"2020-01-03": [0.1, "2020-01-10"]} and not split
    assert corporate_actions(TABLE, "2020-01-02", "2020-01-10")[1] == {"2020-01-06": 2}
    bars = json.dumps([BAR, {**BAR, "day": "2020-01-03"}]).encode()
    assert len(daily_bars(bars, "2020-01-02")) == 1
    with pytest.raises(Problem):
        corporate_actions("<html></html>", "2020-01-01", "2020-12-01")


@pytest.mark.parametrize(
    "change",
    [{"volume": -1}, {"low": 5}, {"open": "nan"}, {"high": "inf"}, {"close": 0}],
)
def test_bankrupt_feed_rejected(change):
    with pytest.raises(Problem):
        daily_bars(json.dumps([{**BAR, **change}]).encode(), "2020-01-10")


def test_nav_cross_check():
    js = (
        b'var fS_code = "510300"; var Data_netWorthTrend = '
        b'[{"x":1577894400000,"y":4,"unitMoney":""}];'
    )
    prices = json.dumps([BAR, {**BAR, "day": "2020-01-03"}]).encode()
    result = fund("510300", prices, js, TABLE.encode(), "2020-01-03")
    assert result["dividends"]["2020-01-03"][0] == 0.1
    with pytest.raises(Problem):
        fund("511260", prices, js, TABLE.encode(), "2020-01-03")
    with pytest.raises(Problem):
        fund(
            "510300",
            prices,
            js.replace(b"1577894400000", b"1577980800000"),
            TABLE.encode(),
            "2020-01-03",
        )


def test_treasury_validation():
    r = {
        "SOLAR_DATE": "2020-01-03",
        "EMM00588704": 1,
        "EMM00166466": 3,
        "EMM00166469": 4,
        "EMM01276014": 2,
    }

    def fetch(url):
        return json.dumps({"result": {"pages": 1, "data": [r]}}).encode()

    assert report("yields", fetch, "2020-01-04")["cn10"]["2020-01-03"] == 3
    r["EMM01276014"] = 3
    with pytest.raises(Problem):
        report("yields", fetch, "2020-01-04")


def test_core_outage_fails_closed(cfg):
    def fail(_):
        raise requests.ConnectionError("untrusted input")

    with pytest.raises(Problem, match="未更新") as err:
        collect(cfg, fail, datetime(2021, 1, 1, tzinfo=CN))
    assert "untrusted" not in str(err.value)


def test_macro_knowledge_date(market):
    assert market.observation("cpi_yoy", pd.Timestamp("2020-03-19")) is None
    assert market.observation("cpi_yoy", pd.Timestamp("2020-03-20"))["value"] == 3
    assert market.observation("cpi_yoy", pd.Timestamp("2020-04-19"))["value"] == 3
    assert market.observation("vix", pd.Timestamp("2020-01-11"))["value"] == 12
    assert market.observation("vix", pd.Timestamp("2020-01-12"))["value"] == 32
    assert market.observation("vix", market.end)["stale"]


def test_dividends_and_halted_split(data, cfg):
    eq = data["funds"]["510300"]
    eq["dividends"]["2020-01-03"] = [0.2, "2020-01-06"]
    eq["bars"][1][4] = 3.8
    overseas = data["funds"]["513500"]
    overseas["splits"]["2020-01-03"] = 2
    del overseas["bars"][1]
    for row in overseas["bars"][1:]:
        row[4] /= 2
    m = Market(data, cfg)
    q = m.quotes(pd.Timestamp("2020-01-03"), ["513500"])["513500"]
    assert q.close == 1 and q.volume == 0 and q.nav is None
    for code in ["510300", "513500"]:
        assert m.frames[code].loc["2020-01-03", "return"] == pytest.approx(0)


def test_nav_mark_is_never_tradable(data, cfg):
    del data["funds"]["511260"]["bars"][2:5]
    frame = Market(data, cfg).frames["511260"]
    assert frame.iloc[3]["mark"] == "nav_only" and frame.iloc[3].volume == 0
    data["funds"]["511260"]["nav"] = {}
    with pytest.raises(Problem):
        Market(data, cfg)


def test_empty_distribution_table_recovers_only_verified_dates():
    bars = json.dumps([BAR, {**BAR, "day": "2020-01-03"}]).encode()
    rows = [
        {"x": 1577894400000, "y": 4, "unitMoney": ""},
        {"x": 1577980800000, "y": 3.90, "unitMoney": "分红：每10份派现金元"},
    ]
    nav = (
        'var fS_code = "510300"; var Data_netWorthTrend = ' + json.dumps(rows)
    ).encode()
    reference = {
        "dividends": {"2020-01-03": [0.1, "2020-01-10"]},
        "splits": {},
        "sha256": "verified",
    }
    empty = "<table>除息日 每10份分红 暂无分红信息 拆分折算日</table>".encode()
    out = fund("510300", bars, nav, empty, "2020-01-03", reference)
    assert out["verified_actions"]["dates"] == ["2020-01-03"]
    with pytest.raises(Problem):
        fund("510300", bars, nav, empty, "2020-01-03")
    with pytest.raises(Problem):
        fund(
            "510300",
            bars,
            nav,
            TABLE.replace("1.0000", "2.0000").encode(),
            "2020-01-03",
            reference,
        )


def test_audit_does_not_truncate_mismatches():
    from steadymix.audit import compare_prices

    dates = pd.bdate_range("2019-01-01", periods=40).strftime("%Y-%m-%d")
    primary = [[d, 4, 4, 4, 4, 100] for d in dates]

    def fetch(_):
        return json.dumps(
            {"data": {"sh510300": {"day": [[d, 4, 4.01] for d in dates]}}}
        ).encode()

    check = compare_prices("510300", primary, "2019-01-01", "2019-03-01", fetch)
    assert not check["complete_match"]
    assert len(check["discrepancies"]) == check["different"] == 40


def test_calendar_gap_in_anchor_detected(data, cfg):
    data["funds"]["510300"]["bars"].pop(90)
    with pytest.raises(Problem, match="日历"):
        Market(data, cfg)


def test_yahoo_unadjusted_and_unavailable_source():
    from steadymix.audit import compare_prices

    primary = [["2020-01-02", 4, 4, 4, 4, 10], ["2020-01-03", 4, 4, 4, 4, 10]]
    result = {
        "meta": {"currency": "CNY", "symbol": "510300.SS"},
        "timestamp": [1577894400, 1577980800],
        "indicators": {
            "quote": [{"close": [4.00000001, 4.0049999]}],
            "adjclose": [{"adjclose": [0.2, 0.3]}],
        },
    }

    def fetch(url):
        return json.dumps({"chart": {"result": [result]}}).encode()

    report = compare_prices(
        "510300", primary, "2020-01-02", "2020-01-03", fetch, "yahoo"
    )
    assert report["matched"] == 1 and report["different"] == 1
    assert report["discrepancies"] == [["2020-01-03", 4, 4.005]]
    result["meta"]["currency"] = "USD"
    with pytest.raises(Problem):
        compare_prices("510300", primary, "2020-01-02", "2020-01-03", fetch, "yahoo")

    def failed(_):
        raise requests.ConnectionError("sensitive")

    with pytest.raises(Problem, match="未修改"):
        compare_prices("510300", primary, "2020-01-02", "2020-01-03", failed)


def test_partial_audit_is_not_a_sensitivity(market):
    from steadymix.audit import impact

    records = {
        "510300": dict(discrepancies=[], different=1, only_primary=0, only_secondary=0)
    }
    with pytest.raises(Problem, match="差异明细"):
        impact(market, {"snapshot": market.id, "records": records})


def test_no_phantom_payout_when_html_has_another_products_rows():
    rows = [
        {"x": 1577894400000, "y": 4, "unitMoney": ""},
        {"x": 1577980800000, "y": 4, "unitMoney": "", "equityReturn": 0},
    ]

    def run(reference):
        nav = (
            'var fS_code = "518880"; var Data_netWorthTrend = ' + json.dumps(rows)
        ).encode()
        bars = json.dumps([BAR, {**BAR, "day": "2020-01-03"}]).encode()
        return fund("518880", bars, nav, TABLE.encode(), "2020-01-03", reference)

    ref = {"dividends": {}, "splits": {}, "sha256": "old", "through": "2020-01-03"}
    result = run(ref)
    assert not result["dividends"]
    assert result["rejected_events"]["dates"] == ["2020-01-03"]
    with pytest.raises(Problem):
        run(dict(ref, through="2020-01-02"))
    rows[1]["unitMoney"] = "分红"
    with pytest.raises(Problem):
        run(ref)
    rows[1]["unitMoney"] = ""
    rows[1]["y"] = 3.90
    assert run(dict(ref, through="2020-01-02"))["nav_return_verified"] == ["2020-01-03"]
    rows[1]["equityReturn"] = 5
    with pytest.raises(Problem):
        run(ref)
