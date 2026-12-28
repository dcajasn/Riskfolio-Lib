import xml.etree.ElementTree as ET
import zipfile

import numpy as np
import pandas as pd
import pytest

import riskfolio as rp

EXPECTED_SHEETS = [
    "Resume",
    "Returns",
    "Portfolios",
    "Absdev",
    "CumRet",
    "Drawdown",
    "devBelowTarget",
    "devBelowMean",
]


def _read_sheet_names(xlsx_path):
    with zipfile.ZipFile(xlsx_path) as zf:
        root = ET.fromstring(zf.read("xl/workbook.xml"))
    ns = {"main": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    return [sheet.attrib["name"] for sheet in root.findall(".//main:sheet", ns)]


def _read_sheet_cells(xlsx_path, sheet_member):
    ns = {"main": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(xlsx_path) as zf:
        shared_strings = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sst_root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in sst_root.findall("main:si", ns):
                text = "".join(t.text or "" for t in si.findall(".//main:t", ns))
                shared_strings.append(text)
        sheet_root = ET.fromstring(zf.read(sheet_member))

    cells = {}
    for cell in sheet_root.findall(".//main:c", ns):
        ref = cell.attrib["r"]
        formula = cell.find("main:f", ns)
        value = cell.find("main:v", ns)
        cell_type = cell.attrib.get("t")
        if formula is not None:
            cells[ref] = ("formula", formula.text)
        elif value is not None:
            if cell_type == "s":
                cells[ref] = ("str", shared_strings[int(value.text)])
            else:
                cells[ref] = ("val", value.text)
    return cells


@pytest.fixture
def sample_data():
    rng = np.random.default_rng(42)
    dates = pd.date_range("2023-01-02", periods=20, freq="B")
    values = rng.normal(0.001, 0.01, size=(20, 3))
    returns = pd.DataFrame(values, index=dates, columns=["A", "B", "C"])
    weights = pd.DataFrame([0.4, 0.35, 0.25], index=["A", "B", "C"], columns=["w"])
    return returns, weights


@pytest.mark.parametrize("series_name", [None, "weights"])
def test_excel_report_accepts_series_weights(tmp_path, sample_data, series_name):
    returns, weights_df = sample_data
    weights_series = pd.Series(
        weights_df["w"].to_numpy(), index=weights_df.index, name=series_name
    )

    series_base = tmp_path / "report_series"
    df_base = tmp_path / "report_df"

    rp.excel_report(returns, weights_series, name=str(series_base))
    rp.excel_report(returns, weights_df, name=str(df_base))

    series_xlsx = tmp_path / "report_series.xlsx"
    df_xlsx = tmp_path / "report_df.xlsx"

    assert series_xlsx.exists()
    assert _read_sheet_names(series_xlsx) == EXPECTED_SHEETS
    assert _read_sheet_cells(series_xlsx, "xl/worksheets/sheet1.xml") == (
        _read_sheet_cells(df_xlsx, "xl/worksheets/sheet1.xml")
    )


@pytest.mark.parametrize(
    "index",
    [
        pd.RangeIndex(20),
        pd.Index([f"t{i}" for i in range(20)]),
    ],
    ids=["RangeIndex", "StringIndex"],
)
def test_excel_report_accepts_non_datetime_index(tmp_path, sample_data, index):
    returns, weights_df = sample_data
    returns_non_dt = returns.copy()
    returns_non_dt.index = index
    weights_series = weights_df["w"]

    out_base = tmp_path / "report_non_dt"
    rp.excel_report(returns_non_dt, weights_series, name=str(out_base))

    out_xlsx = tmp_path / "report_non_dt.xlsx"
    assert out_xlsx.exists()
    assert _read_sheet_names(out_xlsx) == EXPECTED_SHEETS
    assert returns_non_dt.index.equals(index)


@pytest.mark.parametrize("calendar", [False, True])
def test_excel_report_preserves_tz_aware_returns_index(
    tmp_path, sample_data, calendar
):
    returns, weights_df = sample_data
    returns_tz = returns.copy()
    returns_tz.index = returns_tz.index.tz_localize("UTC")
    original_index = returns_tz.index.copy()

    out_base = tmp_path / f"report_tz_{calendar}"
    rp.excel_report(returns_tz, weights_df, calendar=calendar, name=str(out_base))

    out_xlsx = tmp_path / f"report_tz_{calendar}.xlsx"
    assert out_xlsx.exists()
    assert _read_sheet_names(out_xlsx) == EXPECTED_SHEETS
    assert returns_tz.index.tz is not None
    assert str(returns_tz.index.tz) == "UTC"
    assert returns_tz.index.equals(original_index)
