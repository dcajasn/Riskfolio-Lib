from xml.etree import ElementTree
from zipfile import ZipFile

import pandas as pd

import riskfolio as rp


def test_excel_report_drawdowns_include_initial_value(tmp_path):
    returns = pd.DataFrame(
        {"A": [-0.20] + [0.01] * 11, "B": [0.05, -0.03] + [0.01] * 10},
        index=pd.date_range("2024-01-31", periods=12, freq="ME"),
    )
    weights = pd.DataFrame(
        {"loss_first": [1.0, 0.0], "gain_first": [0.0, 1.0]}, index=returns.columns
    )
    path = tmp_path / "report"
    rp.excel_report(returns, weights, t_factor=12, name=str(path))

    # XlsxWriter caches zeros until a spreadsheet application recalculates.
    # Read the formulas themselves without adding an Excel reader dependency.
    with ZipFile(path.with_suffix(".xlsx")) as report:
        book = ElementTree.fromstring(report.read("xl/workbook.xml"))
        sheets = [s.get("name") for s in book.findall(".//{*}sheet")]
        number = sheets.index("Drawdown") + 1
        sheet = ElementTree.fromstring(report.read(f"xl/worksheets/sheet{number}.xml"))

    def formula(cell):
        return sheet.findtext(f".//{{*}}c[@r='{cell}']/{{*}}f")

    # A starts 20% below its initial value. B sets a positive peak on day one.
    assert formula("B2") == "MAX(0,CumRet!$B$2)-CumRet!B2"
    assert formula("B13") == "MAX(0,CumRet!$B$2:$B$13)-CumRet!B13"
    assert formula("C3") == "MAX(0,CumRet!$C$2:$C$3)-CumRet!C3"
