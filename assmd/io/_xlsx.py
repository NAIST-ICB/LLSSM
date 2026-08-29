"""Standard-library xlsx writer used when openpyxl is not installed.

Only the openpyxl surface this package actually uses is provided: ``Workbook()``,
``wb.active``, ``ws.title``, ``ws.append(row)``, ``wb.create_sheet(title)`` and
``wb.save(path)``. Call :func:`get_workbook_class` to pick openpyxl when it is
importable and this fallback otherwise; both write the same cell values.
"""

from __future__ import annotations

import numbers
import zipfile
from pathlib import Path
from typing import Any, Iterable
from xml.sax.saxutils import escape

_NS_MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
_NS_REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
_NS_PKG_REL = "http://schemas.openxmlformats.org/package/2006/relationships"
_CT_SHEET = (
    "application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"
)
_CT_BOOK = (
    "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"
)
_CT_STYLES = "application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"
_DECL = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'

# Excel rejects a styleSheet whose fills are not led by 'none' and 'gray125'.
_STYLES_XML = (
    f'{_DECL}<styleSheet xmlns="{_NS_MAIN}">'
    '<fonts count="1"><font><sz val="11"/><name val="Calibri"/></font></fonts>'
    '<fills count="2"><fill><patternFill patternType="none"/></fill>'
    '<fill><patternFill patternType="gray125"/></fill></fills>'
    '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
    '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
    '<cellXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/></cellXfs>'
    '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>'
    "</styleSheet>"
)

_ROOT_RELS_XML = (
    f'{_DECL}<Relationships xmlns="{_NS_PKG_REL}">'
    f'<Relationship Id="rId1" Type="{_NS_REL}/officeDocument" Target="xl/workbook.xml"/>'
    "</Relationships>"
)


def _column_ref(index: int) -> str:
    """0-based column index to its spreadsheet letters (0 -> A, 26 -> AA)."""
    ref = ""
    while index >= 0:
        index, rem = divmod(index, 26)
        ref = chr(ord("A") + rem) + ref
        index -= 1
    return ref


def _cell_xml(ref: str, value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return f'<c r="{ref}" t="b"><v>{int(value)}</v></c>'
    if isinstance(value, numbers.Number):
        # openpyxl serialises every number with %.16g; match it so the two
        # writers put byte-identical text in the file.
        return f'<c r="{ref}" t="n"><v>{"%.16g" % value}</v></c>'
    text = str(value)
    if text == "":
        return f'<c r="{ref}" t="inlineStr" />'
    return f'<c r="{ref}" t="inlineStr"><is><t>{escape(text)}</t></is></c>'


def _sheet_xml(rows: list[list[Any]]) -> str:
    parts = [_DECL, f'<worksheet xmlns="{_NS_MAIN}"><sheetData>']
    for r_index, row in enumerate(rows, start=1):
        cells = "".join(
            _cell_xml(f"{_column_ref(c_index)}{r_index}", value)
            for c_index, value in enumerate(row)
        )
        parts.append(f'<row r="{r_index}">{cells}</row>')
    parts.append("</sheetData></worksheet>")
    return "".join(parts)


def _workbook_xml(titles: list[str]) -> str:
    sheets = "".join(
        '<sheet name="{}" sheetId="{}" r:id="rId{}"/>'.format(
            escape(title, {'"': "&quot;"}), i, i
        )
        for i, title in enumerate(titles, start=1)
    )
    return (
        f'{_DECL}<workbook xmlns="{_NS_MAIN}" xmlns:r="{_NS_REL}">'
        f"<sheets>{sheets}</sheets></workbook>"
    )


def _workbook_rels_xml(n_sheets: int) -> str:
    rels = "".join(
        f'<Relationship Id="rId{i}" Type="{_NS_REL}/worksheet" '
        f'Target="worksheets/sheet{i}.xml"/>'
        for i in range(1, n_sheets + 1)
    )
    rels += (
        f'<Relationship Id="rId{n_sheets + 1}" Type="{_NS_REL}/styles" '
        'Target="styles.xml"/>'
    )
    return f'{_DECL}<Relationships xmlns="{_NS_PKG_REL}">{rels}</Relationships>'


def _content_types_xml(n_sheets: int) -> str:
    overrides = "".join(
        f'<Override PartName="/xl/worksheets/sheet{i}.xml" ContentType="{_CT_SHEET}"/>'
        for i in range(1, n_sheets + 1)
    )
    return (
        f'{_DECL}<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" '
        'ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        f'<Override PartName="/xl/workbook.xml" ContentType="{_CT_BOOK}"/>'
        f'<Override PartName="/xl/styles.xml" ContentType="{_CT_STYLES}"/>'
        f"{overrides}</Types>"
    )


class _Worksheet:
    def __init__(self, title: str) -> None:
        self.title = title
        self._rows: list[list[Any]] = []

    def append(self, row: Iterable[Any]) -> None:
        self._rows.append(list(row))


class Workbook:
    """Stand-in for ``openpyxl.Workbook`` covering this package's usage."""

    def __init__(self) -> None:
        self._worksheets = [_Worksheet("Sheet")]

    @property
    def active(self) -> _Worksheet:
        return self._worksheets[0]

    def create_sheet(self, title: str | None = None) -> _Worksheet:
        worksheet = _Worksheet(title or f"Sheet{len(self._worksheets) + 1}")
        self._worksheets.append(worksheet)
        return worksheet

    def save(self, path: str | Path) -> None:
        n_sheets = len(self._worksheets)
        with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
            archive.writestr("[Content_Types].xml", _content_types_xml(n_sheets))
            archive.writestr("_rels/.rels", _ROOT_RELS_XML)
            archive.writestr(
                "xl/workbook.xml",
                _workbook_xml([ws.title for ws in self._worksheets]),
            )
            archive.writestr("xl/_rels/workbook.xml.rels", _workbook_rels_xml(n_sheets))
            archive.writestr("xl/styles.xml", _STYLES_XML)
            for i, worksheet in enumerate(self._worksheets, start=1):
                archive.writestr(
                    f"xl/worksheets/sheet{i}.xml", _sheet_xml(worksheet._rows)
                )


def get_workbook_class() -> type:
    """openpyxl's ``Workbook`` when importable, otherwise the fallback above."""
    try:
        from openpyxl import Workbook as OpenpyxlWorkbook
    except ImportError:
        return Workbook
    return OpenpyxlWorkbook
