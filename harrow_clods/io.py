"""Reading of the myRIO (LabVIEW) run files exported to .xlsx.

Columns (time stamp / value pairs): B - shaft encoder, D - disc encoder,
F - carriage travel encoder, H - drive shaft torque x10 (N m, negative sign),
J - rotational speed x10 (rpm); A, C, E, G, I - time stamps (us).
"""
import io
import zipfile
import numpy as np
import openpyxl

_EMPTY_STYLES = (b'<?xml version="1.0" encoding="UTF-8"?>'
                 b'<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"/>')


def _open_workbook(path):
    try:
        return openpyxl.load_workbook(path, read_only=True)
    except TypeError:  # files with a stylesheet openpyxl cannot parse
        zin = zipfile.ZipFile(path)
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w") as zout:
            for name in zin.namelist():
                data = zin.read(name)
                if name == "xl/styles.xml":
                    data = _EMPTY_STYLES
                zout.writestr(name, data)
        buf.seek(0)
        return openpyxl.load_workbook(buf, read_only=True)


def read_run(path):
    """Return an (n, 13) float array with the raw columns A-M of a run file."""
    ws = _open_workbook(path).worksheets[0]
    rows = []
    for i, r in enumerate(ws.iter_rows(values_only=True)):
        if i == 0:
            continue
        if r[0] is None:
            break
        rows.append([float(x) if isinstance(x, (int, float)) else np.nan for x in r[:13]])
    return np.array(rows)
