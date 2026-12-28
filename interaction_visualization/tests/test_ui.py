from io import BytesIO
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from session import LIMIT, fingerprint, inputs


def test_upload_identity_and_cleanup():
    f = BytesIO(b"first")
    f.name, f.size = "same.pdb", 5
    first = fingerprint(f)
    with inputs((f, None)) as (path, _):
        assert Path(path).read_bytes() == b"first"
    assert not Path(path).exists()
    f.write(b"other")
    assert fingerprint(f) != first
    f.size = LIMIT + 1
    with pytest.raises(ValueError):
        fingerprint(f)


def test_demo_dashboard():
    ui = AppTest.from_file(str(Path(__file__).parents[1] / "app.py"), default_timeout=180).run()
    assert not ui.exception and not ui.error and not ui.warning
    assert [m.value for m in ui.metric][:3] == ["1","6","9"]
    for fmt in ("PNG","PDF"):
        ui.radio[0].set_value(fmt).run()
        assert not ui.exception and not ui.warning
    for mode in ("Heatmap","3D pocket","Timeline"):
        ui.segmented_control[0].set_value(mode).run()
        assert not ui.exception and not ui.error
    ui.multiselect[0].set_value(["Hydrogen bond"]).run()
    assert ui.metric[2].value == "1"
    assert ui.selectbox(key="occupancy").value is None
    ui.selectbox(key="occupancy").set_value(100).run()
    assert ui.metric[2].value == "1" and not ui.exception
    ui.selectbox(key="occupancy").set_value(10).run()
    assert ui.metric[2].value == "1" and not ui.exception
    ui.number_input(key="distance").set_value(0.1).run()
    assert ui.metric[2].value == "0"
    assert not ui.exception

    pdb = (Path(__file__).parents[1] / "demo/1EVE_donepezil.pdb").read_bytes()
    ui.file_uploader[0].set_value(("same.pdb", pdb, "chemical/x-pdb")).run()
    assert not ui.metric and not ui.error and not ui.exception
    ui.button[0].click().run()
    assert ui.metric[2].value == "9"
    ui.file_uploader[0].set_value(("same.pdb", b"invalid", "chemical/x-pdb")).run()
    assert not ui.metric and ui.error and not ui.exception
