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
    ui = AppTest.from_file(str(Path(__file__).parents[1] / "app.py"), default_timeout=300)
    ui.run()
    assert not ui.exception and not ui.error
    assert not ui.metric  # the home page shows first
    ui.button(key="open_tool").click().run()
    assert not ui.exception and not ui.error and not ui.warning
    assert [m.value for m in ui.metric][:3] == ["12","13","123"]
    ui.select_slider(key="frame_window").set_value((0,2)).run()
    assert [m.value for m in ui.metric][:3] == ["3","6","27"]
    ui.toggle(key="one_frame").set_value(True).run()
    ui.select_slider(key="single_frame").set_value(4).run()
    assert ui.metric[0].value=="1" and not ui.exception
    ui.toggle(key="one_frame").set_value(False).run()
    ui.select_slider(key="frame_window").set_value((0,11)).run()
    for fmt in ("PNG","PDF"):
        ui.radio[0].set_value(fmt).run()
        assert not ui.exception and not ui.error
    for mode in ("Heatmap","3D pocket","Timeline"):
        ui.segmented_control[0].set_value(mode).run()
        assert not ui.exception and not ui.error
    ui.segmented_control[0].set_value("3D pocket").run()
    for key, value in (("protein_style", "Lines"), ("ligand_colors", "By atom (element)"),
                       ("pocket_background", "Black")):
        ui.selectbox(key=key).set_value(value).run()
        assert not ui.exception and not ui.error
    ui.multiselect[0].set_value(["Hydrogen bond"]).run()
    assert ui.metric[2].value == "18"
    assert ui.selectbox(key="occupancy").value is None
    ui.selectbox(key="occupancy").set_value(100).run()
    assert ui.metric[2].value == "0" and not ui.exception
    ui.selectbox(key="occupancy").set_value(10).run()
    assert ui.metric[2].value == "18" and not ui.exception
    ui.number_input(key="distance").set_value(0.1).run()
    assert ui.metric[2].value == "0"
    assert not ui.exception

    pdb = (Path(__file__).parents[1] / "demo/1EVE_donepezil.pdb").read_bytes()
    ui.file_uploader[0].set_value(("same.pdb", pdb, "chemical/x-pdb")).run()
    assert not ui.metric and not ui.error and not ui.exception
    ui.button(key="analyse").click().run()
    assert ui.metric[2].value == "9"
    ui.file_uploader[0].set_value(("same.pdb", b"invalid", "chemical/x-pdb")).run()
    assert not ui.metric and ui.error and not ui.exception
    ui.button(key="go_home").click().run()
    assert not ui.exception and ui.button(key="open_tool")
