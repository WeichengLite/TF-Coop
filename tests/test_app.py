from pathlib import Path

from streamlit.testing.v1 import AppTest


def test_dashboard_pages():
    app_path = Path(__file__).resolve().parents[1] / "app.py"
    app = AppTest.from_file(str(app_path), default_timeout=25).run()
    assert not app.exception
    pages = app.sidebar.radio[0].options
    for page in pages:
        app.sidebar.radio[0].set_value(page).run()
        assert not app.exception, page
        assert not app.error, page
        if page == "Regulatory DNA Viewer":
            app.radio[0].set_value("Synthetic scanner example").run()
            assert not app.exception and not app.error
        if page == "Cooperativity Model":
            app.radio[0].set_value("Thermodynamic").run()
            assert not app.exception and not app.error


def test_curated_promoter_default_and_offline_controls(monkeypatch):
    def fail_network(*args, **kwargs):
        raise AssertionError("The curated promoter must load and scan offline.")

    monkeypatch.setattr("tfcoop.evidence.PublicClient.get", fail_network)
    app_path = Path(__file__).resolve().parents[1] / "app.py"
    app = AppTest.from_file(str(app_path), default_timeout=25).run()
    assert not app.exception
    assert any(heading.value == "CXCL8 promoter" for heading in app.title)
    assert app.radio[0].value == "Core proximal promoter"
    assert app.selectbox[0].value == "nfkb"
    app.selectbox[0].set_value("cebp").run()
    assert not app.exception
    assert any(heading.value == "C/EBP evidence" for heading in app.subheader)
    assert any("Knockdown of either subunit" in card.value for card in app.markdown)
    app.multiselect[0].select("STAT3").run()
    app.multiselect[0].select("Glucocorticoid receptor").run()
    app.radio[0].set_value("Extended promoter").run()
    app.selectbox[0].set_value("stat3-chip").run()
    assert any(heading.value == "STAT3 evidence" for heading in app.subheader)
    app.checkbox[0].check().run()
    assert not app.exception
    assert any("outlined diamonds" in row.value for row in app.caption)
    app.selectbox[0].set_value("gr-chip").run()
    assert not app.exception
    assert any(heading.value == "Glucocorticoid receptor evidence" for heading in app.subheader)

def test_shared_regulator_selection_updates_evidence_and_model():
    app_path = Path(__file__).resolve().parents[1] / "app.py"
    app = AppTest.from_file(str(app_path), default_timeout=25).run()
    app.multiselect[0].unselect("C/EBP").select("STAT3").run()
    assert not app.exception
    assert not any("C/EBP" in option for option in app.selectbox[0].options)
    assert any("STAT3" in option for option in app.selectbox[0].options)
    app.selectbox(key="cxcl8_graph_focus").set_value("STAT3").run()
    assert not app.exception
    assert any("STAT3 → CXCL8" in entry.value for entry in app.markdown)
    assert app.selectbox[0].value == "nfkb"
    assert set(app.dataframe[0].value["Regulator"]) == {"AP-1", "NF-κB", "STAT3"}
    assert list(app.dataframe[1].value["Site"]) == ["AP-1", "NF-κB"]
    assert any("Modeled neighboring pairs · None" in caption.value for caption in app.caption)
    app.sidebar.radio[0].set_value("Cooperativity Model").run()
    assert set(app.multiselect[0].value) == {"AP-1", "NF-κB", "STAT3"}
    assert list(app.dataframe[0].value["Site"]) == ["AP-1", "NF-κB"]
    app.multiselect[0].set_value([]).run()
    assert not app.exception
    assert any("Select AP-1" in info.value for info in app.info)
