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
