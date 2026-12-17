"""Streamlit AppTest runtime integration tests for all GeneRisk AI pages."""

from streamlit.testing.v1 import AppTest

PAGES = [
    "Dashboard",
    "Genetic Explorer & ML Analysis",
    "Patient Profile",
    "Family History",
    "Inheritance Calculator",
    "Genetic Risk Interpretation",
    "Reports",
    "Analysis History",
    "Model Information",
    "About & Help",
]


def test_all_pages_render_without_exception():
    at = AppTest.from_file("app.py", default_timeout=15)
    at.run()
    assert not at.exception, f"Default Dashboard raised: {at.exception}"

    for page in PAGES:
        at.sidebar.radio[0].set_value(page).run()
        assert not at.exception, f"Page '{page}' raised: {at.exception}"
