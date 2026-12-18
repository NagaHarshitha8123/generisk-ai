"""Shared visual treatment for the Streamlit research workspace."""

import os

import streamlit as st
from streamlit.errors import StreamlitSecretNotFoundError

NAVIGATION_KEY = "research_workspace_page"

STYLES = """
<style>
[data-testid="stMainBlockContainer"] {
    max-width: 88rem;
    padding-top: clamp(1.5rem, 4vw, 3rem);
    padding-bottom: 3rem;
}
[data-testid="stSidebar"] {
    border-right: 1px solid #dce6ec;
}
[data-testid="stSidebar"] [role="radiogroup"] label {
    padding: .33rem .5rem;
    border-radius: .55rem;
    min-height: 2.15rem;
}
[data-testid="stSidebar"] [role="radiogroup"] label:has(input:checked) {
    background: #dceeea;
    font-weight: 650;
}
[data-testid="stSidebar"] [role="radiogroup"] label:focus-within {
    outline: 2px solid #126b64;
    outline-offset: 1px;
}
[data-testid="stMetric"] {
    min-width: 0;
    background: #fff;
    border: 1px solid #dce6ec;
    border-radius: .85rem;
    padding: .85rem 1rem;
}
[data-testid="stMetricValue"] {
    font-variant-numeric: tabular-nums;
}
.research-hero {
    position: relative;
    isolation: isolate;
    overflow: hidden;
    border-radius: 1.15rem;
    background: linear-gradient(115deg, #102235, #143b49 68%, #12645e);
    padding: clamp(1.4rem, 4vw, 3rem);
    color: #f4fbfc;
}
.research-hero::before,
.research-hero::after {
    content: "";
    position: absolute;
    z-index: -1;
    pointer-events: none;
    width: 29rem;
    height: 29rem;
    border: 1px solid #76ddd852;
    border-radius: 50%;
    top: -13rem;
    right: -4rem;
    box-shadow: 0 0 0 24px #76ddd81a, 0 0 0 52px #76ddd812, 0 0 0 84px #76ddd80c;
}
.research-hero::after {
    top: 8rem;
    right: 2rem;
    width: 15rem;
    height: 15rem;
}
.research-hero h1 {
    color: #fff;
    margin: 0 0 .6rem;
    padding: 0;
    font-size: clamp(1.85rem, 3.65vw, 3.2rem);
    line-height: 1.13;
    letter-spacing: -.04em;
}
.research-hero p {
    color: #c6e8e8;
    margin: 0;
    max-width: 36rem;
    font-size: clamp(.96rem, 1.5vw, 1.12rem);
}
@media (max-width: 720px) {
    [data-testid="stMainBlockContainer"] { padding-inline: 1rem; }
    .research-hero::before { right: -18rem; }
    .research-hero::after { right: -11rem; }
    [data-testid="stMetric"] { padding: .7rem .8rem; }
    .st-key-variant_examples [data-testid="stHorizontalBlock"] {
        display: grid;
        grid-template-columns: repeat(2, minmax(0, 1fr));
        gap: .35rem;
    }
    .st-key-variant_examples [data-testid="stColumn"] { width: 100%; min-width: 0; }
}
</style>
"""


def configure_workspace_style():
    st.html(STYLES)


def navigate(page):
    st.session_state[NAVIGATION_KEY] = page


def session_demo_enabled():
    value = os.environ.get("GENERISK_SESSION_DEMO")
    if value is None:
        try:
            value = st.secrets.get("GENERISK_SESSION_DEMO", False)
        except StreamlitSecretNotFoundError:
            value = False
    return str(value).strip().lower() in {"true", "1", "yes"}
