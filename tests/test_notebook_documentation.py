"""Keep published notebook pages linked to their single maintained sources."""

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs" / "source"


def test_documentation_contains_links_instead_of_notebook_copies():
    assert not list(DOCS.rglob("*.ipynb"))
    links = sorted(DOCS.glob("*.nblink"))
    assert links
    targets = []
    for link in links:
        target = (link.parent / json.loads(link.read_text())["path"]).resolve()
        assert target.is_file(), f"Broken notebook link: {link.name}"
        assert target.suffix == ".ipynb"
        assert target.parent in {ROOT / "Test_Case", ROOT / "Emcee_Workflow"}
        notebook = json.loads(target.read_text())
        assert notebook["nbformat"] == 4
        targets.append(target)
    assert len(targets) == len(set(targets)), "Each notebook needs only one docs page"


def test_documentation_links_cover_the_notebook_pages_in_the_navigation():
    index = (DOCS / "index.rst").read_text()
    notebook_pages = [
        "test_EOSgenerators", "test_TOVsolver", "test_Inference",
        "test_Bayesian_inference_DDH", "test_Bayesian_inference_Strangeon_EOS",
        "test_Bayesian_inference_MITbag_EOS", "test_Bayesian_inference_SpeedOfSound_EOS",
        "test_Inference_polytrope", "DownloadCompose", "UnitConventionForDeveloper",
        "EMCEE_RMF", "EMCEE_strangeon", "EMCEE_MIT_bag", "EMCEE_polytrope",
    ]
    for page in notebook_pages:
        assert f"   {page}\n" in index
        assert (DOCS / f"{page}.nblink").is_file()
