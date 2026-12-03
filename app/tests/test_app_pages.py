"""app.py loads each page separately (2026-12-03): a page that cannot be
loaded (a package the image does not have yet, an error in its code) becomes
a small page that says why, and the other pages keep working."""
import importlib.util
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "app_under_test", Path(__file__).resolve().parents[1] / "app.py")
app_py = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(app_py)            # the pages are only loaded under __main__


def test_a_page_that_loads_is_its_own_function():
    import subpages.index as index
    assert app_py.load_page("index", "Home") is index.app


def test_a_page_that_cannot_load_becomes_a_page_that_says_why(monkeypatch):
    shown = []
    for name in ("title", "error", "info", "caption"):
        monkeypatch.setattr(app_py.st, name, lambda text, _n=name: shown.append((_n, text)))
    page = app_py.load_page("no_such_page", "Gone")
    assert callable(page) and page.__name__ == "broken_no_such_page"
    page()
    assert ("title", "Gone") in shown
    assert any(n == "error" and "could not be loaded" in t for n, t in shown)
    # a missing file of the app is not a missing package: no rebuild hint
    assert not any(n == "info" for n, _t in shown)


def test_a_missing_package_says_rebuild(monkeypatch):
    shown = []
    for name in ("title", "error", "info", "caption"):
        monkeypatch.setattr(app_py.st, name, lambda text, _n=name: shown.append((_n, text)))

    def boom(name):
        raise ModuleNotFoundError("No module named 'Bio'", name="Bio")
    monkeypatch.setattr(app_py.importlib, "import_module", boom)
    app_py.load_page("primer_probe_checker", "Primer & Probe Checker")()
    assert any(n == "info" and "`Bio`" in t and "docker compose up -d --build" in t for n, t in shown)
