"""
The algorithm pages ``docs/algorithms/prediction.qmd`` and ``evaluation.qmd``
name the functions behind every step (#455). This test fails when one of those
names no longer exists in the code, so the page gets updated with the code.

What is checked, per page:

* every backticked ``brdr.<module>...`` path resolves (import + getattr);
* every function-like name (snake_case with an underscore, or CamelCase) in a
  Mermaid diagram or in the "Where in the code" section is known to the code:
  a function, method, class, parameter, constant (name or value), enum member
  or property key of the modules the pages describe;
* the figures the page includes exist.
"""

import builtins
import importlib
import inspect
import re
from pathlib import Path

import pytest

DOCS = Path(__file__).resolve().parents[1] / "docs" / "algorithms"
TESTS = Path(__file__).resolve().parent
PAGES = ["prediction.qmd", "evaluation.qmd"]

# The modules the two pages describe.
SCOPE_MODULES = [
    "brdr.aligner",
    "brdr.predictor",
    "brdr.evaluator",
    "brdr.result",
    "brdr.descriptor",
    "brdr.enums",
    "brdr.constants",
    "brdr.utils.metrics",
    "brdr.be.grb.grb",
]

# Words in the diagrams that look like code but are plain terms.
NOT_SYMBOLS = {
    "no_equality",  # not used; guard against future prose in a diagram
}

TOKEN = re.compile(r"[A-Za-z_][A-Za-z0-9_]*(?:\.[A-Za-z_][A-Za-z0-9_]*)*")
CODE_LIKE = re.compile(r"^(?:\w*_\w*|[A-Z][a-z0-9]+(?:[A-Z][A-Za-z0-9]*)+)$")


def _known_names() -> set[str]:
    known: set[str] = set()

    def add_callable(obj):
        try:
            known.update(inspect.signature(obj).parameters)
        except (TypeError, ValueError):
            pass

    for module_name in SCOPE_MODULES:
        module = importlib.import_module(module_name)
        for name, obj in vars(module).items():
            known.add(name)
            if isinstance(obj, str) and name.isupper():
                known.add(obj)  # constants: brdr_stability, brdr_prediction_score
            if inspect.isfunction(obj):
                add_callable(obj)
            if inspect.isclass(obj) and obj.__module__.startswith("brdr"):
                for member_name, member in vars(obj).items():
                    known.add(member_name)
                    if inspect.isfunction(member):
                        add_callable(member)
    return known


def _resolve_dotted(path: str):
    """Import the longest module prefix of `path` and getattr the rest."""
    parts = path.split(".")
    for i in range(len(parts), 0, -1):
        try:
            obj = importlib.import_module(".".join(parts[:i]))
        except ImportError:
            continue
        for attr in parts[i:]:
            obj = getattr(obj, attr)
        return obj
    raise ImportError(path)


def _mermaid_text(text: str) -> str:
    blocks = re.findall(r"```\{mermaid\}\n(.*?)```", text, flags=re.S)
    # only the quoted labels carry text; drop <br/> and the arrows
    labels = re.findall(r'"([^"]*)"', "\n".join(blocks))
    return "\n".join(label.replace("<br/>", " ") for label in labels)


def _where_in_code_text(text: str) -> str:
    section = text.split("## Where in the code", 1)[1]
    return " ".join(re.findall(r"`([^`]+)`", section))


def _is_known(token: str, known: set[str]) -> bool:
    segments = token.split(".")
    return all(seg in known or ("brdr_" + seg) in known for seg in segments)


@pytest.fixture(scope="module")
def known() -> set[str]:
    return _known_names()


@pytest.mark.parametrize("page", PAGES)
def test_dotted_brdr_paths_resolve(page):
    text = (DOCS / page).read_text(encoding="utf-8")
    paths = set(re.findall(r"`(brdr\.[A-Za-z0-9_.]+)`", text))
    assert paths, "the page names no brdr.<module>.<function> path"
    for path in sorted(paths):
        _resolve_dotted(path)


@pytest.mark.parametrize("page", PAGES)
def test_function_names_in_diagrams_and_code_table_exist(page, known):
    text = (DOCS / page).read_text(encoding="utf-8")
    scanned = _mermaid_text(text) + "\n" + _where_in_code_text(text)
    unknown = set()
    for token in TOKEN.findall(scanned):
        if token in NOT_SYMBOLS or token.startswith("brdr."):
            continue
        if token.endswith(".py"):  # a test file named in the code table
            assert (TESTS / token).is_file(), token
            continue
        if hasattr(builtins, token):  # ValueError
            continue
        if not any(CODE_LIKE.match(seg) for seg in token.split(".")):
            continue
        if not _is_known(token, known):
            unknown.add(token)
    assert not unknown, f"{page}: not found in the code: {sorted(unknown)}"


@pytest.mark.parametrize("page", PAGES)
def test_figures_exist(page):
    text = (DOCS / page).read_text(encoding="utf-8")
    figures = re.findall(r"!\[[^\]]*\]\((_figures/[^)]+)\)", text)
    assert figures, "the page has no figure"
    for figure in figures:
        assert (DOCS / figure).is_file(), figure


def test_check_detects_a_missing_name(known):
    """The check must be able to fail: a renamed function is reported."""
    assert _is_known("determine_stability", known)
    assert _is_known("_drop_trivial_baseline_streak", known)
    assert not _is_known("determine_stability_v2", known)
