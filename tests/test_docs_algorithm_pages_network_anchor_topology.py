"""
The algorithm pages ``docs/algorithms/network.qmd``, ``anchor.qmd`` and
``topology.qmd`` name the function behind every step (#455). This test fails
when one of those names no longer exists in the code, so the page gets updated
with the code. It complements ``test_docs_algorithms.py`` (which checks every
backticked name of every page) with the Mermaid labels and the "Where in the
code" tables, which also hold private helpers of the graph and topology
modules.

What is checked, per page:

* every backticked ``brdr.<module>...`` path resolves (import + getattr);
* every function-like name (snake_case with an underscore, or CamelCase) in a
  Mermaid diagram or in the "Where in the code" section is known to the code:
  a function, method, class, parameter, constant (name or value), enum member
  or attribute of the modules the pages describe;
* the figures the page includes exist, and the Network and Anchor pages each
  have a "Network vs Anchor" section with the shared comparison figure.
"""

import ast
import builtins
import importlib
import inspect
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs" / "algorithms"
TESTS = Path(__file__).resolve().parent
PAGES = ["network.qmd", "anchor.qmd", "topology.qmd"]

# The modules the three pages describe.
SCOPE_MODULES = [
    "brdr.processor.network",
    "brdr.processor.anchor",
    "brdr.processor.topology",
    "brdr.processor.base",
    "brdr.processor.base.processor",
    "brdr.processor.base.reference",
    "brdr.processor.base.processing_area",
    "brdr.processor.base.postprocess",
    "brdr.processor.base._helpers",
    "brdr.graph.edges",
    "brdr.graph.nodes",
    "brdr.graph.connect",
    "brdr.graph.snapping",
    "brdr.graph.build",
    "brdr.graph.paths",
    "brdr.graph_backend",
    "brdr.topo_utils",
    "brdr.path_scoring",
    "brdr.geometry.validity",
    "brdr.geometry.convert",
    "brdr.geometry.operations",
    "brdr.geometry.normalize",
    "brdr.geometry.shapes",
    "brdr.geometry.snap",
    "brdr.configs",
    "brdr.enums",
    "brdr.constants",
    "brdr.utils.common",
]

# Names in diagrams or tables that are not defined in brdr itself.
EXTERNAL = {
    "shortest_simple_paths",  # networkx / rustworkx, via brdr.graph_backend
    "shortest_path",
    "get_parts",  # shapely
    "polygonize",  # shapely.ops
    "nearest_points",
    "topojson",
    "to_geojson",
    "hausdorff_distance",
}

TOKEN = re.compile(r"[A-Za-z_][A-Za-z0-9_]*(?:\.[A-Za-z_][A-Za-z0-9_]*)*")
CODE_LIKE = re.compile(r"^(?:\w*_\w*|[A-Z][a-z0-9]+(?:[A-Z][A-Za-z0-9]*)+)$")


def _known_names() -> set[str]:
    known: set[str] = set(EXTERNAL)

    def add_callable(obj):
        try:
            known.update(inspect.signature(obj).parameters)
        except (TypeError, ValueError):
            pass

    for module_name in SCOPE_MODULES:
        module = importlib.import_module(module_name)
        # attributes (`self.wkb_to_ids = ...`) and local variables of the source
        tree = ast.parse(Path(inspect.getsourcefile(module)).read_text("utf-8-sig"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Attribute):
                known.add(node.attr)
            elif isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
                known.add(node.id)
        for name, obj in vars(module).items():
            known.add(name)
            if isinstance(obj, str) and name.isupper():
                known.add(obj)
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
    labels = re.findall(r'"([^"]*)"', "\n".join(blocks))
    return "\n".join(label.replace("<br/>", " ") for label in labels)


def _where_in_code_section(text: str) -> str:
    return text.split("## Where in the code", 1)[1]


def _where_in_code_text(text: str) -> str:
    # code spans without a path (paths are checked by `test_named_files_exist`)
    spans = re.findall(r"`([^`]+)`", _where_in_code_section(text))
    return " ".join(span for span in spans if "/" not in span)


def _is_known(token: str, known: set[str]) -> bool:
    return all(seg in known for seg in token.split("."))


@pytest.fixture(scope="module")
def known() -> set[str]:
    return _known_names()


@pytest.mark.parametrize("page", PAGES)
def test_dotted_brdr_paths_resolve(page):
    text = (DOCS / page).read_text(encoding="utf-8")
    paths = set(re.findall(r"`(brdr\.[A-Za-z0-9_.]+)`", text))
    for path in sorted(paths):
        _resolve_dotted(path)


def test_dotted_paths_are_checked_somewhere():
    """The Network page names path-scoring functions with their module."""
    text = (DOCS / "network.qmd").read_text(encoding="utf-8")
    assert re.search(r"`brdr\.path_scoring\.[a-z_]+`", text)
    assert re.search(r"`brdr\.graph\.[a-z_.]+`", text)


@pytest.mark.parametrize("page", PAGES)
def test_function_names_in_diagrams_and_code_table_exist(page, known):
    text = (DOCS / page).read_text(encoding="utf-8")
    scanned = _mermaid_text(text) + "\n" + _where_in_code_text(text)
    unknown = set()
    for token in TOKEN.findall(scanned):
        if token.startswith("brdr."):
            continue
        if token.endswith(".py"):  # a test file or a module named in the table
            if token.startswith("test_"):
                assert (TESTS / token).is_file(), token
            else:
                assert list((ROOT / "brdr").rglob(token)), token
            continue
        if hasattr(builtins, token):  # ValueError
            continue
        if not any(CODE_LIKE.match(seg) for seg in token.split(".")):
            continue
        if not _is_known(token, known):
            unknown.add(token)
    assert not unknown, f"{page}: not found in the code: {sorted(unknown)}"


@pytest.mark.parametrize("page", PAGES)
def test_named_files_exist(page):
    """The `tests/...` and `brdr/...` files of the "Where in the code" section."""
    section = _where_in_code_section((DOCS / page).read_text(encoding="utf-8"))
    paths = re.findall(r"`((?:tests|brdr)/[\w/]+\.py)`", section)
    assert paths, "the section names no file"
    for path in paths:
        assert (ROOT / path).is_file(), path


@pytest.mark.parametrize("page", PAGES)
def test_figures_exist(page):
    text = (DOCS / page).read_text(encoding="utf-8")
    figures = re.findall(r"!\[[^\]]*\]\((_figures/[^)]+)\)", text, flags=re.S)
    assert figures, "the page has no figure"
    for figure in figures:
        assert (DOCS / figure).is_file(), figure


@pytest.mark.parametrize("page", ["network.qmd", "anchor.qmd"])
def test_network_and_anchor_pages_have_the_comparison(page):
    """#455: each of the two pages has a "Network vs Anchor" section with the
    same input shown with both results."""
    text = (DOCS / page).read_text(encoding="utf-8")
    assert "\n## Network vs Anchor\n" in text
    section = text.split("\n## Network vs Anchor\n", 1)[1].split("\n## ", 1)[0]
    assert "_figures/network_vs_anchor.png" in section
    assert "| Network " in section or "| Anchor " in section  # the table


def test_anchor_page_states_the_vertex_rule():
    """#441 (maintainer decision): anchors are matched to reference vertices on
    purpose; the Anchor page says so."""
    text = (DOCS / "anchor.qmd").read_text(encoding="utf-8")
    assert "no vertex, no anchor" in text.lower()


def test_check_detects_a_missing_name(known):
    """The check must be able to fail: a renamed function is reported."""
    assert _is_known("build_custom_network", known)
    assert _is_known("_resolve_crossing_arcs", known)
    assert _is_known("_anchor_points", known)
    assert not _is_known("build_custom_network_v2", known)
