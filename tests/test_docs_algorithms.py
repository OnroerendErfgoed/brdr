"""The algorithm pages (``docs/algorithms/*.qmd``, issue #455) name the function
behind every step of their flow diagrams, so a page can be checked against the
code. This test fails when a page names a function, class or parameter that no
longer exists (renamed or removed code), or links a file that does not exist.
"""

import ast
import builtins
import importlib
import pkgutil
import re
from pathlib import Path

import pytest

import brdr
import brdr.constants

ROOT = Path(__file__).resolve().parents[1]
PAGES_DIR = ROOT / "docs" / "algorithms"
PAGES = sorted(PAGES_DIR.glob("*.qmd"))

# Names on the pages that are not defined in brdr itself (Python builtins such
# as ValueError are accepted too).
EXTERNAL_NAMES = {
    "ThreadPoolExecutor",
    "GeometryCollection",
    "Polygon",
    "MultiPolygon",
    "LineString",
    "MultiLineString",
    "Point",
    "MultiPoint",
    "LinearRing",
    "make_valid",  # shapely: the repair step of ensure_valid
    "remove_repeated_points",  # shapely: repeated vertices in Snap results
}

# Documented names that are not an attribute of the class they are written
# with: the evaluation page says there is *no* `Aligner.diff_metric`.
NOT_ATTRIBUTES = {"Aligner.diff_metric"}

IDENTIFIER_CHAIN = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*(\.[A-Za-z_][A-Za-z0-9_]*)*$")
CAMEL_CASE = re.compile(r"^[A-Z][a-z0-9]+([A-Z][A-Za-z0-9]*)+$")
SNAKE_CASE = re.compile(r"^_*[a-z][a-z0-9]*(_[a-z0-9]+)+_*$|^_[a-z][a-z0-9]*$")
UPPER_SNAKE = re.compile(r"^_*[A-Z][A-Z0-9]*(_[A-Z0-9]+)+$")
CODE_SPAN = re.compile(r"`([^`\n]+)`")
MERMAID_BLOCK = re.compile(r"```\{mermaid\}\n(.*?)```", re.S)
MERMAID_CALL = re.compile(r"[A-Za-z_][A-Za-z0-9_]*(?:\.[A-Za-z_][A-Za-z0-9_]*)*\(\)")


def _brdr_modules():
    for info in pkgutil.walk_packages(brdr.__path__, prefix="brdr."):
        try:
            yield importlib.import_module(info.name)
        except Exception:  # optional dependencies (cli, mcp, viz) may be missing
            continue


def _collect_names():
    """Every name defined or used as a parameter/attribute in the brdr source,
    the brdr classes by name, and the string values of ``brdr.constants``."""
    names = set()
    for path in (ROOT / "brdr").rglob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8-sig"))
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                names.add(node.name)
            if isinstance(node, ast.arg):
                names.add(node.arg)
            if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
                names.add(node.target.id)
            if isinstance(node, ast.Assign):
                names.update(t.id for t in node.targets if isinstance(t, ast.Name))
            if isinstance(node, ast.Attribute):
                names.add(node.attr)
    classes = {}
    for module in _brdr_modules():
        for name, value in vars(module).items():
            if isinstance(value, type) and getattr(value, "__module__", "").startswith(
                "brdr"
            ):
                classes.setdefault(name, value)
    values = {
        v for k, v in vars(brdr.constants).items() if k.isupper() and isinstance(v, str)
    }
    # The pages also name result properties without the field prefix
    # (`full_base` for `brdr_full_base`).
    prefix = brdr.constants.PREFIX_FIELDNAME
    values |= {v.removeprefix(prefix) for v in values if v.startswith(prefix)}
    return names, classes, values


NAMES, CLASSES, CONSTANT_VALUES = _collect_names()


def _check_token(token: str, called: bool) -> str | None:
    """None when `token` is fine, else a short reason."""
    if not IDENTIFIER_CHAIN.match(token):
        return None
    head, _, _ = token.partition(".")
    last = token.rsplit(".", 1)[-1]
    if (
        head in EXTERNAL_NAMES
        or hasattr(builtins, head)
        or token in CONSTANT_VALUES
        or token in NOT_ATTRIBUTES
    ):
        return None
    if "." in token:
        if head in CLASSES:
            obj = CLASSES[head]
            for part in token.split(".")[1:]:
                if not hasattr(obj, part):
                    # instance attributes (set in __init__) are not class
                    # attributes: accept them when brdr assigns them somewhere
                    if part in NAMES:
                        return None
                    return f"{head} has no attribute {part!r}"
                obj = getattr(obj, part)
            return None
        if head[0].isupper():
            return f"unknown class {head!r}"
        if called and last not in NAMES:
            return f"no function named {last!r}"
        return None
    if called or CAMEL_CASE.match(token) or UPPER_SNAKE.match(token):
        if token not in NAMES and token not in CLASSES:
            return "not defined in brdr"
    elif SNAKE_CASE.match(token) and token not in NAMES:
        return "not defined in brdr (function, parameter or field)"
    return None


def unknown_names(text: str) -> list[str]:
    """The names in `text` (code spans and calls in Mermaid diagrams) that are
    not found in brdr, as ``"name (reason)"``."""
    problems = []
    for block in MERMAID_BLOCK.findall(text):
        for call in MERMAID_CALL.findall(block):
            reason = _check_token(call[:-2], called=True)
            if reason:
                problems.append(f"{call} ({reason})")
    text = MERMAID_BLOCK.sub("", text)
    for span in CODE_SPAN.findall(text):
        called = span.endswith("()")
        reason = _check_token(span[:-2] if called else span, called=called)
        if reason:
            problems.append(f"{span} ({reason})")
    return problems


def test_there_are_pages_to_check():
    # the index and the first pages exist, so the parametrized tests below run
    names = {p.name for p in PAGES}
    assert {
        "index.qmd",
        "pipeline.qmd",
        "dieussaert.qmd",
        "snap.qmd",
        "aligner-processor.qmd",
        "postprocessing.qmd",
        "prediction.qmd",
        "evaluation.qmd",
    } <= names


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.name)
def test_names_on_the_page_exist_in_brdr(page):
    """Regression #455: every function, class, parameter or constant a page
    names must exist, so a rename in the code shows up here."""
    assert unknown_names(page.read_text(encoding="utf-8")) == []


def test_the_name_check_can_fail():
    # the checker must flag a renamed function, a missing method and a typo,
    # and accept the real ones
    good = (
        "`BaseProcessor._postprocess_preresult` and `Aligner.process()`, "
        "`od_strategy`, `ProcessRemark.RESULT_UNCHANGED`\n"
        '```{mermaid}\nflowchart TD\n  A["_process_core()"]\n```\n'
    )
    assert unknown_names(good) == []
    bad = (
        "`DieussaertGeometryProcessor.no_such_method()` `_removed_helper()` "
        "`Alinger.process` `ProcessRemark.NO_SUCH_REMARK` `no_such_parameter_x`\n"
        '```{mermaid}\nflowchart TD\n  A["_gone_step()"]\n```\n'
    )
    assert len(unknown_names(bad)) == 6


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.name)
def test_links_and_figures_exist(page):
    text = page.read_text(encoding="utf-8")
    targets = re.findall(r"\]\(([^)\s#]+)(?:#[^)\s]*)?\)", text)
    missing = []
    for target in targets:
        if re.match(r"^[a-z]+:", target):
            continue  # external URL
        if not (page.parent / target).resolve().exists():
            missing.append(target)
    assert missing == []
    assert (
        page.name == "index.qmd" or "```{mermaid}" in text
    ), "a page needs a flow diagram"


def _algorithms_section():
    """The `algorithms` entry of `sections:` in docs/great-docs.yml (#334)."""
    import yaml

    config = yaml.safe_load((ROOT / "docs" / "great-docs.yml").read_text("utf-8"))
    sections = [s for s in config["sections"] if s.get("dir") == "algorithms"]
    assert len(sections) == 1, "great-docs.yml needs one `algorithms` section"
    return sections[0]


def test_pages_are_in_the_algorithms_sidebar():
    """The folder is a great-docs section with a sidebar of its own, reached
    from the Processor Guide and not from the navbar. The sidebar groups name
    existing pages and keep the reading order of the `order:` front matter."""
    section = _algorithms_section()
    assert section.get("sidebar", True) is True
    assert section.get("navbar") is False
    listed = [name for group in section["sidebar_groups"] for name in group["contents"]]
    pages = {p.name for p in PAGES if p.name != "index.qmd"}
    assert len(listed) == len(set(listed)), "a page is listed twice"
    assert set(listed) == pages, "every page is in exactly one sidebar group"

    def order(name):
        text = (PAGES_DIR / name).read_text(encoding="utf-8")
        return int(re.search(r"^order:\s*(\d+)\s*$", text, re.M).group(1))

    assert listed == sorted(listed, key=order)
