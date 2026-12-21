"""Write ``docs/api.md``, the reference for gratinglab's public Python names.

    python tools/api_reference.py          # rewrite docs/api.md
    python tools/api_reference.py --check  # exit 1 if docs/api.md is stale

The page is built from the source by reading it with :mod:`ast`, never by
importing it, so it needs nothing beyond the standard library and runs the
same on a machine with no scipy, no Qt and no matplotlib. What it lists is
what each module's ``__all__`` says it exports. A name re-exported from
another module (``gratinglab.solve`` from ``gratinglab.solvers``) is followed
to the module that defines it, so its signature and docstring are the ones
that run. Each entry is the signature as written and the first paragraph of
the docstring: the reference says what a name is and where it lives, and
leaves the rest to the docstring itself, to ``docs/python.md`` and to the
theory pages.

``tests/test_api_reference.py`` fails when the page and the source disagree,
so a renamed argument or a new export cannot leave the page behind.
"""

from __future__ import annotations

import argparse
import ast
import copy
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SRC = REPO / "src"
PAGE = REPO / "docs" / "api.md"

#: The modules documented, in reading order, with a heading for each group.
#: A module is listed only if its ``__all__`` is the interface it means to
#: keep; internals (``solvers.rcwa._core``) and the GUI are left out.
SECTIONS: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("The grating, the light and the result", (
        "gratinglab.problem",
        "gratinglab.profiles",
        "gratinglab.illumination",
        "gratinglab.result",
    )),
    ("Solving and comparing", (
        "gratinglab.solvers",
        "gratinglab.compare",
        "gratinglab.convergence",
        "gratinglab.checks",
        "gratinglab.resolution",
        "gratinglab.geometry",
    )),
    ("Materials and coatings", (
        "gratinglab.materials",
        "gratinglab.materials.cc0",
        "gratinglab.materials.epics",
        "gratinglab.materials.typical",
        "gratinglab.materials.factors",
        "gratinglab.mirror",
    )),
    ("Measurements and files", (
        "gratinglab.measured",
        "gratinglab.io.boundary",
        "gratinglab.io.ggp",
        "gratinglab.io.efficiency_table",
        "gratinglab.io.txl",
    )),
    ("Groove metrology", (
        "gratinglab.metrology",
        "gratinglab.metrology.boundary",
    )),
    ("Housekeeping", (
        "gratinglab.updates",
    )),
)

HEADER = """\
# Python API reference

This page lists every public name in gratinglab's Python interface: what
each module exports, with its signature and the first paragraph of its
docstring. [`python.md`](python.md) is the tour and [`examples/`](../examples/)
the runnable scripts; this page is where to look a name up. Lengths are in nm
and angles in degrees at the interface, as [`conventions.md`](conventions.md)
defines.

The page is generated from the source by `tools/api_reference.py`, and
`tests/test_api_reference.py` fails when the two disagree, so edit the
docstrings, not this file. The project is before 1.0, so these names can
change in a minor release; the [changelog](../CHANGELOG.md) says when one does.
"""


# ---------------------------------------------------------------------------
# Reading the source


def _module_path(module: str) -> Path:
    base = SRC.joinpath(*module.split("."))
    package = base / "__init__.py"
    return package if package.is_file() else base.with_suffix(".py")


def _is_package(module: str) -> bool:
    return _module_path(module).name == "__init__.py"


_TREES: dict[str, ast.Module] = {}


def _tree(module: str) -> ast.Module:
    if module not in _TREES:
        _TREES[module] = ast.parse(_module_path(module).read_text(encoding="utf-8"))
    return _TREES[module]


def _exports(module: str) -> list[str]:
    """The literal ``__all__`` of ``module``, or its public top-level names."""
    for node in _tree(module).body:
        targets = node.targets if isinstance(node, ast.Assign) else (
            [node.target] if isinstance(node, ast.AnnAssign) else [])
        if any(getattr(t, "id", None) == "__all__" for t in targets):
            return [n for n in ast.literal_eval(node.value) if not n.startswith("__")]
    return [n.name for n in _tree(module).body
            if isinstance(n, (ast.FunctionDef, ast.ClassDef)) and not n.name.startswith("_")]


def _absolute(module: str, node: ast.ImportFrom) -> str:
    if not node.level:
        return node.module or ""
    parts = module.split(".")
    if not _is_package(module):
        parts = parts[:-1]
    parts = parts[: len(parts) - (node.level - 1)]
    return ".".join(parts + ([node.module] if node.module else []))


def _lazy_table(module: str) -> dict[str, str]:
    """A ``_LAZY = {"name": "module"}`` table, the package's on-first-use exports."""
    for node in _tree(module).body:
        target = node.target if isinstance(node, ast.AnnAssign) else (
            node.targets[0] if isinstance(node, ast.Assign) else None)
        if getattr(target, "id", None) == "_LAZY" and node.value is not None:
            try:
                table = ast.literal_eval(node.value)
            except ValueError:
                return {}
            if isinstance(table, dict):
                return {k: (v[0] if isinstance(v, tuple) else v) for k, v in table.items()}
    return {}


def resolve(module: str, name: str, _seen=None):
    """``(defining_module, node)`` for ``name`` as ``module`` exports it.

    ``node`` is the ``ClassDef``/``FunctionDef``/assignment, or ``None`` when
    the name is a submodule or cannot be followed (it is then listed by name
    alone, which the test treats as a failure for top-level names).
    """
    seen = _seen or set()
    if (module, name) in seen:
        return module, None
    seen.add((module, name))
    for node in _tree(module).body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and node.name == name:
            return module, node
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            if any(getattr(t, "id", None) == name for t in targets):
                return module, node
    for node in ast.walk(_tree(module)):
        if isinstance(node, ast.ImportFrom):
            for alias in node.names:
                if (alias.asname or alias.name) == name:
                    source = _absolute(module, node)
                    if not source.startswith("gratinglab"):
                        return module, None
                    submodule = f"{source}.{alias.name}"
                    if _module_path(submodule).exists():
                        return submodule, None
                    return resolve(source, alias.name, seen)
    lazy = _lazy_table(module)
    if name in lazy:
        return resolve(lazy[name], name, seen)
    candidate = f"{module}.{name}"
    if _module_path(candidate).exists():
        return candidate, None
    return module, None


# ---------------------------------------------------------------------------
# Writing the page


def markdown(text: str) -> str:
    """reStructuredText inline markup, as the docstrings write it, in markdown."""
    text = re.sub(r":math:`([^`]+)`", r"\1", text)
    text = re.sub(r":\w+:`~([\w.]+)`",
                  lambda m: f"`{m.group(1).rsplit('.', 1)[-1]}`", text)
    text = re.sub(r":\w+:`([^`]+)`", r"`\1`", text)
    return re.sub(r"``([^`]+)``", r"`\1`", text)


def first_paragraph(doc: str | None) -> str:
    """The docstring up to its first blank line, on one line."""
    lines = []
    for line in (doc or "").strip().splitlines():
        if not line.strip():
            break
        lines.append(line.strip())
    return markdown(" ".join(lines))


def parameters(doc: str | None) -> list[tuple[str, str]]:
    """``(name, first sentence)`` from a numpy-style ``Parameters`` section."""
    lines = (doc or "").splitlines()
    out: list[tuple[str, str]] = []
    for i, line in enumerate(lines):
        if line.strip() == "Parameters" and i + 1 < len(lines) and set(
            lines[i + 1].strip()
        ) == {"-"}:
            break
    else:
        return out
    name, text = None, []
    for j in range(i + 2, len(lines)):
        line = lines[j]
        nxt = lines[j + 1].strip() if j + 1 < len(lines) else ""
        if line.strip() and nxt and set(nxt) == {"-"} and not line.startswith(" "):
            break  # the next section
        if line.strip() and not line.startswith((" ", "\t")):
            if name:
                out.append((name, markdown(_first_sentence(" ".join(text)))))
            name, text = line.split(":")[0].strip(), []
        elif line.strip():
            text.append(line.strip())
    if name:
        out.append((name, markdown(_first_sentence(" ".join(text)))))
    return out


def _parameter_lines(doc: str | None, indent: str = "") -> list[str]:
    return [f"{indent}- `{n}`: {t}" if t else f"{indent}- `{n}`" for n, t in parameters(doc)]


def _signature(node: ast.FunctionDef | ast.AsyncFunctionDef, drop_first: bool) -> str:
    """``name(args) -> returns``, without ``self`` or ``cls`` for a method."""
    args = copy.deepcopy(node.args)
    if drop_first:
        positional = args.posonlyargs + args.args
        if positional:
            if len(args.defaults) == len(positional):
                args.defaults = args.defaults[1:]
            if args.posonlyargs:
                args.posonlyargs = args.posonlyargs[1:]
            else:
                args.args = args.args[1:]
    text = f"{node.name}({ast.unparse(args)})"
    if node.returns is not None:
        text += f" -> {ast.unparse(node.returns)}"
    return text


def _decorators(node) -> set[str]:
    return {ast.unparse(d).split("(")[0].split(".")[-1] for d in node.decorator_list}


def _class_entry(node: ast.ClassDef) -> list[str]:
    bases = ", ".join(ast.unparse(b) for b in node.bases)
    out = [f"`class {node.name}({bases})`" if bases else f"`class {node.name}`", ""]
    summary = first_paragraph(ast.get_docstring(node, clean=True))
    if summary:
        out += [summary, ""]
    fields = []
    for item in node.body:
        if isinstance(item, ast.AnnAssign) and isinstance(item.target, ast.Name):
            field = item.target.id
            if field.startswith("_") or field == "model_config":
                continue
            annotation = ast.unparse(item.annotation)
            if annotation.startswith("ClassVar"):
                continue
            default = f" = {ast.unparse(item.value)}" if item.value is not None else ""
            if len(default) > 60:
                default = " = ..."
            fields.append(f"- `{field}: {annotation}{default}`")
    if fields:
        out += ["Fields:", "", *fields, ""]
    members = []
    for item in node.body:
        if not isinstance(item, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        if item.name.startswith("_"):
            continue
        kinds = _decorators(item)
        if "field_validator" in kinds or "model_validator" in kinds or "validator" in kinds:
            continue
        if "property" in kinds or "cached_property" in kinds:
            label = f"`{item.name}` (property)"
        else:
            static = "staticmethod" in kinds
            label = f"`{_signature(item, drop_first=not static)}`"
            if "classmethod" in kinds:
                label += " (classmethod)"
        doc = ast.get_docstring(item, clean=True)
        line = first_paragraph(doc)
        members.append(f"- {label}" + (f": {_first_sentence(line)}" if line else ""))
        members += _parameter_lines(doc, indent="  ")
    if members:
        out += ["Methods and properties:", "", *members, ""]
    return out


def _first_sentence(text: str) -> str:
    for end in (". ", ".\n"):
        cut = text.find(end)
        if cut != -1:
            return text[: cut + 1]
    return text


def _function_entry(node: ast.FunctionDef) -> list[str]:
    out = [f"`{_signature(node, drop_first=False)}`", ""]
    doc = ast.get_docstring(node, clean=True)
    summary = first_paragraph(doc)
    if summary:
        out += [summary, ""]
    params = _parameter_lines(doc)
    if params:
        out += ["Parameters:", "", *params, ""]
    return out


def _constant_entry(node) -> list[str]:
    target = node.targets[0] if isinstance(node, ast.Assign) else node.target
    value = ast.unparse(node.value) if node.value is not None else ""
    if len(value) > 70:
        value = "..."
    return [f"`{ast.unparse(target)} = {value}`", ""]


def entry(module: str, name: str) -> list[str]:
    home, node = resolve(module, name)
    where = f" (defined in `{home}`)" if home != module else ""
    out = [f"#### `{name}`{where}", ""]
    if isinstance(node, ast.ClassDef):
        out += _class_entry(node)
    elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
        out += _function_entry(node)
    elif isinstance(node, (ast.Assign, ast.AnnAssign)):
        out += _constant_entry(node)
    elif _module_path(home).exists() and home.endswith(f".{name}"):
        out += [f"The submodule `{home}`, listed below where it is part of this page.", ""]
    else:
        out += ["(no definition found in the source)", ""]
    return out


def _anchor(module: str) -> str:
    return module.replace(".", "")


def top_level() -> list[str]:
    out = ["## The package itself: `gratinglab`", "",
           "What a script needs is importable from the package itself. Each name "
           "is documented under the module that exports it:", "",
           "| Name | Documented under |", "|---|---|"]
    for name in _exports("gratinglab"):
        home, _ = resolve("gratinglab", name)
        section = home if home in _listed() else _parent_listed(home)
        out.append(f"| `{name}` | [`{section}`](#{_anchor(section)}) |")
    out.append("")
    return out


def _listed() -> list[str]:
    return [m for _, modules in SECTIONS for m in modules]


def _parent_listed(module: str) -> str:
    listed = _listed()
    while module and module not in listed:
        module = module.rpartition(".")[0]
    return module or "gratinglab"


def build() -> str:
    lines = [HEADER, "## Contents", ""]
    for title, modules in SECTIONS:
        links = ", ".join(f"[`{m}`](#{_anchor(m)})" for m in modules)
        lines.append(f"- {title}: {links}")
    lines.append("")
    lines += top_level()
    for title, modules in SECTIONS:
        lines += [f"## {title}", ""]
        for module in modules:
            lines += [f"### `{module}`", ""]
            summary = first_paragraph(ast.get_docstring(_tree(module), clean=True))
            if summary:
                lines += [summary, ""]
            for name in _exports(module):
                lines += entry(module, name)
    return "\n".join(lines).rstrip() + "\n"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--check", action="store_true",
                        help="exit 1 if docs/api.md differs from the source")
    args = parser.parse_args(argv)
    text = build()
    if args.check:
        current = PAGE.read_text(encoding="utf-8") if PAGE.exists() else ""
        if current != text:
            print("docs/api.md is out of date; run python tools/api_reference.py")
            return 1
        return 0
    PAGE.write_text(text, encoding="utf-8")
    print(f"wrote {PAGE.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
