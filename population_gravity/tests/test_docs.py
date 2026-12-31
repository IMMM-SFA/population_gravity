"""Keep docstrings and type hints in step with the code that the API reference is built from."""

import ast
import inspect
from pathlib import Path
import re
import unittest

import population_gravity
from population_gravity import Model, ReadConfig

PACKAGE_DIR = Path(population_gravity.__file__).parent


def _section_names(docstring: str, section: str) -> list[str]:
    """Return the item names listed in a NumPy-style docstring section."""
    lines = inspect.cleandoc(docstring).splitlines()
    names: list[str] = []
    inside = False
    for i, line in enumerate(lines):
        underlined = i + 1 < len(lines) and re.fullmatch(r"-{3,}", lines[i + 1])
        if underlined:
            inside = line == section
        elif inside and re.match(r"\w", line):
            names.append(line.split(":")[0].strip())
    return names


def _public_definitions():
    """Yield ``(label, node, is_method)`` for each public class, function and method."""
    for path in sorted(PACKAGE_DIR.rglob("*.py")):
        rel = path.relative_to(PACKAGE_DIR)
        if rel.parts[0] == "tests":
            continue
        for node in ast.parse(path.read_text(encoding="utf-8")).body:
            if not isinstance(node, (ast.ClassDef, ast.FunctionDef)) or node.name.startswith("_"):
                continue
            yield f"{rel}:{node.name}", node, False
            if isinstance(node, ast.ClassDef):
                for sub in node.body:
                    if isinstance(sub, ast.FunctionDef) and not sub.name.startswith("_"):
                        yield f"{rel}:{node.name}.{sub.name}", sub, True


def _arguments(node: ast.FunctionDef) -> list[ast.arg]:
    args = node.args.posonlyargs + node.args.args + node.args.kwonlyargs
    return [a for a in args if a.arg not in ("self", "cls")]


def _is_setter(node: ast.FunctionDef) -> bool:
    return any(isinstance(d, ast.Attribute) and d.attr == "setter" for d in node.decorator_list)


class TestDocumentation(unittest.TestCase):
    """Check that the public API is fully documented and annotated."""

    def test_everything_public_has_a_docstring(self):
        for label, node, _ in _public_definitions():
            if isinstance(node, ast.FunctionDef) and _is_setter(node):
                continue
            with self.subTest(label):
                self.assertTrue(ast.get_docstring(node))

    def test_documented_parameters_match_signatures(self):
        for label, node, _ in _public_definitions():
            if not isinstance(node, ast.FunctionDef) or _is_setter(node):
                continue
            with self.subTest(label):
                documented = _section_names(ast.get_docstring(node) or "", "Parameters")
                self.assertEqual(documented, [a.arg for a in _arguments(node)])

    def test_everything_public_is_annotated(self):
        for label, node, _ in _public_definitions():
            if not isinstance(node, ast.FunctionDef):
                continue
            with self.subTest(label):
                missing = [a.arg for a in _arguments(node) if a.annotation is None]
                self.assertEqual(missing, [])
                self.assertIsNotNone(node.returns)

    def test_dataclass_attributes_match_fields(self):
        for label, node, _ in _public_definitions():
            if not isinstance(node, ast.ClassDef) or not node.decorator_list:
                continue
            with self.subTest(label):
                fields = [n.target.id for n in node.body if isinstance(n, ast.AnnAssign)]
                documented = _section_names(ast.get_docstring(node) or "", "Attributes")
                self.assertEqual(documented, fields)

    def test_model_documents_every_option(self):
        signature = list(inspect.signature(Model).parameters)
        self.assertEqual(_section_names(Model.__doc__, "Parameters"), signature)
        # ReadConfig refers readers to Model, so the two must accept the same options.
        self.assertEqual(list(inspect.signature(ReadConfig).parameters), signature)


if __name__ == "__main__":
    unittest.main()
