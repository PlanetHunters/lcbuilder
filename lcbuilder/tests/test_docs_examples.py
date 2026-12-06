"""The documents show code. The blocks marked ``python offline`` are executed; for every other block, every import must exist.
A document that shows a class or an argument that does not exist is found here, not by the next user."""
import ast
import importlib
import os
import pathlib
import re

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
DOCUMENTS = [ROOT / "README.md", ROOT / "AGENTS.md", ROOT / "docs" / "AGENTS_USER.md"]
FENCE = re.compile(r"^```(python[^\n]*)\n(.*?)^```", re.S | re.M)


def blocks():
    found = []
    for document in DOCUMENTS:
        if document.exists():
            for tag, code in FENCE.findall(document.read_text()):
                found.append(pytest.param(document.name, tag.strip(), code, id=f"{document.name}:{len(found)}"))
    return found


@pytest.mark.smoke
@pytest.mark.parametrize("document, tag, code", blocks())
def test_every_import_of_a_documented_block_exists(document, tag, code):
    try:
        tree = ast.parse(code)
    except SyntaxError as error:
        pytest.fail(f"{document}: the block does not parse: {error}")
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module and node.module.split(".")[0] == "lcbuilder":
            module = importlib.import_module(node.module)
            for alias in node.names:
                assert hasattr(module, alias.name), f"{document}: {node.module} has no {alias.name}"
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] == "lcbuilder":
                    importlib.import_module(alias.name)


@pytest.mark.smoke
@pytest.mark.parametrize("document, tag, code", [block for block in blocks() if "offline" in block.values[1]])
def test_the_offline_blocks_run(document, tag, code, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    os.makedirs("output", exist_ok=True)
    exec(compile(code, document, "exec"), {})
