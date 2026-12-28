"""Print definitions from fingerprinted original atlas scripts without executing them."""
import argparse
import ast
import hashlib
from pathlib import Path

SOURCES = {
    "scripts/analysis/analyze_stage8f1_assembly_shard.py":
        "16ea97a3b6efc38695a13d490ffa1f3ca795403d55d1b7d0b218b39b7f1c4254",
    "scripts/analysis/analyze_stage8f1r_repair_shard.py":
        "6e1480de942ae8e5ad7ae735420f1f13db845a087dc0b2040ca8670f471b3ab6",
}
TERMS = ("assembly", "interface", "metal", "heavy_atom", "cofactor")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True, help="Original GPS2M checkout")
    args = parser.parse_args()
    verified = []
    for relative, expected in SOURCES.items():
        path = args.root / relative
        if not path.is_file():
            raise SystemExit(f"[STOP] Missing {path}")
        data = path.read_bytes()
        actual = hashlib.sha256(data).hexdigest()
        if actual != expected:
            raise SystemExit(f"[STOP] Hash mismatch for {path}: {actual}")
        source = data.decode("utf-8")
        verified.append((relative, source, ast.parse(source)))
    for relative, source, tree in verified:
        print(f"\n=== {relative} ===")
        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                name = node.name
            elif isinstance(node, ast.Assign):
                name = " ".join(t.id for t in node.targets if isinstance(t, ast.Name))
            elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
                name = node.target.id
            else:
                continue
            if any(term in name.lower() for term in TERMS):
                print(f"\n# {name}, line {node.lineno}")
                print(ast.get_source_segment(source, node))
    print("\n[PASS] Definitions printed from both verified source files; no code executed.")

if __name__ == "__main__":
    main()
