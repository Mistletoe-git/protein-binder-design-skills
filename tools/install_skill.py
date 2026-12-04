"""Install the complete Protein Binder Design skill into a host's discovery directory."""
import argparse
import filecmp
import os
from pathlib import Path
import shutil
import tempfile

SOURCE = Path(__file__).resolve().parents[1]
NAME = "protein-binder-design"
ROOT_FILES = {"SKILL.md", "CATALOG.md", "README.md", "INSTALL.md", "LICENSE", "agents", "skills",
              "scripts", "tools", "docs", "tests", "examples", ".github", ".gitignore", ".gitattributes"}
LOCATIONS = {
    "claude-code": (".claude/skills", ".claude/skills"),
    "deepseek-harness": (".dsh/skills", ".dsh/skills"),
    "codex": (".agents/skills", ".agents/skills"),
    "opencode": (".config/opencode/skills", ".opencode/skills"),
}
IGNORED = {"__pycache__", ".pytest_cache"}


def io_path(path):
    """Allow deeply nested skill resources on Windows with legacy MAX_PATH settings."""
    if os.name != "nt":
        return path
    native = str(path)
    if native.startswith("\\\\?\\"):
        return path
    if native.startswith("\\\\"):
        return Path("\\\\?\\UNC\\" + native[2:])
    return Path("\\\\?\\" + native)


def contents(root):
    return {p.relative_to(root): p for p in root.rglob("*") if p.is_file()
            and p.suffix != ".pyc" and not IGNORED.intersection(p.relative_to(root).parts)}


def install(parent):
    parent = parent.expanduser().resolve()
    target = parent / NAME
    if target == SOURCE or SOURCE in target.parents and target.relative_to(SOURCE).parts[0] in ROOT_FILES:
        raise ValueError("Choose a destination outside the distributed files.")
    source = io_path(SOURCE)
    dest = io_path(target)
    if dest.is_symlink() or (dest.exists() and not dest.is_dir()):
        raise ValueError(f"Destination is not a regular directory: {target}")
    included = [source / name for name in sorted(ROOT_FILES) if (source / name).exists()]
    for required in ("SKILL.md", "CATALOG.md", "scripts/review_pocket.py", "skills/binder-gauntlet/SKILL.md"):
        if not (source / required).is_file():
            raise ValueError(f"Incomplete distribution: missing {required}")
    if dest.exists():
        expected = {}
        for item in included:
            if item.is_file():
                expected[Path(item.name)] = item
            else:
                expected.update({Path(item.name) / key: value for key, value in contents(item).items()})
        actual = contents(dest)
        if expected.keys() != actual.keys() or not all(filecmp.cmp(path, actual[key], shallow=False)
                                                        for key, path in expected.items()):
            raise ValueError(f"A different copy already exists at {target}. Preserve it or choose another destination.")
        print(target)
        return
    parent_io = io_path(parent)
    parent_io.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=parent_io) as temp:
        stage = Path(temp) / NAME
        stage.mkdir()
        for item in included:
            if item.is_dir():
                shutil.copytree(item, stage / item.name, ignore=shutil.ignore_patterns(*IGNORED, "*.pyc"))
            else:
                shutil.copy2(item, stage / item.name)
        stage.rename(dest)
    print(target)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--agent", choices=LOCATIONS, help="Host that will discover the skills")
    group.add_argument("--dest", type=Path, help="Explicit parent skill directory for any harness")
    parser.add_argument("--project", type=Path, help="Install into one project's discovery directory")
    parser.add_argument("--skill", choices=[NAME], help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.dest is not None and args.project is not None:
        parser.error("Use --project with --agent, or pass the full parent directory via --dest.")
    if args.agent:
        user_path, project_path = LOCATIONS[args.agent]
        parent = args.project / project_path if args.project is not None else Path.home() / user_path
        if args.agent == "deepseek-harness" and args.project is None and os.getenv("DSH_HOME"):
            parent = Path(os.environ["DSH_HOME"]).expanduser() / "skills"
    else:
        parent = args.dest
    try:
        install(parent)
    except (OSError, ValueError) as exc:
        parser.exit(2, f"Install failed: {exc}\n")
