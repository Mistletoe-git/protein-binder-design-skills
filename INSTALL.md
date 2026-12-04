# Install from the repository link

Give a coding agent the URL of **this repository** and ask it to install Protein Binder Design in the current project. The URL identifies the complete distribution. An agent can read this file via the repository's README and carry out these steps with its normal filesystem and shell permissions.

> Install the Protein Binder Design skill from REPOSITORY_URL into this project for the harness we are using. Follow INSTALL.md in that repository. Verify the single installed entry point and run the offline 1RSU example.

## Agent installation procedure

1. Resolve the destination project to an absolute path **before** changing directory. For a user-wide installation, use that scope only when requested.
2. Clone the supplied repository once into a fresh temporary directory, or extract the repository archive already supplied by the user. For a GitHub folder link, clone the owner/repository URL, check out its indicated revision and then enter the linked subdirectory. For a GitHub repository home-page link, use the default branch and start in the clone root. Locate this file beside the top-level `SKILL.md` and `tools/install_skill.py`.
3. From that root, run the installer for the current host. Substitute the absolute project path. The installer uses Python 3.10+ and the standard library.

```sh
python tools/install_skill.py --agent codex --project "/absolute/path/to/project"
```

Use `claude-code`, `deepseek-harness` or `opencode` in place of `codex` for those hosts. For any other harness use `python tools/install_skill.py --dest "/absolute/path/to/its/skills"`. For a requested personal install, omit `--project`.

4. The installer prints **one directory**. Check for `SKILL.md`, `CATALOG.md`, `scripts/review_pocket.py` and `skills/binder-gauntlet/SKILL.md` there. From the printed directory run the following, using a fresh output location outside the installed skill.

```sh
python scripts/review_pocket.py --out "/absolute/path/to/new-1rsu-review"
```

5. Report the installed absolute path and the generated `index.md`. If a host caches its skill list, reopen its project or session before invocation. All module paths are resolved within this install. Existing, edited installations are protected. Choose a separate destination or preserve and move the existing copy before replacing it.

## Manual or air-gapped install

Transfer `protein-binder-design-skills.zip` and extract it. From the extracted `protein-binder-design-skills/` directory, run the installer above with the project's absolute path. For a manual installation, copy the contents of that extracted directory, including its top-level `SKILL.md`, into `<skills directory>/protein-binder-design/`. Verify the host can read `<skills directory>/protein-binder-design/SKILL.md`. A local terminal can run the example without an agent. Computational backends have separate runtime requirements on their local cards.
