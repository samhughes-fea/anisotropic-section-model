"""Write docs/d/D8_tracker.md from the repository's GitHub issues.

    python scripts/tracker.py            # fetch and rewrite the page
    python scripts/tracker.py --check    # exit 1 if the API cannot be reached

The docs workflow runs it before the build, so the published tracker shows the
issues as they were at that build. It reads ``GITHUB_TOKEN`` when set (higher rate
limit) and needs nothing else. If GitHub cannot be reached, the committed page is
left as it is and the build goes on.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PAGE = ROOT / "docs" / "d" / "D8_tracker.md"
REPO = os.environ.get("GITHUB_REPOSITORY", "samhughes-fea/anisotropic-section-model")
API = f"https://api.github.com/repos/{REPO}/issues"


def fetch(state: str) -> list[dict]:
    out: list[dict] = []
    headers = {"Accept": "application/vnd.github+json", "User-Agent": "asm-docs-tracker"}
    token = os.environ.get("GITHUB_TOKEN")
    if token:
        headers["Authorization"] = f"Bearer {token}"
    for page in range(1, 11):
        url = f"{API}?state={state}&per_page=100&page={page}&sort=updated&direction=desc"
        with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=30) as resp:
            batch = json.load(resp)
        out.extend(i for i in batch if "pull_request" not in i)
        if len(batch) < 100 or state == "closed":  # the closed list is capped at the latest 100
            break
    return out


def _cell(text: str) -> str:
    return text.replace("|", "\\|").replace("\n", " ").strip()


TYPES = {"bug", "enhancement", "documentation", "maintenance", "dependencies", "question"}


def _types(issue: dict) -> str:
    return ", ".join(sorted(lb["name"] for lb in issue["labels"] if lb["name"] in TYPES))


def _areas(issue: dict) -> str:
    return ", ".join(sorted(lb["name"].split(":", 1)[1].strip() for lb in issue["labels"] if lb["name"].startswith("area:")))


def render(open_issues: list[dict], closed: list[dict], when: str) -> str:
    lines = [
        "# D8 · Tracker",
        "",
        "GitHub Issues is the one live tracker for this repository: it holds the",
        "discussion, labels, assignees and the pull requests that close each issue. This",
        "page is a snapshot of it, written by `scripts/tracker.py` when the site was built.",
        f"Snapshot: {when}. Live list: [issues]({'https://github.com/' + REPO}/issues).",
        "",
        f"## Open ({len(open_issues)})",
        "",
    ]
    if open_issues:
        lines += ["| Issue | Title | Type | Areas | Updated |", "|---|---|---|---|---|"]
        for i in sorted(open_issues, key=lambda i: i["number"]):
            lines.append(
                f"| [#{i['number']}]({i['html_url']}) | {_cell(i['title'])} | {_types(i)} | "
                f"{_areas(i)} | {i['updated_at'][:10]} |"
            )
    else:
        lines.append("No open issues.")
    recent = sorted(closed, key=lambda i: i.get("closed_at") or "", reverse=True)[:30]
    lines += ["", f"## Recently closed ({len(recent)} most recent)", ""]
    if recent:
        lines += ["| Issue | Title | Closed |", "|---|---|---|"]
        for i in recent:
            lines.append(f"| [#{i['number']}]({i['html_url']}) | {_cell(i['title'])} | {(i.get('closed_at') or '')[:10]} |")
    else:
        lines.append("None.")
    lines += [
        "",
        "Defects are recorded in the bug log (D6) and features in the feature log (D7)",
        "of the [D manual](index.md); an issue links to its entry.",
        "",
    ]
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true", help="fail if GitHub cannot be reached")
    args = parser.parse_args()
    try:
        open_issues, closed = fetch("open"), fetch("closed")
    except Exception as exc:  # network, rate limit, no access
        print(f"tracker: GitHub not reached ({exc}); keeping {PAGE.relative_to(ROOT)}")
        return 1 if args.check else 0
    when = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    PAGE.write_text(render(open_issues, closed, when), encoding="utf-8")
    print(f"tracker: wrote {PAGE.relative_to(ROOT)} ({len(open_issues)} open)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
