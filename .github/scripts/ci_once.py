#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""Does a pull request's run already test the commit of this push (docs/02-testing.md 8a, "Run once")?

A branch of this repository with an open pull request gets two runs of ci.yml for each push, one for the push and one
for the pull request. The push's run then leaves its suites to the other one, but only while that one waits for a runner
or goes on, and only if it is fresh: made at most EARLY seconds before the push's own run. That is a filter and does not
say which push the run was made for: one of up to EARLY seconds before passes it, and so does any later one of the same
commit (a push's run that is run again meets those). A finished run never counts, a passed one neither: it may be of an earlier push of the same commit, of a closed pull request or against an older main.
The names below, a run that is not certainly this commit's, one that failed or was cancelled, and any answer that does
not read as expected all give `twin=false`, and both run in full.

  ci_once.py REPO REF SHA PUSHED < the answer of repos/REPO/actions/runs?head_sha=SHA&event=pull_request
             PUSHED: when the push's own run was made (created_at)
"""
import datetime
import json
import sys

WORKFLOW = ".github/workflows/ci.yml"
SPECIAL = ("form-twin", "fast-mode", "sample-census")  # jobs ci.yml runs by the pushed branch's name, never for a pull request
LIVE = ("queued", "in_progress")
OLD = 6 * 3600  # seconds: GitHub can list a run that will never end as going on
EARLY = 30  # seconds the pull request's run may be made before the push's: GitHub makes the two in either order (3 s at most in 50 pairs)


def pushed_for_itself(ref):
    """A branch whose push run always runs in full: main, a request of the merge queue or a probe, a special lane."""
    name = ref.removeprefix("refs/heads/").lower()  # ci_lane.py reads these names in any case too
    return (not ref.startswith("refs/heads/") or name == "main" or name.startswith("ci/") or name.endswith("-full")
            or any(word in name for word in SPECIAL))


def when(text):
    return datetime.datetime.fromisoformat(text.replace("Z", "+00:00"))


def twin(answer, repo, ref, sha, pushed, now):
    """The id of a live, fresh pull request run that tests `sha` against main, or None; the push's run was made at `pushed`."""
    if pushed_for_itself(ref):
        return None
    runs = answer["workflow_runs"]
    if answer["total_count"] != len(runs):
        return None  # not all of them are listed
    ours = [
        r for r in runs
        if r["event"] == "pull_request" and r["path"].split("@")[0] == WORKFLOW and r["head_sha"] == sha
        and r["head_branch"] == ref.removeprefix("refs/heads/") and (r["head_repository"] or {}).get("full_name") == repo
        and any(p["base"]["ref"] == "main" and p["head"]["sha"] == sha for p in r["pull_requests"])
    ]

    if any(r["status"] == "completed" and r["conclusion"] != "success" for r in ours):
        return None  # this commit failed there, or was stopped

    def live(r):
        return (r["status"] in LIVE and (now - when(r["run_started_at"])).total_seconds() < OLD
                and (when(r["created_at"]) - when(pushed)).total_seconds() >= -EARLY)

    return max((r["id"] for r in ours if live(r)), default=None)


def main(repo, ref, sha, pushed):
    try:
        run = twin(json.load(sys.stdin), repo, ref, sha, pushed, datetime.datetime.now(datetime.timezone.utc))
    except (AttributeError, KeyError, TypeError, ValueError) as e:
        print(f"the list of runs did not read ({e!r}): the suites run here", file=sys.stderr)
        run = None
    print(f"twin={'true' if run else 'false'}")
    if run:
        print(f"run=https://github.com/{repo}/actions/runs/{run}")


if __name__ == "__main__":
    main(*sys.argv[1:])
