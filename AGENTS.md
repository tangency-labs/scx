# Working in SCX

Start with the [project notes](docs/README.md). Follow the reading order there
for decisions, status and research. Use the [architecture](docs/01-architecture.md)
and [testing guide](docs/02-testing.md) for the crates you change.

## Ask when something is unclear

If you don't know how something should be implemented, or which of two behaviours
is right, ask before you build it. Ask on the issue or the pull request you are
working on, or [open an issue](https://github.com/tangency-labs/scx/issues/new)
if there is none. The maintainers will reply promptly. This goes for agents too:
ask there rather than guess.

A good question names the shape or the code it is about, the choices you see and
the one you would take. Carry on with the parts that don't depend on the answer,
and keep the pull request in draft while a question that could change its design
is open.

## Sending a pull request for review

**Ready for review puts a PR in the review and landing queue.** A draft stays
out of the queue even when every CI check passes.

1. Keep work in progress in draft. For a design discussion, keep the prototype
   in draft and say which decision you want feedback on in the PR description.
2. When the change is tested and intended to land, record the checks you ran,
   any limitations and any prerequisite PRs. Choose **Ready for review** on
   GitHub or run `gh pr ready <number>`. If the author asked to keep it in
   draft, leave it there.
3. For a stack, mark the base ready first, then each completed dependent PR.
   They can all enter review together. The maintainers land the base first.
4. Confirm the handoff with `gh pr view <number> --json state,isDraft,url`.
   Expect `OPEN` and `isDraft: false` for a PR awaiting review.

Maintainers integrate your change with their current main on a landing branch
and run CI there. They gate the combined main before publishing it. You can
submit without waiting for GitHub's `main` to catch up. If an earlier change already landed, identify overlapping commits
and any regression tests worth retaining in the PR description.

See the [maintainer's explanation of the workflow](https://github.com/tangency-labs/scx/pull/234#issuecomment-7923399810).
