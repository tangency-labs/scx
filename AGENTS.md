# Working in SCX

Start with the [project notes](docs/README.md). Follow the reading order there
for decisions, status and research. Use the [architecture](docs/01-architecture.md)
and [testing guide](docs/02-testing.md) for the crates you change.

## Use a frontier model

SCX is complicated CAD geometry. If you work on it with an AI model, only use a frontier
model of the higher level, such as Claude Opus, Gemini Neon or GPT Astra 6.3. Don't use a
smaller or faster model, and don't hand part of the work to one through a subagent.

A mistake in this code often gives a solid that looks right and is slightly wrong, with no
error. A weaker model can write such a change, and pass its own tests with it, without
noticing.

If you are an agent running on a smaller model, stop before you change anything, and tell
the person you work for.

## Ask when something is unclear

If you don't know how something should be implemented, or which of two behaviours
is right, ask before you build it. Ask on the issue or the pull request you are
working on, or [open an issue](https://github.com/tangency-labs/scx/issues/new)
if there is none. The maintainers will reply promptly. This goes for agents too:
ask there rather than guess.

**A decision that has been made can still be questioned.** If you have a very good
reason to think that one is wrong, whether it is in the [decisions](docs/04-decisions.md),
the design notes, an issue or a review, raise it as a question for the maintainers.
Name the decision, and show what speaks against it: a shape that comes out wrong, a
measurement, or a case it didn't consider. Until they answer, follow the decision as it
stands, and don't build against it or work around it without saying so.

A good question names the shape or the code it is about, the choices you see and
the one you would take. Carry on with the parts that don't depend on the answer,
and keep the pull request in draft while a question that could change its design
is open.

To find something to work on, and to ask for it, see
[issue tracking](docs/15-issue-tracking.md).

## Handle a seam where it is

Never solve a failure by turning a surface's seam out of the way, or by choosing the start
of a new surface so that a cut misses it. The solid doesn't depend on where a seam lies, and
another cut will meet it. Make the operation work through the seam, and test the shape with
the seam in several places. The full rule is in the
[conventions](docs/07-conventions.md#3-parameter-domains), rule 5.

## Shared helpers (`scx-base`)

Before writing a general non-numeric helper, check `crates/scx-base`. If you
find yourself writing the same helper a second time across unrelated crates,
move it to `scx-base` with thorough tests when it meets all four rules:

- no geometry, tolerances or numerics
- depends on nothing else in the workspace
- needed by several unrelated crates
- settled behaviour, documented, with its own thorough tests

**Imports during migration:** new code uses `scx_base::error::{ErrorKind, chain}`
directly. The re-exports in `scx-num` are only there for crates that have not
been switched yet; once every crate has switched, the re-exports and this note
will be removed.

## Sending a pull request for review

**Ready for review puts a PR in the review and landing queue.** A draft stays
out of the queue even when every CI check passes.

1. Keep work in progress in draft. For a design discussion, keep the prototype
   in draft and say which decision you want feedback on in the PR description.
2. When the change is tested and intended to land, record the checks you ran,
   any limitations and any prerequisite PRs. Choose **Ready for review** on
   GitHub or run `gh pr ready <number>`. If the author asked to keep it in
   draft, leave it there.
3. Say in the PR description which AI models were used to make the change, with their
   versions, and what each one did, such as writing the code, the tests or a review. Count
   subagents too. If no model was used, say so. Every PR needs this, drafts included; keep
   it up to date when a later push uses another model.
4. For a stack, mark the base ready first, then each completed dependent PR.
   They can all enter review together. The maintainers land the base first.
5. Confirm the handoff with `gh pr view <number> --json state,isDraft,url`.
   Expect `OPEN` and `isDraft: false` for a PR awaiting review.

Maintainers integrate your change with their current main on a landing branch
and run CI there. They gate the combined main before publishing it. You can
submit without waiting for GitHub's `main` to catch up. If an earlier change already landed, identify overlapping commits
and any regression tests worth retaining in the PR description.

See the [maintainer's explanation of the workflow](https://github.com/tangency-labs/scx/pull/234#issuecomment-7923399810).
