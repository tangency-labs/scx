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

## Shared helpers

### Look before you write one

Before you write a function, a type or a mechanism that isn't special to your
change, see whether it exists:

1. in the crate you are in
2. in the crates it depends on, nearest first: the [API index](docs/11-api.md)
   leads to every public item of each
3. as a private function in another crate. Search for what it does (the loop, the
   formula, the words of its doc comment), not only for the name you would give it

If one does nearly what you need, find out whether the difference is meant. If it
is, say so in a comment at yours. If it isn't, use the one that is there. If you
can't tell, ask.

Some copies are meant, and stay: each feature family carries the frame it needs
([conventions](docs/07-conventions.md) §10), and a reference in `scx-testkit` stands
apart from the library it checks.

### Put it where it makes sense, not as low as it can go

A helper that more than one crate needs belongs in the lowest crate that

- knows every type it takes, without a new dependency
- can be reached by each crate that uses it
- has it as part of its subject ([architecture](docs/01-architecture.md) §1.1)

| It is about | Its home |
|---|---|
| indices, keys, hashes, errors | `scx-base`, by the four rules below |
| numbers, vectors, boxes, intervals | `scx-num`; an algorithm over them `scx-algo` |
| curves, surfaces, plane regions | `scx-curve`, `scx-surface`, `scx-planar` |
| the faces, edges and shells of a body | `scx-brep` |
| a question about a finished body | `scx-bodyq`; its volume and signs `scx-mass` |
| one operation or feature | that crate, written once and not public |

So what `scx-blend` and `scx-local` both need often belongs in `scx-bodyq` or
`scx-brep`, not in `scx-num` or `scx-base`. What only `scx-blend` uses stays there.

If you need a helper a second time, move it and use it in both places, with its
tests. If that is too much for your pull request, open an issue that names both
places.

### What goes in `scx-base`

A helper goes there when it meets all four rules:

- no geometry, tolerances or numerics
- depends on nothing else in the workspace
- needed by several unrelated crates
- settled behaviour, documented, with its own thorough tests

**Imports during migration:** new code uses `scx_base::error::{ErrorKind, chain}`
directly. The re-exports in `scx-num` are only there for crates that have not
been switched yet; once every crate has switched, the re-exports and this note
will be removed.

## Long functions

Before you add to a function that is over the 500-line `clippy::too_many_lines`
limit, or push one past it, first consider decomposing it or making it shorter:
smaller steps have a name, so they can be found, reused and tested on their own.

An urgent fix is never held up; it may take
`#[expect(clippy::too_many_lines, reason = "...")]` and an issue for the split.
A split follows the real steps of the code: a helper that needs fifteen arguments
is no improvement, and then it's better to leave the function whole and say why.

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
