# 101. Ops carry their own crossing proofs (PF2597)

Status: 12-10, design ruled OK (coordinator, conditions below); slice 1 built (area-cross-proof-1-1). Row PF2597 (tier P), option (c) of PF2575, in the shape
PF2574 names for the offset gate. Measured need: a check-side `cross_new` (every pair with a new
or moved face) costs a median 3.2x the Feature check and up to 49x (PF2575's figures), and on
these bodies the cost sits in a new face against the faces it shares an edge with. Until this
lands, Feature stays at the pin's level (no face-pair test) and Full at save and export catches
crossings.

## The question a proof answers

The check's face-pair question (`scx_check::cross`, research 74 §3.3): do two faces of one body
meet anywhere other than along what they share, deeper into both than the pair's coincidence
reach `allowed = coincidence_reach_3d(res, acc_a, acc_b, size)`? A proof of a pair is the answer
"no" to exactly that question at exactly that reach, reached by the op from what it built and
handed to the check. A proof never says "yes": an op that finds a crossing refuses. A pair with
no proof is asked as it is today.

## Which ops can prove which pairs, from construction alone

### Booleans (scx-boolean): every pair, but for three named kinds

The Boolean answers the face-pair question for every pair of operand faces whose boxes meet
before it builds anything. Stage 4 (`faceface`) intersects each such pair of faces, one from each
operand, over their uv boxes at the same coincidence reach the check uses. It keeps every
piece inside both faces as a section, and every section becomes an edge that bounds the kept
pieces. Every result face is a piece of one operand face, on the same surface (`Changes`
lineage: `Origin::Operand(op, Face(g))`).

- **A piece of `fa` (operand a) against a piece of `fb` (operand b).** `fa ∩ fb` is the set of
  sections, lying pieces and touches stage 4 found. Each section inside both pieces is an edge
  of both. So the pieces meet only on their boundaries, and nothing crosses. Proved: `Met`.
- **Two pieces of faces `g`, `h` of one operand.** The pieces are subsets of `g` and `h`, on the
  same surfaces. `g` and `h` are a pair of a body that was itself checked (the base, or a maker's
  result: the same induction PF2575 took for untouched pairs). So the pieces meet only where
  `g` and `h` met, on what they shared. Proved: `Inherited`.

Unproved, asked by the check:
- a pair stage 4 answered by the sampled method (`FaceFace::sampled`, `general::intersect_sampled`);
- a face with more than one origin (kept faces of two operands on one surface, merged), or one
  whose surface differs from its origin's;
- a pair stage 4 never asked because the operand boxes did not meet, but the result faces'
  boxes, grown as the check grows them, do. This should be empty. It is kept as a guard, not
  assumed.

### Blends (scx-blend): the room check's pairs, and a round against its supports

**(1) The room check's far pairs: not a proof (coordinator condition 1).** BL40's room check
(`room.rs`) asks the check's crossing test on each new blend or fill face against every face
its box meets that shares no vertex with it. It asks through `faces_cross_pairs`, which runs
`cross::run_pairs` with `touch` off: it never asks whether two shells touch, which Feature's
face-pair test does (`touch` on), and its budget is the pass's, shared differently. An answer
to a different question is not a proof for the check, so these pairs are left to be asked.
They are the non-adjacent pairs, the cheap ones (PF2575: 1.04x).

**(2) A tube round against a face kept clear of its spine (rolling ball).** A round of constant
radius `r` whose surface is a closed-form tube about a spine is a cylinder (the spine is its axis
segment), a torus (an arc of its core circle) or a sphere (its centre). Every point of the face
lies at exactly `r` from the spine point of its own section. Let `S` be the other face's surface.
If every spine point over the face's span is at least `r - allowed` from all of `S`, then a
point of the round lying on `S` lies where `S` reaches at most `allowed` into the ball. The
surfaces part by no more than the reach there, which is a contact, not a crossing (the check's
own strip rule). The round's supports are kept clear by construction: the spine is the offset
of each support by `r`. For a plane, a cylinder, a cone, a sphere or a torus, the offset distance
is the global distance from the surface (closed-form foot), so it also holds away from the rail.

This proof is **checkable from the two surfaces alone**, so it is not carried by the op at
all: the check proves it itself (`scx_check::rolled`) on every asked pair that shares an edge
(one shell, so the shell-touch question does not arise), from the tube's spine over its box
and the other surface's closed form. Nothing the op says is trusted for it (condition 3). A certified lower bound on
`dist(spine(t), S)` over the span uses the support's closed-form distance and interval bounds in
`t`. It is a few dozen interval evaluations. The check asks pairs with an SSI, bands and strips,
from 0.01 G to 32 G a pair. Taken as: `Taken::Tube`.

The margin `m` is `WITHIN` (1/16) of the pair's coincidence reach with no accuracy joined: the
least reach the check could ask the pair at, and a sixteenth of it, so a surface that dips
inside the ball by that much parts from the tube by far less than the reach.

Unproved for blends in slice 1, asked by the check:
- a round whose surface is a net (variable radius, NURBS supports, chamfers, mitre seams);
- a round against a NURBS or procedural support (no closed-form global distance);
- the end faces and the neighbours across a rail's end (BL28 holds them as an invariant, asserted
  in debug builds only, and that is not a proof);
- the faces one pass makes against each other (a corner's fill against its rounds, two rounds of
  a turn);
- a trimmed support against its other neighbours. The support is a subset of its old self only
  where the pass trims it, not on rollover, fill past a rim or overflow. A per-route statement of
  that subset is a later slice.

### Other ops

Offsets and shells already have a cross gate (PF2570; PF2574 carries its pairs in this same
shape). Makers' results are the base of the induction. Their pairs are asked whole, as today.

## What the proof value looks like

In scx-brep, beside `UseProof` (one module, `cross_proof.rs`):

```rust
/// Face pairs of one body an op proved do not cross (research 101).
pub struct CrossProof {
    of: Brep,                      // the body the pairs were proved on (a cheap clone)
    pairs: BTreeMap<(FaceId, FaceId), CrossWhy>,   // lower id first
}
pub enum CrossWhy { Met, Inherited }   // Tube is the check's own (Taken::Tube)
```

- **Bound to its values.** It holds the body it was proved on. The check reads
  `body.changed_since(&proof.of)`. A pair with a face that differs, or that sits at an edge or
  vertex that differs (`touched_faces`, the set PF2575 factored out), loses its proof and is
  asked. A proof handed to the wrong body proves nothing, so a stale proof costs work, never a
  wrong verdict.
- **Sampled.** A pair whose answer rests on a sampled method carries no proof. No new Owed kind
  is needed.
- Ops return it in a new field of each op's output, next to `Done` (for the Boolean, a
  `boolean_proved` variant that returns `(Done, CrossProof)`), so the 198 `Done::new` callers do
  not change. Moving it into `Done` itself is PF2574's call, and the shape is the same either way.

## How the check takes it

- `scx_check::check_since(body, base, cross: &[CrossProof], cx, scope)`, PF2575's entry with the
  proofs added. Under `Scope::Feature` it asks the face pairs `pairs_since(body, base)` (a face
  that differs from the base) **less the pairs a live proof covers, and less the pairs the tube
  lemma decides**. Under every other scope it is `check`: Full is unchanged in slice 1 (taking
  proofs under Full is PF2574's use, left to it).
- `scx_check::pairs_taken(body, base, cross)` gives the pairs asked and the pairs taken, each
  with why (`Taken::Proof(CrossWhy)` or `Taken::Tube`), for a census and the tests.
- The harness keeps Full without proofs (rig and difftest verdicts), so any wrong proof shows up
  as a Full finding that the Feature-with-proofs run missed. That gives a test: on every built
  rig case, Feature-with-proofs must find at least what Full finds among the pairs Feature asks.

## Order of slices

1. The check side (built): `CrossProof`, `check_since` with proofs and `pairs_taken`, and the
   tube lemma (`rolled`) for a line spine against a plane, cylinder or sphere, a circle spine
   against a plane, sphere or cylinder, and a point spine against any surface. Measured on the
   13 PF2575 cases: Feature, Feature + cross_new, and Feature + cross_new less what is taken.
2. The Boolean's `Met` and `Inherited` proofs (stage 4's answered pairs, carried out of `staged`).
3. The blend's corner pairs (a round against a round or a fill it meets at a corner): the
   slice 1 figures put the fillet cases' cost there. Later: net rounds (a certified fit to the
   canal surface is owed first), and the trimmed-support subset per route.

## Figures to beat (PF2575, check-only G instructions:u)

Median Feature + cross_new / Feature is 3.19x. With every edge-sharing pair dropped it is 1.04x.
The proofs above aim at the edge-sharing pairs. The target is that median near 1.04x, without
dropping any pair unproved.

## Slice 1 figures (12-06, check-only G instructions:u, best of 3, release)

Feature is `check` under `Scope::Feature`. "+ cross_new" is Feature plus PF2575's
`faces_cross_since` (every pair with a face that differs from the base). "less taken" is
`check_since` with no op proofs: the same pairs less what the tube lemma takes. Pairs is the
count `pairs_since` gives; Tube is how many of them the lemma took.

| case | Feature G | + cross_new / Feature | less taken / Feature | pairs | Tube |
|---|---|---|---|---|---|
| booleans 1107 hub with nine blades #30 | 0.634 | 43.58 | 43.57 | 30 | 0 |
| booleans 114 coincident wall #6 | 0.005 | 1.03 | 1.03 | 2 | 0 |
| booleans 3455 64 pegs #192 | 2.181 | 1.56 | 1.57 | 9072 | 0 |
| fillets 23831 #5 | 0.009 | 1.25 | 1.24 | 34 | 3 |
| fillets 23831 #8 | 0.158 | 33.07 | 29.13 | 59 | 13 |
| fillets 4365 chain ending at boss #3 | 1.229 | 1.79 | 1.79 | 67 | 24 |
| fillets 851 arc and upright #3 | 1.898 | 2.14 | 2.14 | 18 | 5 |
| fillets 851 top front and upright #3 | 0.030 | 7.50 | 7.50 | 18 | 5 |
| fillets 851 top front then upright #3 | 0.448 | 4.17 | 2.27 | 27 | 9 |
| fillets cov pocket floor #3 | 0.032 | 1.20 | 1.17 | 56 | 24 |
| fillets peg concave r3 then front #3 | 0.717 | 20.20 | 20.19 | 28 | 4 |
| fillets peg rounds together r2 #2 | 0.010 | 3.17 | 3.17 | 11 | 2 |
| fillets peg rounds together r2 #5 | 1.536 | 12.71 | 12.66 | 25 | 6 |

Median 3.17x -> 2.27x, worst 43.58x -> 43.57x. Summed over the 13 cases, 78.7 G -> 77.1 G
against 8.9 G of Feature: the lemma takes 95 pairs but saves 2%. The median moves only
because one case (851 top front then upright) crosses it. Op cost is unchanged: slice 1 has
no op code.

**Where the cost is (one pair at a time, the check's work units).** The tube lemma takes the
cheap pairs, a round against a flat or a cylinder support. The dear pairs are pairs whose
surfaces truly cross along the edge they share, so no distance bound can settle them:
- a round against another round or a fill at a corner (Cylinder x Cylinder, Torus x Cylinder,
  Cylinder x Procedural, Procedural x Sphere): 851, 4365, the pegs, 23831;
- a round against a NURBS support: the pegs;
- in 1107, the hub's cylinder against each blade's cylinder (9 pairs, 0.37 to 0.95 s each):
  pairs stage 4 answered. These are what slice 2's `Met` takes.

So slice 2 (the Boolean) should take the worst case. The fillet cases need the blend to
carry what it already knows of the round-round and round-fill pairs at a corner. That is
slice 3, no longer "only if the figures call for it".
