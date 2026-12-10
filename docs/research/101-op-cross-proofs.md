# 101. Ops carry their own crossing proofs (PF2597)

Status: 12-10, design ruled OK (coordinator, conditions below); slice 1 built (area-cross-proof-1-1), slice 2 built (area-cross-proof-1-2). Row PF2597 (tier P), option (c) of PF2575, in the shape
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

**Exactly which stage 4 outcomes count (condition 2), as built in slice 2
(`scx_boolean::proof`).** A result face is named by its operand face only if the build kept
it whole from that one face (in the build's `kept` map and not a merge's survivor) and its
surface equals that face's surface exactly. A named pair of pieces of A's face `fa` and B's
face `fb` is `Met` only if all of these hold:
- stage 3 paired `fa` and `fb` (`Interference::pairs`), so stage 4 answered them;
- the pair is not in `FaceFace::sampled` (no sampled answer, whatever it owes);
- no `Section` of the pair has `sampled` set (the pin's sampled span test, BO40);
- the pair is not in `FaceFace::coincident` (any coincident answer, of either sense);
- neither face is bounded by an operand edge in `FaceFace::feet` (`Owed::NurbsEdgeFoot`),
  `ranged` (`Owed::CoincidentRange`), `runs` (`Owed::RunAlongSampled`), `retried`
  (`Owed::PinRetry`) or `undecided` (`Owed::ScxRetry`). Interference's own `feet` and
  `ranged` are folded into these by stage 4;
- neither face was read as another surface: a coincident pair whose `film` is above zero
  bans both its faces (a refit at a looser reach).

What does count: sections of closed-form pairs (exact or `near`, the edge then records the
gap), sections the general intersector traced and certified (`stated`), lying edges and touch
points. Each of these becomes an edge or a vertex of both pieces.

`Inherited`: two named pieces of one operand's faces, where that operand is one the caller
passed (`boolean_proved`: both; `boolean_all_proved`: `first`, and the tools only when every
tool is apart from the others, so the tools' body is the caller's operands side by side).
A union of a group of tools built on the way holds nothing. The balanced fold route proves
nothing. Pairs of different parts of a composed tools body have boxes apart, so they cannot
meet.

Unproved, asked by the check:
- every pair the list above leaves out;
- a face with more than one origin (a merge's survivor), or one whose surface differs from
  its origin's;
- a pair stage 3 never paired because the operand boxes did not meet, but the result faces'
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
- Ops return it next to `Done` (for the Boolean, `boolean_proved` and `boolean_all_proved`
  return `(Done, CrossProof)`), so the 198 `Done::new` callers do not change. The Boolean names
  its pairs by origin (`CrossProof::by_origin`: each face's operand face, the operand face
  pairs met, the operands whose own pairs hold), so the proof is linear in the faces, not in
  the pairs. Moving it into `Done` itself is PF2574's call, and the shape is the same either way.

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
2. The Boolean's `Met` and `Inherited` proofs (built: `boolean_proved`, `boolean_all_proved`).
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

## Slice 2 figures (12-06, G instructions:u, best of 3, release)

The three Boolean cases, with the proof from `boolean_proved` (rig `boolean`, after its
narrow and squeeze) or `boolean_all_proved` (rig `union_all`). Check-only counts; op counts
are the op call alone.

| case | Feature G | less taken / Feature, slice 1 | with the proof / Feature | taken | op G without -> with the proof |
|---|---|---|---|---|---|
| booleans 1107 hub with nine blades #30 | 0.634 | 43.57 | 1.00 | Met 18, Inherited 12, asked 0 | 1.367410 -> 1.367427 |
| booleans 114 coincident wall #6 | 0.005 | 1.03 | 1.03 | asked 2 (the coincident pair) | 0.004561 -> 0.004564 |
| booleans 3455 64 pegs #192 | 2.181 | 1.57 | 1.02 | Inherited 9072, asked 0 | 1.177944 -> 1.178763 |

Op cost rises by at most 0.07%: the proof reads what stage 4 and the build hold, plus one
surface comparison per result face. On the 13 cases, Feature + the new-face pairs less what
is taken, over Feature: median 2.14x (slice 1 2.27x, PF2575 3.17x), worst 29.13x (fillets
23831 #8; slice 1 43.57x, the 1107 Boolean). Summed, 49.0 G against 8.9 G of Feature (slice 1
77.1 G). Feature with the proof finds what Full finds on all three (nothing). Taken in all, by
why: Tube 95, Met 18, Inherited 9084. What is left is the blend's corner pairs (slice 3).

## Slice 3 design (12-06; ruled 12-06 by the coordinator: items 1 and 2 as proposed): what the blend can prove at its corners

**Where the fillet cases' cost sits, pair by pair.** Each costly asked pair of the ten fillet
cases, with the work units the check spends on it alone and how its shared edge was made
(the edge's recorded basis):

| case | pair (work) | faces | shared edge |
|---|---|---|---|
| 851 arc and upright #3 | 6 x 7 (17125) | torus round x cylinder round, both new | turn rib, sampled (`ScxRetry`) |
| | 1 x 6 (3966) | front plane x torus round | end rib, certified (Bernstein) |
| 851 top front and upright #3 | 5 x 6 (4059) | cylinder round x cylinder round | side-face turn, sampled (`SideFaceTurn`) |
| 851 top front then upright #3 | 1 x 9 (4037) | front plane x torus round | end rib, certified |
| 4365 chain ending at boss #3 | 11 x 13 (12713), 11 x 20 (6565) | boss-side cylinder x round | rib march, sampled (`RibTrace`) |
| 23831 #8 | 17 x 20 (10167) | net round x corner sphere | the section circle |
| peg concave r3 then front #3 | 0 x 1 (27223), 0 x 4 (16544) | the first pass's net round x its own supports, both old | rails (Stated) |
| | 0 x 9 (14053), 0 x 10 (7446) | the old round x new faces | rails |
| peg rounds together r2 #5 | 5 x 7 (27083) | old cylinder x new round, no shared edge | one vertex |
| | 5 x 9, 7 x 9, 8 x 9 (21914) | cylinders and torus x net round | rails |

So "round x round at a corner" is only part of it, and most of that part rests on a
sampled rib.

**What the blend proves by construction, and so carries (proposed):**

1. **`Inherited` for the faces a pass only trims.** A support that the pass cuts back to a
   rail, keeping its surface, is a subset of the face it was in the body the pass started
   from. Two such faces, or such a face and a face the pass left alone, meet only where
   their originals met. Their originals were a pair of the base, which its own check passed.
   This is the induction the Boolean's `Inherited` uses, and research 101's "trimmed-support
   subset per route". The blend names it through `CrossProof::by_origin`: each trimmed face
   has the base face as its origin, and the base is the one operand. It names only faces of
   routes that cut and never extend: a rail laid inside the face, the strip between the rail
   and the edge taken off. A face that a rollover, a fill past a rim, an overflow or crease
   run-on, an end extension or a run past a seam continues past its old boundary keeps no
   origin. Its surface must equal the original's exactly. This takes the peg r3-then-front
   case's two dearest pairs (0 x 1, 0 x 4: 43.8 k of its units) and the small old x old pairs
   elsewhere (851 4 x 5, 23831 3 x 10).
2. **`Met` for a rib traced by the general intersector and certified.** These are a round's
   end on its end face (rows `BL14h`, `BL7p`: the round met with the end face's surface) and a
   turn mitre found by `traced_mitre`. The intersector returns every branch over the two boxes
   it was given. The pair is `Met` only if all of these hold:
   - each final face's uv box lies inside the box it was asked over;
   - the answer owes nothing (`Traced::owed` empty, the certificate within `within`);
   - every branch, and every part of the rib's own branch past the rib's ends, has a pcurve
     box on at least one of the two nets that lies apart from that face's final uv box,
     grown by the check's reach. This is a box test after the draft is written, not a
     sample.

   Anything else names nothing. Today this takes the two end-face pairs (851 1 x 6 and
   1 x 9, about 4 k units each). No measured turn mitre is certified.

**Not taken, asked by the check (honest limits):**
- Ribs the march found (`RibTrace`), and those that owe `ScxRetry` or `SideFaceTurn`. The
  blend's own answer for these pairs is sampled, so it proves nothing (the "sampled" rule
  above). They are the dearest pair in 851 arc (17 k), 4365 (19 k) and 851 top front and
  upright (4 k). They become provable when those ribs are certified (tier L, certify later).
- A net round against its support, a corner sphere or a cylinder (23831 #8, peg #5). A
  canal-surface version of the tube lemma would need a certified bound between the net and
  its spine's offset, which is owed first (the "net rounds" line above).
- A new face against a face it shares only a vertex with (peg #5 5 x 7). The room check's
  answer is not a proof (condition 1).

**Expected.** Slice 3 takes roughly 48 k of the peg r3-then-front case's work and about 4 k in
each of two 851 cases. It leaves 23831 #8 (29.1x), 4365 and 851 arc at their slice 2 figures,
because their dear pairs are sampled or net rounds. The median of the 13 should move only a
little. The honest route to the rest is the rib certification and net-round rows, not this
slice.

**Cost to the op.** Item 1 reads the pass's face list, with one surface comparison per trimmed
face. Item 2 runs one box test per branch per certified rib after the draft. Both are
expected to cost well under 0.1%, measured as in slice 2.

**Tests (planned).** A trimmed support's pairs are taken, and a rolled-over support's are not.
An end-face rib's pair is taken, and is not taken once a second branch is placed inside both
faces. Feature with the proofs finds what Full finds on every rig case it is run on.

## Slice 3 as built (12-06, area-cross-proof-3-1): item 1 only

`scx_blend::blend_proved` returns `blend_with`'s result with a `CrossProof` named by origin:
a result face is named by its own face of the body given (`Inherited`) where its record is
that face's own (the same shared record), or where its surface is the same, it has as many
loops, every edge is a piece of an old edge of it (same curve and pcurve, interval inside
the old one) or a rail it shares with a rolled round of a removed edge of it, every removed
edge is such a round's, and no edge, vertex or use owes a proof. Decided after the build
from the result, the body given and `Blended::made`; no route is trusted, so a route that
extends a face, splits it, or bounds it by a rib, a spring or a crease names nothing.
`blend_with` and its callers are unchanged.

Item 2 (Met for traced end-face ribs) is not built: it needs each rib's other branches'
pcurve boxes and the boxes it was asked over carried from `cut_pieces` through `Rib` and the
writer to the final faces (a `MadeFace` field is the narrowest carrier; `Blended` has 84
construction sites).

**Figures (one host, release, check-only G instructions:u best of 3; "before" is
`check_since` without the blend's proof, "after" with it).**

| case | before G | after G | Inherited taken | op G without -> with the proof |
|---|---|---|---|---|
| fillets 23831 #5 | 0.07083 | 0.07085 | 0 | 0.059269 -> 0.059294 (+0.04%) |
| fillets 23831 #8 | 5.6215 | 5.6205 | 3 | 1.012785 -> 1.012733 (noise) |
| fillets 4365 #3 | 2.4642 | 2.4635 | 12 | 0.237191 -> 0.237241 (+0.02%) |
| fillets 851 arc #3 | 5.5211 | 5.5210 | 1 | 1.472670 -> 1.472690 (+0.001%) |
| fillets 851 top front and upright #3 | 0.25657 | 0.25652 | 1 | 0.031577 -> 0.031598 (+0.07%) |
| fillets 851 top front then upright #3 | 2.92778 | 2.92755 | 5 | 1.909556 -> 1.909586 (+0.002%) |
| fillets cov pocket floor #3 | 0.06867 | 0.06769 | 16 | 0.030894 -> 0.030940 (+0.15%) |
| fillets peg concave r3 then front #3 | 30.868 | 30.864 | 1 | 16.347492 -> 16.347472 (noise) |
| fillets peg rounds together r2 #2 | 0.04137 | 0.04105 | 6 | 0.010595 -> 0.010595 (0) |
| fillets peg rounds together r2 #5 | 30.3355 | 30.3341 | 1 | 11.154851 -> 11.154913 (+0.001%) |

The three Boolean cases are slice 2's (1107 29.88 -> 2.05 G, 3455 4.73 -> 3.51 G, 114
unchanged). Over the ten fillet cases the check falls 78.176 G -> 78.166 G (0.01%): item 1
is sound but takes almost none of the dear pairs. The design's expectation for peg r3 then
front (its 0 x 1 and 0 x 4) does not hold: face 0, the first pass's net round, is the second
round's end face (cut by a rib, not a rail) and has a use owing `VanishingNet`; face 4 keeps
an edge whose pcurve the writer rewrote. Those pairs stay asked. The op cost of building the
proof is 21-50 k instructions a call, above 0.1% only on the smallest case (cov, +0.15%,
46 k); it is paid only by `blend_proved`'s callers.

### Slice 3 measured, not landed (12-10, coordinator ruling)

Item 1 (`blend_proved`: faces a blend only trims named Inherited, decided after the build) was built and passed CI on area-cross-proof-3-1 (be003ac57c), but is not landed. On the 10 fillet cases it takes 78.176 G -> 78.166 G of check work (about 0.01%): the dear pairs are end faces cut by ribs, new faces, sampled ribs, or kept edges whose pcurve the writer rewrote, none of which item 1 can take. Building the proof costs +21 to 50 k instructions per call (+0.15% on cov). Item 2 (Met for traced end-face ribs) would take about 4 k work units on each of two 851 cases and is not built. Blend cross-proofs stop here; the Boolean proofs of slice 2 stand (1107 29.9 G -> 2.1 G, 3455 4.7 G -> 3.5 G). What would make blend proofs pay: ribs carrying their other branches' pcurve boxes and asked boxes through `Rib` and the writer to the final faces (a `MadeFace` field), worth doing only if the check on a blend becomes a real share of user time.
