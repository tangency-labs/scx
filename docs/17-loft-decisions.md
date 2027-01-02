# How a loft curves: what was decided, and why

A loft is given by its sections. Between them more than one wall is sound, so somebody has to choose.
This page lists those choices: the question, the maintainer's answer, the day, and the cases that led to
it. **Read this page before you change how a loft is spaced**, how it leaves its ends, or how it runs
along a rail. If you meet one of these cases again, the answer is here. A new case is a reason to ask
again when it shows something the page doesn't.

Sizes are in millimetres, volumes in cubic millimetres. "Circles 20, 12, 20 at 0, 16, 160" are three
circles about one axis with those radii at those heights.

## In force

| Date | Question | Answer | What stands in the code |
|---|---|---|---|
| 2026-12-31 | Where do stations go when a rail winds around a pipe at a mitre? | Take equal shares of the chord and the mitre slope for a new loft. | [`LoftRules::mitre_chords`](#a-winding-rail-at-a-mitre) |
| 2026-12-31 | How is a free loft through three or more curved sections spaced, and how do its ends leave? | As in solidcore, both, for a new loft. A saved one keeps the way it was made. | [`LoftRules::curve_spacing`, `LoftRules::cubic_ends`](#spacing-and-ends) |
| 2027-01-01 | And one whose ends leave at an angle, with a strength, square or drafted? | The same spacing, for a new loft. A saved one, by 0.11.0 too, keeps the way it was made. | [`LoftRules::curve_spacing_at_ends`](#ends-with-a-condition) |
| 2027-01-01 | What does an end's angle, or its strength, start from? | From the loft you see without it, in a new loft. A saved one keeps the way it was made. | [`LoftRules::leave_from_free`](#what-an-angle-starts-from) |
| 2026-12-31 | Does it change a loft how a section is drawn: where a circle is cut, or whether a side is one line or two? | No, in a new loft: it is made through the curves drawn whole. Where a whole circle starts can still count, [off one axis](#spacing-and-ends). A saved one keeps the way it was made. | [`LoftRules::whole_curves`](#sections-drawn-in-parts) |
| 2026-12-31 | Two rails or more run on the walls that the loft has without them, but far round it or at their own pace. What do they do to it? | Nothing, in a new loft. A saved one keeps the way it was made. | [`LoftRules::own_walls`](#rails-on-the-lofts-own-walls) |
| 2026-12-28 | One rail beside sections that lean to each other: where does the middle run? | It bends along with the sections, in every loft, with no option. | [One rail in a bend](#one-rail-in-a-bend) |
| 2026-12-24 | Is a typed angle held all along the edge? | Yes in a new loft. A saved one keeps its shape. | [`LeaveRule`](#a-typed-angle) |
| 2026-12-22 | Corners that get very narrow swell far out. Which shape is the default? | The one that keeps the typed angle. Limited is an option. | [`Swell`](#corners-that-swell) |
| 2026-12-22 | A loft to a point far to the side would pass through itself. | Build it by height. Refuse it only if it still crosses itself. | [A point far to the side](#a-point-far-to-the-side) |
| 2026-12-17 | What does a loft mean that says nothing of its joins? | The same as saying that nothing is joined. Piece by piece is an operation of its own. | [`loft_piecewise`](#no-joins-given) |
| 2026-12-16 | A loft along rails: scx's own stations or solidcore's? | scx's. | [Stations along rails](#stations-along-rails) |

## Replaced

| Date | Question | Answer then | Replaced |
|---|---|---|---|
| 2026-12-23 | How is a free loft through three or more curved sections spaced? | As scx did it: by the control points | on 2026-12-31, [below](#spacing-and-ends) |

## A winding rail at a mitre

**2026-12-31.** A rail winds round a pipe in two straight chords. The pipe has two equal end
circles and turns at a mitre. How far along a chord is the station halfway along a leg?
[The maintainer's answer](https://github.com/tangency-labs/scx/issues/3975#issuecomment-8258664558)
is halfway, with half the mitre's slope. This starts where a corner has already been found.
Finding the corner in rows 1 to 3 of [#3975](https://github.com/tangency-labs/scx/issues/3975)
is a separate question.

Seen along a leg, each point of the end circle travels along a chord, turning and scaling with
the rail. Its height at the mitre is set by the plane halfway between the two leg directions.
Take the same fraction of that height as of the chord. Turning a sloping section and moving it
as a whole can put the rail on the wall while moving the opposite side out of place.

In rows 4 and 5, each leg is 10 long, the radius is 5, the bend is 60° and each chord spans
67°. At fraction t the squared radius is 25 (1 − 2 t (1 − t) (1 − cos 67°)). Integrating gives
1,251.784. With the seam at 35.13° the earlier curves give 1,258.330 and 1,258.470.
Taking shorter steps alone leaves both too large. With the chords both give 1,251.784 at
tolerance 0.004. Outlines already pair the ends of each chord. Bisecting the pipe's legs
at the mitre brings both from 1,251.710 to 1,251.784.

**[The rule](https://github.com/tangency-labs/scx/issues/3975#issuecomment-8258750791).**
`LoftRules::mitre_chords` is on in `for_new_loft()` and off in `as_saved()`. It applies to
a single scaling rail winding between two equal circles on two straight legs. A saved loft
without it keeps the former construction. With `weighted_spacing` there is no intermediate
mitre to change. Row 4 at 35.13° then keeps its 1,568.691.

**How the circles are written.** Equal parameters on the two circles are equal angles from the rail
only where both start alike and have like weights. So a loft of curves takes the first circle, brought
onto the last one with the rail on the rail, in place of the last one as drawn. It is the same circle
to about the resolution, and what it is off goes into the loft's stated error. Without that, turning
the second circle's start alone by 1.3 in row 4 gave 1,115.848, with 3.68 for the radius of 5 at the
mitre. An outline's points are paired by its own rules, and where they don't wind with the rail it
keeps the former construction.

A rail that winds evenly by more than 135° in all is refused, as it was where both circles start alike:
the sections could have turned the other way as well. The limit is a careful choice, the same as for
other lofts that turn with a rail. It isn't measured, and it doesn't say that a wider one can't be
built. Exactly 135° is built, to within the resolution round the pipe. With the second start turned, some of those were
built before, and the ones we saw were far off.

**A leg too short for its winding.** Seen along a leg of length L on which the rail winds by w,
the tube is narrowest halfway, r cos(w / 2). About that waist the wall goes on along the leg by
L − r tan(bend / 2) / cos(w / 2) where it goes on least. From nought down it crosses itself: at
a bend of 120° with 60° on each leg and a radius of 5, that is a leg of 10. The wall made is off
the true one, so the loft is refused as turning too tightly when little more is left: for curves
1.25 √(tolerance · r), 0.18 at a tolerance of 0.004 and a radius of 5, and for outlines r / 160.
Both are measured, on pipes of radius 5 at tolerances from 0.0003 to 0.1.

## Spacing and ends

**The question.** A loft goes through its sections one after the other. How long it takes from one to the
next decides how the wall curves in between. scx took the distance between the sections' control points,
solidcore takes the distance between points on their curves. The two differ for arcs, whose control points
lie off them. And where a loft through three sections, given curve by curve, would dip behind its end,
solidcore lets that end leave by a cubic and scx did by a quadratic.

**2026-12-23, replaced.** The answer was to keep scx's spacing. Solidcore's spacing taken alone then broke
28 lofts that built before or should have: necks pinched shut, or refused. One of the cases was circles
12, 10, 3 at 0, 0.3, 30, whose volume was 1,006.9 with the circles drawn whole and 855.5 with each in three
arcs.

**2026-12-31, in force.** Asked again, because walls that run back or through themselves are now made again
from section to section. With that, and with both of solidcore's rules, all 28 are built and stay open.
The maintainer's answer: solidcore's spacing **and** its ends, for new lofts, because scx's own rules make
wrong geometry. A saved loft keeps the way it was made.

The cases:

| Case | By control points | By the curves |
|---|---|---|
| circles 20, 12, 20 at 0, 16, 160 | 40,923.765, a neck 0.52 wide where 24 is drawn | 116,156.349, 24 wide |
| circles 20, 14, 18 at 0, 152, 160 | 37,221.923, a neck 0.14 wide where 28 is drawn | 133,806.714, 28 wide |
| circles 20, 10, 20 at 0, 5, 40, an ordinary loft | 17,876.631, 13.8 wide | 16,624.367, 12.2 wide |
| circles 20, 16, 20 at 0, 8, 160 | 45,279.915, 3.3 wide | 42,972.987, 1.9 wide |
| one stack of circles on one axis, drawn whole and in thirds | up to 2.8 times the volume | the same, in all 13 stacks tried |

In the third case both are sound. That is why this is a choice and not only a repair.

"As in solidcore" holds for ordinary lofts like the third and the fourth. In the first two solidcore's own wall
swings past its sections, and it doesn't give the figures of the column "By control points". scx's figures
there, by the curves, are right.

**Known when it was decided**, and no reason to ask again by itself:
- 15 of 1,302 trial lofts given curve by curve get thinner than a tenth of the drawn width, as in solidcore.
- Some sound waists get narrower, as in the last two rows of circles.
- A wide thin flange right under an end is refused, as before.

**In the code.** `LoftRules::for_new_loft()` asks for both, and for `whole_curves` ([below](#sections-drawn-in-parts)), `LoftRules::as_saved()` for none of them. There is no
default, so that nobody gets one of them by leaving something out. Each can be asked for by itself, for a
loft made by solidcore for example. Two spacings together are refused by every operation that takes rules,
before it looks at the sections.

**To make a saved loft again**, start from `as_saved()` and ask for the rules that are stored with it, and
for no others. A rule that isn't stored is off. Never take one from another: that `curve_spacing` is stored
says nothing of `cubic_ends` or `steady_halves`. So store all of them with every loft. In version 0.11.0
`curve_spacing` was for free ends alone, and it was stored with lofts whose ends have a condition too. Those keep the
spacing by the control points: what they lack is [`curve_spacing_at_ends`](#ends-with-a-condition), which must
not be given to them.

They are for closed sections on parallel planes, the spacing with free ends and
[with conditioned ones](#ends-with-a-condition). Sections of straight lines keep their
spacing. Rails (but for [the walls they are compared with](#rails-on-the-lofts-own-walls)), given stations, motions, corners, points, leaning planes and surface lofts are not touched.
An open surface loft of degree 2 keeps the degree it is asked for.

**How a section is written.** With `curve_spacing`:
- All the weights of a section times one number are the same curve, and the same loft. Solidcore spaces them
  alike but fits them as written: with quarter circles of 20, 10, 20 at 0, 5, 40 and factors of 1, 2, 3 it gives
  23,859.480 in place of 16,624.367, and with 1, 0.62, 1 nothing.
- Weights of which the least and the greatest are alike to a part in 1e12 are none, wherever the section starts, and the section is spaced by its control points. This is a
  jump. The poles of those quarter circles with weights of 1 throughout give 18,967.695, and with a middle
  weight of 1 + 2e-12 they give 17,891.047. Solidcore gives the same two and jumps at any difference, 1e-13
  included. An edit of a weight too small to see can therefore change the wall.

**Two whole circles.** The rules say nothing about a loft through two sections, but they do change how the wall
alone between two whole circles (`loft_uncapped`) is written. It is a cone with either of the two new rules or `whole_curves` and with no rule at all, and
a spline when only an older rule such as `steady_halves` is stored, because those lofts were written so. The
shape is the same.

**Circles off one axis** give another wall when they start elsewhere, and by these two rules alone also when they
are cut into another number of arcs.
The spacing is a mean over points round the sections, the joint before the start counts twice in it, and the points
go by the arcs. That is solidcore's rule, kept with the rest of its spacing. On one axis every point gives the same,
so it makes no difference there. Circles 20, 10, 20 at 0, 5, 40, the middle one moved by (8, 3), each in quarters:

| First quarter from | By control points | By the curves, as in solidcore |
|---|---|---|
| 0 degrees | 18,743.553 | 17,818.196 |
| 90 degrees | 17,923.579 | 17,341.842 |
| 180 degrees | 18,457.946 | 17,649.414 |
| 270 degrees | 18,889.560 | 17,905.767 |

All begun at 0 degrees, by the curves: whole 17,341.842, halves 17,905.767, thirds 17,820.830, quarters 17,818.196,
sixths 17,698.569. Solidcore gives the same volume in every one of these cases. With `whole_curves` all of them give
the 17,341.842 of the whole circle. Where a whole circle starts still counts: begun at 90, 180 and 270 degrees it gives
17,649.414, 17,905.767 and 17,818.196. That is open.

### Ends with a condition

**The question.** An end may leave at an angle, with a strength, square or drafted. Is such a loft spaced by points
on the curves too? And what of one that only holds together by the control points?

**2027-01-01, in force.** Yes, as in solidcore, for a new loft. It has a rule of its own,
`LoftRules::curve_spacing_at_ends`, which counts together with `curve_spacing`: `for_new_loft()` asks for it,
`as_saved()` doesn't, and it isn't among the rules that 0.11.0 stored. A wall that folds, crosses
itself, comes back through an end or turns too sharply for an edge, so spaced, is refused by name, also where the
other spacing gives a wall: it never falls back on the control points. As without the rule, a wall that would leave
the space between the end planes is first taken by the planes' heights, without a word, and then tested. Solidcore
refuses a conditioned wall that folds too.
A saved loft keeps the way it was made. Circles 20, 10, 20 at 0, 5, 40, the middle one 3 off the axis and both ends
square of order 2, were 28,286.149 in 0.11.0 and are so again by its stored rules; new, the wall crosses itself
and is refused.

**Square and drafted ends of order 1.** Where such a wall, spaced by its curves, runs through itself or back through
an end section, no solid has it, and it is made again as a wall between free ends is: cubics from section to section at
the planes' heights, the ends held as asked. Solidcore refuses these. The new wall is taken only where it is proved to
rise from the first section to the last, as one between free ends always does; otherwise the loft is refused for what
the first wall was. A held end that goes more than some three to four times as far as the gap to the next section runs
past that section and back, and a body that overshoots so isn't what was asked for. In mm³, by hand:

| Circles | Ends | Made again |
|---|---|---|
| 20, 6, 18 at 0, 144, 160 | first one square | 93,110.904 |
| 10, 14, 20 at 0, 36, 40 | both square | 18,443.602 |
| 20, 12, 20 at 0, 10, 40 | first one square, weight 2.5 | 32,009.181 |
| 20, 6, 18 at 0, 1, 10 | first one square | refused, `BackThroughEnd` |
| 20, 6, 18 at 0, 4, 40 | first one square | refused, `BackThroughEnd` (made again it would run back by 0.15) |

Whether a wall runs through itself is read from the answer of the proofs that look for it, those that refused the loft
before. So the volume jumps where a wall is first found to. A square end of order 2 or 3 is not made again. An end at
an angle or with a strength [turns the free wall](#what-an-angle-starts-from), made again or not.

Walls alone (`loft_uncapped`) have no end faces, so a wall that comes back through an end circle's plane may cross
nothing, and keeps its own shape, as it was built before. For circles 20, 12, 20 at 0, 10, 40 with the first end square,
weight 2.5, the walls alone dip 0.33 below the first circle and have 5,263.407 mm²; the solid's wall has 4,520.505 mm².
Where the walls themselves cross, both are made again and are the same.

Circles 20, 10, 20 at 0, 5, 40, in mm³. By hand, apart from any kernel, the new column is the same to every digit shown:

| First end | By control points | By the curves |
|---|---|---|
| strength 1.2 | 19,031.916 | 17,998.965 |
| 10 degrees | 18,100.978 | 16,785.336 |

A square of 20 with sides bowed in by arcs of radius 26, to circles of 5 and 8 at 20 and 35, with 15 and 30 degrees
held at the control points, has 5,513.317887 and 5,513.323552, and solidcore saves the second.

**Known when it was decided**, and no reason to ask again by itself: some lofts that were built are refused now.
Circles 12, 10, 3 at 0, 0.3, 30 with 10 degrees at the first end gave 496.728 drawn whole and 313.731 in thirds, and
by the curves the wall runs through its own axis. Fewer that were refused are built now.

### What an angle starts from

**The question.** An angle turns the direction in which the loft leaves its end section, a strength scales how fast. But
the free loft isn't always the plain skin: where that would dip behind an end section its end leaves toward the
neighbour instead, and a wall that still runs through itself is made again by the planes' heights. Do the angle and
the strength start from the loft you see without them, or from the skin before any of that?

**2027-01-01, in force.** From the loft you see, in a new loft, whichever way that one was made:
`LoftRules::leave_from_free`. Solidcore starts from the skin nobody sees, and so do lofts saved without the rule. There
the arrow shown at the end and the body disagree, and an angle of almost 0 jumps to another loft. Circles 20, 36, 37 at
0, 5, 10, in mm³, the new column by hand too:

| First end | From the plain skin | From the loft you see |
|---|---|---|
| free | 36,242.382 | 36,242.382 |
| 10 degrees | refused | 36,889.395 |
| -10 degrees | 40,495.152, dips 0.98 below the first circle | 35,608.952 |
| strength 1.2 | 39,916.159 | 36,167.010 |

- A loft saved before the rule existed keeps its original reference for angle and strength. It is made again by
  `as_saved()` with each stored rule asked for by itself. A missing `leave_from_free` stays off, even where
  `curve_spacing_at_ends` is on. A new loft starts with the free wall as built and stores that choice.
- No angle and a strength of 1 at both ends are the free loft itself.
- A free wall made again by the heights is turned in the pieces beside the end sections, and the others stay as they are.
  It is taken only where it is proved to rise from the first section to the last still, as with square ends. Circles 10,
  14, 20 at 0, 152, 160 have 97,026.619 with 10 degrees at the first end, and were refused before.
- A loft that is refused with free ends is refused for the same reason with an angle.
- What can't be had is refused by name: an angle that turns the wall down behind its section
  (circles 5, 20, 8 at 0, 0.5, 10 with 10 degrees), or one after which a wall made again isn't proved to rise from
  section to section still. By hand, with -10 degrees at the first of circles 20, 36, 37 at 0, 0.5, 10 that wall goes up
  to 0.77, 0.27 past the second circle, and comes down to 0.47 before it rises again. It overhangs there and doesn't
  cross itself, so the refusal (`LeaveFolds`) says that the rise isn't proved, not that the loft would run through itself.
- Where moving a section makes the free loft jump, one with an angle jumps with it.
- Surface lofts don't change: their free wall is never made again.

## Sections drawn in parts

**The question.** A side drawn as two lines, an arc cut by a smooth vertex or a circle drawn as four arcs is the
same curve as the whole one. Should it give the same loft? On 2026-12-21 the answer was to keep solidcore's, where
it doesn't, until there was a design of its own for it. Issue 1497 and pull request 2920 are that design.

**2026-12-31, in force.** Yes. In a new loft neighbouring lines of one line, and arcs of one circle or one ellipse,
are put together before the sections are matched, and the body is the one through the sections drawn whole, with the
spacing and the ends above. Every part keeps a face of its own, but where the wall has no area and so no face.
Each is a plane or a piece of the skin by its own corners and edges: of a wall twisted by a hair a short part can be a
plane where the rest is not.
A saved loft keeps the way it was made.

This leaves solidcore on purpose in three cases:

| Case | Solidcore | A new loft |
|---|---|---|
| circles 20, 40, 41 at 0, 1, 2, begun on the x axis, or at 45 degrees | 8,805.675, or 8,743.184 | 8,805.675 |
| circles 20, 10, 20 off one axis, as above, whole, or in quarters | 17,341.842, or 17,818.196 | 17,341.842 |
| a square of sides bowed in by 2 to a circle, the sides whole, or cut in the middle | 3,539.690, or 3,548.631 | 3,539.690 |

In the first case scx compares the wall with the one at the planes' heights where it would leave the space between
the end planes. It did so by the control points, which turn with the place a circle starts at. With `whole_curves` it
measures the curves.

**Known when it was decided**, and no reason to ask again by itself: where the whole section gives a poor loft, the
cut one now gives it too. Squares 40, 12 and 36 wide at 0, 2 and 40 have 11,776.794 and are 0.21 wide at the
narrowest place. With each side cut at 0.4 of its length they had 16,017.367 and were 12 wide. Of 1,835 trial lofts
cut so, 35 got over a tenth narrower, 67 over a tenth wider, and 2 are refused as the whole ones are.

**Not put together:** parts of a spline, all the arcs round an ellipse in a section of segments, and open sections of
segments. In sections given curve by curve, arcs cut at other shares in one section than in the next stay apart,
because the caller pairs them. `loft_piecewise` never puts parts together. What should run to a point inside a side is held
there by a connector.

## Rails on the loft's own walls

**The question.** A rail guides one point of the sections, which goes evenly from where the rail meets one to
where it meets the next, by the shorter way. A rail that lies on the wall but goes round it at another pace,
or by the longer way, then pulls the wall off itself.

**2026-12-31, in force.** This is a repair and no choice between two sound shapes: rails that lie on the walls of
a loft say nothing against it, so it stays as it is. It has a rule only so that a saved loft keeps the body it
was saved with. The walls the rails are compared with are those of the same loft without rails, **by the
same rules**: a new loft's with its spacing and ends, a saved one's with its own.

The cases, two circles of 8 or two squares of 16, 30 apart:

| Rails | Saved | New |
|---|---|---|
| a quarter round the cylinder, side by side, stretch | 4,895.55 | 6,031.86 |
| 170 degrees round, side by side, stretch | 3,084.64 | 6,031.86 |
| 225 degrees round, past one that stays at 100 degrees | 2,002.47 | 6,031.86 |
| 2.4 and 2 sides round the prism, scale and stretch | 8,521.92 and 7,987.18 | 7,680 |

A rail counts as on the walls only if that is proved over its whole length, within the loft's tolerance. One that
leaves them for a short way between two sections guides the loft, so two rails up the prism that go 0.2 out and
back over 1.875 of its height give 7,686 and not 7,680.

Off those walls the rails guide the loft as before, but by this rule each is asked which way round it goes.

**Known, and no reason to ask again by itself:** the stretch fit widens a section only along the line between its
two rails. Two rails that swell out with a barrel and don't turn give less than the barrel (6,836.11 of
7,769.03), as in solidcore.

**Open:** by the stretch fit, two rails that turn round walls that swell give a loft that is narrower still (two
thirds of the barrel at 120 degrees, half of it at 200), because the sections begin where the first rail
meets them and the loft between them is drawn in. solidcore's is as narrow in most of them.

## One rail in a bend

2026-12-28. Two circles of radius 6 at the ends of a quarter bend of radius 40, with one rail along the
outside. The middle used to run straight from centre to centre, so the loft swelled to reach its rail and
had about 7 times the volume of the pipe. With the rail on the inside it had half the volume or was
refused. The answer is that the middle bends with the sections. It holds for all lofts, saved ones too,
because the straight middle isn't what anybody drew. Lofts between parallel sections don't change.

## A typed angle

2026-12-24. A loft leaves a square at 15 degrees and reaches a circle at 30. The wall had those angles only
at some places along each edge and drifted in between. With the square's sides bowed in by 2 the volume is
5,105.4 with the drift and 5,158.6 with the angle held. A new loft holds it at every point
(`LeaveRule::AlongEnd`), even where a very narrow corner then makes the loft fail. A saved one asks for
`LeaveRule::ControlPoints` and keeps its shape.

solidcore has turned the control points in another way since its 0.72.0 where an end holds arcs or other
curves with unequal weights. A 26 by 26 square with its sides bowed in by 3, lofted to a circle of 8 at a
height of 17, at 12 and 25 degrees, is 7,276.2 by that way and 7,086.2 by the older one. A loft whose saved
walls solidcore 0.72.0 or later made asks for `LeaveRule::ControlNormals` and keeps its shape too. It isn't
for new lofts: between its control points the angle still drifts.

## Corners that swell

2026-12-22. A 20 by 20 square with its sides bowed in by 4, lofted to a circle at 15 and 30 degrees: its
corners are only 2.8 degrees wide, and both walls at a corner can keep their angles only by running far
out. The corner edges reach 30.6 from the axis where the section reaches 10. At 4.142 the corners are
closed. The answer is to keep that shape, as the angles are what was asked for, and to offer Limited
(`Swell`), which reaches 14.2.

## A point far to the side

2026-12-22. Two equal rectangles 10 apart, then a point 40 to the side. The usual wall crosses itself. Built
by height instead, every level slice has a height of its own and the body can't cross itself. With the point
30 above the last rectangle it looks as drawn. With the point only 2 above, it swings 52 out to the other
side first. The answer is to build it all the same. One that would still cross itself or pinch to a point on
the way is refused by name.

## No joins given

2026-12-17. Two skew squares with a connector: 248,252.449 with smooth walls at the connector, 248,663.385
with a crease of 12 degrees there. The crease came from a loft that said nothing of its joins and was made
piece by piece. Saying nothing now means that nothing is joined, and gives the smooth walls. The loft made
piece by piece has a name of its own, `loft_piecewise`.

## Stations along rails

2026-12-16. A loft between rounded rectangles along rails: solidcore lays 15 sections evenly in between, scx
as many as it needs to prove how close the wall is to the rails, 20 in that case. The walls are at most
0.0042 apart, a quarter of the tolerance. scx keeps its own.
