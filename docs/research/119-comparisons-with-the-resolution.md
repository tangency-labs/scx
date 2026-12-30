# 119. Every comparison with the resolution in scx-boolean

For [#1052](https://github.com/tangency-labs/scx/issues/1052): the steps of one operation disagree on two bodies that
overlap by exactly the resolution. This lists where `scx-boolean` compares a length with the resolution, which way, and
what is decided there. Nothing is changed by it. Lines are those of `4fe251feac`, paths are under
`crates/scx-boolean/src`.

## The names

- `zone`, `res`: the document's resolution, 0.00001 mm.
- `reach`, `coin`, `coincidence`: the largest of the resolution and the two accuracies, and `gamma(32)` of the largest
  coordinate past it for rounding (`Operands::coincidence`, `geom.rs:88`). Exactly the resolution is within it.
- `approx`: half the resolution. `tol`, `within`, `by` and the like are set by the caller from one of these.

So there are two rules in use. **One place** is `<=` the reach, and rounding counts towards it. **Thin** is mostly a
proved upper bound `<` the resolution, and the bound's rounding counts against it. Exactly the resolution is one place
by the first and not thin by the second. Two planes are one place at `<` the reach (`scx-ssi` `analytic/section.rs:390`),
so exactly the reach is apart there. Exactly the resolution is still one place, being less than the reach by the
rounding.

A third form is in `scx-num` and not used here: `tol::least_apart_along`, the resolution less the rounding of both
places (D190). What is thinner than that is thin, and exactly the resolution stays whichever way it was rounded.

## Where #1052 comes from

| Row | Step | What happens at 0.00001 |
|---|---|---|
| 1, 4 | `geom.rs:186`, the planes read by `scx-ssi` `analytic/section.rs:390` at the reach | the two flats are one place |
| 1, 4 | `guard.rs:477`, `:479` | the slab between them is held to the same reach, but with four times the rounding added: `ThinnerThanResolution` |
| 1 | `scx-brep` `check/geometry.rs:396` | behind that refusal stands the next: the slab's short edges are exactly the resolution long, and an edge is refused at `<=`: `ShorterThanResolution` |
| 1 | `scx-check` `gaps.rs:1586` | and behind that the Full check: an edge whose extent is `<=` its reach is a `DegenerateEdge` |
| 4 | `interference.rs:223` | the search cannot say, so the intersection is asked, and its refusal comes back |
| 2, 3 | `scx-ssi` `analytic/coaxial.rs:490` | the walls cross, the lens and the groove are built with the right volume |
| 2, 3 | `scx-check` `clearance.rs:248` | the lens's edges are apart by exactly the allowance, so the Full check leaves `EdgesWithinCoincidence` (row 2) and `EdgeAlongChain` (row 3) undecided |

Rows 2 and 3 have nothing to change in `scx-boolean`. Row 1 needs `scx-brep` and `scx-check` as well. A block made
0.00001 by 10 by 10 is refused on its own today, and one a last bit thicker is built at the origin but not 810 mm along x,
where the edge measures 0.000009999999974752. The rounding to allow is that of the edge's parameters and not only of its
points: the slab's edge from -0.00001 to 0 lies at the origin, runs over the last bit of a parameter near 10, and measures
0.00000999999999962.

## Thin or not

Each of these measures an overlap, a wall, a gap or a strip. They decide whether it stays, goes with a warning, or is
refused. "Exactly the resolution" says how a length is read that is it to the last bit.

| Where | Comparison | What it decides | Exactly the resolution |
|---|---|---|---|
| `guard.rs` `thin_at_contacts` | 477: `depth >= zone`<br>477: `depth <= ops.coincidence(None, None)`<br>479: `depth >= zone` | solid the selection drops between two faces read as one place: past the resolution but within the reach it goes with a warning, past both it is refused | thin as read, but the bound's own rounding is wider than the reach's: refused |
| `guard.rs` `thin_at_contacts` | 521: `bound < zone`<br>523: `a.nominal(more) <= ops.coincidence(None, None)`<br>534: `cap < zone` | wall left along a contact: pinched away with a warning, else refused | thin where the middle of the contact reads the wall, else not |
| `guard.rs` `thin_at_contacts` | 558: `depth < zone`<br>566: `depth >= zone` | wall at a corner's edge, or a corner dipping through a face: pinched away, else refused | not thin: refused |
| `guard.rs` `thin_at_contacts` | 257: `spread < zone` | how wide a ring's wall opens beside its touch: past it nothing is proved | not proved |
| `guard.rs` `film_at_near_touch` | 644: `depth < res.zone().mm()` | film between a ball and a post that nearly touch: refused | not thin: built |
| `guard.rs` `nearly_touch` | 686: `gap.abs() <= 4.0 * reach + feet_rounding([a, b], o)` | whether a ball and a post are near enough to be asked | asked |
| `guard.rs` `piece_within_plane` | 2113: `gap < zone` | dropped piece beside a flat | not thin |
| `guard.rs` `flat_within_wall` | 2145: `gap < zone` | dropped flat piece beside a cylinder | not thin |
| `guard.rs` `plane_off` | 2355: `bound < zone` | dropped flat piece beside a flat | not thin |
| `guard.rs` `lost_sliver` | 2913: `turn > (ka + kb) * zone + NORMAL_ROUNDING` | whether two walls turn from each other by more than a film between them can bend | not turned |
| `guard.rs` `lost_sliver` | 2936: `s.abs() <= zone`<br>2965: `bound <= zone` | film of one body between two faces, as read and as proved | thin; not where rounding puts it over |
| `guard.rs` `sheets` | 3398: `bound < zone`<br>3398: `bound <= reach` | dropped sheet beside the other body: proved thin, else the result is refused | not thin, but for the pairs of line 477 |
| `witness.rs` `on_film` | 140: `crate::guard::pair_depth(ops, [fa, face_b.id()], None) < zone` | corner of a film that made an empty result: allowed, else `EmptyRefuted` | not thin |
| `faceface.rs` `lone_lens` | 7021: `under &= upper < zone`<br>7030: `upper < zone` | dip of a rim through a flat: gone, else a crossing | not thin: a crossing |
| `faceface.rs` `lone_lens` | 7165: `x.at.distance(hold) > reach` | nothing else meets the dip |  |
| `faceface.rs` `touch_lens` | 7935: `d - 2.0 * rounding > reach` | whether a rim's dip is near enough to be a touch | a touch, then read by `lone_lens` |
| `faceface.rs` `vertex_dips` | 7315: `depth + rounding < zone` | dip of a corner through a flat: gone, else built | not thin: built |
| `faceface.rs` `edge_dips` | 7623: `gap.exceeds(zone)` | dip of an edge through a face: measured by `dip_depth`, else built | measured, if the bound has no rounding of its own; `dip_depth` (13683) then says a crossing, so it is built, unless the operands' own accuracies are as wide |
| `faceface.rs` `dip_depth` | 13676: `own < zone`<br>13683: `proved.upper() < zone`<br>13683: `g.upper() < zone` | dip of an edge between two crossings: a touch, else a crossing | not thin: a crossing |
| `faceface.rs` `spindle_pair` | 8197: `pair.apart_at_most() > zone` | two spindle tori: one surface, else crossed | one surface |
| `contact.rs` `shallow_in_own_ball` | 4046: `depth + rounding_of_copies(size_of(&[q, c])).mm() < zone` | straight edge dipping into the ball its own face lies on | not thin |
| `plane_lens.rs` `plane_lenses` | 110: `l.depth >= zone` | lens between a circle and a line in one plane: named as gone | not thin |
| `classify.rs` `read_pair` | 2282: `p.least <= reach`<br>2283: `gap <= reach` | strip between two faces with one outline (2282: two flats whose bodies lie on one side): one place, else two | one place |
| `classify.rs` `one_sided` | 2609: `self.unsure < zone` | part of a strip where two flats are not told apart | told apart |
| `clearance.rs` `reached_over` | 161: `near > ops.coincidence(a.accuracy(), b.accuracy())`<br>163: `(if asked == Asked::Left { near } else { far }) <= 2.0 * (ops.coincidence(ra, rb) + zone)` | gap that a wider record of either body reaches over: refused |  |
| `interference.rs` `decide` | 230: `gap.lower() > coin`<br>233: `gap.upper() > coin` | gap between two bodies: apart, touching, or not told | a touch |
| `weld.rs` `clipped_dip` | 473: `depth <= ops.a.resolution().zone().mm()` | dip of a ball or a ring through a flat, past the flat's rim: welded | thin; not where rounding puts it over |
| `weld.rs` `weld` | 662: `depth < -rounding`<br>662: `-depth < res`<br>668: `depth <= res` | dip of a ball or a ring through a flat, or its gap over it: welded, else left as answered | dip: thin, not where rounding puts it over; gap: not welded |
| `build.rs` `third_walls` | 636: `apart >= zone` | third wall at the end of a strip, too far off to go with it: refused | too far off |
| `build.rs` `selected` | 1550: `b < zone`<br>1571: `gap < zone`<br>1589: `b < zone` | dropped piece beside a spline or a bent face: recorded as thin | not thin |
| `build.rs` `selected` | 1739: `b < zone`<br>1740: `crate::guard::pair_depth(ops, dent.faces, toward) >= zone` | dent the result keeps open: named as thin | not thin |
| `build/lens.rs` `lens` | 1390: `gap.upper() < tol` | face bounded by two edges: collapsed. `tol` is the wider of the edges' records, at least the resolution, or beside two walls that cross as little as half of it | collapsed where a record makes `tol` wider than the resolution, else not |
| `build/lens.rs` `chain_lens` | 1574: `gap.upper() < tol` | the same with a chain of edges on one side, each edge at its own `tol` | as `lens` |
| `build/lens.rs` `crevice` | 1756: `off * (1.0 - gamma(8)) > summed + reach`<br>1803: `closed >= summed`<br>1803: `height * tilt >= summed`<br>1837: `bound < zone`<br>1860: `spread >= summed`<br>1863: `spread >= bar`<br>1908: `g < zone`<br>1915: `spread < walls_records(m, [f, across])` | crevice between two cylinders: shut, else left open | 1803, 1860, 1863: wide enough to stay open; 1837, 1908: not thin |
| `build/lens.rs` `beside_fold` | 2015: `point_curve_gap(p, s, s_over, aim, budget, stop).ok()?.upper() >= zone`<br>2027: `curve_curve_gap(&c, &over, s, s_over, aim, budget, stop).ok()?.upper() < zone` | edge beside a fold of the crevice's face | not beside it |
| `build/wafer.rs` `close` | 83: `height >= zone` | wafer under a lid: closed | stays |
| `build/wafer.rs` `close_one` | 466: `far + rounding + bound >= zone`<br>539: `far + rounding < zone` | the wafer's side and cap, with their rounding | stays |
| `build/wedge.rs` `lens_of` | 94: `width < zone` | face between two straight edges: gone | stays |
| `build/wedge.rs` `find` | 163: `w < zone` | void between two flats that meet in an edge: filled | stays |
| `build/cusp.rs` `trim` | 322: `width >= 3. * zone` | the two ends of a cusp: too wide to be one contact | 3 resolutions: too wide |
| `build/cusp/tip.rs` `thin` | 153: `n.cross(m).length_squared() <= 8. * bends * zone` | two faces lean so little that the material between them is thin | 8 bends times the resolution: thin |
| `imprint.rs` `fold_spurs` | 3135: `width < zone` | spur between two pieces of a rim: folded away | stays |
| `imprint/paired/ring.rs` `below` | 232: `h < zone` | strip beside a ring's chord: folded away | stays (D190) |
| `imprint/paired/ring.rs` `strip_spans` | 559: `zone >= strip.minor.lo` | a ring's radius is wide enough to be read | not read |
| `imprint/paired/ring.rs` `trace_gap` | 661: `end <= zone`<br>661: `on < zone` | a trace's end is at the line's, and the line is beside it |  |
| `lump.rs` `proved_thickness` | 171: `hi - lo + rounding >= zone` | lump between two flats: thin as a whole | not thin |
| `lump.rs` `span_reaches` | 238: `hi - lo - rounding >= zone` | the same, told early from its corners | not told |
| `mouth.rs` `too_narrow` | 354: `across.length() <= 2.0 * (reach + zone)` | mouth of a crevice too narrow to be cut | 2 (reach + resolution): too narrow |
| `band.rs` `through` | 197: `t.off_ball(off) <= zone` | rings on a ball: a band between a cone and the ball | on it |
| `band.rs` `bands` | 241: `apart.hi > 4.0 * zone` | the band's walls may stand 4 resolutions apart |  |
| `band.rs` `beside` | 385: `off > zone` | the ball's centre is on the cone's axis | on it |
| `curve_sweep.rs` `flat_strips` | 479: `w <= zone` | end part of a swept section, inside its neighbour: left out | left out |
| `curve_sweep.rs` `fold_strips` | 717: `r.2 <= zone` | the same for a spline section | left out |
| `stop.rs` `wide` | 1079: `slits.iter().map(\|s\| s.width).fold(0.0, added) <= zone`<br>1098: `x - at <= zone + off(i) + most`<br>1102: `(p - q).length() <= zone + off(i) + off(j)`<br>1120: `*w <= zone` | slits along a run: together thin, and which slits are one run | thin |
| `guard.rs` `encloses_volume` | 3832: `hi <= floor` | solid of the result: its volume is over the cube of the resolution, else a defect | a defect |

Two more hold no length on their own: `guard.rs:3473` refuses a weld that does not leave one solid region, and
`classify.rs:729` refuses one that is not inside its curve's box widened by the resolution and the depth.

## Handed to other crates

These call sites pass the resolution or the reach on, and the comparison is made there.

| From | To | Comparison | Exactly the resolution |
|---|---|---|---|
| `geom.rs:186`, `:216`, `:253` `closed_form*` | `scx-ssi` `analytic/section.rs:390`, two flats | distance as read `<` reach | one place |
| | `scx-ssi` `analytic/coaxial.rs:490`, two cylinders side by side, two balls, coaxial walls | depth and its rounding `<` resolution less the rounding of copies: a touch | a crossing |
| | `scx-ssi` `analytic/coaxial.rs:491`, sloped walls | depth `<=` reach: a touch | a touch |
| | `scx-ssi` `analytic/coaxial.rs:530`, `:541`, a gap between the same | gap `<=` reach: a touch | a touch |
| | `scx-ssi` `analytic/quadric.rs:402`, two cylinders that lean | depth and its rounding `<=` reach at both ends: a touch | a crossing, by the rounding |
| | `scx-ssi` `analytic/section.rs:1664`, ball and flat | bound `<` resolution: a touch | a crossing |
| | `scx-ssi` `analytic/section.rs:1769`, ring and flat | depth and its rounding `<` resolution: a touch | a crossing |
| | `scx-ssi` `analytic/swept/pair.rs:919`, two extrusions | depth and its rounding `>=` resolution: a crossing | a crossing |
| `mouth.rs` | `scx-ssi` `analytic/section/mouth.rs:196`, `:396`, `:441`, `:512`, `:603` | gap `<` resolution: a union closes it | not closed |
| `interference.rs:204` | `scx-bodyq` `contact.rs` | gap against the reach | a touch, or not told |
| `interference.rs:236` | `scx-bodyq` `flush.rs:347` | gap `>` reach: not flush | flush |
| `build.rs:2585` | `scx-brep` `check/geometry.rs:371`, `:396`, an edge's length | `<=` its accuracy, at least the resolution: `ShorterThanResolution` | too short |
| every search that gives a bracket | `scx-surface` `gap.rs:147` `Bracket::exceeds` | lower bound `>`: over; upper bound `<=`: not over; else not told | not over, or not told |

The Full check asks `Bracket::exceeds` with nothing on either side (`scx-check` `clearance.rs:82`, `:248`, `gaps.rs:793`,
`:983`). A result with a part of exactly the resolution meets it at the allowance. It stays undecided where the bracket
straddles the allowance, its lower end at or under it and its upper end over it. An upper end at the allowance is decided:
not over.

## The rest: one place or two

These ask whether two points, curves or faces are the same, or whether a record is needed. They do not measure what a
body keeps. By file:

### `analytics/circles.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `degenerate` | 101: `h - l <= tol` | a circle is a point |

### `analytics/poles.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `poles_stay` | 213: `(d - z).length().min((d + z).length()) <= tol` | a pole stays in place on the sphere a face is read as |

### `ball_ring.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `clear_of` | 158: `self.away(p).lo > reach` | a point is off the circle |
| `holds` | 164: `self.away(p).hi <= reach` | a point is on the circle |
| `ends_at` | 186: `(self.radius + off).hi <= reach` | a flat meets the ball beside its edge alone |
| `passes` | 196: `(self.radius * sin).lo - n.dot(centre).mag() > reach` | the circle runs past the other's plane both ways |
| `short_arc` | 219: `half.sqrt().lo * 2.0 <= reach` | an arc is no longer than the reach |
| `beside` | 301: `x.mag() <= reach` | a circle beside the seam meets the plane |
| `dip_clears` | 563: `r * ((t - mid).abs() + off - half) <= zone` | a seam's dip is clear of a curve but at its ends |
| `near` | 681: `far > reach`<br>681: `(a.abs() - far).abs() <= reach` | a seam passes the plane without crossing it |
| `lifted` | 722: `r * off <= reach` | two crossings of a seam are known closely enough |
| `met_by` | 755: `half.lo * 2.0 > reach` | a circle crosses the plane at two places apart |

### `band.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `rings` | 448: `beside <= reach`<br>463: `fmath::hypot(r.radius - radius, r.height - height) <= reach` | circles about one axis, and one circle: a band's rim |

### `build.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `within` | 901: `p.distance(at) <= r + reach`<br>906: `b.min_distance(&at) <= reach` | a piece passes a place |
| `record_bridged` | 2737: `v.point().distance(*point) <= zone` | a bridged end needs no wider record |
| `record_mouth_corners` | 2886: `gap.exceeds(zone)` | a piece beside a mouth needs a record |
| `corner_stays` | 3555: `(Ivl::from(tol) * Ivl::from(n.dot(d).mig())).lo >= (high * d.norm()).hi`<br>3594: `(Ivl::from(step) * c.norm()).lo >= way` | a corner stays in place where its flat is moved onto another |
| `edge_stays` | 3878: `(Ivl::from(tol) * n.cross(normal).norm()).lo >= (high * normal.norm()).hi` | an edge stays in place where its face is moved onto another |
| `facing_partings` | 4021: `p.gap(q) <= ops.coincidence(p.accuracy, q.accuracy)` | two lines that part crossing walls are one |
| `corners_stay` | 4183: `high <= tol * n.cross(*p.frame().z()).length()` | a flat's corners stay in place where it is moved onto another |
| `box_on` | 4208: `n.dot(k.point(Point2::new(u, v)) - o).abs() < tol` | a flat lies on another flat, read as the closed forms read it |
| `one_circle` | 6138: `ra > reach` | two circles are one: same radius |
| `lines_run_on` | 6189: `off(p) > reach` | two pieces of line run on as one |
| `holds_end` | 6265: `miss <= reach`<br>6279: `Vec3::new(x, y, z).norm().hi <= reach` | a joined line still ends at its vertex |
| `closed_run` | 6389: `gap * c.radius().mm() <= reach` | a circle's run closes on itself |
| `trims_run_on` | 6442: `r <= zone` | two arcs of one circle run on as one |
| `join_plan` | 6538: `p.distance(at) <= zone` | two edges meet at the vertex they are joined at |
| `circles_run_on` | 6688: `(gap.abs() + FRAMES_ROUNDING) * a.radius().mm() > reach`<br>6703: `a.point(run.max()).distance(outer) > reach.max(own)` | two pieces of a circle run on as one, and end at their vertices |

### `build/caps.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `parted_copies` | 157: `p.distance(*q) > zone` | two outlines part |

### `build/crumb.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `short_edges` | 129: `p.distance(q) <= 3.0 * own + off` | an edge is too short for the finish |
| `small` | 182: `p.distance(from) <= reach` | an edge stays within twice the resolution of its start |
| `read` | 422: `off <= reach` | a vertex is at the crumb's new place |

### `build/cusp.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `taken` | 208: `begins.lo >= -zone`<br>208: `ends.lo >= s - zone`<br>208: `ends.hi <= s + zone` | an end is taken back to the same place |
| `remains` | 259: `curve.point(lo).distance(curve.point(hi)) > zone` | an edge cut at its ends keeps a piece |
| `extent` | 288: `s > zone` | the ends are taken back at all |
| `holding` | 380: `off.length().mm() <= zone` | a record is needed |
| `rerecord` | 499: `far.length().mm() <= zone` | a record is needed at the new end |

### `build/cusp/rail.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `straight` | 88: `off <= 0.5 * zone` | an end starts along a straight line |
| `bent` | 119: `off <= 0.5 * zone` | a contact starts along a straight line |

### `build/cusp/tip.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `parts` | 181: `far > 0.5 * zone` | an edge leaves its face before its other end |
| `read` | 254: `begins[0] + begins[1] >= APART * zone`<br>300: `points[0].0.distance(points[1].0) <= 1.25 * held.length().mm()` | two thin ends at a vertex start apart, and end together |

### `build/lens.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `on_cylinder` | 348: `(k.radius().mm() - c.radius().mm()).abs() <= tol`<br>349: `z.cross(w).length() * (1.0 + k.radius().mm()) <= tol`<br>350: `(d - z * d.dot(z)).length() <= tol` | a face lies on a given cylinder |
| `turned_gaps` | 713: `far <= reach`<br>745: `was > reach` | an edge is still within its record after a seam is turned |
| `collapse` | 967: `far > reach`<br>1055: `far > before.map_or(zone, \|a\| a.length().mm().max(zone))` | an edge or a vertex needs a wider record after a collapse |
| `covers` | 1241: `d.length() * (1.0 + gamma(4)) <= r`<br>1270: `hi.x - lo.x < zone`<br>1270: `hi.y - lo.y < zone` | a face still holds its own ground beside the strip taken from it |

### `build/run_on.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `shape` | 318: `off(p0) > zone`<br>318: `off(p1) > zone`<br>318: `p0.distance(p1) <= zone`<br>321: `(p1 - p0).dot(up).abs() <= zone`<br>346: `c.frame().origin().distance(centre) > zone`<br>346: `(c.radius().mm() - r).abs() > zone` | a rim's piece is on a wall, straight or round |
| `proved` | 410: `d.dot(frame.y().as_vec()).abs() <= zone`<br>410: `d.dot(frame.x().as_vec()) >= -zone`<br>433: `travel(pw)? > here + zone`<br>476: `h > from_h + zone`<br>500: `h > from_h + zone`<br>510: `(h - c).abs() <= zone`<br>517: `x.0 - c <= zone`<br>528: `b.0 - a.0 <= zone`<br>529: `c - x.0 <= zone`<br>551: `q.distance(c) <= zone` | a ruling runs on, and two heights are one or apart |

### `build/run_on/complete.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `proved` | 131: `d.dot(y).abs() <= zone`<br>131: `d.dot(x) > zone`<br>153: `(curve.point(t) - o).dot(y).abs() <= zone`<br>170: `b.h - a.h <= zone` | an edge runs along a ruling, for longer than the resolution |

### `cells.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `on_merged` | 674: `off <= ops.coincidence(held, None)` | a touch is on a face |

### `classify.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `lies_on` | 1613: `d <= reach` | a whole piece is one place with a face of the other body |
| `bent_gap` | 2535: `far <= reach`<br>2559: `far <= reach` | a bent strip lies on a plane |
| `on_theirs` | 2872: `foot.distance > ops.coincidence(fm.accuracy(), ft.accuracy())` | a point of a piece lies on the coincident face |
| `within_convex` | 2925: `turn * (e.x * (q.y - a.y) - e.y * (q.x - a.x)) / len >= -reach` | a point is in the shared region of two flats, its rim included |

### `clear.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `clear` | 215: `above &= off.lo * UNIT > band`<br>216: `below &= -off.hi * UNIT > band`<br>220: `off.mag() <= reach` | the faces about a place are apart from a face |

### `clearance.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `widest` | 242: `a.length().mm() > zone` | a face's record is wider than the resolution |
| `drawn` | 368: `was <= zone`<br>396: `was <= zone` | a record is wider than the resolution, so it can be drawn in |
| `record` | 421: `need <= zone` | a record is needed |

### `contact.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `vertex_counts_for_edge` | 1151: `x.point().distance(w.point()) <= ops.coincidence(recorded(x.accuracy()), Some(a))` | a wide vertex reaches an edge's end |
| `at` | 1230: `p.distance(w) <= ops.coincidence(Some(a), self.edge)` | a wide vertex reaches a point |
| `run_from_vertex` | 1733: `curve.point(x).distance(curve.point(y)) <= coincidence` | a run is a point |
| `other_event_at` | 1773: `gap <= m.reach.max(c.reach)` | two contacts are one place |
| `covers_run` | 1838: `along.point(end).distance(along.point(from)) > coincidence` | a span holds a neighbour's run |
| `within_gap` | 1864: `gap.upper() <= reach`<br>1869: `reached.upper() <= reach` | a curve lies along another |
| `touches_on_lying` | 2015: `foot.distance > reach` | a touch is on the edge beside it |
| `unnamed_crossings` | 2132: `curve.point(x).distance(p) <= coincidence` | a crossing is known already |
| `band_crossings` | 2427: `ec.point(x).distance(pe) <= r`<br>2430: `gc.point(x).distance(pg) <= r`<br>2461: `pe.distance(pg) > r`<br>2475: `c.mid().distance(pe) <= r` | a shallow crossing of two edges is one place |
| `run_within` | 2628: `lo <= reach` | an edge passes a face at all |
| `vv` | 2827: `d <= reach`<br>2828: `d <= reach + rounding` | two vertices are one place |
| `vertex_on_edge` | 2895: `f.distance <= reach`<br>2895: `f.distance <= slack` | a vertex is on an edge |
| `vf` | 3013: `w.point().distance(p) <= ops.coincidence(acc, Some(a))`<br>3048: `foot.distance > reach`<br>3063: `foot.distance > reach`<br>3064: `foot.distance <= slack` | a vertex is on a face |
| `near_face` | 3246: `foot.distance > reach`<br>3257: `q.point().distance(p) <= reach`<br>3261: `f.distance <= reach` | a point is on a face |
| `clear_of` | 3380: `p.distance(at) > reach`<br>3438: `left > rounding_of_copies(size_of(&[p])).mm() + off` | a pole is clear of a face |
| `net_corners` | 3515: `up.abs() > reach` | a ring's corner is off a flat |
| `seam_between` | 3672: `h <= clear` | a seam stands between two walls, clear of both |
| `between_at` | 3728: `foot.distance > reach`<br>3768: `(gat - at).dot(n) - bent <= reach`<br>3768: `(at - gat).dot(gn) - bent <= reach`<br>3771: `h.min(gh) > clear` | a point stands between two faces |
| `passes_beside` | 3851: `h > reach + slack`<br>3865: `h > sin * reach + b + slack`<br>3866: `h.max(reach) + b + slack < 2.0 * reach` | a wall passes a point at a slope |
| `apart_by_own_wall` | 3954: `t.abs() <= reach` | a crossing is at a vertex |
| `wider_than_resolution` | 3973: `reach > ops.coincidence(None, None)` | a pair's records widen its reach |
| `pierces_apart` | 4097: `at.distance(p) <= reach` | an edge crosses a face at a place |
| `on_rails` | 4270: `farthest(c, over, c.point(x)) <= reach`<br>4293: `length_over(ec, over_e).min(length_over(rc, over_r)) > reach`<br>4299: `p.distance(q) > reach` | a rail's crossing is on an edge |
| `agrees` | 4454: `mine(&m.contact).distance(p) <= m.contact.reach`<br>4455: `o.at.distance(p) <= o.wide + c.reach` | two readings name one contact |
| `takes` | 4515: `self.at.distance(hit) <= self.wide + self.reach` | a contact is this crossing |
| `one_with` | 4521: `self.at.distance(other.at) + self.within + other.within <= self.reach.min(other.reach)` | two crossings are one place |
| `crossings_on` | 4686: `surface.point(*uv).distance(point) <= reach` | a crossing is on a surface's piece |
| `on_face` | 5063: `q.distance(*point) > reach`<br>5124: `foot.distance < coincide`<br>5144: `foot.distance > most.0`<br>5246: `p.distance(point) <= reach`<br>5649: `d > reach + gap`<br>5661: `x.bound <= reach`<br>5862: `q.distance(point) <= reach`<br>5960: `point.distance(fc.surface().point(uv)) > reach + gap` | an edge's contact is on the face, and its ends and spans on its rim |
| `inner_end` | 6059: `curve.point(x).distance(p) <= coincidence`<br>6064: `foot.distance <= reach` | a span's end is on a face |
| `run_end` | 6176: `foot.distance <= reach`<br>6218: `curve.point(on).distance(curve.point(off)) <= reach * f64::EPSILON.sqrt()` | a followed curve is on the face |
| `own_edge` | 6269: `Point3::from(*p).distance(Point3::from(*q)) <= reach`<br>6280: `d <= reach` | two ends of an edge are one place, and a boundary edge is part of it |
| `on_own_net` | 6312: `(Ivl::from(lift) + Ivl::from(past)).hi <= reach` | an edge stays on its own spline surface |
| `boundary_near` | 6411: `v.point().distance(p) <= reach`<br>6445: `f.distance <= reach` | a vertex or an edge of a face is at a point |

### `coplanar_circles.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `arcs_within` | 464: `y < tol`<br>471: `e(self.re).sub(&e(rho_lo)).sub(&band).sign() <= 0` | two arcs run together |

### `covered.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `clear_of` | 97: `distance(whole.at, s.from, s.to) > s.reach + whole.radius + slack`<br>112: `nearest > s.reach + self.bow + p.radius.max(q.radius) + slack` | a spline surface's side is clear of a piece |
| `past` | 210: `seen > self.zone`<br>231: `most <= self.zone` | a dropped point is off its place |

### `crescent.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `on_rim` | 144: `(w - line.d * w.dot(line.d)).length() > line.wide.mm() + reach`<br>173: `c.point(s).distance(x) <= reach` | a generator meets a rim at its touch |
| `within` | 303: `place_along(line, p).1 + off <= most` | a curve stays in the crescent |
| `open` | 453: `h.length() > reach`<br>459: `run[1] - run[0] > reach`<br>477: `p.distance(end) * (1.0 + gamma(8)) + 2.0 * off <= reach` | a run is longer than a point |
| `beside` | 532: `w.dot(self.off) >= off - reach`<br>532: `w.dot(square).abs() + off <= reach` | a curve runs in the crescent |
| `joined` | 687: `lo <= last[1] + reach` | two runs are one |
| `along` | 711: `(w - line.d * *run).length() > reach` | a line runs along the generator |

### `enclosed.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `stays` | 109: `farthest(curve, (a, b), p, budget, stop)? <= reach`<br>113: `curve.point(t).distance(p) <= reach` | a piece of curve stays at a place |

### `faceface.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `place_owing` | 997: `foot.distance > ops.coincidence(Extent3d::from_point(p).and_then(\|b\| accuracy_near(of.face, &...` | an edge's foot is recorded or owed |
| `turns_off` | 1964: `length <= 2.0 * ops.a.resolution().zone().mm()` | a section piece is long enough to turn off an edge |
| `settle_turns` | 2043: `off(curve.point(end)).length() > zone` | a section piece turns off the edge |
| `proved_apart` | 2372: `gap.exceeds(allowance)` | a section piece leaves the edge beside it: refused as a strip that is too thin |
| `runs_along` | 2525: `gap <= reach`<br>2531: `p.distance(q) > reach`<br>2556: `apart <= reach`<br>2576: `2.0 * circles_apart(a, b) * (1.0 + gamma(2)) <= reach`<br>2602: `2.0 * (circles_apart(a, &b) + h) * (1.0 + gamma(2)) <= reach`<br>2686: `ball > reach`<br>2697: `edge.point(s).distance(seam) <= reach` | a section piece runs along an edge |
| `vertex_ball` | 2793: `x.distance(v.point()) <= r` | a vertex's record holds one of the points |
| `straight_run_on_line` | 2849: `tol >= 0.0`<br>2871: `rhs.sub(&lhs).sign() >= 0` | a line runs along a straight edge |
| `circles_run_along` | 2908: `d <= reach`<br>2915: `(2.0 * d + 2.0 * gap) * (1.0 + gamma(2)) <= reach` | an arc runs along a circular edge |
| `round_closed` | 2956: `scx_num::interval::round_up(circles_apart(a, b) + h) <= reach` | an arc runs along a closed circular edge |
| `along_a_touch` | 3306: `gap.exceeds(reach)` | a section runs along a touch |
| `shuts_a_crevice` | 3465: `gap.exceeds(bar)` | a section shuts a crevice |
| `end_within` | 3569: `d <= reach` | a point is at an edge's end |
| `boundary_beside` | 3615: `apart > 2.0 * ops.coincidence(rim.worst, acc)` | a short cut lies beside an edge's end |
| `on_rim_within` | 3770: `f.distance <= reach` | a point is on the rim |
| `left_at_rim` | 3820: `from_face(t, budget)? <= read` | an open end stands at the rim only by rounding |
| `end_beside` | 4269: `(q - curve.point(s)).dot(d).abs() <= reach * d.length()`<br>4279: `off <= reach * fmath::hypot(from.0, from.1)` | a curve comes to an end beside a point |
| `lies_on` | 4371: `line_gap(a, t, b) <= reach`<br>4372: `arc_gap(a, t, b) <= reach` | a curve lies on an edge's curve, carried on |
| `collapsed` | 4412: `length <= reach`<br>4412: `middle.distance(vx.point()) <= reach` | a section piece is a point at a vertex |
| `loop_of` | 4453: `gap > reach` | an open curve is a loop |
| `at` | 4610: `f.distance <= reach`<br>4614: `c.point(t).distance(p) <= reach` | a point is on the curve |
| `holds_crossing` | 4742: `q.distance(p.at) <= xsect`<br>4791: `ec.point(s).distance(q) > on`<br>4809: `a.abs() <= reach + tol`<br>4809: `(w - along * a).length() <= tol + stray`<br>4811: `w.length() <= limit + tol` | a merged point holds a crossing of the curve |
| `edge_point_holds_end` | 4940: `a.abs() <= limit + tol`<br>4940: `(w - along * a).length() <= tol + stray`<br>4942: `w.length() <= limit + tol` | an edge's merged point holds a curve's end |
| `nurbs_foot` | 5200: `d <= reach` | a point is on a spline surface |
| `one_spindle` | 5319: `p.apart_at_most() <= reach` | two spindle faces are one surface |
| `shared_spindle` | 5343: `d <= reach` | a point is on both spindle faces |
| `clear_of` | 5523: `lo > reach + slack`<br>5523: `hi < -(reach + slack)` | a surface is clear of a box |
| `is_past_half` | 5605: `to > tol`<br>5608: `*w > tol` | a traced curve is more than half the reach off a surface |
| `traced` | 5812: `*w <= tol`<br>5981: `dist(p, q) <= tol.mm()`<br>6066: `dist(p, q) <= tol.mm()`<br>6126: `dist(p, q) <= tol.mm()`<br>6165: `dist(p, q) <= tol.mm()` | two ends of a trace are one point, and a trace is near enough |
| `speck_at` | 6421: `d.sqrt() <= tol` | a traced curve is a speck |
| `rim_join` | 6552: `dist(p, q) <= tol`<br>6582: `dist(p, q) <= tol` | two arcs of a contact join at a rim |
| `stage` | 6812: `e.distance(p.at) > zone`<br>6814: `q.at.distance(p.at) <= zone + q.gap.max(by)` | two merged points are one touch |
| `corner_on` | 7508: `off > approx` | a corner's edge leaves a face to one side |
| `touch_lens` | 7952: `(at + slope * v_c - r).abs() <= reach`<br>7953: `z.cross(axis).length() * size <= reach`<br>7954: `(off - z * v_c).length() <= reach` | a circle and its wall share one axis |
| `spindle_pair` | 8211: `u.start().point().distance(p) <= zone`<br>8238: `pair.off_meridian(p, k, q) <= one_place`<br>8239: `pair.off_parallel(p, k, *h) <= zone`<br>8240: `widest <= zone`<br>8247: `pair.meridians_cross_by(t.at, [p, q]) <= zone` | two spindles meet at a seam, a rim or an edge's end |
| `spindle_windows` | 8394: `pair.off_parallel(t.at, k, rise) <= zone` | a crossing is on a face's rim |
| `rim_window` | 8474: `round >= zone` | a box's rounding reaches the resolution |
| `pairs` | 9765: `m.at.distance(p.at) <= reach + m.gap`<br>9797: `m.at.distance(q) <= reach + m.gap`<br>9858: `m.at.distance(at.p) <= reach + m.gap`<br>9960: `q.at.distance(p) <= reach + q.gap` | a point is at a merged point |
| `pole_points` | 10652: `q.at.distance(pole) <= zone + reach + q.gap`<br>10666: `q.at.distance(p) <= reach + q.gap` | a merged point is at a pole |
| `weld_seams` | 10922: `m.3.distance(p) <= pole_zone`<br>10930: `foot.distance <= reach`<br>10949: `q.3.distance(p) <= reach`<br>10958: `q.distance(p) > crate::guard::feet_rounding(faces, p)`<br>10998: `f.distance <= within`<br>11048: `theirs.distance > within` | a weld's crossing of a seam is at a merged point, and on the seam; else refused |
| `pole_edge_along` | 11141: `q.at.distance(pole) <= zone + q.gap`<br>11186: `foot.distance <= reach` | an edge starts at a pole and runs on the other face |
| `branches` | 11241: `c.curve.point(t).distance(p) <= reach`<br>11247: `q.at.distance(p) <= reach + q.gap` | a branch point is on a curve, and at a merged point |
| `sections` | 11492: `c.curve.point(t).distance(p.at) > reach`<br>11503: `c.curve.point(t).distance(p.at) <= d.max(ix.capture(ops))`<br>11526: `c.curve.point(u).distance(at) <= reach + q.gap`<br>11555: `off <= reach + p.gap`<br>11563: `q.at.distance(on) <= reach`<br>11564: `near <= reach + q.gap`<br>11565: `near < off`<br>11610: `c.curve.point(other.0).distance(at) <= reach`<br>11611: `(off_curve(other), other.1) < own`<br>11694: `at.distance(e.point.at) <= reach + gap`<br>11755: `c.curve.point(u).distance(p) <= reach + m.gap`<br>11760: `e.point.at.distance(p) <= reach + e.point.gap`<br>11792: `m.at.distance(p) <= reach + m.gap`<br>11795: `f.point.at.distance(p) <= reach + f.point.gap`<br>11927: `x >= d.max() - near`<br>11927: `x <= d.min() + near`<br>12015: `p.at.distance(q.at) > reach`<br>12015: `far.distance(q.at) <= reach + q.gap`<br>12051: `reach <= at`<br>12311: `d < Dip::AtZone` | a merged point or an edge is on a section, and which of two is nearer |
| `corner_of` | 12480: `vt.at.distance(p) > reach` | a merged point is at a corner |
| `beside_shared_edge` | 12537: `vt.at.distance(p) <= reach` | a merged point is at a vertex of a shared edge |
| `crossing_runs` | 12986: `face_foot(other.face, other.side, mid, budget, stop)?.distance > reach` | a stretch beside a shallow crossing leaves the face |
| `held_by_ends` | 13048: `end_stretch(curve, h, reach) >= h.length()` | a stretch is within the reach of its ends |
| `section_follows` | 13083: `gap.exceeds(reach)` | a section follows an edge |
| `beside_pole` | 13363: `curve.point(s).distance(p) <= zone + reach` | a section passes a pole |
| `ends_beside_net_pole` | 13410: `p.distance(pole) <= zone` | a section ends at a spline surface's pole |
| `crossings_depth` | 13605: `gap.exceeds(within)` | a dip is within the reach of the other face |
| `spread_end` | 13743: `off <= within`<br>13743: `off > capture.max(within)`<br>13782: `d > reach`<br>13786: `face_foot(other.face, other.side, mid, budget, stop)?.distance > within`<br>13808: `gap.exceeds(within)` | an open end is held by a dip's touch |
| `inside_between_crossings` | 13888: `between = (hi.lo - lo.hi) * speed > reach`<br>13893: `depth_in_cylinder(o + d * mid, c, z, r).lo > reach` | two crossings are apart, and the stretch between them is inside |
| `off_the_seam` | 14096: `fmath::hypot(up, out - r) <= reach` | a touch is only near a seam |
| `net_crossings` | 14432: `apart > reach`<br>14457: `apart > reach` | two crossings of a spline surface are apart |
| `net_within` | 14530: `upper <= reach`<br>14532: `lower > reach` | a spline surface passes a point |
| `proved_cylinder_crossings` | 14556: `(hi.lo - lo.hi) * l.direction().length() > reach` | two crossings of a cylinder are apart |
| `told_crossings` | 14574: `(b - a) * speed > reach` | two crossings known already are apart |
| `hook_cut` | 14722: `curve.point(at).distance(q.at) <= reach` | a cut is at its merged point |
| `turn_cut` | 14834: `off <= reach`<br>14834: `off > hold`<br>14843: `Point3::new(p[0], p[1], p[2]).distance(q.at) <= hold`<br>14860: `*by <= hold`<br>14877: `by > zone` | an end is held off its point, so a sharp turn is cut |
| `in_dip` | 14939: `gap.exceeds(within)` | a touch reaches as far as asked |
| `ends_on_rim` | 14973: `f.distance <= reach` | a point is on the rim |
| `meets_again` | 15000: `f.distance <= reach` | a point is on the edges of a merged point |
| `on_twin_edges` | 15164: `x.distance <= reach` | a point is on the other body's edge too |
| `passed_by` | 15286: `p.at.distance(curve.point(t)) <= reach + p.gap`<br>15293: `curve.point(u).distance(at) <= reach` | a section passes a merged point |
| `mirrored_seams` | 15424: `at.distance(p) <= reach` | a plane cuts a seam at a given place |
| `dip_ends_before` | 15724: `surface_foot(other.face, other.side, at, budget, stop)?.2 > within` | a dip has no far crossing on the section |
| `dip_crossings` | 15839: `p.distance(q.at) <= within`<br>15840: `x.point.at.distance(p) <= reach` | a crossing is at a touch |
| `mouth_ends` | 15929: `x.point.at.distance(p) <= reach` | a mouth's end is at a crossing |
| `mouth_line_ends` | 16060: `p.distance(p0) <= within`<br>16061: `p.distance(p1) <= within`<br>16062: `x.point.at.distance(p) <= within` | a mouth's line ends at a crossing |
| `lying_crossings` | 16292: `p.distance(q) > 2.0 * reach` | two crossings are apart |
| `beyond_holes` | 16332: `h.distance(e0) > reach`<br>16332: `h.distance(e1) > reach` | a crossing is apart from the ends of a line |
| `lain_edges` | 16723: `x.distance <= reach` | a point is on an edge that lies on a face |
| `gap_on_edge` | 17490: `far <= coincidence_reach_3d(ops.a.resolution(), recorded(ed.accuracy()).unwrap_or(Accuracy::Z...` | the gap at a section's end lies on an edge |
| `tube_on_edge` | 17539: `far <= coincidence_reach_3d(ops.a.resolution(), recorded(ed.accuracy()).unwrap_or(Accuracy::Z...` | the gap at a section's end lies on an edge, for a curve of any kind |
| `lying` | 17778: `p.distance(q) <= reach` | two ends of a lying piece are one point |

### `filled.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `beside` | 203: `(a.0.abs() - a.1).min(b.0.abs() - b.1) > near` | a plane is clear of a piece |
| `clear_of_edge` | 239: `(p + d * foot).length() > near`<br>251: `(side - r).abs() > near + 2.0 * self.slack` | an edge is clear of a piece |

### `foot_along.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `foot_along` | 212: `p.off <= reach`<br>218: `dc + c.radius().mm() * tilt > reach` | a piece's feet stay on a circle |
| `plane_foot_along` | 309: `bound <= reach` | a piece's feet stay on a straight edge |
| `plane_point_along` | 337: `bound <= reach` | a point's foot is on a straight edge |
| `proved` | 444: `bound <= reach` | a piece's feet stay on a circle |

### `geom.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `foot_on` | 695: `(q - p).length() <= reach`<br>695: `(q - f.point).length() <= reach`<br>697: `f.distance > reach` | a point is on an edge |
| `passes_within` | 770: `curve.foot_within(&interval, p, inv).distance <= reach` | a curve passes a point |
| `branches_within` | 809: `d.hi <= far.lo`<br>811: `d.lo > far.hi` | a curve leaves the ball about a point, or passes it whole |
| `span_beyond` | 935: `gap2 > reach * reach` | a span is proved past a point |

### `grazing.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `near_edge` | 267: `from(v) <= near`<br>285: `far > near`<br>289: `from(curve.point(m)) <= near` | an edge passes a place |
| `holds` | 862: `h.hi <= self.reach`<br>864: `h.lo >= -self.reach` | a distance is within the reach, on the side asked |
| `beyond` | 871: `h.lo > self.reach`<br>873: `h.hi < -self.reach` | a distance is past the reach, on the side asked |
| `clear_of` | 944: `apart_of(&x, p).lo > reach`<br>958: `((dot(d, p) - r) / own).lo > reach`<br>963: `far <= reach` | a face is clear of a point |
| `bound_beside` | 1163: `h * than.past.signum() > than.reach`<br>1182: `x.aside > than.reach` | a face stands past the reach beside a place |
| `leaves` | 1452: `q.distance(leg.p) <= reach`<br>1477: `x.0 <= step + reach` | a walk ends at the face's rim |
| `meets` | 1618: `self.on.sheet.face(face)?.surface().point(on).distance(p) > self.reach` | a place is on both faces |
| `place_on` | 1638: `foot.distance <= reach`<br>1647: `face.surface().point(uv).distance(p) <= reach` | a place is on a face |
| `walk` | 1731: `h.abs() <= met.reach`<br>1779: `h.abs() > met.reach` | a walk still touches, or has left |
| `no_deeper` | 2102: `own.size().length() - chord <= 8.0 * met.reach`<br>2190: `h.abs() > met.reach`<br>2199: `foot.distance <= met.reach` | a tool goes no deeper than the reach |

### `guard.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `lying_cap` | 1340: `allowance <= 0.0`<br>1369: `onto > allowance`<br>1385: `b.min_distance(&q) > allowance`<br>1388: `rim <= allowance` | a lying piece's wall ends at the trim |
| `runs_on_past` | 1975: `run.x / run.y * depth - to_edge.x <= zone` | a wall runs on past a contact |
| `may_be_tangent` | 2761: `p.frame().z().as_vec().dot(c.frame().z().as_vec()).abs() <= zone / c.radius().mm() + NORMAL_R...` | two surfaces can be tangent along an edge |

### `imprint.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `reaching` | 769: `off > zone + own.min(held)`<br>776: `need > zone` | an edge's piece needs a record |
| `off_net` | 1159: `own <= width`<br>1180: `d <= zone` | an edge stands on a spline surface |
| `vertices` | 1465: `b_bound > self.ops.coincidence(recorded(rec.accuracy.as_deref()), None)`<br>1563: `gap > held` | a merged point needs a record |
| `end_at_pole` | 2225: `(pole - x.point()).length() <= reach` | an edge ends at a pole |
| `write_loops` | 2429: `gap.lower() <= zone` | a gap carried over is not proved past the resolution |
| `record_left` | 2498: `b.acc.length().mm() <= reach` | a gap is within the edge's record |
| `carried` | 2716: `apart > reach(onto.accuracy.as_deref()) + zone` | an edge's use is carried over to its twin's surface |
| `phased` | 2781: `row.apart > zone` | two threads are one up to a turn |
| `twin_lying` | 2860: `twin.apart <= zone`<br>2863: `row.apart <= zone` | a screw's wall is the twin of another |
| `within` | 3049: `x * x + past * past <= reach * reach` | an edge's piece lies along another |
| `lenses_apart` | 4101: `ga.abs() <= zone`<br>4101: `gb.abs() <= zone`<br>4115: `ha.abs() <= zone`<br>4116: `hb.abs() <= zone` | both edges of a lens run together at an end |
| `crosses_once` | 4272: `bent > 0.5 * zone`<br>4278: `height(curve.point_over(Ivl::from(far))).mig() > zone`<br>4279: `(hit - over(at)).norm().hi <= zone` | two edges meet only at their vertex |
| `lens_apart` | 4332: `h.hi >= zone`<br>4332: `h.lo <= -zone` | an edge is off a plane between two vertices |
| `line_circle_apart` | 4533: `(p - here).length() <= zone`<br>4533: `(p - far).length() <= zone` | a line and a circle meet only at their vertices |
| `walls_within` | 4886: `sq.hi <= scx_num::interval::round_down(reach * reach)` | two walls are one at a place |
| `off_merged_ends` | 4964: `off <= zone + own.min(held)` | an edge ends off a merged point by no more than its record |
| `left_off` | 5091: `bound <= reach`<br>5110: `gap.exceeds(reach)` | an edge is off the surface it was written on |
| `lens_touch` | 5354: `angle * angle <= 2.0 * zone * (a - b).abs()` | two curves leave a vertex as one |
| `next` | 5463: `g.abs() > zone`<br>5505: `g.abs() > zone`<br>5505: `(g - g0).abs() > zone` | two edges at a vertex are told apart by how far they part |

### `imprint/doubled.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `near` | 353: `d <= reach`<br>356: `d <= reach` | a curve lies along another |

### `imprint/ends_off.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `ends_off` | 66: `off.lo <= rv`<br>69: `off.lo > re + rv.max(zone)` | an edge ends off its vertex |

### `imprint/fitted_off.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `stands` | 165: `proved <= reach`<br>180: `b.exceeds(reach)`<br>195: `gap.exceeds(reach)`<br>198: `bound <= allowed.within`<br>214: `gap.exceeds(allowed.within)` | a fitted curve is on its surface |

### `imprint/paired.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `pair` | 256: `c >= i.lo - reach`<br>256: `c <= i.hi + reach`<br>277: `foot.distance <= reach`<br>380: `foot.distance <= reach` | an edge's end is on the longer edge beside it |

### `imprint_curves.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `imprinted_on` | 323: `along > res.zone().mm() * least` | a curve is long enough to cut |
| `touching_cuts` | 537: `uv.x >= lo.x - zone`<br>538: `uv.x <= hi.x + zone`<br>539: `uv.y >= lo.y - zone`<br>540: `uv.y <= hi.y + zone` | a touch is in the face's box |
| `touch` | 556: `d <= zone`<br>560: `(d - (ra + rb)).abs() <= zone`<br>563: `(d - (ra - rb).abs()).abs() <= zone` | two circles touch |
| `note` | 760: `dist(*q, at) <= coin` | two points are one |
| `pieces` | 855: `dist(*q, local(frame, c.curve.point(t)).0) > coin` | two marks are apart |
| `merged` | 906: `vv.point().distance(at) <= c`<br>924: `f.distance <= reach` | a mark is at a vertex or on an edge |

### `imprint_curves/joins.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `shared` | 153: `apart > zone`<br>154: `apart > APART * zone`<br>181: `a > zone` | two circles are one |
| `beside` | 202: `length <= zone`<br>213: `off(lo).max(off(hi)) <= zone + rounds` | two lines run together, for longer than the resolution |
| `joined` | 243: `l > zone`<br>255: `(between + (*x - w)).length() <= near` | a cut is longer than a point, and two join |

### `imprint_curves/uv.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `landed` | 272: `m.at.distance(at) <= coin`<br>285: `d <= coin` | a curve's end is on an edge of the face |
| `read` | 331: `c.curve.point(span.min()).distance(c.curve.point(span.max())) <= coin` | a curve is closed |
| `meets` | 545: `ka.min_distance(&kb) > coin`<br>562: `ka.max_distance_to_point(p) <= 2.0 * coin`<br>563: `kb.max_distance_to_point(p) <= 2.0 * coin`<br>571: `p.distance(q) <= coin`<br>580: `p.distance(q) <= coin`<br>600: `ka.min_distance(&kb) > coin`<br>604: `ka.max_distance_to_point(*p) <= coin`<br>604: `kb.max_distance_to_point(*p) <= coin`<br>633: `surface.point(a.point(*s0)).distance(p) <= coin` | two curves on a face meet |
| `joined_ends` | 780: `p.distance(q) <= coin` | two curves join end to end |
| `touches` | 1045: `surface.point(b.point(u)).distance(place) <= coin`<br>1046: `k.max_distance_to_point(place) <= coin` | two curves touch at an end |
| `bends_apart` | 1427: `most <= common.reach`<br>1428: `speed * common.far <= coin`<br>1431: `common.far <= common.reach`<br>1432: `speed * past.first.min(2.0 * past.width) <= coin` | two curves that leave an end together part once |
| `crossing_past` | 1600: `away.hi <= 0.5 * coin` | a second meet is known closely enough |
| `inside_end` | 1753: `surface.point(b.point(u)).distance(surface.point(p)) > coin` | an end is on the other curve |
| `touching` | 1856: `off <= ON_LINE * coin`<br>1870: `ball.max_distance_to_point(at) <= coin` | a curve ends on a line |
| `note` | 2036: `m.at.distance(at) <= coin` | a mark is there already |
| `pieces` | 2123: `m.at.distance(c.curve.point(t)) > coin` | two marks are apart |
| `merged` | 2155: `vv.point().distance(m.at) <= c` | a mark is at a vertex |

### `interference.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `depth` | 372: `found.width() <= width` | the depth is bracketed finely enough |

### `interference/bored.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `ways` | 140: `long > coin`<br>148: `(*k - way).length() > coin` | two axes are apart |
| `inward` | 273: `edge_distance(body, e.id(), at.point, budget, stop).map_err(query)?.mm() <= most + coin` | a point is on an edge or a vertex |

### `intersect.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `holds` | 164: `f.distance <= zone` | a point is on a sheet's rim |
| `near_vertex` | 174: `d <= zone` | a point is at a vertex |
| `write` | 279: `p.distance(t.at) <= self.zone` | two points are one |
| `fresh` | 321: `gap > self.zone` | a record is needed |
| `cut_edge` | 387: `f.distance > self.zone`<br>409: `need > self.zone` | a point is on an edge, and a record is needed |
| `edge` | 441: `m.distance(mid) <= self.zone` | an edge is written already |

### `junction.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `fits` | 67: `e.point.distance(p) <= (e.reach + reach) * under` | a vertex's record holds an edge's end |
| `any` | 223: `q.distance(p) <= self.zone.max(acc)` | a vertex is at a point |
| `nearest` | 238: `d <= own.max(acc)`<br>238: `d <= least`<br>239: `d < least` | a vertex is at another |
| `takes` | 255: `d <= held`<br>267: `own > held` | a vertex may take an anchor's place, and its record grows |
| `anchored` | 334: `p.distance(q) > self.zone` | a vertex moves |
| `one_place` | 373: `n.rec.point.distance(m.rec.point) <= zone.max(n.acc()).max(m.acc())`<br>380: `p.distance(e.point) > zone` | vertices are one place |
| `settle` | 432: `n.rec.point.distance(m.rec.point) <= near` | two vertices are near |

### `loss.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `holds` | 98: `d * (1.0 + gamma(8)) + zone <= w.radius` | a neck holds a sliver |
| `necks` | 141: `v.at.distance(w.at) <= zone` | two necks are one |

### `mouth.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `at_edge` | 418: `f.distance <= zone` | a place is on an edge |
| `mouth_on_faces` | 538: `foot.distance <= reach + c.near.mm()` | a mouth's line is on both faces |

### `near_touch.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `told` | 104: `e.d.lo > reach`<br>108: `read <= reach`<br>113: `d.hi <= reach` | a wall touches a flat |
| `met` | 291: `(Ivl::from(foot.distance).square() - Ivl::from(d.lo).square()).lo > self.reach * self.reach` | a place on a wall is off its face |
| `held` | 395: `(q - p).length() <= reach` | stage 4 found something at a place |

### `one_crossing.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `stretch_within` | 155: `d.dot(d).hi <= most` | two stretches run together |

### `one_sphere.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `one_sphere` | 72: `d + dr <= reach` | two balls are one |
| `place` | 265: `h > 0.5 * self.reach` | a step inward is still longer than half the reach |
| `parted` | 329: `strip <= self.reach` | a strip is no wider than the reach |
| `read` | 398: `farthest(x.curve, over, x.curve.point(t)) <= self.reach` | a piece of outline is a point |

### `one_touch.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `without_twin_touches` | 131: `c.mid().distance(d.mid()) <= reach` | two touches are one |
| `one_place` | 209: `length(r.first * h).hi <= reach`<br>212: `(length(apart) + length(a.first * h - b.first * k)).hi <= reach` | two touches are one all the way between them |
| `of` | 287: `speed * (hi - lo) > 4.0 * reach` | a stretch is short enough to be one touch |

### `over_seam.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `only_ends` | 316: `entered <= zone` | faces only end in a strip |
| `one_line` | 356: `p.distance(a + *e * t) <= zone` | two chains are one line |
| `of` | 561: `chord.length() > zone` | a line has a length |
| `met` | 583: `far + self.slack <= zone` | a curve runs along the line |
| `halved` | 635: `half > NARROW * zone.max(by)` | a piece is still too long to tell |
| `near` | 682: `off.abs() > deep + zone + reach` | a piece is beside the line |
| `beside_segment` | 776: `off <= reach`<br>787: `w0.length() <= reach`<br>791: `off <= reach` | a line passes a segment |

### `own_crossing.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `cross_at_one` | 753: `q.distance(p) <= reach`<br>755: `w.distance(q) <= reach` | two seams cross at one place |
| `passes_the_end` | 831: `x.at.distance(p) <= reach` | a rim's end is at a place |
| `off_its_corner` | 840: `x.at.distance(p) <= reach` | an edge crosses at a place other than its corner |
| `leaves_level` | 1075: `far > reach` | a cone or a round leaves its rim's level by more than the reach |
| `seams` | 1307: `gap > self.reach + self.slack`<br>2188: `reach > widest`<br>2188: `over[1] - over[0] <= reach`<br>2206: `x.abs() <= reach + slack`<br>2215: `part > reach`<br>2215: `part * fmath::cos(core::f64::consts::PI / 16.0) <= reach`<br>2245: `out(c.frame().origin(), other) > reach + slack`<br>2265: `2.0 * haze > reach`<br>2284: `height(t).abs() > 4.0 * reach * steep.min(1.0) + slack`<br>2289: `height(t).abs() <= reach + slack - haze`<br>2343: `2.0 * m <= reach` | a seam is clear of the other wall, or beside it, and its crossings are apart |
| `at_a_line` | 1329: `off(self.cylinders[0], l.origin(), p) <= self.reach + self.slack` | a point is on a line both walls share |
| `beyond` | 1360: `p.level < other[0] - self.reach`<br>1360: `p.level > other[1] + self.reach`<br>1367: `low + self.reach < p.level`<br>1367: `p.level < high - self.reach` | a chamfer or a round is past the other wall's end |
| `leaving` | 1513: `back > self.reach`<br>1513: `on <= self.reach`<br>1513: `off_rim(corner) > self.reach`<br>1518: `back <= self.reach`<br>1519: `end: off_rim(at) <= self.reach` | an edge leaves the corner before it crosses |
| `lines` | 1573: `past(l) > bar`<br>1574: `past(l) < -bar`<br>1609: `self.common((o, z), l.origin()) > self.reach + bulge + 2.0 * slack` | two walls cross in two lines that are apart |
| `generator_past` | 1745: `stray > reach`<br>1770: `apart.abs() > reach`<br>1770: `past <= reach + round`<br>1781: `apart.abs() > reach`<br>1786: `past.abs() < reach`<br>1786: `half(past.abs() + blur) - half(past.abs()) > reach`<br>1853: `neck <= reach`<br>1853: `apart.abs() > reach`<br>1857: `a.abs() <= bar`<br>1857: `fmath::hypot(a, from(h, a)) <= bar.max(2.0 * neck)`<br>1863: `chord() <= 2.0 * bar`<br>1877: `off(e) <= bar`<br>1881: `turn(past) > reach` | a seam crosses, touches or passes the other wall |
| `together` | 1911: `beside(m, on, l.point(t)) <= reach` | two seams meet |
| `runs_along` | 1959: `((from - w * from.dot(w)).length() - other.radius().mm()).abs() <= reach` | a seam runs along the other wall |
| `pass_within` | 1984: `beside(l, on, near) <= reach`<br>1984: `beside(m, along, near) <= reach` | two seams pass each other |
| `section_crossings` | 2049: `((t - Ivl::from(at)) * speed).mag() <= 0.5 * reach` | a crossing is known closely enough |
| `resolved` | 2550: `2.0 * moved <= reach` | rounding moves a crossing by less than half the reach |

### `planar.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `planar_faces_on` | 247: `level.abs() > band`<br>247: `h.abs() > band`<br>253: `level.abs() > res.zone().mm()` | a flat lies in a plane |
| `face_region_edges` | 337: `h.abs() > zone`<br>337: `he.abs() > zone`<br>358: `hc.abs() > zone`<br>358: `hx.abs() > zone`<br>358: `hy.abs() > zone`<br>387: `hc.abs() > zone`<br>387: `hx.abs() > zone`<br>387: `hy.abs() > zone`<br>405: `hm.abs() > zone` | an edge lies in a plane |
| `bezier_param` | 809: `dist(bezier(p, t).0, q) <= zone` | a curve passes a point |
| `along` | 887: `dist(start, end) > zone`<br>901: `off(p) > zone`<br>901: `off(q) > zone`<br>905: `t1.min(len) - t0.max(0.0) > zone`<br>911: `dist(c, d) > zone`<br>911: `(r - rt).abs() > zone`<br>919: `shared * r > zone` | two segments run together, for longer than the resolution |

### `planes.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `planes_part` | 80: `level.sin_phi * diagonal <= coincidence` | two flats part by more than their band |

### `points.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `components` | 214: `pi.distance(*pj) <= ci.reach.max(cj.reach)`<br>246: `d <= ci.reach.max(cj.reach)` | two contacts are one place |
| `one_touch` | 396: `foot.distance > c.reach` | two contacts are one touch |
| `within_edge_crossing` | 846: `length * sine * (1.0 + 4.0 * f64::EPSILON) <= approx` | two edges cross so shallowly that the place is not told |
| `one_corner` | 927: `own >= reach` | an edge's record is wider than the reach |
| `in_plane` | 1018: `off.mag() * SLACK <= reach` | a flat lies in a plane |
| `beside_one_wall` | 1118: `p.min(q) <= c.reach` | a crossing is at an edge's end |
| `piece_touches_face` | 1261: `gap_v * 4.0 * (1.0 + 4.0 * f64::EPSILON) > approx`<br>1275: `exact = own >= c.reach` | an edge's end parts from a face by enough to be told |
| `parting_from_the_corner` | 1550: `(Ivl::from(from) * gg.sqrt()).hi <= reach` | two edges are still together at a hit |
| `piece_near` | 1646: `da <= reach`<br>1646: `db <= reach` | a piece of curve is near a place |
| `vertices_of` | 1751: `p.point().distance(q.point()) <= c` | two vertices of one body are one place |
| `end_near` | 1788: `at.distance(v.point()) <= ops.coincidence(recorded(v.accuracy()), recorded(ed.accuracy()))` | an edge's end is at a place |
| `as_vertex` | 1807: `w.point().distance(end.point()) > ops.coincidence(recorded(w.accuracy()), recorded(end.accura...` | a contact is at a vertex |
| `compatible` | 1850: `distance <= ops.coincidence(recorded(vx.accuracy()), None)` | a vertex can be at a contact |
| `apart` | 2038: `pa.distance(pb) <= ops.coincidence(recorded(xa.accuracy()), recorded(xb.accuracy()))` | two vertices are one place |
| `merge` | 2130: `va.point().distance(vb.point()) > reach`<br>2201: `p.distance(q.at) <= zone.max(q.gap)`<br>2207: `d > held` | two vertices are merged, and a merged point needs a record |
| `shortened_in` | 2388: `c.members[0].point.distance(c.members[1].point) > c.reach` | two crossings merged stand apart |
| `spread` | 2588: `lo.distance(hi) <= cap`<br>2595: `d > cap` | a merged point spreads no wider than its cap; else refused |
| `ruling_over_rim` | 2830: `q.distance(p) <= reach` | a ruling passes a rim |
| `rests_on_rim` | 2895: `off.length() <= reach`<br>2895: `h.abs() > reach`<br>2903: `at.distance(foot) <= rounding`<br>2905: `w > reach`<br>2905: `apart <= 2.0 * reach`<br>2912: `d <= reach`<br>2914: `(p - o).dot(n).abs() > reach` | a wall rests on a rim |
| `rim_foot` | 2968: `s >= -reach`<br>2968: `s <= length + reach`<br>2988: `(at - t).abs() * r <= reach` | a point is on a rim, its ends included |

### `pole_join.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `find` | 92: `curve.point(at).distance(by.at) <= reach + by.gap` | a cut is at a merged point |
| `apply` | 130: `pa.at.distance(pb.at) > 2.0 * j.reach` | two points joined stand off each other |

### `read_touch.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `places` | 57: `d.mm() > tol` | a face's spline is read wider than half the resolution |

### `reading.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `one_ball` | 313: `apart + g + h <= reach` | two faces are on one ball |
| `sliver` | 800: `0.5 * twice.abs() < reach * 0.5 * round` | a common part is a sliver |
| `round_uv` | 870: `d <= reach` | a point is on a face read as a simple surface |
| `on_other` | 926: `d <= reach` | a point is on the other face |
| `walk_told` | 1119: `(turn - TAU).abs() * radius <= reach` | a turn closes on itself |
| `turned_net` | 1172: `off <= reach` | a spline surface has its cylinder's rulings |
| `on_both` | 1194: `da.max(db) <= reach` | a point is on both faces |
| `copy_near` | 1275: `s.point(at).distance(p) <= reach` | a copy one period on is the same point |
| `read` | 1305: `r.deviation <= acc.length()` | a spline surface is read as a simple one |

### `rim_crossings.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `roots` | 161: `chord.lo <= reach`<br>189: `off > PLACED * reach`<br>194: `(x * x + y * y + z * z).sqrt().lo > reach` | a rim's two crossings are apart, and on the wall |
| `parts` | 234: `m.cross(n).length() * chord <= 4.0 * reach` | a face parts from the wall between two crossings |
| `on_net` | 275: `far > PLACED * reach` | a crossing is off its touch |

### `rim_touch.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `is_shut` | 334: `q.at.distance(p.at) <= zone + q.gap` | a crossing is one a mouth closes |
| `beside_all_along` | 435: `gap.exceeds(reach)` | an edge runs beside the wall |
| `side_by_side` | 576: `ra.min(rb) > 4.0 * reach` | two cylinders are wide enough to be told apart |
| `touch_along` | 601: `off > reach + read`<br>626: `-reach <= x`<br>626: `x <= long + reach` | two walls touch along a line, and within their ends |

### `sampled.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `edge_coincides` | 191: `curve.point(a).distance(edge.point(b)) <= reach`<br>208: `g.mm() <= reach` | an edge runs along another, by samples |

### `seam_strip.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `beside_contact` | 397: `f.distance <= reach`<br>400: `p.at.distance(t.at) <= reach + p.gap` | an edge is beside a contact |
| `strip_to` | 874: `gap + off <= ops.coincidence(fo.accuracy(), fx.accuracy())` | the strip from a touch to an edge is one place with the other wall |
| `joined` | 958: `gap <= within` | the strip from a touch to a place is one place with the other wall |
| `strip` | 1147: `gap(f, t) <= widest`<br>1175: `gap(f, t) <= width` | a section runs into a seam through such a strip |
| `touch_strip` | 1297: `gap > ops.coincidence(fo.accuracy(), fx.accuracy())` | the strip beside a touch leaves the other wall |

### `section.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `tool` | 561: `d.abs() > h + zone` | the cutting plane passes the body |

### `split_faces.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `merged` | 856: `q.at.distance(p.at) <= coin` | two points are one |
| `plane_roots` | 878: `lo >= -coin`<br>878: `hi <= coin`<br>882: `lo > coin`<br>882: `hi < -coin` | a curve lies in a plane or is clear of it |
| `spline_roots` | 926: `off(Point3::new(x, y, z)).abs() <= coin`<br>934: `d.abs() <= coin` | a spline lies in a plane |
| `on_cut` | 984: `d.curve.point(s).distance(p) <= coin` | a point is on a cut |
| `pieces_overlap` | 1089: `e.distance(p) > coin` | two cuts share more than their ends |
| `one_line` | 1107: `off(l, x.curve.point(s)) <= zone` | two cuts are on one line |
| `touch_apart` | 1122: `s * ra.max(rb) <= zone`<br>1123: `(ob - oa).dot(na).abs() <= zone`<br>1135: `(pa.distance(oa) - ra).abs() <= zone`<br>1135: `(pb.distance(ob) - rb).abs() <= zone`<br>1136: `pa.distance(pb) <= zone` | two circles touch |
| `crossed` | 1303: `q.at.distance(p3) <= coin`<br>1398: `q.at.distance(at0) <= coin` | a meeting is at a point known already |
| `overlap_marks` | 1457: `e.distance(p) > coin` | a shared stretch ends off a cut's end |

### `standing.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `restated` | 138: `g.upper() <= covered.max(rounding)`<br>141: `g.lower() > covered`<br>141: `g.upper() <= reach + zone / 1024.0`<br>144: `g.lower() > covered`<br>144: `g.lower() <= reach` | an edge needs a wider record on a wall |

### `stop.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `recorded` | 922: `off <= zone` | a section is recorded as drawn off |
| `hold` | 1196: `*lo <= first + zone` | a slit lies along an edge |

### `strip_crossing.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `beside` | 183: `g > margin`<br>183: `g < -margin` | a face lies on one side of a plane beside an edge |
| `within_band` | 191: `sense * g + s + rounding < reach` | a point is in the band of a plane |

### `tangent_along.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `side` | 564: `(Ivl::from(b) + Ivl::from(gap) + Ivl::from(past.within)).hi <= 0.25 * reach`<br>566: `delta <= 0.25 * reach` | a tangent rim is told closely enough |

### `tangent_ball.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `meets_along` | 144: `wide <= reach` | a round meets a cone only along its rail |

### `tangent_wall.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `near` | 130: `off.mig() <= reach` | a point is on the wall |
| `clear_from` | 394: `c.lo > off` | a round's far end is clear of the wall |

### `three_spindles.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `lies_along` | 340: `round_up(d.mag() + wall.torus.within) <= reach` | a curve lies on a wall |
| `kept_apart` | 408: `point.distance(m.point) > reach`<br>415: `o.point.distance(m.point) > reach` | a move keeps hits apart |
| `placed` | 486: `wide > SHARE * reach`<br>494: `round_up(foot.distance + wide) <= reach`<br>523: `foot.distance <= reach` | a hit is on the wall, and known closely enough |

### `trim.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `picked_regions` | 485: `second - near <= coin.mm()` | a point is as near to two regions |
| `near_faces` | 589: `rounding <= coin`<br>589: `reach < every`<br>593: `least - f.distance >= apart` | two faces are as near to a point |

### `trim_dropped.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `trim_by_dropped_curves` | 276: `lo > fhi + zone`<br>276: `hi < flo - zone` | a dropped curve's box passes the face's |
| `is_open` | 481: `apart > 2.0 * zone` | a curve's ends are apart |

### `twin_faces.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `one_face` | 81: `gap <= reach` | two faces are one |

### `weld.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `rim_within` | 240: `(a + ab * t).distance(p) <= reach`<br>248: `scx_num::fmath::hypot(h, rho - c.radius().mm()) <= reach` | a rim is within a neck's reach: the weld is refused |
| `weld` | 659: `depth > rounding`<br>889: `(p - q).length() <= gap` | two ends of a weld's cuts are one point |
| `seams_crossed` | 1266: `p.at.distance(at) <= reach + p.gap`<br>1283: `off.max(theirs.distance) > reach`<br>1294: `foot.distance <= reach`<br>1330: `p.at.distance(at) <= reach + p.gap`<br>1334: `f.distance <= reach` | a weld crosses a seam, and at a merged point |
| `grazes_seam` | 1394: `h - d.abs() <= reach` | a weld runs over a seam and back beside it |
| `passes_pole` | 1501: `d <= zone`<br>1532: `x.distance(n.pole) <= zone` | a weld passes a pole |
| `cut_at_pole` | 1587: `x.distance(m) <= pole_zone`<br>1591: `d <= core::f64::consts::FRAC_1_SQRT_2 * res`<br>1592: `d <= pole_zone` | a weld is cut at a pole |
| `reaches_pole_along_seam` | 1679: `(h - d.abs()).abs() > reach`<br>1683: `circle.point(t).distance(pole) <= zone` | a weld reaches a pole along the seam |
| `apart` | 1715: `w.at.distance(v.at) <= w.radius + v.radius + zone` | two welds are clear of each other; else refused |

### `wires.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `passed_again` | 582: `w.curve.point(s).distance(w.curve.point(t)) <= reach` | a wire passes a place twice |
| `at_corners` | 640: `p.distance(q) > reach` | a cut is at a vertex |
| `breaks` | 652: `curve.point(t).distance(curve.point(s)) <= reach` | two cuts are one |

### `witness.rs`

| Function | Comparison | Asks whether |
|---|---|---|
| `refute_empty` | 85: `x.point().distance(v.point()) <= ops.coincidence(recorded(x.accuracy()), recorded(v.accuracy()))` | two vertices are one place |

## How it was made

A script read every `<`, `<=`, `>`, `>=` and `exceeds` in `scx-boolean` outside the tests and kept those with a side that
comes from the resolution, a reach or an accuracy, followed through the `let`s of the function. That gave 928. Those
that compare only against rounding, order two values or narrow a search were taken out by hand, which leaves 86 in the
first table and 716 in the second. What the first table says was read in the source. The second goes by the functions'
own docs, and 26 of its 384 rows, picked at random, were read in the source: two said the wrong thing and were put right.

It can miss a comparison in a function that takes the resolution under a name of its own, one made by `min` or `max`,
and one inside a macro. The other crates are listed only where the operations of #1052 reach them.
