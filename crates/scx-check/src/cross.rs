// Written for solidcorex. Apache-2.0.
//! Faces crossing (research 74 §3.3, tasks `CF3` and `CF4`): under
//! [`Scope::Full`](crate::Scope), two faces of one body whose intersection runs into both
//! further than coincidence.
//!
//! **Which pairs.** Each face's box ([`Face::bounding_box`], grown by its accuracy and the
//! resolution) against the box tree ([`Brep::faces_meeting`]); every pair whose boxes meet
//! is asked once, the lower id first.
//!
//! **The contact classifier first** (74 F8). Each edge the pair shares, with one fin on
//! each, is read by CK3's leaving test ([`fold`]): faces that leave it in directions apart
//! (a crease or a smooth joint) meet along it; a fold whose bends part separates at second
//! order; a fold whose bends tie is [`Undecided::FacesTangent`], and the pair is not
//! searched, unless the closed forms prove the faces one surface ("Tied folds on one
//! surface"). A tangent joint (a blend on its support) is so decided from the edge alone.
//! An edge of more fins (a sheet standing on a solid's edge) is read on the pair's own two
//! fins (row `PF1963`): how two faces leave an edge is theirs alone, so a crease or smooth
//! joint there is classified and banded as on a two-fin edge. A pair whose two fins there do
//! not part is searched as before, not taken as tangent (the half-ellipse wall and the sheet
//! slid straight up off its rim, one translational surface parted at that rim: 292 s searched
//! along the whole rim, milliseconds banded).
//!
//! **The intersection** is `scx_ssi::analytic::intersect` over the faces' uv boxes at the
//! pair's coincidence reach `allowed = coincidence_reach_3d(res, acc_a, acc_b, size)` (the
//! tolerance and the rounding of copies at the body's size, PF1179), the reach every
//! operation intersects these faces to; a procedural face is asked too, so a pair the
//! closed forms decide from the definitions (a spindle part against a cylinder, PF1563) is
//! decided as the builder decides it. A pair with a NURBS face, or one the
//! closed forms answer [`Closed::General`] for, goes to `scx_ssi::general::intersect` over
//! the same boxes at the same tolerance (task `CF4`), asking each branch's certificate for
//! [`WITHIN`]` allowed`. Its refusals are [`Undecided::SsiRefused`] with the cause, its
//! budget [`Why::Exhausted`]; an empty answer is its proof that the faces do not meet.
//! Tangent curves and points (the SSI's strip rule: surfaces that part by no more than the
//! tolerance between two crossings are one tangent piece), transversal points (a crossing
//! no longer than the tolerance) and the general method's touches are contacts, not
//! crossings.
//!
//! **Rim strips.** The general method resolves crossings inside its boxes, not ones along
//! their rims, and two adjacent faces meet exactly along a rim. So each face's box is first
//! cut by a strip at each side (a certified bound on the speed over the box, from
//! [`Surface::along`], turns an image width into a uv one). A point of the face in a strip
//! reaches the region's boundary within the strip's image along the iso-line to the side.
//! Where that boundary is a curve edge, it lies within the strip's width plus the face's
//! accuracy (the edge's distance from its pcurve) of an edge. So on a pair that shares an
//! edge the faces part from at second order (a smooth joint, [`Fold::Apart`], or a fold
//! whose bends part) the strip is cut **wide**,
//! `allowed - acc`: every point in it has `sd` at most `allowed`, and nothing there
//! crosses (row `PF81`: such faces are otherwise searched along their whole common rim,
//! where they part more slowly than the tolerance resolves). So too, on a pair that shares
//! vertices and no edge, each side that is a curve edge's pcurve ending at a shared vertex
//! (row `PF2470`): two drafted walls either side of a kink's corner face meet only at its
//! bottom vertex, within a wedge about `1e-5` radians wide, far inside what the corner's
//! ball can resolve ("Shared corners" below), and their nets' pads leave no narrow strip,
//! so the asks met the near-coincident walls at the vertex and refused there. Cut wide,
//! each wall's strip along its corner edge holds every point that close to its boundary
//! (the proof above), and what is left of the two is apart by about twice the strip.
//! Chosen from the topology before anything is asked. Other pairs and sides cut every strip
//! narrow, since a wider cut only moves the search's cell edges there. A side
//! a collapsed edge's point or a seam comes within the wide strip of is cut **narrow**,
//! [`RIM`]` allowed / 3`, and kept whole where one comes within that. The exception is a
//! seam running from side to side no wider across than the other direction's narrow strip
//! (a cylinder's or cone's): a point of a narrow strip reaching it first is within
//! `2 RIM allowed / 3` along it of its end, a vertex of curve edges, so its `sd` is at most
//! `RIM allowed`, inside the band the verdict leaves to [`Why::AtAllowance`]. A side is also
//! kept whole on a face with no loop and across a closed direction the box spans a whole
//! period of, where the box is cut to one period (it is an outward enclosure, longer by its
//! rounding). A face wholly in its strips has nothing deeper to cross with.
//!
//! **The band** (rows `PF945`, `PF1176`). Two faces that meet at a crease along a shared edge
//! lie within the coincidence of each other over a strip about `allowed / sin theta` wide,
//! far wider than the narrow strip, and there the general intersector's seed solve finds no
//! isolated root and sweeps the strip's side to the resolution. When the edge's pcurve on
//! each face is a side of its uv box, each face is given a band along that side, reaching
//! thousands of allowances from the other face (`band::APART`). The two bands are
//! proved first (`band`, by the mean value theorem along the edge and across the bands): every
//! point of both faces in them lies within the allowance of a face's boundary, so none
//! crosses. Then the first face less its band is asked against the second as the strips cut
//! it, and the first's band against the second less its band, and the answers are read as
//! one. A smooth joint, and a crease that closes to one at an end, is banded too, proved from
//! the bands' sides (`band`, "Flat ends"); faces sharing several edges get bands along each.
//! Pairs whose bands are not proved, and every other pair, are asked whole. A pair the
//! general intersector answers in closed form (`general::in_closed_form`: a ring torus and a
//! cylinder off its axis) is asked whole without bands, decided from the surfaces before
//! anything is asked: the form holds the whole curves, the crease's strip included, so the
//! bands would save no sweep, while each of the many boxes their tubes cut asks the pair
//! again (row `PF1826`: a disc's rim against a round running out through it, 267 asks
//! where its mirror image, whose band proof the budget's share for the pair cut short, asked
//! one).
//!
//! **Narrow ends** (row `PF1811`, the `narrow` module). A face with a curve edge's pcurve on
//! each of two opposite sides of its box (a chamfer between its rails) is no wider across,
//! near an end where the surface collapses, than twice the allowance: every point there lies
//! within the allowance of an edge, so nothing crosses in it. That end is found before any
//! ask (a certified bound on the speeds over it) and cut from the face's box with the rim
//! strips, and the band proof skips pieces inside it.
//!
//! **A traced branch is a fitted curve**, within its certificate's `c` of the true
//! intersection at every parameter (parametric Krawczyk, rounding included). Its points are
//! scored as the closed forms' are, and each piece's bracket is widened by its claim `3 c`
//! both ways: the true point `q` near a fitted point `p` lies within `c` of it, `p` lies
//! within `c` of each surface (`q` is on both), so `p`'s foot is within `2 c` of `q` and
//! `min(sd_a, sd_b)` differs between them by at most `3 c`. The search settles a bracket at
//! the allowance once it is within [`NEAR`]` allowed` plus the claims of the two pieces its
//! ends were read on (the top piece's, and the best lower bound's), the width their
//! certificates leave, unless its top piece reaches into a shared corner's ball ("Shared
//! corners" below), where cutting still decides. A piece of a tight branch is not held at
//! the width another, looser branch of the pair leaves (row `PF2379`: halfcyl3's torus and
//! cylinder, whose piece beside a vertex claims 1.9e-6 and was settled at 4.6e-4, twice
//! another branch's claim and 46 times the allowance). A crossing piece whose claim, less
//! its farthest distance from either face's boundary, is past the allowance is set aside
//! uncut (row `PF2747`, `Pair::futile`): no cut of it scores at or under the allowance, nor
//! its lower end past it, so it holds the pair open at the allowance.
//!
//! **Depth.** The intersection's points are scored by `f(p) = min(sd_a(p), sd_b(p))`, `sd`
//! the signed distance in space from `p` to the face's boundary edges (positive inside the
//! face, by [`Face::contains_uv`] at `p`'s foot): a curve that runs into both faces past
//! `allowed` is a crossing; one that leaves either face is not. The depth is the largest
//! `f` over the transversal curves, bracketed by a best-first search over pieces of each
//! curve: a piece's lower bound is `f` at its middle, its upper bound that plus the
//! farthest the piece's certified box reaches from the middle (`f` is 1-Lipschitz, up to
//! the curve's distance from the surfaces at the point, added). A piece that bound would
//! cut is also bounded by its one-sided Hausdorff distance to the boundary edge found
//! nearest its middle on either face (`scx_surface::curve_curve_gap`): no point lies
//! further from a face's boundary than from one of its edges, so a crossing that runs
//! beside an edge at the allowance is decided whole, not cut to the allowance's length. A
//! middle farther from every edge of a face than the width left to [`Why::AtAllowance`]
//! reaches past the allowance asks none of them, where its side of that face is decided and
//! its foot lies within half the allowance: the distance would settle nothing, and cutting
//! the piece does. Where cutting would not either, the distance still orders the search.
//! Each edge distance is `scx_surface::point_curve_gap`'s bracket, edges taken nearest box
//! first and skipped once their box is past the nearest distance found. The spans of a curve that follow an edge
//! the pair shares are not scored: there the faces meet along their common boundary, and
//! whether that edge lies on both faces is the gap check's question (`CF2a`). A traced branch
//! that stops short of the edge's end is cut over the part both cover, and scored past it.
//! A closed edge and a closed branch each start where they were cut, and are followed over
//! each other's starts.
//!
//! **Followed edges** (row PF1813). A traced branch within the follow reach of a shared
//! edge is taken to be the edge's own trace only where it lies on the edge's own sheet of each
//! face: at each sample of the edge and its foot on the branch, the face's point midway in uv
//! (the short way round a closed direction) between the edge's pcurve and the branch's lies
//! within the reach of the edge's point too. Near the edge's own trace the two uv points
//! are a reach apart at most, and the midway point lies between. A branch the face reaches
//! from far off over its surface (a wall that turns back over its edge and comes down
//! through the other face a zone and a half beside it) has its uv far from the edge's, and
//! the point midway is far from both: that branch is scored, not cut, so its crossing is
//! found and never taken as the edge (it is clean otherwise, wrongly). Where a face's use
//! has no pcurve, or the samples run on past a closed branch's end, the reach alone decides,
//! as before; a closed-form curve has no pcurves and is cut by the reach alone.
//!
//! **Shared corners** (row PF1213). No point lies further inside a face than its distance
//! from the end of one of the face's boundary edges, so a point within `d` of a vertex both
//! faces use scores at most `d` plus the vertex's gap: the least distance from it of an end
//! of a boundary edge of either face that ends there (a seam's end is none: the scores read
//! the boundary edges alone, row `PF2744`), measured (the vertex's recorded reach, at
//! least the resolution's zone, would take the whole allowance). A true crossing point lies
//! within its curve's bound `c` of the curve's points, so a piece whose box lies within `d`
//! of the vertex scores at most `d + gap + c`, the curve's own bound and not its claim `3 c`: two faces that meet only
//! at a shared vertex with a common tangent plane (a smooth corner), whose traced contact
//! claims more than the allowance, are proved clean there once the pieces beside the vertex
//! are within the allowance of it. Where a branch's claim is itself past the allowance,
//! the geometry at the vertex decides the pieces beside it (`corner`, ruled 12-05 (b)):
//! inside a ball round the vertex the faces are proved to meet only within an inner disc of
//! it, from their tangent plane, their curvatures over the ball and their edges' directions,
//! and a piece whose true points lie in the ball scores at most the disc's bound, so a
//! piece reaching into the ball is cut on past the certificate's width.
//! Outside the ball the certificates apply as before. Faces tangent at the vertex that the geometry
//! there does not separate leave the pair undecided naming it ([`Why::TangentCorner`]).
//!
//! **Node runs** (row PF2491). Beside a crossing node, where the faces are tangent, a traced
//! crossing's spans touching the node are bounded only by their reach from it, while the rest
//! are proved tightly; the certificate then carries that tighter bound outside balls about
//! its nodes (`general::Away`). A piece whose box is clear of the balls claims three times
//! the tighter bound, for the same reason as the whole bound's three (above); others claim
//! the whole bound. A crossing piece whose box, grown by its curve's own bound, lies within a
//! shared vertex's recorded accuracy of its point is the vertex's, as a touch within a
//! vertex's reach is: the op that made the vertex records the node run in its accuracy. Only
//! a recorded accuracy counts, never the zone's floor, which would take the whole allowance.
//!
//! **Corners decided first** (G-25 P3, ruled 12-06). Where two faces share vertices and no
//! edge (a corner patch touching a wall at one point), the general intersector asked about
//! the whole boxes meets their contact at the vertex, where the surfaces are tangent or
//! close, and refuses it. So before anything is intersected, each such vertex's ball is
//! proved as above (`corner`, with no branch claim yet: the radius derived there from the allowance,
//! cut to the nearest other edge); where it holds, every common point of the faces inside
//! the ball lies within the inner disc and scores at most the disc's bound, inside the
//! allowance. A uv box about the vertex's foot on each face whose image lies inside the
//! ball (`corner::hole`, from certified bounds on the surface's speeds and on the image of
//! its box) is then taken out of every ask: a common point with either face's parameters in
//! its hole lies in the ball, so the points left to find have both outside, and the asks
//! are the boxes less the holes (`corner::less`, at most four boxes a face). Each face's hole
//! stands on its own, so where one face's is not found (row `PF2715`: an edge of it at the
//! vertex lies in the ball whole) the other's is still taken out. A hole's sides
//! stop where its image's box first leaves the ball, and a uv box cannot cover the ball's
//! disc on a face, so a point of the ball beside it may still be asked and not resolved
//! (row `PF2331`: pt-11f84741's strip against its round, touching across at `0.76 r` from
//! the vertex). So the part of each face's box the ball may reach is cut into cells, each
//! kept when its image is proved in the ball (`corner::spent`), and the hole grows side by
//! side over them as one box (`corner::grown`), so the asks stay boxes. A vertex whose
//! ball is not proved leaves the asks whole, as before. An ask with either box's image
//! inside a proved ball is not asked either (row `PF2378`), by the same proof as a hole's:
//! the hole is one box about the foot, and the cuts by the bands and the holes leave
//! slivers beside it that lie in the ball too (dprism's torus beside its fill patch,
//! between a tube's dropped run and the hole, where the faces touch along the joint and
//! the intersector refuses).
//! So too at a vertex where a shared edge's side band is cut short of either face's box at
//! that end (row `PF2392`; `band` module doc, "Short edges"): the strip past the cut is asked
//! with the rest of the box up to the vertex, and where the faces leave the edge smoothly
//! their surfaces go on touching along the joint's line past it, beyond the face whose box
//! runs on (a loft split at its knots, the next section's face trimmed higher). The search
//! ran along that line until its budget ran out. The ball there bounds the points along the
//! edge inside it as at a tube's run (below), and its hole takes the touch out of the asks.
//! The same is done where the faces also share an edge, at a vertex where the edge's tube
//! drops an end run (row `PF1653`; `band` module doc, "Tubes": a straight edge coming in
//! beside the joint, rig 1207 r0-5). The run is left to the asks, where the faces touch
//! along the joint and the intersector refuses; the ball's shared-edge case (`corner`, "A
//! shared edge decides its own band") bounds the points along the edge inside it, and the
//! ball reaches at least as far as the run (its sizing only, `corner::local`'s `least`), so
//! its hole takes the run out of the asks and the bands' parts alike. A hole square about
//! the foot stops where its far corner on the side away from the run leaves the ball, short
//! of a run that leaves the vertex one way, leaving a thin column of the face between hole
//! and tube that the intersector cannot resolve (row `PF2307`, `touching_flat` r14/r15). So the
//! ball is sized up front to hold the certified image of the uv hull of the foot and the
//! runs' pcurve enclosures (`corner::reach_toward`), and the hole then grows each side the
//! runs lie beyond on its own (`corner::hole`). That square keeps its width across the run,
//! so where the ball is sized by the run's reach alone its corner across the run's far end
//! leaves the ball first and the square stops short of the kept tube, a column of the face
//! 0.025 wide on the shelled box's top beside its corner patches, where the faces touch along
//! the joint (row `PF2458`). So the runs' own hull with the foot, as narrow across as their
//! enclosures and within the reach the ball was sized to, is taken out of the asks beside the
//! square where its image lies in the ball (`corner::run_hole`). The search's balls
//! ("Shared corners") reach as far too (row `PF1983`): a branch the asks still traced in the
//! run, beside the hole, is decided by the ball that sized it. At other vertices of
//! a shared edge the bands decide what lies near the joint, and no ball is proved. A blend
//! face is read as its exact net here too ("Blend faces"): the same points, so the ball is
//! the face's. A pair asked as a procedural surface is refused at its first ask, so no ball
//! is proved for it.
//!
//! **Asks apart** (row SD47). Cutting the boxes by bands and corner holes leaves many small
//! asks (1207 after-boss round: 2,348 for the boss cylinder against the round), most of
//! them over parts of the faces far from each other, where the intersector finds nothing
//! but still pays its setup (the moved net, the survey's cells, the field side). So each ask
//! is first read from the surfaces' certified boxes over its two uv boxes
//! ([`Surface::box_over`]): where they lie apart along an axis by more than the reach (the
//! pair's allowance, or the coincidence of the accuracies as asked where that is larger),
//! no point of one lies within it of a point of the other, so there is no common point,
//! contact or touch to find, and the ask is not made. The answer is the one the intersector
//! owes them, nothing. Decided from the boxes before any ask, never after a refusal; a pair
//! asked as a procedural surface is still refused at its first ask.
//!
//! **Outside the face** (row `PF2378`). A face's uv box is the hull of its pcurves'
//! enclosures, which may reach past its region: dprism's torus, whose box runs to the quarter
//! turn its circles' arcs are enclosed by, 0.0064 of a turn past its trim. An ask's box that
//! [`Face::side_of_cell`] proves outside its face holds no point of it, so no common point,
//! and is not asked; beside a smooth joint such a sliver against the other face touches it
//! along the joint's continuation, and the intersector refuses. Decided before any ask, as
//! "Asks apart" is.
//!
//! **Blend faces** (PF1501). The general intersector has no enclosure of a procedural
//! surface and refuses one before any work. A blend's procedural surface is exactly its
//! placed net (its points are the net's at the same parameters), so a blend face is asked
//! as that NURBS net: the same points, no tolerance added. Other procedural surfaces are asked
//! as their nets within a bound ("Procedural faces as their nets"). The rim strips and the bands read the net too (its
//! speeds and partials), so the strips, the bands and the asks are of the same points
//! (PF1579). A blend face whose pair shares an edge it parts from slowly (a smooth joint, as
//! a blend meets its supports) is asked as its net only where the bands along every such
//! edge are proved, so no ask runs along the joint; otherwise it is still refused: asked
//! whole as nets, those pairs ran to the budget (1207 after-boss round 1.7 s -> 154 s, two
//! pairs Exhausted) where the refusal was immediate, and the joint's proof is G-25's (PF1483,
//! PF1487).
//!
//! **Procedural faces as their nets** (PF1620). A procedural face other than a blend's is not
//! its net, but its net is within `Procedural::bound` of it at the same parameters, a
//! certified bound: for a revolution or extrusion (a spindle's wall, a generator moved along
//! a vector) the definition's exact rational form with rounded controls, a few ulps of its
//! size; for a screw the exact net of its approximate turn, the bound adding the turn's
//! certified gap; for a path sweep, a draft wall, an offset and an in-volume surface a fit,
//! the bound the fit's certificate. Such a face is asked as that net, the same way as a
//! blend's, with its accuracy as asked grown by the bound, and each branch's distance from the
//! intersection, and from the surfaces, grown by both faces' bounds. The strips, the narrow
//! ends and the bands read the net too (its speeds, partials and images), so every distance
//! they bound runs between two points of the net, each within the bound (the pad) of the
//! face's point at the same parameters: each such reader takes the face's accuracy as its own
//! plus twice the pad, and the narrow strip as narrower by twice the pad (`net_accuracy`). A
//! face whose bound is not finite (a fit whose certificate failed) is still refused, and so is
//! a pair with a face whose accuracy on its net reaches the allowance: nothing read on that
//! net can settle anything under it (a tapered extrusion's draft walls, fitted at about half
//! the allowance, whose pairs asked so were left at the allowance, `Why::AtAllowance`, for
//! more work than the refusal); not a pair that shares no edge and no vertex, whose pads
//! together are within the ask's coincidence: it has no claim under the allowance to settle,
//! and a common point of its faces leaves its nets within the pads' sum, which the ask does
//! not answer empty (row `PF2671`). Where the two nets' pads alone leave a shared edge no band,
//! the bands read each face's definition instead, whose points are the face's (`band`
//! module doc, "Procedural definitions", row `PF2461`); a face so read whose own accuracy is
//! under the allowance is not refused for its net's (`band` module doc, "Framed sweeps", row
//! `PF2580`), and its pair is refused as before only where a shared edge is left unbanded.
//!
//! **Coincident surfaces** (two planes, two equal spheres, one cylinder): the faces cross
//! where one face's boundary runs inside the other, so each face's edges that the pair does
//! not share are scored against the other face's `sd`. Two faces of one surface whose
//! boundaries are all shared are one region or its complement (two lunes of a sphere): the
//! complement when the classifier found them leaving a shared edge apart, and then clean;
//! else undecided ([`Why::Enclosure`]). Only a shared piece the tracer gives with width
//! (`Overlap::has_width` at the allowance, as the boolean reads it) makes the faces one
//! surface; a piece of no width is where the patches only touch within the coincidence (a
//! small patch beside a face, PF1516), read as touch points for shells touching and not as
//! one surface: scoring a boundary against the other face's `sd` holds only on its surface.
//! A shared piece with width need not hold the whole of either face (a face that meets the
//! other at a shallow crease lies within the allowance of it over a strip, PF2399), so a
//! boundary point is scored against the other face `k` only where it lies within the
//! allowance of `k`'s surface: a point off that surface by more is no point of the shared
//! piece, whatever its `sd`, and is never a crossing. A point is proved within where its
//! foot's distance (a point of the surface, so at least the distance) is; elsewhere its
//! score has no lower bound. A piece is proved off where the surface's certified distance
//! floor from its middle over the face's uv box ([`Surface::distance_floor`], NURBS
//! included), less the box's reach from it, is past the allowance; it then scores nothing.
//! The depth of a crossing within the coincidence is its `sd`, as before, but against a
//! plane face it is also scored by its foot's depth in the face (PF2399 slice 2): the
//! least of `sd_k(p)` and `sd_k(q)`, `q` the orthogonal projection of `p` on the plane. A
//! boundary that rises off the plane straight over the plane face's own edge has its
//! height as `sd_k(p)`, which reaches the allowance where it leaves the strip, but its foot
//! lies on that edge, at depth about zero: it is no crossing (row PF2399's imported pair,
//! a rim rising over a plane's edge, was [`Why::AtAllowance`] by its height). A point
//! inside the face at a height within the allowance scores its foot's depth, at most its
//! `sd`. The projection is 1-Lipschitz, so the foot's depth is as `sd` on the plane, and a
//! piece's bound from it is its middle's plus the piece's reach, with no slack for the
//! height; every other bound on a piece (its edge distance, the cells in uv, the corners)
//! bounds `sd_k(p)` and so the least. On a curved face the point is scored by the least of
//! `sd_k(p)` and `sd_k(q)` too, `q` its foot on the surface (row PF2547), but only at the
//! point: the foot map stretches by up to `1 / (1 - kappa d)` at height `d`, so a piece's
//! upper bound still grows from `sd_k(p)`, which is at least the least. Without it a
//! boundary lying just inside the allowance off the face beside the face's own edge scored
//! its height, not a depth: pt-d759922e's slab wall, whose hole edge on the corner's top
//! leaves the section's top vertex about 1.9 degrees from face 6's top edge, lies 9.129e-3 off
//! face 6 at 0.28 along with its foot 4.5e-4 from that edge, and read as crossing at
//! [9.137e-3, 2.76e-2] against an allowance of 9.134e-3.
//!
//! **Tied folds on one surface** (row `PF2464`). A shared edge whose fold ties says only
//! that the classifier cannot tell which face lies where near it. Where the closed forms
//! prove the two surfaces one surface with width at the pair's reach (two planes closer
//! than it: a box thinner than its reach, whose wide faces a heal brought onto one edge),
//! there is no side to tell: the pair is read by the coincident rule above, as it was
//! before the faces shared the edge, and the tie is no [`Undecided::FacesTangent`]. Any
//! other tied pair, a NURBS face's included, stays [`Undecided::FacesTangent`].
//!
//! **Flat faces as their planes** (row `PF2832`). Two faces that each lie in a plane and
//! continue each other across a smooth joint (a swept bar's flat side and its bend's flat
//! side: one plane, the joint a straight angle) are one surface, but where either is a NURBS
//! net the closed forms are not asked and the general intersector traced the pair along the
//! whole joint, the faces' boxes within the allowance of each other there (rig 566's offset
//! shell: 100k to 255k units a pair, most of its gate's work). So where a shared edge is a smooth
//! joint, each face that is a plane, or a NURBS face whose surface `recognize_kinds` proves
//! within the face's recorded accuracy of a plane over its uv box (the zone where none is
//! recorded; nothing owed), is asked of the closed forms as that plane, over the box
//! enclosing its points' projections on the plane (`plane_box`). Where they answer that the
//! two are one plane, the pair is read by the coincident rule above (boundaries scored
//! against the other face's `sd`, a piece of no width a touch), on the faces' own
//! surfaces: the planes decide only that the faces are one surface, as the closed forms do
//! for two planes, and every score is read on the faces themselves. The faces lie within
//! their accuracies of the planes, so reading them as the planes raises no accuracy and the
//! pair's reach is unchanged. Any other answer, or a face proved no plane, leaves the pair
//! to be asked as before. Decided from the geometry before anything is asked. A NURBS face
//! with a collapsed edge's use or a point use (a pole chart's) is not read so: the proof
//! below needs its normal over the whole face, and that vanishes at the pole.
//!
//! *A net on its partner's cylinder* (row `PF2992`). The same reading for a cylinder face and
//! a NURBS face continuing it across a smooth joint (a sheared prism's wall on a body's own
//! cylinder, joined to that body's wall along an ellipse): the net is read as the cylinder
//! `recognize_kinds` proves within its recorded accuracy over its uv box (the zone where
//! none is recorded; nothing owed), charted on that cylinder by the box holding its net's
//! control points over one period of its box (`Cylinder::box_holding`, the box the boolean
//! reads such a net on), and the cylinder face as itself over its own box. Where the closed
//! forms answer that the two cylinders are one, the pair goes to the coincident rule on the
//! faces' own surfaces, as for two planes; any other answer asks the pair as before. The
//! continuing-boundary proof below is the plane's alone, so a cylinder's reading carries no
//! normal for it. Two nets, or a plane and a net, are still read as planes only.
//!
//! *On the partner's own surface* (row `PF3001`). A net's reading is proved within its bound
//! of the surface `C'` recognition fits it, and the closed forms prove `C'` one with the
//! partner's surface `C` only within the pair's reach, so the net alone could lie about
//! twice the reach off `C`, where the coincident rule skips boundary points and traces no
//! crossing. So where the closed forms answer one surface, each NURBS face is also proved
//! within its bound of the other face's reading itself (`C` where the other face is a plane
//! or a cylinder; the other net's reading where both are nets), by the surface certificate
//! over its uv box clipped to its domain; where that is not proved the pair is asked as
//! before. Only a reading's acceptance narrows: no pair is read that was not read before.
//!
//! *Continuing boundaries.* Where one face's boundary runs on past a corner both faces use
//! along the other face's own edge (the two bottom edges of a wall split by a connector),
//! the coincident rule scores it against the other face's `sd`, which is at most its
//! distance from the corner, while the point lies about as far from the other face's
//! surface: the two bounds tie at the allowance, a point that far from the corner neither
//! scored within it nor proved off the surface, and the search cut the piece down to the
//! floats' precision ([`Why::Precision`], a hair over the allowance). For a NURBS face read
//! as its plane, a boundary piece farther from the corner than its own width is proved to
//! have no nearest point of that surface inside the face ([`Pair::beyond_flat`]: a nearest
//! point inside the uv box lies on the surface's normal line through the point, and the
//! cells of the uv box within reach of the piece are each proved off that line, across the
//! plane, or outside the face). Its `sd` is then at most its distance from the surface, so
//! a point scored at all scores within the allowance: the piece scores nothing. Only such a
//! piece's bound moves; every other piece is scored as before, and a nearer one is cut
//! finer first.
//!
//! **The short-cut in uv** (task `CF3b`) comes before the search and settles a pair only
//! when it proves every item scores within the allowance; otherwise the search runs on
//! every item as if it had not been tried, so a pair it does not settle gets the same
//! verdict and bracket. An item is scored against the faces whose `sd` bounds it (both for
//! an intersection curve, the other face for a boundary edge). Each end of the item that
//! lies within the allowance of a boundary end of such a face is cut off as far as every
//! point of the piece cut stays within the allowance of that boundary point: `sd` is no
//! more than the distance to any boundary point. The rest is cut into cells (at most
//! [`UV_CELLS`] an item) and each cell read in the face's uv by
//! [`Face::side_of_cell`]; a cell outside one such face scores at most zero there. A
//! plane's cell is the item's box projected on the plane's frame: the feet themselves,
//! so a cell outside the face is `sd` below zero by its definition. On one surface in one
//! parameterization (the two faces' surfaces equal) a boundary edge's cell is its
//! pcurve's: each pcurve point lies outside the other face, and the edge lies within its
//! use's bound of it (at most the face's accuracy, so within the allowance), which `sd`
//! being 1-Lipschitz carries. A traced branch's cell on face `k` is its own pcurve's
//! there, when the pcurve's residual `r_k` plus the branch's claim is within the
//! allowance: each pcurve point outside the face lies within `r_k` of the branch and so
//! within `r_k + 3 c` of the true crossing. An item's end cut and plane cells take its
//! claim off the allowance too. A cell inside, or one still near the boundary at the cap,
//! sends the pair to the search.
//!
//! **Verdict** (74 R2): a lower bound past `allowed` is [`Finding::FacesCross`] with its
//! witness; an upper bound within it is clean; a bracket that closes to within
//! [`NEAR`]` allowed` still holding it is [`Why::AtAllowance`]; a piece that cannot be cut
//! finer is [`Why::Precision`]; a share of the budget spent, or [`PIECES`] pieces held, is
//! [`Why::Exhausted`].
//!
//! **Shells touching** (row `PF1120`, under [`Scope::Full`](crate::Scope) from
//! [`check`](crate::check) only). Two shells of one body meet only on topology they share: a
//! point loop's vertex, a vertex of two regions (BO25). A pair of faces with no shell in common
//! (neither side of one is a shell of the other) and no shared edge, which the crossing finds
//! clean, is asked once more: every item the crossing scored, its contact curves (tangent
//! curves, and a traced branch bound only to the surfaces) and its isolated points (tangent
//! points, short crossings, touches) are scored by `t(p) = min(sd_a(p), sd_b(p), |p - v| - r_v)`
//! over the vertices `v` the two faces share, `r_v` the vertex's reach (at least the zone)
//! plus twice the allowance. A lower bound past `-allowed` is [`Finding::ShellsTouch`]: a point
//! of the intersection within the allowance of both faces and held by no vertex, a void
//! touching its solid's skin inside a face at a point or along a curve, or crossing it within
//! coincidence. An upper bound within it is clean, a bracket that holds it is undecided
//! ([`Undecided::ShellsTouch`]). The search is the crossing's, every score lifted by twice the
//! allowance so that its threshold is the allowance; the edge distance and the short-cut in uv
//! bound scores from above by zero at best and are not asked. A pair of faces of one shell is
//! not asked (a skin that touches itself inside its faces is left), nor are points the rim
//! strips keep from the general intersector.
//!
//! **Budget** (74 R6): each pair in order gets an equal share of what is left; each piece
//! scored costs one unit and the foot and edge searches inside it charge their own.

use core::cell::OnceCell;
use core::cmp::Ordering;
use core::f64::consts::{FRAC_PI_2, PI};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap};
use std::sync::Arc;

use scx_bodyq::{BodyqError, FaceUv, face_uv};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, FaceSide, UseGeom, UvSide, VertexId};
use scx_curve::circle_gap::{arc_gap, circle_on_arc};
use scx_curve::{Curve, Curve2, CurveError, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis, closure};
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Contact, Intersection};
use scx_ssi::general::{self, Away, Branch, CurveBound, OnSurface, SharedRegion, Traced};
use scx_surface::certificate::{Analytic, Proof, on_analytic};
use scx_surface::{
    Aim, Bracket, Closed, GapError, RecognizeKinds, Short, Surface, SurfaceError, curve_curve_gap,
    point_curve_gap, recognize_kinds,
};

use crate::error::CheckError;
use crate::findings::{Finding, Undecided, VanishingTouch, Why};
use crate::gaps::{Found, NEAR};
use crate::{Fold, fold};

use self::corner::Local;

mod band;
mod corner;
mod fan;
mod narrow;
mod side;
mod wedge;

/// The most pieces one pair's search holds: past it the pair is undecided
/// ([`Why::Exhausted`]), as if its share had run out. A curve that runs along another
/// face's boundary without sharing its edge keeps `f` near zero over its whole length and
/// would otherwise be cut to the allowance (lengths over `2^16` allowances).
pub(crate) const PIECES: usize = 1 << 16;

/// The samples of a shared edge that must lie on an intersection curve for the curve to be
/// taken to follow the edge there.
const FOLLOW_SAMPLES: usize = 9;

/// The most uv cells one item is cut into by the short-cut in uv before the pair goes to
/// the search in space.
const UV_CELLS: usize = 64;

/// The share of the allowance a traced branch's certificate is asked for
/// (`general::intersect`'s `within`). A branch's claim is three times what its certificate
/// states, so at this share an exact certificate leaves the bracket `3/8` of the
/// allowance wide either way: a crossing at a tenth of the allowance is still proved
/// clean and one at twice it still found.
pub(crate) const WITHIN: f64 = 1.0 / 16.0;

/// Three times the width of the narrow rim strips (beside a seam or a collapsed point) the
/// general intersector is not asked about, as a share of the allowance (module doc):
/// [`NEAR`], the width the verdict already leaves to [`Why::AtAllowance`].
pub(crate) const RIM: f64 = NEAR;

/// Every crossing of two faces of `body`, and with `touch` every pair of shells that touch
/// (see the module doc). Never a false finding, and never an error but the stop.
pub(crate) fn run(
    body: &Brep,
    touch: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    run_pairs(body, &pairs(body), touch, budget, stop)
}

/// The crossings of the given pairs of faces of `body`, each asked as [`run`] asks it (the
/// lower id first), in the order given; a pair naming a face the body lacks is skipped.
pub(crate) fn run_pairs(
    body: &Brep,
    pairs: &[(FaceId, FaceId)],
    touch: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let mut out = Found::default();
    let n = pairs.len();
    // Each face's speeds over its box, worked out at its first pair and kept for the rest
    // (`band::AxisSpeeds`): a face is asked as the same surface over the same box in every
    // pair it is in, and its bands read the same surface in every pair (its definition or
    // its net, `pair`), keyed by whether it is the definition.
    let mut speeds = BTreeMap::new();
    // Each NURBS face's plane or cylinder where it is proved on one ([`read_as`]), read at its
    // first pair that asks and kept for the rest.
    let mut flats = BTreeMap::new();
    for (i, &(a, b)) in pairs.iter().enumerate() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let (a, b) = (a.min(b), a.max(b));
        let (Some(fa), Some(fb)) = (body.face(a), body.face(b)) else {
            continue;
        };
        let share = budget.remaining() / (n - i) as u64;
        let mut sub = Budget::new(share);
        pair(
            body,
            fa,
            fb,
            touch,
            &mut speeds,
            &mut flats,
            &mut sub,
            stop,
            &mut out,
        )?;
        // A share is at most what is left, so this charge fits.
        let _ = budget.charge(sub.used().min(share));
    }
    Ok(out)
}

/// The pairs whose boxes meet, and every pair with a face that has no box, each once, the
/// lower id first, in order.
pub(crate) fn pairs(body: &Brep) -> Vec<(FaceId, FaceId)> {
    let mut set = BTreeSet::new();
    let mut unboxed = Vec::new();
    for a in body.faces() {
        let Some(bx) = a.bounding_box() else {
            unboxed.push(a.id());
            continue;
        };
        for b in body.faces_meeting(bx) {
            let (x, y) = (a.id(), b.id());
            if x != y {
                set.insert((x.min(y), x.max(y)));
            }
        }
    }
    for (i, &x) in unboxed.iter().enumerate() {
        for &y in unboxed.iter().skip(i + 1) {
            set.insert((x.min(y), x.max(y)));
        }
    }
    set.into_iter().collect()
}

/// A boundary edge of a face: its curve, interval and certified box, and its pcurve on the
/// face (over the same interval).
#[derive(Clone)]
struct Bound<'a> {
    edge: EdgeId,
    curve: &'a Curve,
    over: Extent1d,
    bx: [Ivl; 3],
    uv: Option<&'a Curve2>,
}

/// Whether `e` is a seam of `face`: used more than once, by this face alone. A sheet's free edge,
/// used once, bounds it.
fn seam(e: Edge<'_>, face: Face<'_>) -> bool {
    e.fins().len() > 1 && e.uses().all(|w| w.face().id() == face.id())
}

/// Whether every use of `face` is a pcurve of an edge with a curve: then its boundary in uv
/// is pcurves whose images lie near edges' curves: [`bounds`]' (a seam's two pcurves part
/// no side from another), and nothing else (`Pair::outside_plane`, row `PF2744`).
fn pcurves_on_curves(face: Face<'_>) -> bool {
    face.uses().all(|u| {
        matches!(u.geom(), UseGeom::Pcurve { .. })
            && matches!(u.edge().shape(), EdgeShape::Curve { .. })
    })
}

/// The face's boundary edges: every edge with a curve that is not a [`seam`], each once.
/// `None` when one cannot be enclosed.
fn bounds(face: Face<'_>) -> Option<Vec<Bound<'_>>> {
    let mut out: Vec<Bound<'_>> = Vec::new();
    for l in face.loops() {
        for u in l.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            if out.iter().any(|b| b.edge == e.id()) || seam(e, face) {
                continue;
            }
            let p = curve.enclose_over(interval.min(), interval.max());
            let bx = [p.x, p.y, p.z];
            if !bx.iter().all(|c| c.is_finite()) {
                return None;
            }
            let uv = match u.geom() {
                UseGeom::Pcurve { curve, .. } => Some(curve),
                UseGeom::Point(_) => None,
            };
            out.push(Bound {
                edge: e.id(),
                curve,
                over: *interval,
                bx,
                uv,
            });
        }
    }
    Some(out)
}

/// Whether a face is asked of `scx_ssi::analytic`'s closed forms: every surface but a NURBS
/// net. A procedural face reaches the closed forms the builder's intersector reads (a spindle
/// part, an extrusion or revolution cut by a plane, a screw wall on a cylinder's axis, ...),
/// each chosen from the two definitions before anything is solved, so the check and the
/// builder share one answer (PF1563); a pair with none answers [`Closed::General`] and goes
/// to the general intersector as before.
const fn analytic(s: &Surface) -> bool {
    !matches!(s, Surface::Nurbs(_))
}

/// Whether a pair is asked of `scx_ssi::analytic`'s closed forms: both faces [`analytic`],
/// or a procedural face against a NURBS net (a revolution's face and a net across the plane
/// of its end meridian, the builder's own answer there, row PF2641).
const fn asks_closed_forms(a: &Surface, b: &Surface) -> bool {
    (analytic(a) && analytic(b))
        || matches!(
            (a, b),
            (Surface::Procedural(_), Surface::Nurbs(_))
                | (Surface::Nurbs(_), Surface::Procedural(_))
        )
}

/// The analytic kind a face is read as at a smooth joint (module doc, "Flat faces as their
/// planes" and "A net on its partner's cylinder").
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Read {
    /// A plane: a plane face, or a NURBS face proved flat.
    Plane,
    /// A cylinder: a cylinder face, or a NURBS face proved on a cylinder.
    Cylinder,
}

impl Read {
    /// What the pair of `a` and `b` is read as: a cylinder where one is a cylinder and the
    /// other a NURBS net (the net read as a cylinder too); a plane otherwise (two nets, or a
    /// plane and a net, as row PF2832 reads them).
    const fn of(a: &Surface, b: &Surface) -> Self {
        match (a, b) {
            (Surface::Cylinder(_), Surface::Nurbs(_))
            | (Surface::Nurbs(_), Surface::Cylinder(_)) => Self::Cylinder,
            _ => Self::Plane,
        }
    }
}

/// `face`'s uv box clipped to its surface's domain: the box is grown by rounding past a
/// NURBS surface's own knots, so it is read inside (as `scx_bodyq`'s face recognition does).
fn inside_box(face: Face<'_>) -> Option<Extent2d> {
    let bx = face.uv_box()?;
    let dom = face.surface().domain();
    let clip = |lo: f64, hi: f64, d: ParamDomain| match d {
        ParamDomain::Bounded(e) => (lo.max(e.min()), hi.min(e.max())),
        _ => d.up_to_cut(lo, hi),
    };
    let (x0, x1) = clip(bx.x_min(), bx.x_max(), dom.u);
    let (y0, y1) = clip(bx.y_min(), bx.y_max(), dom.v);
    Extent2d::from_bounds(x0, y0, x1, y1)
}

/// The surface of kind `kind` `face` lies on (module doc, "Flat faces as their planes" and "A
/// net on its partner's cylinder"): its own surface where that is of the kind; for a NURBS
/// face, the one `recognize_kinds` proves within the face's recorded accuracy (the zone where
/// none is recorded) of every point of its surface over its uv box, with nothing owed; else
/// `None` (none proved: the face is asked as itself, as before). The recognition's work is
/// charged to `budget`.
fn read_as(
    face: Face<'_>,
    kind: Read,
    zone: f64,
    stop: &Stop,
    budget: &mut Budget,
) -> Option<Surface> {
    match (face.surface(), kind) {
        (Surface::Plane(_), Read::Plane) | (Surface::Cylinder(_), Read::Cylinder) => {
            return Some(face.surface().clone());
        }
        // A face with a collapsed edge's use or a point use (a pole chart's) is not read as
        // its plane: its normal vanishes at the pole, so the continuing-boundary proof
        // ([`Pair::beyond_flat`]) has no bound there. A cylinder's reading has no such proof.
        (Surface::Nurbs(_), Read::Plane) if pcurves_on_curves(face) => {}
        (Surface::Nurbs(_), Read::Cylinder) => {}
        _ => return None,
    }
    let over = inside_box(face)?;
    let bound = read_bound(face, zone);
    let accuracy = Accuracy::new(Length::from_mm(bound))?;
    let kinds = match kind {
        Read::Plane => RecognizeKinds::Plane,
        Read::Cylinder => RecognizeKinds::Cylinder,
    };
    let mut own = Budget::new(budget.remaining());
    let found = recognize_kinds(face.surface(), &over, accuracy, kinds, &mut own, stop);
    // A share is at most what is left, so this charge fits.
    let _ = budget.charge(own.used().min(budget.remaining()));
    // None proved (none within the bound, or the recognition refused): not of the kind.
    match found {
        Ok(Some(r)) if r.owed.is_empty() && r.deviation.mm() <= bound => Some(r.surface),
        _ => None,
    }
}

/// The bound a NURBS face is read within at a smooth joint: its recorded accuracy, the zone
/// where none is recorded (module doc, "Flat faces as their planes").
fn read_bound(face: Face<'_>, zone: f64) -> f64 {
    face.accuracy()
        .map(|a| a.length().mm())
        .filter(|&a| a > 0.0)
        .unwrap_or(zone)
}

/// Whether `face` lies within its [`read_bound`] of `partner`, the surface the other face of a
/// smooth joint is read as (module doc, "On the partner's own surface"; row `PF3001`): true
/// for a face that is no NURBS net (it is read as itself); for a net, whether
/// [`on_analytic`] proves every point of its surface over its uv box clipped to its domain
/// ([`inside_box`]) within that bound of `partner` itself, with nothing owed. A refutation,
/// an undecided certificate, a partner of no analytic kind or a refusal is false: the pair is
/// then asked as before. The certificate's work is charged to `budget`.
fn on_partner(
    face: Face<'_>,
    partner: &Surface,
    zone: f64,
    stop: &Stop,
    budget: &mut Budget,
) -> bool {
    if !matches!(face.surface(), Surface::Nurbs(_)) {
        return true;
    }
    let Some(kind) = Analytic::of(partner) else {
        return false;
    };
    let Some(over) = inside_box(face) else {
        return false;
    };
    let Ok(Surface::Nurbs(net)) = face.surface().restrict(over) else {
        return false;
    };
    let bound = read_bound(face, zone);
    let Some(tol) = Accuracy::new(Length::from_mm(bound)) else {
        return false;
    };
    let mut own = Budget::new(budget.remaining());
    let proof = on_analytic(&net, &kind, tol, &mut own, stop);
    // A share is at most what is left, so this charge fits.
    let _ = budget.charge(own.used().min(budget.remaining()));
    matches!(proof, Ok(Proof::Proved { bound: b }) if b.mm() <= bound)
}

/// The plane `face` lies on, [`read_as`] a plane (module doc, "Flat faces as their planes").
#[cfg(test)]
fn flat(face: Face<'_>, zone: f64, stop: &Stop, budget: &mut Budget) -> Option<Surface> {
    read_as(face, Read::Plane, zone, stop, budget)
}

/// The box enclosing the points of `surface` over `uv` charted on the plane `plane` (their
/// orthogonal projections' coordinates along its frame's axes); `uv` itself where `surface`
/// is that plane. `None` where it cannot be enclosed.
fn plane_box(surface: &Surface, plane: &Surface, uv: Extent2d) -> Option<Extent2d> {
    let Surface::Plane(p) = plane else {
        return None;
    };
    if matches!(surface, Surface::Plane(_)) {
        return Some(uv);
    }
    let frame = p.frame();
    let o = frame.origin();
    let range = |d: Vec3| {
        let r = surface.along(d, uv)?.range;
        let at = Ivl::from(d.x) * Ivl::from(o.x)
            + Ivl::from(d.y) * Ivl::from(o.y)
            + Ivl::from(d.z) * Ivl::from(o.z);
        let r = r - at;
        r.is_finite().then_some(r)
    };
    let (x, y) = (range(frame.x().as_vec())?, range(frame.y().as_vec())?);
    Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)
}

/// The box in the cylinder `on`'s uv holding the points of `face`'s surface over its uv box
/// `uv`: `uv` itself where the face is that cylinder; for a NURBS face, the box holding its
/// net's control points over one period of `uv` ([`scx_surface::Cylinder::box_holding`]: the
/// net's points are in their hull, its weights being positive). `None` where it cannot be
/// enclosed.
fn cylinder_box(face: Face<'_>, on: &Surface, uv: Extent2d) -> Option<Extent2d> {
    let Surface::Cylinder(c) = on else {
        return None;
    };
    let surface = face.surface();
    if matches!(surface, Surface::Cylinder(_)) {
        return Some(uv);
    }
    let over = inside_box(face)?;
    let Surface::Nurbs(net) = surface
        .restrict(scx_surface::one_period(surface, over))
        .ok()?
    else {
        return None;
    };
    let points = net
        .points()
        .points()
        .iter()
        .map(|p| Point3::new(p[0], p[1], p[2]));
    c.box_holding(points).map(|(bx, _)| bx)
}

/// The closed form of two faces each read as one plane or one cylinder ([`read_as`], of the
/// kind [`Read::of`] the pair), asked of those surfaces over their boxes charted there
/// ([`plane_box`], [`cylinder_box`]), where it is that they are one surface, with the two
/// surfaces it is charted on; `None` for any other pair or answer (module doc, "Flat faces
/// as their planes", "A net on its partner's cylinder"). `flats` keeps each NURBS face's
/// reading of each kind for the pairs after.
#[allow(clippy::too_many_arguments)]
fn flat_coincident(
    [(a, ea), (b, eb)]: [(Face<'_>, Extent2d); 2],
    zone: f64,
    reach: [Accuracy; 2],
    res: Resolution,
    flats: &mut BTreeMap<(FaceId, Read), Option<Surface>>,
    stop: &Stop,
    budget: &mut Budget,
) -> Option<(Intersection, [Surface; 2])> {
    let kind = Read::of(a.surface(), b.surface());
    let mut read = |f: Face<'_>, budget: &mut Budget| match f.surface() {
        Surface::Nurbs(_) => flats
            .entry((f.id(), kind))
            .or_insert_with(|| read_as(f, kind, zone, stop, budget))
            .clone(),
        _ => read_as(f, kind, zone, stop, budget),
    };
    let pa = read(a, budget)?;
    let pb = read(b, budget)?;
    let (ba, bb) = match kind {
        Read::Plane => (
            plane_box(a.surface(), &pa, ea)?,
            plane_box(b.surface(), &pb, eb)?,
        ),
        Read::Cylinder => (cylinder_box(a, &pa, ea)?, cylinder_box(b, &pb, eb)?),
    };
    match analytic::intersect(&pa, &ba, &pb, &bb, reach, res) {
        // Each net proved on the other face's surface itself, not only on its own reading
        // (module doc, "On the partner's own surface"; row PF3001).
        // perf: one certificate per NURBS face of a pair the closed form proves one surface.
        Closed::Solved(x @ Intersection::Coincident(_))
            if on_partner(a, &pb, zone, stop, budget) && on_partner(b, &pa, zone, stop, budget) =>
        {
            Some((x, [pa, pb]))
        }
        _ => None,
    }
}

/// The largest record of the rim edges and vertices of either face that may lie where the
/// two meet (research 98; rulings 12-08 PF2329 S2 pair reach, option (c)). An edge counts
/// where its box, grown by its own record, meets the overlap of the faces' boxes. A vertex
/// counts where its grown box meets that overlap and, unless both faces reach it, where it
/// may lie within its record and the resolution of the other face's surface
/// ([`within_surface`]): a face's axis box is too loose a test for a point (shell/26766's
/// saddle-end vertex, 8.65e-3, sits inside the box of a slanted face that never comes near
/// it). A record counts where it is: one on a part of a rim the other face does not reach
/// does not loosen the pair, while one beside the overlap does, shared or not (the shared
/// boundary alone is too narrow for `rig_1207`'s round). `None` where none is recorded
/// there; where a face has no box, every rim edge record counts.
fn records_near(a: Face<'_>, b: Face<'_>, zone: f64) -> Option<Accuracy> {
    let overlap = match (a.bounding_box(), b.bounding_box()) {
        // Boxes apart: no point of either rim is near the other face.
        (Some(x), Some(y)) => Some(x.intersect(y)?),
        _ => None,
    };
    let near = |bx: Option<Extent3d>| match (overlap, bx) {
        (Some(o), Some(bx)) => !bx.are_disjoint(&o, 0.0),
        _ => true,
    };
    let mut edges = BTreeSet::new();
    let mut vertices = BTreeSet::new();
    let mut worst: Option<Accuracy> = None;
    let mut take = |r: Accuracy| {
        if worst.is_none_or(|w| r > w) {
            worst = Some(r);
        }
    };
    for f in [a, b] {
        for u in f.uses() {
            let e = u.edge();
            if !edges.insert(e.id()) {
                continue;
            }
            if let Some(r) = e.accuracy()
                && near(e.bounding_box())
            {
                take(r.acc);
            }
            for v in [e.start(), e.end()] {
                if !vertices.insert(v.id()) {
                    continue;
                }
                if let Some(r) = v.accuracy()
                    && near(v.bounding_box())
                    && vertex_near(v, a, b, r.acc, zone)
                {
                    take(r.acc);
                }
            }
        }
    }
    worst
}

/// Whether the vertex `v` of a pair's rims, recorded `acc`, may reach the pair: at once where
/// both faces reach it, else where it may lie within `acc` and `zone` of the surface of the
/// face whose rim it is not on.
fn vertex_near(
    v: scx_brep::Vertex<'_>,
    a: Face<'_>,
    b: Face<'_>,
    acc: Accuracy,
    zone: f64,
) -> bool {
    let reaches = |f: Face<'_>| f.uses().any(|u| u.edge().ends().contains(&v.id()));
    let reach = acc.length().mm() + zone;
    [a, b]
        .into_iter()
        .all(|f| reaches(f) || within_surface(f, v.point(), reach, zone))
}

/// Whether `p` may lie within `reach` of `face`'s surface over the face's uv box: `false`
/// only where certified enclosures of the surface over a cover of that box all lie farther
/// than `reach` (the face lies on its surface inside that box, so this bounds its distance to
/// the face too). A branch and bound on the least distance: the cell whose enclosure is
/// nearest `p` is taken first; once that nearest lower bound is past `reach`, every cell is;
/// a cell whose middle's point is within `reach` decides near; any other is split in four.
/// A cell whose enclosure is within the resolution `zone` of `p`, or that cannot be split,
/// counts as near (so near may be up to the zone past `reach`). Without a uv box or an
/// enclosure, near.
fn within_surface(face: Face<'_>, p: Point3, reach: f64, zone: f64) -> bool {
    let Some(uv) = face.uv_box() else {
        return true;
    };
    let surface = face.surface();
    let lower = |c: Extent2d| {
        surface.box_over(c).map(|bx| {
            let iv = [
                Ivl::new(bx.x_min(), bx.x_max()),
                Ivl::new(bx.y_min(), bx.y_max()),
                Ivl::new(bx.z_min(), bx.z_max()),
            ];
            (box_lower(p, &iv), bx.max_length())
        })
    };
    let Some((d, len)) = lower(uv) else {
        return true;
    };
    let mut cells = vec![(d, len, uv)];
    loop {
        let Some(k) = cells
            .iter()
            .enumerate()
            .min_by(|x, y| x.1.0.total_cmp(&y.1.0))
            .map(|(k, _)| k)
        else {
            return false;
        };
        let (d, len, c) = cells.swap_remove(k);
        if d > reach {
            return false;
        }
        let m = c.mid();
        if (surface.point(m) - p).length() <= reach || len <= zone {
            return true;
        }
        let (lo, hi) = (c.min(), c.max());
        if !(lo.x < m.x && m.x < hi.x && lo.y < m.y && m.y < hi.y) {
            return true;
        }
        for (x0, x1) in [(lo.x, m.x), (m.x, hi.x)] {
            for (y0, y1) in [(lo.y, m.y), (m.y, hi.y)] {
                let Some((q, (d, len))) =
                    Extent2d::from_bounds(x0, y0, x1, y1).and_then(|q| lower(q).map(|l| (q, l)))
                else {
                    return true;
                };
                cells.push((d, len, q));
            }
        }
    }
}

/// The pair `(a, b)`, `a` the lower id; with `touch`, whether their shells touch too.
/// `speeds` keeps each face's [`band::axis_speeds`] over its box as the pair asks it, by face
/// and by whether it is read on a procedural face's definition (the bands, module doc,
/// "Procedural faces as their nets"), for the pairs after this one.
#[allow(clippy::too_many_arguments)]
fn pair(
    body: &Brep,
    a: Face<'_>,
    b: Face<'_>,
    touch: bool,
    speeds: &mut BTreeMap<(FaceId, bool), Option<band::AxisSpeeds>>,
    flats: &mut BTreeMap<(FaceId, Read), Option<Surface>>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let (ia, ib) = (a.id(), b.id());
    // Each face's accuracy joined with the records of the rim edges and vertices near where
    // the two may meet ([`records_near`]): the pair may cross by such an entity's miss.
    let near = records_near(a, b, body.resolution().zone().mm());
    let accs = [a, b].map(|f| match (f.accuracy(), near) {
        (Some(x), Some(n)) => {
            if n > x {
                n
            } else {
                x
            }
        }
        (x, n) => x.or(n).unwrap_or(Accuracy::ZERO),
    });
    let res = body.resolution();
    // The coincidence reach the boolean reads (PF1179, one rule kernel-wide): the tolerance
    // and the rounding of the copies past it, at the largest coordinate the body reaches, so
    // the check never reads as a crossing what the boolean decided is one place.
    let size = body.bounding_box().map_or(0.0, |e| {
        [e.min(), e.max()]
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(0.0, |m: f64, x| m.max(x.abs()))
    });
    let allowed = coincidence_reach_3d(res, accs[0], accs[1], size).mm();
    let open = |why| Undecided::FacesCross {
        a: ia,
        b: ib,
        depth: whole(),
        allowed: Length::from_mm(allowed),
        why,
    };
    let (Some(ea), Some(eb), Some(ba), Some(bb)) = (a.uv_box(), b.uv_box(), bounds(a), bounds(b))
    else {
        out.undecided.push(open(Why::Enclosure));
        return Ok(());
    };
    // The contact classifier on each edge the pair shares.
    let zone = res.zone().mm();
    let shared: Vec<EdgeId> = ba
        .iter()
        .filter(|x| bb.iter().any(|y| y.edge == x.edge))
        .map(|x| x.edge)
        .collect();
    let mut apart = false;
    // A shared edge the faces part from slowly (module doc, rim strips).
    let mut slow = false;
    // The shared edges the faces part from slowly.
    let mut slow_edges: Vec<EdgeId> = Vec::new();
    // The first shared edge whose fold ties (module doc, "Tied folds on one surface").
    let mut tied: Option<EdgeId> = None;
    // Whether a shared edge is a smooth joint (module doc, "Flat faces as their planes").
    let mut smooth_joint = false;
    for &e in &shared {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        // An edge of more fins (a sheet standing on a solid's edge) is read on the pair's two
        // fins (row PF1963); where those do not part (a fold whose bends tie, or a leaving
        // not read) it is left to the search as before, not taken as tangent.
        let manifold = edge.fins().len() == 2;
        let read = fold(edge, [ia, ib], zone);
        if !manifold && matches!(read, Some(Fold::Tied) | None) {
            continue;
        }
        match read {
            Some(Fold::Apart { smooth }) => {
                apart = true;
                smooth_joint |= smooth;
                if smooth {
                    slow = true;
                    slow_edges.push(e);
                }
            }
            Some(Fold::Parted) => {
                slow = true;
                slow_edges.push(e);
            }
            Some(Fold::Tied) | None => {
                tied = tied.or(Some(e));
            }
        }
    }
    // A tied fold is decided only where the closed forms prove the faces one surface, with
    // width, at the pair's reach (module doc, "Tied folds on one surface"): then nothing lies
    // on either side of the other near the edge, and the coincident rule reads the pair.
    // That closed form is the pair's own, kept for the asking below.
    let mut proved_one: Option<Intersection> = None;
    if let Some(e) = tied {
        let one = if analytic(a.surface()) && analytic(b.surface()) {
            if budget.charge(1).is_err() {
                out.undecided.push(open(Why::Exhausted));
                return Ok(());
            }
            let reach = Accuracy::new(Length::from_mm(allowed)).map_or(accs, |r| [r, r]);
            match analytic::intersect(a.surface(), &ea, b.surface(), &eb, reach, res) {
                Closed::Solved(Intersection::Coincident(pieces))
                    if pieces.iter().any(|o| o.has_width(a.surface(), allowed)) =>
                {
                    Some(Intersection::Coincident(pieces))
                }
                _ => None,
            }
        } else {
            None
        };
        let Some(one) = one else {
            out.undecided.push(Undecided::FacesTangent {
                a: ia,
                b: ib,
                edge: e,
            });
            return Ok(());
        };
        proved_one = Some(one);
    }
    // A plane meeting a NURBS face only next to sides of its domain, from the nets (`side`
    // module doc): every common point is within the allowance of that face's boundary, so
    // no crossing.
    let accs_mm = accs.map(|acc| acc.length().mm());
    let faces = [a, b];
    let fits = |k: usize, strip, room| {
        let (Some(&face), Some(&acc)) = (faces.get(k), accs_mm.get(k)) else {
            return false;
        };
        side::boundary_within(face, strip, acc, zone, room, budget)
    };
    if side::meets_near_sides_only(a.surface(), b.surface(), allowed, fits) {
        return Ok(());
    }
    // A plane and a NURBS face meeting along shared edges, decided whole from the net's
    // height over the plane (`band` module doc, "Creases on a plane"; row PF2576): before the
    // strips and bands where a shared edge's pcurve runs across the net's box (no side band
    // is proved there), else at the first ask they leave. Where a cell is left undecided the
    // pair is asked as before, with its whole share.
    // perf: SD250 (PF2576): the cells' proof once on each plane x NURBS pair sharing an edge
    // that runs across the box or reaches an ask, in place of the crease's trace where it
    // decides.
    let mut creased = false;
    if band::crease::across_the_box([a, b], &shared, allowed) {
        creased = true;
        if band::crease::plane_crease_clean([a, b], &shared, allowed, zone, budget) {
            return Ok(());
        }
    }
    // The closed-form intersection: one unit (already charged and asked for a tied fold).
    if proved_one.is_none() && budget.charge(1).is_err() {
        out.undecided.push(open(Why::Exhausted));
        return Ok(());
    }
    // Two faces each a plane or a NURBS face proved flat, or a cylinder and a NURBS face
    // proved on a cylinder, meeting at a smooth joint (module doc, "Flat faces as their
    // planes", "A net on its partner's cylinder"): asked of the closed forms as those
    // surfaces, and taken only where that answer is that they are one surface. Decided from
    // the geometry before anything is asked; any other answer leaves the pair to be asked as
    // before.
    // perf: one plane or cylinder recognition per NURBS face in such a pair (kept for its
    // other pairs), and one closed form a pair, in place of the joint's trace where they are
    // one surface.
    let flat_one =
        if proved_one.is_none() && smooth_joint && !asks_closed_forms(a.surface(), b.surface()) {
            let reach = Accuracy::new(Length::from_mm(allowed)).map_or(accs, |r| [r, r]);
            flat_coincident([(a, ea), (b, eb)], zone, reach, res, flats, stop, budget)
        } else {
            None
        };
    // The surfaces the closed form's pieces are charted on: the faces' own, or their planes.
    let charted_on: [&Surface; 2] = match &flat_one {
        Some((_, [pa, pb])) => [pa, pb],
        None => [a.surface(), b.surface()],
    };
    let closed = if proved_one.is_some() {
        proved_one
    } else if let Some((x, _)) = &flat_one {
        Some(x.clone())
    } else if asks_closed_forms(a.surface(), b.surface()) {
        // The closed forms read the same reach: the intersector's tolerance is the largest
        // of the resolution and the accuracies it is given, so both are given as the reach.
        let reach = Accuracy::new(Length::from_mm(allowed)).map_or(accs, |r| [r, r]);
        match analytic::intersect(a.surface(), &ea, b.surface(), &eb, reach, res) {
            // Partly one surface (an extrusion partly in a plane): the traced answer reads
            // its crossings and its coincidence together.
            Closed::Solved(Intersection::Mixed { .. }) => None,
            Closed::Solved(x) => Some(x),
            _ => None,
        }
    } else {
        None
    };
    // The traced answer, and how far the bands' dropped tube end runs reach from each of
    // [`corners`] (0 where none, and where nothing is traced).
    let (traced, runs, trims): (Vec<Traced>, Vec<f64>, band::Trims) = if closed.is_some() {
        (Vec::new(), Vec::new(), Vec::new())
    } else {
        let within = Length::from_mm(allowed * WITHIN);
        // The rim strips (module doc): two units, one a face.
        if budget.charge(2).is_err() {
            out.undecided.push(open(Why::Exhausted));
            return Ok(());
        }
        // Each face's surface as the general intersector is asked it: a blend as its exact
        // net (module doc, "Blend faces"), whose speeds and partials the strips and bands
        // read too, so all three are of the same points.
        let [(net_a, pad_a), (net_b, pad_b)] = [as_asked(a.surface()), as_asked(b.surface())];
        let nets = [net_a, net_b];
        let pads = [pad_a, pad_b];
        // A procedural face's net is within its bound of the face's surface (module doc,
        // "Procedural faces as their nets"): each face's accuracy as asked carries it. A face whose
        // grown accuracy is no accuracy is refused as its surface would be (PF1632).
        let asked_accs = match grown(accs, [pad_a, pad_b]) {
            Ok(asked) => asked,
            Err(operand) => {
                out.undecided.push(Undecided::SsiRefused {
                    a: ia,
                    b: ib,
                    cause: SsiError::Procedural { operand },
                });
                return Ok(());
            }
        };
        // Each face's strips, narrow ends and bands are read on its net, so every distance
        // they bound ends a pad from the face's points at each end (module doc, "Procedural
        // faces as their nets"): each narrow strip is narrower by twice its face's pad, and
        // each face's accuracy on its net is its own plus twice the pad (0 for a face asked as
        // itself or as its exact net).
        let narrow = pads.map(|pad| net_room(allowed * RIM, pad) / 3.0);
        let on_net = [(accs[0], pad_a), (accs[1], pad_b)]
            .map(|(acc, pad)| net_accuracy(acc.length().mm(), pad));
        // Where the nets' pads alone leave a shared edge no band (`band` module doc,
        // "Procedural definitions"), the bands read each fitted procedural face's definition
        // that encloses its partials over the face's box: its points are the face's, so its
        // bands carry no pad. Elsewhere they read the nets, a pad off (a drafted wall fitted
        // within 1e-6, whose definition's enclosures are wider than its net's). Decided from
        // the pads and the surfaces before anything is asked.
        // perf: one definition `axis_speeds` per such face (kept for its other pairs), and
        // the band proof's enclosures on the definition's formula in place of the net's, only
        // on pairs whose bands the nets could not prove (row PF2461).
        let by_definition = !shared.is_empty() && band::pads_leave_no_band(pads, allowed);
        let own_speeds = [(a, ea, pad_a), (b, eb, pad_b)].map(|(f, bx, pad)| {
            if by_definition && pad > 0.0 {
                *speeds
                    .entry((f.id(), true))
                    .or_insert_with(|| band::axis_speeds(f.surface(), bx))
            } else {
                None
            }
        });
        // A face whose accuracy on its net reaches the allowance leaves no room under it:
        // no strip, band or claim read on the net can settle anything, so the pair is refused
        // as its surface would be, decided from the bounds before anything is asked (a draft
        // wall's fit at half the allowance: module doc, "Procedural faces as their nets").
        // Not where the face is read by its definition at the pair's shared edges and its own
        // accuracy is under the allowance (row PF2580, `band` module doc, "Procedural
        // definitions"): there the bands are proved on the definition, the strips read on
        // the net have no width, and the pair is refused as before unless every shared edge
        // is banded (below).
        // Nor on a pair that shares no edge and no vertex, where the two pads together are
        // within the ask's coincidence (row PF2671: opposite walls of a twisted sweep, 10 mm
        // apart): it has no strip, band or claim under the allowance to settle, only whether
        // the faces meet, and a common point of the faces has points of the two nets within
        // the pads' sum of each other, which the intersector does not drop (it drops a piece
        // pair only when proved apart by more than the coincidence) and so cannot answer
        // empty. It is asked on the nets as any pair is. Decided from the topology and the
        // bounds before anything is asked.
        let pads_within = (Ivl::from(pad_a) + Ivl::from(pad_b)).hi
            <= coincident(res, asked_accs[0], asked_accs[1]).mm();
        let apart = pads_within && shared.is_empty() && corners(body, a, b).is_empty();
        let [(held_a, lifted_a), (held_b, lifted_b)] = [
            (pads[0], on_net[0], own_speeds[0], accs[0]),
            (pads[1], on_net[1], own_speeds[1], accs[1]),
        ]
        .map(|(pad, on_net, own, acc)| {
            let held = pad > 0.0 && on_net >= allowed && !apart;
            (held, held && own.is_some() && acc.length().mm() < allowed)
        });
        let lifted = [lifted_a, lifted_b];
        if let Some(operand) = [held_a && !lifted_a, held_b && !lifted_b]
            .iter()
            .position(|&r| r)
        {
            out.undecided.push(Undecided::SsiRefused {
                a: ia,
                b: ib,
                cause: SsiError::Procedural { operand },
            });
            return Ok(());
        }
        // Wide strips only beside a slow parting, where the faces part too slowly for the
        // search to separate them at the narrow strip's rim (module doc).
        let wide = [(on_net[0], narrow[0]), (on_net[1], narrow[1])].map(|(acc, narrow)| {
            if slow {
                (allowed - acc).max(0.0)
            } else {
                narrow
            }
        });
        // Each face's narrow ends (module doc, "Narrow ends"), decided from the geometry
        // before anything is asked: no common point with its parameters there crosses.
        let ends = [(a, &nets[0], ea, on_net[0]), (b, &nets[1], eb, on_net[1])]
            .map(|(f, net, bx, acc)| narrow::ends(f, net, bx, (allowed - acc).max(0.0), budget));
        // Each face's speeds over its box, as asked (the same net and box in every pair).
        let face_speeds = [(a, &nets[0], ea), (b, &nets[1], eb)].map(|(f, net, bx)| {
            *speeds
                .entry((f.id(), false))
                .or_insert_with(|| band::axis_speeds(net, bx))
        });
        // On a pair meeting only at shared vertices, the sides along the curve edges that end
        // there are cut wide (module doc, "Rim strips"; row PF2470), chosen from the topology
        // before anything is asked.
        let at_corners: Vec<VertexId> = if shared.is_empty() {
            corners(body, a, b).iter().map(|k| k.vertex).collect()
        } else {
            Vec::new()
        };
        let corner_wide = on_net.map(|acc| (allowed - acc).max(0.0));
        let [at_a, at_b] = corner_wide.map(|w| (w, at_corners.as_slice()));
        let (Some(ia_box), Some(ib_box)) = (
            inner(
                a,
                &nets[0],
                ea,
                face_speeds[0].as_ref(),
                narrow[0],
                wide[0],
                at_a,
            )
            .and_then(|x| narrow::less(x, &ends[0])),
            inner(
                b,
                &nets[1],
                eb,
                face_speeds[1].as_ref(),
                narrow[1],
                wide[1],
                at_b,
            )
            .and_then(|x| narrow::less(x, &ends[1])),
        ) else {
            // A face wholly within its strips (or its narrow ends) scores within them
            // everywhere.
            return Ok(());
        };
        // The bands beside shared edges (module doc): each edge's two bands are proved
        // apart, so the first face less all its bands is asked against the other as the
        // strips cut it, and each band of the first against the second less that edge's band.
        // Decided before anything is asked. A pair answered in closed form is asked whole
        // (module doc, "The band").
        // A face whose surface is procedural as asked either way, its net or itself, is
        // refused at the pair's first ask, whatever its bands, and so is the pair (module doc,
        // "Blend faces"); the first face's operand where both would be, and the second's only
        // where the first is asked as no procedural surface either way. Then the bands are
        // proved only where they might leave nothing to ask (`band::banded`, row PF2396).
        let procedural = |s: &Surface| matches!(s, Surface::Procedural(_));
        let refused = procedural(&nets[0]) || (!procedural(a.surface()) && procedural(&nets[1]));
        let band::Banded {
            bands,
            trims: banded_trims,
        } = if general::in_closed_form(a.surface(), b.surface(), res, within) {
            band::Banded::default()
        } else {
            // Each face as its bands read it (`by_definition` above): its definition, no
            // pad, or its net.
            let read = [
                (a, &nets[0], pad_a, face_speeds[0], own_speeds[0]),
                (b, &nets[1], pad_b, face_speeds[1], own_speeds[1]),
            ]
            .map(|(f, net, pad, net_speeds, own)| match own {
                Some(sp) => (f.surface(), 0.0, Some(sp)),
                None => (&**net, pad, net_speeds),
            });
            band::banded(
                body,
                [a, b],
                read.map(|r| r.0),
                [ea, eb],
                [&ends[0], &ends[1]],
                [&ba, &bb],
                &shared,
                read.map(|r| r.2),
                read.map(|r| r.1),
                own_speeds.iter().any(Option::is_some),
                allowed,
                refused.then_some(ia_box),
                budget,
            )
        };
        // A face read on its definition past its net's room (`lifted`, above) leaves the pair
        // to its bands: where a shared edge is not banded the pair is refused as before,
        // decided from the bands before anything is asked (row PF2580).
        // perf: SD297 (row PF2580): such a pair's bands are proved where it was refused at
        // once: the framed quarter-turn sheets' whole Full check goes 0.72e9 -> 5.81e9
        // instructions (twist), 0.64e9 -> 5.13e9 (end scale) and 0.94e9 -> 9.22e9 (upright,
        // proved at 128 pieces; test profile), the images enclosed apart on the definitions
        // (`band::images_apart`); a cancellation through the frame law is the lever.
        if let Some(operand) = lifted.iter().position(|&l| l)
            && shared.iter().any(|e| !bands.iter().any(|(b, _)| b == e))
        {
            out.undecided.push(Undecided::SsiRefused {
                a: ia,
                b: ib,
                cause: SsiError::Procedural { operand },
            });
            return Ok(());
        }
        let rest = bands.iter().fold(vec![ia_box], |boxes, (_, [band_a, _])| {
            boxes.into_iter().flat_map(|bx| band_a.beyond(bx)).collect()
        });
        let mut asked: Vec<(Extent2d, Extent2d)> = rest
            .into_iter()
            .map(|x| (x, ib_box))
            .chain(bands.iter().flat_map(|(_, [band_a, band_b])| {
                let others = band_b.beyond(ib_box);
                band_a
                    .within(ia_box)
                    .into_iter()
                    .flat_map(move |x| others.clone().into_iter().map(move |y| (x, y)))
            }))
            .collect();
        // A blend face is asked as its net, whose points it is (module doc, "Blend faces"),
        // except beside a slow parting whose bands are not proved: decided from the pair's
        // shared edges and their bands before anything is asked (PF1501, PF1579).
        let unbanded = slow_edges
            .iter()
            .any(|e| !bands.iter().any(|(b, _)| b == e));
        let (sa, sb) = match Asked::of_pair(unbanded) {
            Asked::BlendAsNet => (&*nets[0], &*nets[1]),
            Asked::AsIs => (a.surface(), b.surface()),
        };
        // The corner holes (module doc, "Corners decided first"): at a vertex the faces
        // share (with no edge, or where a shared edge's tube drops an end run), a ball the
        // geometry proves holds no common point past its inner disc takes a uv box of each
        // face about the vertex out of every ask. Each face is read as its
        // net where that net is exactly its points (a blend's, row `PF1653`), else as itself.
        // Where a shared edge's tube drops an end run at the vertex, the ball reaches at least
        // past the run (`band` module doc, "Tubes").
        let charted = [(a, &nets[0], pad_a), (b, &nets[1], pad_b)]
            .map(|(f, net, pad)| if pad == 0.0 { &**net } else { f.surface() });
        // A procedural surface asked as itself is refused at the first ask, before any work
        // (module doc, "Blend faces"): no hole would save an ask, so no ball is proved.
        let refused_at_once = [sa, sb].iter().any(|s| matches!(s, Surface::Procedural(_)));
        let runs: Vec<f64> = corners(body, a, b)
            .iter()
            .map(|k| dropped_at(body, &bands, k.vertex))
            .collect();
        // The balls proved, each by its centre and radius: an ask with a box inside one is
        // not asked (module doc, "Corners decided first").
        let mut balls: Vec<(Point3, f64)> = Vec::new();
        for (k, &least) in corners(body, a, b)
            .iter()
            .zip(&runs)
            .filter(|_| !refused_at_once)
        {
            // With a shared edge, only a vertex a tube drops an end run at is left to the asks
            // near the joint; elsewhere the bands decide it and the ball would save no ask.
            // perf: a ball proved at every shared-edge vertex cost the blend room checks of
            // rig 021 +8% (65.2e9 -> 70.6e9 instructions) with no verdict moved. At the
            // dropped runs' vertices only (row PF1653, SD row asked): rig 021 +3.9% (67.7e9),
            // every-block cylinder crease r1 +1.7%, 1207 r0-5 round and check 60.2e9 ->
            // 67.6e9 (its two refused pairs now asked and decided).
            // So too where a shared edge's side band is cut short of either face's box at
            // the vertex (row PF2392; module doc, "Corners decided first"): the strip past the
            // cut is asked with the rest of the box up to the vertex, where the faces touch
            // along the joint's line run on past the edge.
            // perf: a ball proved at such vertices only, found by one `corner::foot` a face
            // and its bands read at a shared-edge vertex with no dropped run; a private loft
            // body's full check 4,391,286 units with one pair left Exhausted -> 1,434,504, all
            // decided (row PF2392, docs/research/88 "sc-hangs-4 slice 2").
            let short = || {
                [(a, ia_box), (b, ib_box)]
                    .iter()
                    .enumerate()
                    .any(|(j, &(f, bx))| {
                        // Every foot: a face whose seam runs into the vertex has one at each
                        // end of its box across it (row PF2850).
                        corner::feet(f, k.vertex).into_iter().any(|at| {
                            bands.iter().any(|(e, strips)| {
                                body.edge(*e).is_some_and(|e| e.ends().contains(&k.vertex))
                                    && strips.get(j).is_some_and(|s| s.cut_short_at(at, bx))
                            })
                        })
                    })
            };
            // And where both faces are collapsed to the vertex (row `PF2850`, the pf87 dome's
            // halves at their pole): the bands along the shared edges run to within a hair of
            // the pole, and the asks between them meet there, where both faces lie within the
            // allowance of each other all round.
            // perf: one walk of each face's loop per shared-edge vertex, and a ball where both
            // faces are collapsed there.
            let poles = || corner::collapsed_at(a, k.vertex) && corner::collapsed_at(b, k.vertex);
            if !shared.is_empty() && least == 0.0 && !short() && !poles() {
                continue;
            }
            // Where both faces are collapsed to the vertex, a side band's dropped run there
            // too (row `PF2850`, [`pole_runs`]).
            let towards = [(a, ia_box, 0), (b, ib_box, 1)].map(|(f, bx, j)| {
                let mut runs = toward_run(body, &bands, k.vertex, j);
                if poles() {
                    runs.extend(pole_runs(body, &bands, f, bx, k.vertex, j));
                }
                runs
            });
            // The ball's reach is chosen once, from the geometry, before anything is asked:
            // at least the dropped runs' reach, and far enough that the certified image of
            // each face's uv hull of the foot and its dropped runs lies in it, so the hole
            // can take the whole run (row `PF2307`, `corner::reach_toward`). One ball, no
            // second try at another radius.
            // perf: one hull image enclosure per face here, and the ball's charts and holes of
            // the wider reach; touching_flat round and check fell (r14 124.8e9 -> 53.8e9
            // instructions, r16 214.5e9 -> 39.5e9), r3 unchanged (row PF2307).
            let reach = [(a, ea, 0), (b, eb, 1)]
                .iter()
                .filter_map(|&(f, uv, j)| {
                    let at = body.vertex(k.vertex)?.point();
                    corner::reach_toward(f, charted.get(j)?, uv, k.vertex, at, towards.get(j)?)
                })
                .fold(least, f64::max);
            let Local::Ball { at, r, .. } = corner::local(
                body,
                [a, b],
                charted,
                [&ba, &bb],
                k.vertex,
                k.gap,
                allowed,
                0.0,
                reach,
                &banded_trims,
            ) else {
                continue;
            };
            balls.push((at, r));
            // Each face's hole on its own: a common point with either face's parameters in
            // its hole lies in the ball, so one face's hole is taken out where the other's is
            // not found (row `PF2715`: a short edge of the other face's at the vertex lies in
            // the ball whole, and its passage is not read).
            let found = [
                corner::hole(a, charted[0], ea, k.vertex, at, r, &towards[0]),
                corner::hole(b, charted[1], eb, k.vertex, at, r, &towards[1]),
            ];
            if found.iter().all(Option::is_none) {
                continue;
            }
            // perf: where one hole is found and the other not, the found one is grown and cut
            // out where before the asks were left whole: `corner::spent`'s cells for that face,
            // and its asks cut in up to four.
            // Each hole grown, as one box, over the cells beside it whose image lies in the
            // ball (row `PF2331`, `corner::spent`, `corner::grown`), and, where a tube dropped
            // a run at the vertex, the run's own hull beside it (`corner::run_hole`, row
            // PF2458): the square about the foot stops where its far corner across the run
            // leaves the ball, short of the kept tube. A face with the square alone is cut by
            // it as before ([`corner::less`]); a face with none is not cut.
            let [ha, hb] = found;
            let holes = [(a, 0, ea, ha), (b, 1, eb, hb)].map(|(f, j, uv, h)| {
                let Some(h) = h else {
                    return Vec::new();
                };
                let h = charted.get(j).map_or(h, |s| {
                    let sx = corner::seam_box(f, s, k.vertex, uv);
                    corner::grown(h, &corner::spent(f, s, sx, k.vertex, at, r, h), sx)
                });
                let run = towards
                    .get(j)
                    .and_then(|t| corner::run_hole(f, charted.get(j)?, uv, k.vertex, at, r, t));
                let mut hs = vec![h];
                // perf: a seam's copies of the hole, only where a face's seam runs into the
                // vertex (row PF2850).
                if let Some(s) = charted.get(j) {
                    hs.extend(corner::seam_copies(f, s, k.vertex, h));
                    // Only where both faces are collapsed to the vertex (row `PF2850`): beside
                    // a face that is not (11429 call 6's revolved face on its axis against a
                    // plane), the strip changed the asks and two pairs were refused.
                    if poles() {
                        hs.extend(corner::pole_holes(f, s, uv, k.vertex, at, r));
                    }
                }
                hs.extend(run);
                hs
            });
            let less = |bx: Extent2d, hs: &[Extent2d]| match hs {
                [] => vec![bx],
                [h] => corner::less(bx, *h),
                _ => corner::less_all(bx, hs),
            };
            let [holes_a, holes_b] = holes;
            asked = asked
                .iter()
                .flat_map(|&(x, y)| {
                    let ys = less(y, &holes_b);
                    less(x, &holes_a)
                        .into_iter()
                        .flat_map(move |x| ys.clone().into_iter().map(move |y| (x, y)))
                })
                .collect();
        }
        // An ask whose two boxes lie apart by more than the coincidence is not asked (module
        // doc, "Asks apart"): decided from the boxes before the intersector is called, and
        // never for a procedural surface asked as itself, which is refused at its first ask.
        let reach = allowed.max(coincident(res, asked_accs[0], asked_accs[1]).mm());
        let mut all = Vec::with_capacity(asked.len());
        for (ea, eb) in asked {
            if !refused_at_once && boxes_apart([sa, sb], [&ea, &eb], reach) {
                continue;
            }
            // A box whose image lies in a proved ball (module doc, "Corners decided first"),
            // or that holds no point of its face (module doc, "Outside the face"), leaves no
            // common point to find.
            // perf: an image enclosure per ask and ball, and a cell's side per ask (row
            // PF2378, docs/research/88 "split-gaps-1 slice 2").
            let spent = [(a, charted[0], ea), (b, charted[1], eb)]
                .into_iter()
                .any(|(f, s, bx)| {
                    balls.iter().any(|&(at, r)| corner::within(s, bx, at, r))
                        || f.side_of_cell(bx) == Some(UvSide::Outside)
                });
            if !refused_at_once && spent {
                continue;
            }
            // The crease proof where it was not tried before the strips (above).
            if !creased {
                creased = true;
                if band::crease::plane_crease_clean([a, b], &shared, allowed, zone, budget) {
                    return Ok(());
                }
            }
            match general::intersect(sa, &ea, sb, &eb, asked_accs, res, within, budget, stop) {
                // A net within a bound of its face widens each branch's distance from the
                // faces' intersection by both bounds (module doc, "Procedural faces as their nets").
                Ok(mut t) => {
                    // A shared region beside a vertex where one face vanishes, every point of
                    // it within that run's reach, is the faces' touch there, not one surface
                    // (module doc, "A face vanishing at the vertex", row PF2606).
                    if !t.coincident.is_empty()
                        && let Some(vertex) =
                            corner::vanishing_touch(body, [a, b], [sa, sb], [&ea, &eb], allowed)
                    {
                        t.coincident.clear();
                        let touch = VanishingTouch {
                            a: ia,
                            b: ib,
                            vertex,
                        };
                        if !out.touches.contains(&touch) {
                            out.touches.push(touch);
                        }
                    }
                    all.push(widened(t, pad_a + pad_b));
                }
                Err(SsiError::Stopped) => return Err(CheckError::Cancelled),
                Err(SsiError::Budget(_)) => {
                    out.undecided.push(open(Why::Exhausted));
                    return Ok(());
                }
                Err(cause) => {
                    out.undecided.push(Undecided::SsiRefused {
                        a: ia,
                        b: ib,
                        cause,
                    });
                    return Ok(());
                }
            }
        }
        (all, runs, banded_trims)
    };
    // A crossing branch's 3D curve, as the curve kind the scores read, with its distance from
    // the intersection. A contact's bound is of the surfaces alone, and cannot widen a score.
    let fitted: Vec<(Curve, &Branch, Length)> = traced
        .iter()
        .flat_map(|t| &t.branches)
        .filter_map(|b| match b.certificate.curve {
            CurveBound::ToIntersection(d) => Some((Curve::Nurbs(b.curve.clone()), b, d)),
            CurveBound::ToSurfaces(_) => None,
        })
        .collect();
    // Faces of shells that share neither and meet on no edge: their contacts too (module doc,
    // shells touching).
    let touch = (touch && shared.is_empty() && apart_shells(a, b)).then(|| {
        let mut t = Touch {
            curves: Vec::new(),
            points: Vec::new(),
        };
        if let Some(Intersection::Pieces { curves, points }) = &closed {
            for c in curves.iter().filter(|c| c.contact != Contact::Transversal) {
                t.curves.push((c.curve.clone(), c.near, c.span));
            }
            t.points.extend(points.iter().map(|p| (p.point, 0.0)));
        }
        if let Some(Intersection::Coincident(pieces)) = &closed {
            let [on, _] = charted_on;
            for o in pieces.iter().filter(|o| !o.has_width(on, allowed)) {
                t.points.extend(o.on_a.iter().map(|&q| (on.point(q), 0.0)));
            }
        }
        for tr in &traced {
            for br in &tr.branches {
                if let CurveBound::ToSurfaces(d) = br.certificate.curve {
                    t.curves
                        .push((Curve::Nurbs(br.curve.clone()), d, br.curve.domain()));
                }
            }
            t.points.extend(tr.touches.iter().map(|p| (p.point, 0.0)));
            // A shared piece of no width is a touch (module doc, coincident surfaces).
            for r in &tr.coincident {
                if let SharedRegion::Polygon(o) = r
                    && !o.has_width(a.surface(), allowed)
                {
                    t.points
                        .extend(o.on_a.iter().map(|&q| (a.surface().point(q), 0.0)));
                }
            }
        }
        t
    });
    // A closed form's curve stands off only where it answers a near pair.
    let off = match &closed {
        Some(Intersection::Pieces { curves, .. }) => {
            curves.iter().map(|c| claim_of(c.near)).fold(0.0, f64::max)
        }
        _ => 0.0,
    };
    let claims = fitted.iter().map(|(_, _, c)| claim_of(*c));
    // Each NURBS face read as its plane, with that plane's normal, and each face read as a
    // cylinder, with that cylinder (module doc, "Flat faces as their planes", continuing
    // boundaries; "A net on its partner's cylinder").
    let flat = match &flat_one {
        Some((_, planes)) => {
            let mut out = [None, None];
            for ((slot, face), plane) in out.iter_mut().zip([a, b]).zip(planes) {
                match (face.surface(), plane) {
                    (Surface::Nurbs(_), Surface::Plane(p)) => {
                        *slot = Some((Lean::Plane(p.frame().z().as_vec()), OnceCell::new()));
                    }
                    (_, Surface::Cylinder(c)) => {
                        *slot = Some((Lean::Cylinder(*c), OnceCell::new()));
                    }
                    _ => {}
                }
            }
            out
        }
        None => [None, None],
    };
    let pair = Pair {
        body,
        faces: [a, b],
        bounds: [ba, bb],
        caps: [a, b].map(span_of),
        width: (NEAR * allowed * 0.25).max(f64::MIN_POSITIVE),
        allowed,
        settles: settles(allowed, claims.fold(off, f64::max)),
        offset: 0.0,
        kept: Vec::new(),
        corners: corners(body, a, b),
        runs,
        trims,
        claim: fitted
            .iter()
            .map(|(_, _, c)| claim_of(*c))
            .fold(0.0, f64::max),
        locals: OnceCell::new(),
        flat,
    };
    let shared_bounds: Vec<&Bound<'_>> = pair.bounds[0]
        .iter()
        .filter(|x| shared.contains(&x.edge))
        .collect();
    let mut items: Vec<Item<'_>> = Vec::new();
    let mut coincident = false;
    match &closed {
        Some(Intersection::Pieces { curves, .. }) => {
            for c in curves.iter().filter(|c| c.contact == Contact::Transversal) {
                let claim = claim_of(c.near);
                let spans = unshared(
                    &c.curve,
                    c.span,
                    &shared_bounds,
                    2.0 * allowed + claim,
                    None,
                    None,
                    budget,
                    stop,
                );
                for (s0, s1) in match spans {
                    Ok(s) => s,
                    Err(h) => return halt(h, open, out),
                } {
                    items.push(Item {
                        claim,
                        ..Item::on(&c.curve, s0, s1)
                    });
                }
            }
        }
        // Only a piece with width makes the faces one surface, as for the traced answer: a
        // closed form's piece of no width (two extrusions of one circle meeting end to end
        // along a ruling, PF2021) is a touch.
        Some(Intersection::Coincident(pieces)) => {
            coincident = pieces.iter().any(|o| o.has_width(charted_on[0], allowed));
        }
        _ => {}
    }
    for (curve, br, c) in &fitted {
        let claim = claim_of(*c);
        let tol = 2.0 * allowed + claim;
        // A branch follows a shared edge only on the edge's own sheet of each face (module
        // doc, "Followed edges"): the edge's pcurve on each face, and the branch's, at each
        // sample and its foot.
        // perf: two surface points per follow sample of a branch near a shared edge.
        let sheet = |bd: &Bound<'_>, t: f64, s: f64| {
            let edge_uv = [
                bd.uv,
                pair.bounds[1]
                    .iter()
                    .find(|x| x.edge == bd.edge)
                    .and_then(|x| x.uv),
            ];
            let q = bd.curve.point(t);
            // A closed branch's feet are unwrapped past its ends.
            let d = br.curve.domain();
            let s = if (d.min()..=d.max()).contains(&s) {
                s
            } else {
                d.min() + (s - d.min()).rem_euclid(d.max() - d.min())
            };
            [a.surface(), b.surface()]
                .into_iter()
                .zip(edge_uv)
                .zip(&br.pcurves)
                .all(|((surface, on_edge), on_branch)| {
                    on_edge.is_none_or(|e| {
                        let mid = between(surface, e.point(t), on_branch.point(s));
                        (surface.point(mid) - q).length() <= tol
                    })
                })
        };
        let spans = unshared(
            curve,
            br.curve.domain(),
            &shared_bounds,
            tol,
            Some(allowed - claim),
            Some(&sheet),
            budget,
            stop,
        );
        let residual = br.certificate.on_surface.map(|o| match o {
            OnSurface::Exact => 0.0,
            OnSurface::Within(r) => r.mm(),
        });
        for (s0, s1) in match spans {
            Ok(s) => s,
            Err(h) => return halt(h, open, out),
        } {
            items.push(Item {
                claim,
                branch: Some((&br.pcurves, residual)),
                away: br.certificate.away,
                ..Item::on(curve, s0, s1)
            });
        }
    }
    // Only a shared piece with width makes the faces one surface there; one of no width is
    // where the patches only touch within the coincidence (`Overlap::has_width`, as the
    // boolean reads it), and the faces' boundaries are not asked against each other for it.
    let wide = |r: &SharedRegion| match r {
        SharedRegion::Polygon(o) => o.has_width(a.surface(), allowed),
        SharedRegion::InBothFaces(_) => true,
    };
    coincident |= traced.iter().any(|t| t.coincident.iter().any(wide));
    if coincident {
        let before = items.len();
        for (k, other) in [(0, 1), (1, 0)] {
            let mine = pair.bounds.get(k).map_or(&[][..], |v| &v[..]);
            for bd in mine.iter().filter(|x| !shared.contains(&x.edge)) {
                items.push(Item {
                    target: Target::Against(other),
                    uv: bd.uv,
                    ..Item::on(bd.curve, bd.over.min(), bd.over.max())
                });
            }
        }
        if items.len() == before && !apart {
            // One surface, the same edges bounding both: the faces are one region or
            // its complement, and faces that leave a shared edge apart are not one.
            out.undecided.push(open(Why::Enclosure));
            return Ok(());
        }
    }
    let crossed = if items.is_empty() {
        Outcome::Clean
    } else {
        pair.verdict(&items, budget, stop)?
    };
    match crossed {
        Outcome::Clean => {}
        Outcome::Over { witness, depth } => {
            out.list.push(Finding::FacesCross {
                a: ia,
                b: ib,
                witness,
                depth,
                allowed: Length::from_mm(allowed),
            });
            return Ok(());
        }
        Outcome::Open { depth, why } => {
            out.undecided.push(Undecided::FacesCross {
                a: ia,
                b: ib,
                depth,
                allowed: Length::from_mm(allowed),
                why,
            });
            return Ok(());
        }
    }
    let Some(touch) = touch else {
        return Ok(());
    };
    if items.is_empty() && touch.curves.is_empty() && touch.points.is_empty() {
        return Ok(());
    }
    // The faces do not cross: whether their shells touch (module doc). Every item scored for
    // the crossing, and the contacts besides.
    for c in &touch.curves {
        items.push(Item {
            claim: claim_of(c.1),
            ..Item::on(&c.0, c.2.min(), c.2.max())
        });
    }
    let pair = Pair {
        offset: 2.0 * allowed,
        kept: kept(body, a, b, allowed),
        ..pair
    };
    let touched = pair.touch(&items, &touch.points, budget, stop)?;
    let allowed = Length::from_mm(allowed);
    match touched {
        Outcome::Clean => {}
        Outcome::Over { witness, .. } => out.list.push(Finding::ShellsTouch {
            a: ia,
            b: ib,
            witness,
            allowed,
        }),
        Outcome::Open { why, .. } => out.undecided.push(Undecided::ShellsTouch {
            a: ia,
            b: ib,
            allowed,
            why,
        }),
    }
    Ok(())
}

/// The uv boxes enclosing face `k`'s tubes' dropped end runs at `vertex` (row `PF2307`): the
/// hole about the vertex grows to hold them ([`corner::hole`]). Empty where no tube of the
/// face drops a run there.
fn toward_run(
    body: &Brep,
    bands: &[(EdgeId, [band::Strip; 2])],
    vertex: VertexId,
    k: usize,
) -> Vec<Extent2d> {
    let mut out = Vec::new();
    for (e, strips) in bands {
        let (Some(edge), Some(band::Strip::Tube(_, _, runs))) = (body.edge(*e), strips.get(k))
        else {
            continue;
        };
        let ends = [edge.start().id(), edge.end().id()];
        for (end, run) in ends.iter().zip(runs) {
            if let (true, Some(run)) = (*end == vertex, run) {
                out.push(*run);
            }
        }
    }
    out
}

/// Where both faces are collapsed to `vertex` (row `PF2850`, the pf87 dome's halves at their
/// pole): the uv boxes of face `k`'s side bands' strips past their stretch toward the vertex,
/// on each band that dropped a failing end run there (`band` module doc, "Failing ends").
/// The run is left to the asks with the rest of the box, beside the joint, where the faces lie
/// within the allowance of each other and the intersector sweeps it; taken toward the ball as
/// a tube's run is ([`toward_run`]), the ball is sized to hold it and the hole grows over it.
/// `bx` is the face's box as asked. Sizing only: every box the hole takes is proved in the
/// ball by its own image.
fn pole_runs(
    body: &Brep,
    bands: &[(EdgeId, [band::Strip; 2])],
    f: Face<'_>,
    bx: Extent2d,
    vertex: VertexId,
    k: usize,
) -> Vec<Extent2d> {
    let Some(at) = corner::foot(f, vertex) else {
        return Vec::new();
    };
    bands
        .iter()
        .filter_map(|(e, strips)| {
            let edge = body.edge(*e)?;
            let strip = strips.get(k)?;
            let ends = [edge.start().id(), edge.end().id()];
            ends.iter()
                .zip(strip.dropped())
                .any(|(&v, d)| v == vertex && d > 0.0)
                .then(|| strip.run_toward(bx, at))
                .flatten()
        })
        .collect()
}

/// How far the dropped end runs of the tubes in `bands` reach from `vertex` (`band::Strip::
/// dropped`), the largest over the bands' edges that end there; 0 where none does.
fn dropped_at(body: &Brep, bands: &[(EdgeId, [band::Strip; 2])], vertex: VertexId) -> f64 {
    bands
        .iter()
        .filter_map(|(e, strips)| Some((body.edge(*e)?, strips)))
        .flat_map(|(e, strips)| {
            let [start, end] = [e.start().id(), e.end().id()];
            strips.iter().flat_map(move |s| {
                let [d0, d1] = s.dropped();
                [(start, d0), (end, d1)]
            })
        })
        .filter(|&(v, _)| v == vertex)
        .map(|(_, d)| d)
        .fold(0.0, f64::max)
}

/// Whether the certified boxes of `s[0]` over `e[0]` and `s[1]` over `e[1]`
/// ([`Surface::box_over`]) lie further apart than `reach` along some axis, the gap rounded
/// down: no point of one surface there is within `reach` of a point of the other, so the
/// pair holds no common point and no contact within the coincidence (module doc, "Asks
/// apart"). `false` where a box cannot be enclosed.
fn boxes_apart(s: [&Surface; 2], e: [&Extent2d; 2], reach: f64) -> bool {
    let (Some(a), Some(b)) = (s[0].box_over(*e[0]), s[1].box_over(*e[1])) else {
        return false;
    };
    let (lo_a, hi_a, lo_b, hi_b) = (a.min(), a.max(), b.min(), b.max());
    [
        (lo_a.x, hi_a.x, lo_b.x, hi_b.x),
        (lo_a.y, hi_a.y, lo_b.y, hi_b.y),
        (lo_a.z, hi_a.z, lo_b.z, hi_b.z),
    ]
    .iter()
    .any(|&(a0, a1, b0, b1)| {
        let gap = (Ivl::from(b0) - Ivl::from(a1))
            .lo
            .max((Ivl::from(a0) - Ivl::from(b1)).lo);
        gap > reach
    })
}

/// What a pair of faces of shells apart adds to the crossing (module doc, shells touching):
/// its contact curves (each with the bound its points stand off by and its span), its
/// isolated points (each with its claim).
struct Touch {
    curves: Vec<(Curve, Length, Extent1d)>,
    points: Vec<(Point3, f64)>,
}

/// How a pair's surfaces are handed to the general intersector, decided up front from the
/// pair's shared edges and their bands before anything is asked (module doc, "Blend faces";
/// PF1501, PF1579).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Asked {
    /// Each blend face as its exact net, every other surface as it is.
    BlendAsNet,
    /// Every surface as it is (a blend stays procedural and is refused): the pair shares an
    /// edge the faces part from slowly (a smooth joint, or a fold whose bends part) and the
    /// bands along it are not proved, so the asks would run along it; its proof is G-25's
    /// (PF1483, PF1487), not the general intersector's.
    AsIs,
}

impl Asked {
    /// The route for a pair; `unbanded` is whether it shares an edge the faces part from
    /// slowly with no proved bands along it.
    const fn of_pair(unbanded: bool) -> Self {
        if unbanded {
            Self::AsIs
        } else {
            Self::BlendAsNet
        }
    }
}

/// The surface the general intersector is asked about for a face on `s`: a procedural
/// surface that is exactly its net (a blend, [`Procedural::exact_net`]) as that net, whose
/// points it is at the same parameters, so the answer is the face's own; every other
/// surface as it is (PF1501).
///
/// [`Procedural::exact_net`]: scx_surface::Procedural::exact_net
fn as_asked(s: &Surface) -> (Cow<'_, Surface>, f64) {
    match s {
        // The asks it lets run cost 1207 after-boss's output check 1.68 s -> 4.82 s (SD47,
        // docs/research/88 "ssi20 slice 1"); "Asks apart" and the intersector's hulls over
        // each ask's boxes alone took most of that back (docs/research/88 "check-cross-perf1
        // slice 1").
        Surface::Procedural(p) => match (p.exact_shared_net(), p.definition()) {
            // The face's own net, shared (AR-6): no copy, and its hulls built once for the
            // face, not once a pair (SD48).
            (Some(net), _) => (Cow::Owned(Surface::Nurbs(on_cover(net))), 0.0),
            // perf: a procedural face's pairs were refused at once; now they are asked (row
            // PF1620: revolutions and extrusions, docs/research/88 "check14 slice 1",
            // "check16 slice 2"; fits and screws, "check-walls-2 slice 1").
            (None, _) if p.bound().is_finite() => (
                Cow::Owned(Surface::Nurbs(on_cover(p.shared_net()))),
                p.bound(),
            ),
            _ => (Cow::Borrowed(s), 0.0),
        },
        Surface::Nurbs(n) => {
            let c = on_cover(n);
            if Arc::ptr_eq(&c, n) {
                (Cow::Borrowed(s), 0.0)
            } else {
                (Cow::Owned(Surface::Nurbs(c)), 0.0)
            }
        }
        _ => (Cow::Borrowed(s), 0.0),
    }
}

/// `n` read on its periodic cover where it closes exactly across one axis and has no period
/// recorded (row `PF2838`): [`NurbsSurface::with_period`] along that axis, whose evaluation
/// past an end is the surface at the other end. Over the domain its points are `n`'s, and
/// as the end rows are one row bit for bit ([`closure::closed_exactly`]) the cover is
/// continuous across the seam, so a face on it is read as one on a periodic analytic surface
/// is (the `band` module's tubes, "Closed surfaces"). `n` itself elsewhere.
///
/// perf: one end-row comparison per asked NURBS face and pair; an exactly closed one is also
/// copied once a pair (its patch tree and hulls shared, not rebuilt).
fn on_cover(n: &Arc<NurbsSurface<3>>) -> Arc<NurbsSurface<3>> {
    if n.period(ParamAxis::U).is_some() || n.period(ParamAxis::V).is_some() {
        return Arc::clone(n);
    }
    match closure::closed_exactly_axis(n)
        .and_then(|(axis, _)| NurbsSurface::clone(n).with_period(axis).ok())
    {
        Some(periodic) => Arc::new(periodic),
        None => Arc::clone(n),
    }
}

/// Each face's accuracy grown by its asked net's bound from its surface (module doc,
/// "Procedural faces as their nets"), or the first operand (0 or 1) whose grown accuracy is not one (the
/// sum is not finite): that face cannot be asked as its net, so the pair is refused as the
/// procedural surface itself is ([`SsiError::Procedural`]), never asked at the ungrown
/// accuracy (row PF1632).
fn grown(accs: [Accuracy; 2], pads: [f64; 2]) -> Result<[Accuracy; 2], usize> {
    let [a, b] = [(accs[0], pads[0]), (accs[1], pads[1])]
        .map(|(acc, pad)| Accuracy::new(Length::from_mm(acc.length().mm() + pad)));
    match (a, b) {
        (Some(a), Some(b)) => Ok([a, b]),
        (None, _) => Err(0),
        (_, None) => Err(1),
    }
}

/// `t` with each crossing branch's distance from the intersection, and its pcurves' distance
/// from the surfaces, widened by `pad`: the asked nets' bounds from the faces' surfaces
/// (module doc, "Procedural faces as their nets"). Exact where `pad` is zero.
fn widened(mut t: Traced, pad: f64) -> Traced {
    if pad == 0.0 {
        return t;
    }
    let up = |d: Length| Length::from_mm((d.mm() + pad) * (1.0 + 2.0 * f64::EPSILON));
    for b in &mut t.branches {
        if let CurveBound::ToIntersection(d) = b.certificate.curve {
            b.certificate.curve = CurveBound::ToIntersection(up(d));
        }
        b.certificate.away = b.certificate.away.map(|a| a.map(up));
        b.certificate.on_surface = b.certificate.on_surface.map(|o| match o {
            OnSurface::Exact => OnSurface::Within(up(Length::ZERO)),
            OnSurface::Within(r) => OnSurface::Within(up(r)),
        });
    }
    t
}

/// A face's accuracy as its net's strips, narrow ends and bands read it, in mm: its own `acc`
/// plus twice `pad`, its net's bound from its surface (module doc, "Procedural faces as their
/// nets"): a distance read between two points of the net is one between the face's points
/// within a pad of each. Rounded up.
pub(crate) fn net_accuracy(acc: f64, pad: f64) -> f64 {
    if pad == 0.0 {
        return acc;
    }
    (Ivl::from(acc) + Ivl::from(2.0) * Ivl::from(pad)).hi
}

/// `room` less twice `pad` (as [`net_accuracy`]), rounded down, and at least 0.
fn net_room(room: f64, pad: f64) -> f64 {
    if pad == 0.0 {
        return room;
    }
    (Ivl::from(room) - Ivl::from(2.0) * Ivl::from(pad))
        .lo
        .max(0.0)
}

/// Whether no shell of face `a` (on either side) is one of face `b`'s.
fn apart_shells(a: Face<'_>, b: Face<'_>) -> bool {
    let of = |f: Face<'_>| [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).id());
    let sb = of(b);
    of(a).iter().all(|s| !sb.contains(s))
}

/// The vertices faces `a` and `b` both use (a point loop's, or a vertex of two regions,
/// BO25), each with its reach (at least the resolution's zone) plus twice `allowed`: a
/// contact within its reach and the allowance of one is the vertex's (module doc).
fn kept(body: &Brep, a: Face<'_>, b: Face<'_>, allowed: f64) -> Vec<(Point3, f64)> {
    corners(body, a, b)
        .into_iter()
        .map(|c| (c.at, c.reach + 2.0 * allowed))
        .collect()
}

/// The vertices faces `a` and `b` both use, each with its reach (its accuracy, at least the
/// resolution's zone: every boundary edge of either face that ends at one passes within it
/// of its point) and its gap: the least distance from its point of the end of a boundary
/// edge of either face that ends there, rounding included. No point lies further inside a
/// face than its distance from such an edge's end, so a point within `d` of the vertex
/// scores at most `d` plus the gap (module doc, "Shared corners").
fn corners(body: &Brep, a: Face<'_>, b: Face<'_>) -> Vec<Corner> {
    let ends =
        |f: Face<'_>| -> BTreeSet<VertexId> { f.uses().flat_map(|u| u.edge().ends()).collect() };
    let of_b = ends(b);
    ends(a)
        .intersection(&of_b)
        .filter_map(|&v| body.vertex(v))
        .map(|v| {
            let reach = crate::gaps::reach(v.accuracy(), body.resolution());
            let p = v.point();
            let scale = p.x.abs().max(p.y.abs()).max(p.z.abs()).max(1.0);
            // A seam's end is no boundary point ([`bounds`] leaves seams out, and scores
            // read the bounds), so only the other edges' ends give the gap (row `PF2744`).
            let gap = [a, b]
                .iter()
                .flat_map(|&f| f.uses().filter(move |u| !seam(u.edge(), f)))
                .filter_map(|u| {
                    let e = u.edge();
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        return None;
                    };
                    let at = if e.start().id() == v.id() {
                        interval.min()
                    } else if e.end().id() == v.id() {
                        interval.max()
                    } else {
                        return None;
                    };
                    // The end's evaluation is within a few ulps of the scale.
                    Some((curve.point(at) - p).length() + 64.0 * f64::EPSILON * scale)
                })
                .fold(reach, f64::min);
            Corner {
                vertex: v.id(),
                at: p,
                reach,
                gap,
                recorded: v.accuracy().map(|r| r.acc.length().mm()),
            }
        })
        .collect()
}

/// A vertex two faces both use ([`corners`]).
#[derive(Clone, Copy, Debug)]
struct Corner {
    vertex: VertexId,
    at: Point3,
    /// Its accuracy, at least the resolution's zone.
    reach: f64,
    /// The least distance of an end of a boundary edge of either face from it, at most the
    /// reach.
    gap: f64,
    /// Its recorded accuracy, where it has one (no zone floor): a crossing piece wholly
    /// within it of its point is the vertex's (row PF2491).
    recorded: Option<f64>,
}

/// What the points of a branch within `c` of the intersection may be off by in their scores:
/// three times that (module doc), rounded up.
fn claim_of(c: Length) -> f64 {
    3.0 * c.mm() * (1.0 + 4.0 * f64::EPSILON)
}

/// The farthest an edge may lie from a piece and its distance still settle the piece, as
/// clean or as [`Why::AtAllowance`]: the width [`Pair::search`] leaves to that verdict past
/// the allowance, rounded up.
fn settles(allowed: f64, claims: f64) -> f64 {
    (allowed + NEAR * allowed + 2.0 * claims) * (1.0 + 8.0 * f64::EPSILON)
}

/// How a side of a face's box is cut (module doc, rim strips).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Cut {
    /// By the wide strip: no seam or collapsed point comes within it.
    Wide,
    /// By the narrow strip only: a seam runs through it from side to side.
    Narrow,
    /// Not at all.
    Whole,
}

/// `uv` less a strip at each side the face's region may be cut at (module doc): `None`
/// when nothing is left (every point of the face lies in a strip). A side is cut by a strip
/// whose image is at most `wide` wide when no seam's pcurve or collapsed edge's point comes
/// within it, by one at most `narrow` wide when a seam runs through that one from side to
/// side no wider across than the other direction's narrow strip, and else kept whole, as
/// it is on a face with no loop and across a closed direction the box spans a whole period
/// of. A strip's width in uv is its image's over a certified bound on the speed `|S_u|` (or
/// `|S_v|`) over `uv` (`axes`, [`band::axis_speeds`] of `s` over `uv`: [`Surface::along`]
/// on the three axes); `uv` whole when that bound is not finite (`axes` `None`), and every
/// side kept whole where a pcurve's enclosure is not finite (row `PF2652`). A sheet's
/// free edge counts as a seam here, which cuts less. `s` is the face's surface as the pair is
/// asked (a blend's exact net, [`as_asked`]). `corner` is `(w, vertices)`: a side whose
/// strip at `w` holds the whole pcurve of a curve edge ending at one of `vertices` is cut
/// at `w` where it is cut wide (module doc, "Rim strips", row `PF2470`): the same proof as
/// the wide strip, for a pair meeting only at those vertices.
#[allow(clippy::too_many_arguments)]
fn inner(
    face: Face<'_>,
    s: &Surface,
    uv: Extent2d,
    axes: Option<&band::AxisSpeeds>,
    narrow: f64,
    wide: f64,
    corner: (f64, &[VertexId]),
) -> Option<Extent2d> {
    let Some(axes) = axes else {
        return Some(uv);
    };
    let mut speed = [0.0f64; 2];
    for [du, dv] in axes {
        speed[0] += du * du;
        speed[1] += dv * dv;
    }
    // Rounded down: a strip's image is never wider than asked.
    let down = 1.0 - 8.0 * f64::EPSILON;
    let width = |w: f64| {
        speed.map(|q| {
            let h = w / q.sqrt() * down;
            if h.is_finite() { h } else { 0.0 }
        })
    };
    let (hn, hw) = (width(narrow), width(wide.max(narrow)));
    let spans = [uv.x_interval(), uv.y_interval()];
    // Each side's wide width: `wide`, or the corner's along a curve edge ending at one of its
    // vertices whose pcurve lies wholly in that strip.
    let mut hw = hw.map(|w| [w; 2]);
    let (corner_w, at_corners) = corner;
    if !at_corners.is_empty() {
        let hc = width(corner_w.max(wide).max(narrow));
        for u in face.uses() {
            let e = u.edge();
            if !e.ends().iter().any(|v| at_corners.contains(v)) {
                continue;
            }
            let (EdgeShape::Curve { .. }, UseGeom::Pcurve { curve, interval }) =
                (e.shape(), u.geom())
            else {
                continue;
            };
            let en = curve.enclose_over(interval.min(), interval.max());
            for ((w, x), (along, c)) in hw
                .iter_mut()
                .zip(&spans)
                .zip([(en.x, hc[0]), (en.y, hc[1])])
            {
                if !along.is_finite() {
                    continue;
                }
                let [low, high] = w;
                if along.hi <= x.min() + c {
                    *low = low.max(c);
                }
                if along.lo >= x.max() - c {
                    *high = high.max(c);
                }
            }
        }
    }
    let domain = s.domain();
    // Per direction, how its low and high sides may be cut: never on a face with no loop,
    // nor across a closed direction the box spans a whole period of.
    let start = if face.loops().len() > 0 {
        Cut::Wide
    } else {
        Cut::Whole
    };
    let mut sides = [[start; 2]; 2];
    for (dom, (side, x)) in [domain.u, domain.v]
        .iter()
        .zip(sides.iter_mut().zip(&spans))
    {
        if dom
            .period()
            .is_some_and(|p| x.max() - x.min() >= p * (1.0 - 1e-9))
        {
            *side = [Cut::Whole; 2];
        }
    }
    // The seams' pcurves and the collapsed edges' points narrow the sides whose wide strip
    // they come within, and keep whole those whose narrow strip they come within, but for a
    // seam running from one side to the other of a direction no wider across it than the
    // other direction's narrow strip: a point of a narrow strip of that direction reaching
    // the seam first is within `narrow` of it, the seam point within `2 narrow` of the
    // seam's end in that strip, and that end is a vertex of curve edges (module doc).
    // A pcurve whose enclosure is not finite (a chart's turn over a closed run of its curve)
    // places no strip: every side is kept whole, and a closed direction is still cut to one
    // period below (row `PF2652`: a thread's crest wall of two and a half turns, asked whole,
    // left the field path no NURBS form of its box and was refused `Unresolved` of size 0).
    'uses: for l in face.loops() {
        for u in l.uses() {
            let (bx, by, ends) = match u.geom() {
                UseGeom::Point(p) => (Ivl::new(p.x, p.x), Ivl::new(p.y, p.y), None),
                UseGeom::Pcurve { curve, interval } => {
                    if !u.edge().uses().all(|w| w.face().id() == face.id()) {
                        continue;
                    }
                    let e = curve.enclose_over(interval.min(), interval.max());
                    let at = |t: f64| curve.point_over(Ivl::new(t, t));
                    (e.x, e.y, Some([at(interval.min()), at(interval.max())]))
                }
            };
            if !(bx.is_finite() && by.is_finite()) {
                sides = [[Cut::Whole; 2]; 2];
                break 'uses;
            }
            let ends = ends.map(|[p, q]| [(p.x, q.x), (p.y, q.y)]);
            let [hn_u, hn_v] = hn;
            let [hw_u, hw_v] = hw;
            let dirs = [(bx, by, hw_u, hn_u, hn_v), (by, bx, hw_v, hn_v, hn_u)];
            for (d, ((side, x), (along, across, w, h, h_across))) in
                sides.iter_mut().zip(&spans).zip(dirs).enumerate()
            {
                let near = |h: f64| [along.lo <= x.min() + h, along.hi >= x.max() - h];
                let wide_near = [along.lo <= x.min() + w[0], along.hi >= x.max() - w[1]];
                for (cut, wide_near) in side.iter_mut().zip(wide_near) {
                    if wide_near && *cut == Cut::Wide {
                        *cut = Cut::Narrow;
                    }
                }
                let at_low = |i: Ivl| i.hi <= x.min() + h;
                let at_high = |i: Ivl| i.lo >= x.max() - h;
                let through = ends
                    .and_then(|e| e.get(d).copied())
                    .is_some_and(|(p, q)| (at_low(p) && at_high(q)) || (at_low(q) && at_high(p)));
                if through && across.hi - across.lo <= h_across {
                    continue;
                }
                for (cut, narrow_near) in side.iter_mut().zip(near(h)) {
                    if narrow_near {
                        *cut = Cut::Whole;
                    }
                }
            }
        }
    }
    let mut out = [(0.0, 0.0); 2];
    for (o, ((x, [low, high]), (w, h))) in out
        .iter_mut()
        .zip(spans.iter().zip(sides).zip(hw.into_iter().zip(hn)))
    {
        let by = |c: Cut, w: f64| match c {
            Cut::Wide => w,
            Cut::Narrow => h,
            Cut::Whole => 0.0,
        };
        let (a, b) = (x.min() + by(low, w[0]), x.max() - by(high, w[1]));
        if a > b {
            return None;
        }
        *o = (a, b);
    }
    // The box encloses the loops outward, so a face of a whole turn has one longer than the
    // period by its rounding, past what the surface's NURBS form takes: one period of it has
    // every point of the surface. Where the face has a seam (a pcurve on one exact line of
    // that parameter), the period is taken between two copies of it, the window covering
    // most of the box (row PF2606): a window edge a rounding off the seam (a box rounded
    // outward past a period) cuts every curve crossing the seam a rounding short of its
    // vertex there, a piece of no length the intersector cannot certify as closely as the
    // rest.
    let seams = seam_lines(face);
    for ((o, dom), seams) in out.iter_mut().zip([domain.u, domain.v]).zip(&seams) {
        if let Some(p) = dom.period() {
            let excess = o.1 - o.0 - p;
            let on_seam = seams
                .iter()
                .flat_map(|&a| [(a - p, a), (a, a + p)])
                .filter(|w| w.0 >= o.0 - excess && w.1 <= o.1 + excess)
                .max_by(|w, x| overlap(w, o).total_cmp(&overlap(x, o)));
            *o = match on_seam {
                Some(w) if excess > 0.0 => w,
                _ => (o.0, o.1.min(o.0 + p)),
            };
        }
    }
    let [(u0, u1), (v0, v1)] = out;
    Extent2d::from_bounds(u0, v0, u1, v1).or(Some(uv))
}

/// How much of `o` the window `w` covers.
fn overlap(w: &(f64, f64), o: &(f64, f64)) -> f64 {
    w.1.min(o.1) - w.0.max(o.0)
}

/// The lines of constant `u` and of constant `v` the face's seams lie on: each pcurve of an
/// edge only this face uses that is a line along `v` (or `u`), exactly, at its origin's
/// `u` (or `v`).
fn seam_lines(face: Face<'_>) -> [Vec<f64>; 2] {
    let mut out = [Vec::new(), Vec::new()];
    for l in face.loops() {
        for u in l.uses() {
            let UseGeom::Pcurve {
                curve: Curve2::Line(line),
                ..
            } = u.geom()
            else {
                continue;
            };
            if !u.edge().uses().all(|w| w.face().id() == face.id()) {
                continue;
            }
            let (o, d) = (line.origin(), line.direction());
            for (lines, (at, across)) in out.iter_mut().zip([(o.x, d.x), (o.y, d.y)]) {
                if across == 0.0 && at.is_finite() {
                    lines.push(at);
                }
            }
        }
    }
    out
}

/// Ends the pair on a halt outside the search: the stop is the check's, anything else
/// leaves the pair undecided.
fn halt(h: Halt, open: impl Fn(Why) -> Undecided, out: &mut Found) -> Result<(), CheckError> {
    match h {
        Halt::Cancelled => Err(CheckError::Cancelled),
        Halt::Exhausted => {
            out.undecided.push(open(Why::Exhausted));
            Ok(())
        }
        Halt::Enclosure => {
            out.undecided.push(open(Why::Enclosure));
            Ok(())
        }
    }
}

/// `x` rounded up by a few ulps of itself.
fn round_up_by(x: f64) -> f64 {
    x + 8.0 * f64::EPSILON * x.abs()
}

/// `[0, inf)`: nothing known.
fn whole() -> Bracket {
    Bracket::new(0.0, f64::INFINITY).unwrap_or_else(|| unreachable!())
}

/// The largest side of a face's box: the depth credited to a point of a face with no
/// boundary edge (a whole sphere or torus), from which every point is that deep at least.
fn span_of(f: Face<'_>) -> f64 {
    f.bounding_box()
        .map_or(f64::INFINITY, |b| b.max_dimension())
}

/// The parts of `span` of the intersection curve `c` that follow none of the `shared` edges:
/// an edge is followed where all of its samples lie within `tol` of `c`, over the span of
/// `c`'s parameter their feet run through ([`followed`]).
///
/// A traced branch may stop short of the edge it follows: a rim strip cuts it, far back along
/// it where the strip's side is tangent to the edge (a round's end on the face it leaves). So
/// on one (`reach`, the allowance less the branch's claim) an edge not followed whole is asked
/// again over the part both cover ([`covered`]), and only the branch's span beside that part is
/// cut away. That span's own samples must also lie within `reach` of the edge: a branch that
/// starts and ends at one point of it is not beside it between.
///
/// Both tests sample, at [`FOLLOW_SAMPLES`] evenly spaced parameters, an eighth of the part
/// apart, and then bound the part between them ([`followed`]): a branch that leaves the edge by
/// more than the allowance and is back on it between two neighbours does not follow it.
#[allow(clippy::too_many_arguments)]
fn unshared(
    c: &Curve,
    span: Extent1d,
    shared: &[&Bound<'_>],
    tol: f64,
    reach: Option<f64>,
    sheet: Option<&OnSheet<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, f64)>, Halt> {
    let mut left = vec![(span.min(), span.max())];
    let turn = turn(c, tol);
    for bd in shared {
        let whole = (bd.over.min(), bd.over.max());
        // The edge's samples and their feet on `c` must also be on the edge's own sheet of
        // each face, where `sheet` asks it (module doc, "Followed edges").
        let on_sheet = |(span, pairs): Followed| {
            let kept = match (sheet, pairs) {
                (Some(f), Some(p)) => p.iter().all(|&(t, s)| f(bd, t, s)),
                _ => true,
            };
            kept.then_some(span)
        };
        let mut on = followed_at(bd.curve, whole, c, None, tol, budget, stop)?.and_then(on_sheet);
        if on.is_none()
            && let Some(reach) = reach
            && let Some(part) = covered(c, span, bd, tol, reach, budget, stop)?
            && let Some(beside) =
                followed_at(bd.curve, part, c, None, tol, budget, stop)?.and_then(on_sheet)
            && followed(c, beside, bd.curve, Some(&bd.over), reach, budget, stop)?.is_some()
        {
            on = Some(beside);
        }
        let Some((lo, hi)) = on else {
            continue;
        };
        if let Some(turn) = turn {
            let k0 = ((span.min() - hi) / turn).floor() as i64;
            let k1 = ((span.max() - lo) / turn).ceil() as i64;
            for k in k0..=k1 {
                let shift = k as f64 * turn;
                left = cut(&left, lo + shift, hi + shift);
            }
        } else {
            left = cut(&left, lo, hi);
        }
    }
    Ok(left)
}

/// Whether a shared edge's sample `t` and its foot `s` on a branch lie on the edge's own sheet
/// of each face (module doc, "Followed edges").
type OnSheet<'s> = dyn Fn(&Bound<'_>, f64, f64) -> bool + 's;

/// A followed part `(lo, hi)` of a curve, with its samples' `(t, foot)` pairs where they were
/// sampled ([`followed_at`]).
type Followed = ((f64, f64), Option<Vec<(f64, f64)>>);

/// The middle of `p` and `q` in `surface`'s uv, the short way round a closed direction
/// (module doc, "Followed edges").
fn between(surface: &Surface, p: Point2, q: Point2) -> Point2 {
    let domain = surface.domain();
    let half = |a: f64, b: f64, period: Option<f64>| {
        let d = b - a;
        let d = period.map_or(d, |t| d - t * (d / t).round());
        a + 0.5 * d
    };
    Point2::new(
        half(p.x, q.x, domain.u.period()),
        half(p.y, q.y, domain.v.period()),
    )
}

/// The parameter a closed curve comes round in: a circle's or an ellipse's turn, and the domain
/// of a NURBS curve whose ends lie within `tol` of each other. A closed edge and the branch
/// along it start where each was cut, so one's feet on the other pass its ends.
fn turn(c: &Curve, tol: f64) -> Option<f64> {
    match c {
        Curve::Circle(_) | Curve::Ellipse(_) => Some(core::f64::consts::TAU),
        Curve::Nurbs(n) => {
            let d = n.domain();
            let gap = (c.point(d.max()) - c.point(d.min())).length();
            (gap <= tol).then_some(d.max() - d.min())
        }
        _ => None,
    }
}

/// The parameter the edge `bd` comes round in, where it is closed: the whole of a closed curve
/// ([`turn`]), its ends within `tol` of each other.
fn round(bd: &Bound<'_>, tol: f64) -> Option<f64> {
    let (a, b) = (bd.over.min(), bd.over.max());
    let met = (bd.curve.point(b) - bd.curve.point(a)).length() <= tol;
    turn(bd.curve, tol).filter(|t| met && 2.0 * (b - a) >= *t)
}

/// The span of `on`'s parameter the feet of `c`'s samples over `[t0, t1]` run through
/// (unwrapped by whole turns on a closed curve, [`turn`]); `None` when one lies further than
/// `tol` from `on` (over `within`).
fn followed(
    c: &Curve,
    span: (f64, f64),
    on: &Curve,
    within: Option<&Extent1d>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, Halt> {
    Ok(followed_at(c, span, on, within, tol, budget, stop)?.map(|(s, _)| s))
}

/// [`followed`], with its samples: each `(t, s)`, a sample of `c` and its foot on `on`
/// (`None` where a closed curve runs on past its end).
#[allow(clippy::type_complexity)]
fn followed_at(
    c: &Curve,
    (t0, t1): (f64, f64),
    on: &Curve,
    within: Option<&Extent1d>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Followed>, Halt> {
    let turn = turn(on, tol);
    let mut prev: Option<f64> = None;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    // Each sample's parameter and its foot's (unwrapped); `None` once one runs on past a
    // closed curve's end.
    let mut pairs = Some(Vec::with_capacity(FOLLOW_SAMPLES));
    for i in 0..FOLLOW_SAMPLES {
        let mut t = t0 + (t1 - t0) * i as f64 / (FOLLOW_SAMPLES - 1) as f64;
        // Past the end of a closed curve's domain ([`covered`]) it runs on from its start.
        if let Curve::Nurbs(n) = c
            && t > n.domain().max()
        {
            t = (t - n.domain().max() + n.domain().min()).min(n.domain().max());
            pairs = None;
        }
        let Some(foot) = foot_near(on, within, c.point(t), tol, budget, stop)? else {
            return Ok(None);
        };
        let at = match (prev, turn) {
            (Some(prev), Some(turn)) => {
                prev + (foot - prev + 0.5 * turn).rem_euclid(turn) - 0.5 * turn
            }
            _ => foot,
        };
        prev = Some(at);
        (lo, hi) = (lo.min(at), hi.max(at));
        if let Some(v) = pairs.as_mut() {
            v.push((t, at));
        }
    }
    // Between the samples nothing is bounded: a NURBS curve that leaves the other by more
    // than `tol` and is back on it between two neighbours (PF806) is caught by the certified
    // one-sided distance over the whole part, asked only to decide against `tol`. A straddling
    // or unsettled answer leaves the samples' verdict. Two lines or conics within `tol` at all
    // nine samples (five fix a conic) stay near each other between them, and are not asked.
    let nurbs = |x: &Curve| matches!(x, Curve::Nurbs(_));
    if !(nurbs(c) || nurbs(on)) {
        return Ok(Some(((lo, hi), pairs)));
    }
    let end = match c {
        Curve::Nurbs(n) => t1.min(n.domain().max()),
        _ => t1,
    };
    // A closed `on` is asked over its whole turn: the feet's span is unwrapped past its ends.
    let whole = match (turn, on) {
        (Some(_), Curve::Nurbs(n)) => Some(n.domain()),
        (Some(t), _) => Extent1d::new(0.0, t),
        (None, _) => Extent1d::new(lo, hi),
    };
    // Only where the samples' own correspondence does not bound the distance within `tol`
    // ([`unbounded`]) is the search asked; with no samples to read (a closed curve run on past
    // its end), over the whole part.
    let runs = match &pairs {
        Some(p) => unbounded(c, on, p, turn.is_some(), tol, budget, stop)?,
        None => vec![(t0, end)],
    };
    let Some(near) = within.copied().or(whole) else {
        return Ok(Some(((lo, hi), pairs)));
    };
    for (a, b) in runs {
        let Some(part) = Extent1d::new(a, b.min(end)) else {
            continue;
        };
        let aim = Aim::Decide {
            allowance: tol,
            width: tol / 4.0,
        };
        match curve_curve_gap(c, &part, on, &near, aim, budget, stop) {
            Ok(r) if r.lower() > tol => return Ok(None),
            Err(GapError::Undecided {
                why: Short::Exhausted(_),
                ..
            }) => return Err(Halt::Exhausted),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(Halt::Cancelled),
            _ => {}
        }
    }
    Ok(Some(((lo, hi), pairs)))
}

/// The runs of `c`'s parameter between the samples `pairs` (each `(t, s)`: a sample of `c`
/// and its foot on `on`, within `tol`) where the samples do not bound `c`'s distance from
/// `on` within `tol`.
///
/// Any `s(t)` bounds the distance by `|g(t)|`, `g(t) = c(t) - on(s(t))`. Here `s` is
/// piecewise linear through the samples' feet and, at each knot of `c` between them and at
/// each split, the point of `on` Newton's method reaches from `s`'s value there (any point
/// will do: it is a bound, not a foot). Cut there and at `on`'s knots, `g` is smooth on each
/// piece and `|g| <= max(|g(a)|, |g(b)|) + (b - a)^2 / 8 sup |g''|`, with `g'' = c'' - s'^2
/// on''` from both curves' derivative enclosures over the piece (their centres cancel where
/// the curves run together). A piece left above `tol` is halved, up to [`FOLLOW_SPLITS`]
/// times; one still above it is a run (adjacent ones joined), as is a whole interval whose
/// feet leave a closed NURBS `on`'s domain (`closed`).
///
/// Each knot node's Newton start and each piece bounded charge one unit of `budget` and poll
/// `stop` (PF1434): a knot-dense pair of curves makes up to [`FOLLOW_SPLITS`] halvings per
/// knot piece, which ran unbudgeted on adopted thread nets.
fn unbounded(
    c: &Curve,
    on: &Curve,
    pairs: &[(f64, f64)],
    closed: bool,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, f64)>, Halt> {
    let mut runs: Vec<(f64, f64)> = Vec::new();
    for w in pairs.windows(2) {
        let [(ta, sa), (tb, sb)] = *w else {
            continue;
        };
        if ta >= tb || ta.is_nan() || tb.is_nan() {
            continue;
        }
        if closed
            && let Curve::Nurbs(n) = on
            && !(n.domain().min() <= sa.min(sb) && sa.max(sb) <= n.domain().max())
        {
            join(&mut runs, ta, tb);
            continue;
        }
        let sigma = (sb - sa) / (tb - ta);
        let mut nodes = vec![(ta, sa)];
        for k in knots_in(c, ta, tb) {
            spend(budget, stop)?;
            let guess = sa + sigma * (k - ta);
            nodes.push((k, toward(on, c.point(k), guess)));
        }
        nodes.push((tb, sb));
        let follow = Follow { c, on, tol };
        for n in nodes.windows(2) {
            let [a, b] = *n else {
                continue;
            };
            follow.pieces(a, b, &mut runs, budget, stop)?;
        }
    }
    Ok(runs)
}

/// One unit of `budget` charged and `stop` polled: a turn of a loop whose own work (a few jet
/// or enclosure evaluations) charges nothing else.
fn spend(budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    stop.check().map_err(|_| Halt::Cancelled)?;
    budget.charge(1).map_err(|_| Halt::Exhausted)
}

/// How many times [`unbounded`] halves a piece its bound leaves above the allowance.
const FOLLOW_SPLITS: u32 = 12;

/// `[lo, hi]` added to the runs `runs`, joined to the last where they meet.
fn join(runs: &mut Vec<(f64, f64)>, lo: f64, hi: f64) {
    match runs.last_mut() {
        Some(r) if r.1 >= lo => r.1 = r.1.max(hi),
        _ => runs.push((lo, hi)),
    }
}

/// The first knot of a NURBS `x` strictly inside `(lo, hi)` (the first of [`knots_in`],
/// with nothing collected); none for another kind.
fn first_knot_in(x: &Curve, lo: f64, hi: f64) -> Option<f64> {
    let Curve::Nurbs(n) = x else {
        return None;
    };
    let k = n.knots();
    k.get(k.partition_point(|&v| v <= lo))
        .copied()
        .filter(|&v| v < hi)
}

/// The distinct knots of a NURBS `x` strictly inside `(lo, hi)`; none for another kind.
fn knots_in(x: &Curve, lo: f64, hi: f64) -> Vec<f64> {
    let Curve::Nurbs(n) = x else {
        return Vec::new();
    };
    let k = n.knots();
    let a = k.partition_point(|&v| v <= lo);
    let b = k.partition_point(|&v| v < hi).max(a);
    let mut out: Vec<f64> = k.get(a..b).unwrap_or(&[]).to_vec();
    out.dedup();
    out
}

/// A parameter of `on` near `p`: three Newton steps on `(on(s) - p) . on'(s)` from `s`, each
/// kept inside a NURBS curve's domain; `s` itself where a step is not finite.
fn toward(on: &Curve, p: Point3, mut s: f64) -> f64 {
    let clamp = |x: f64| match on {
        Curve::Nurbs(n) => x.clamp(n.domain().min(), n.domain().max()),
        _ => x,
    };
    for _ in 0..3 {
        let j = on.jet::<2>(s, Approach::Above);
        let (Some(&d1), Some(&d2)) = (j.d.first(), j.d.get(1)) else {
            break;
        };
        let r = j.point - p;
        let f = r.dot(d1);
        let df = d1.dot(d1) + r.dot(d2);
        let next = clamp(s - f / df);
        if !next.is_finite() {
            break;
        }
        s = next;
    }
    s
}

/// The curves [`unbounded`] reads and its allowance.
struct Follow<'c> {
    c: &'c Curve,
    on: &'c Curve,
    tol: f64,
}

impl Follow<'_> {
    /// `|c(t) - on(s)|`, rounded up by the points' rounding.
    fn gap(&self, t: f64, s: f64) -> f64 {
        let (p, q) = (self.c.point(t), self.on.point(s));
        let m = |v: Point3| v.x.abs().max(v.y.abs()).max(v.z.abs());
        (p - q).length() + 8.0 * f64::EPSILON * m(p).max(m(q))
    }

    /// The piece from `(ta, sa)` to `(tb, sb)`, `s` linear over it: cut at `on`'s knots,
    /// bounded, and halved while its bound is above `tol`; what stays above it is a run.
    ///
    /// The pieces wait on a stack, each with its halving depth, the left one on top, so the
    /// runs are met (and [`join`]ed) in order of `t`. Neither the knot cuts (one per knot of
    /// `on` the piece crosses, with no bound on their number) nor the halvings (up to
    /// [`FOLLOW_SPLITS`]) nest calls, so a knot-dense `on` cannot run out of the thread's
    /// stack (PF1242: a 94-face union's check overflowed the default stack when this
    /// recursed once per knot).
    ///
    /// Each piece popped charges one unit of `budget` and polls `stop` (PF1434).
    fn pieces(
        &self,
        from: (f64, f64),
        to: (f64, f64),
        runs: &mut Vec<(f64, f64)>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Halt> {
        let mut stack = vec![(from, to, 0)];
        while let Some(((ta, sa), (tb, sb), depth)) = stack.pop() {
            if ta >= tb || ta.is_nan() || tb.is_nan() {
                continue;
            }
            spend(budget, stop)?;
            let sigma = (sb - sa) / (tb - ta);
            if sigma != 0.0
                && let Some(k) = first_knot_in(self.on, sa.min(sb), sa.max(sb))
            {
                // The cut's `t` is where `c` comes nearest `on(k)` (Newton's method from the
                // linear guess), not the guess itself: where `s` runs unevenly along `t`
                // between the samples, the guess's `c(t)` lies further than `tol` from
                // `on(k)`, and no halving lowers a piece's bound below that end's gap
                // (PF2426: every knot piece of a knot-dense traced branch halved to
                // [`FOLLOW_SPLITS`], the check out of budget at any limit).
                let guess = (ta + (k - sa) / sigma).clamp(ta, tb);
                let near = toward(self.c, self.on.point(k), guess);
                // A foot at or past an end of the piece: `on` steps back along `c` there,
                // and the knot is that end's `s` instead of the end's own (any `s(t)`
                // bounds the distance, and it need not be continuous at a node). The piece
                // keeps its `t` and loses the part of its `s` beyond the knot. At the guess
                // inside, the cut's end lay off `c`, and each later knot of `on`, cut from
                // that end, lay further off, every piece halved to [`FOLLOW_SPLITS`]
                // (PF2494: a traced branch crawling into a vertex, its feet back and forth
                // by its own miss, the check out of budget at 179M units).
                if near >= tb {
                    stack.push(((ta, sa), (tb, k), depth));
                    continue;
                }
                if near <= ta {
                    stack.push(((ta, k), (tb, sb), depth));
                    continue;
                }
                if ta < near && near < tb {
                    stack.push(((near, k), (tb, sb), depth));
                    stack.push(((ta, sa), (near, k), depth));
                    continue;
                }
            }
            let bound =
                self.gap(ta, sa).max(self.gap(tb, sb)) + self.bend((ta, sa), (tb, sb), sigma);
            if matches!(
                bound.partial_cmp(&self.tol),
                Some(Ordering::Less | Ordering::Equal)
            ) {
                continue;
            }
            let tm = ta + (tb - ta) / 2.0;
            if depth >= FOLLOW_SPLITS || !(ta < tm && tm < tb) {
                join(runs, ta, tb);
                continue;
            }
            let sm = toward(self.on, self.c.point(tm), sa + sigma * (tm - ta));
            stack.push(((tm, sm), (tb, sb), depth + 1));
            stack.push(((ta, sa), (tm, sm), depth + 1));
        }
        Ok(())
    }

    /// `(b - a)^2 / 8 sup |c'' - sigma^2 on''|` over the piece, rounded up; infinite where an
    /// enclosure is missing.
    fn bend(&self, (ta, sa): (f64, f64), (tb, sb): (f64, f64), sigma: f64) -> f64 {
        let c2 = self
            .c
            .enclose_derivs_over::<2>(Ivl::new(ta, tb))
            .d
            .get(1)
            .copied();
        let o2 = self
            .on
            .enclose_derivs_over::<2>(Ivl::new(sa.min(sb), sa.max(sb)))
            .d
            .get(1)
            .copied();
        let (Some(c2), Some(o2)) = (c2, o2) else {
            return f64::INFINITY;
        };
        let ss = Ivl::from(sigma) * Ivl::from(sigma);
        let m = [c2.x - ss * o2.x, c2.y - ss * o2.y, c2.z - ss * o2.z].map(Ivl::mag);
        let norm = (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt() * (1.0 + 4.0 * f64::EPSILON);
        let h = Ivl::from(tb) - Ivl::from(ta);
        (h * h * Ivl::from(norm) / Ivl::from(8.0)).hi
    }
}

/// The part of the edge `bd` that the traced branch `c` over `span` reaches along: between the
/// edge's ends that lie within `tol` of the branch and the feet of the branch's ends that lie
/// within `reach` of the edge. A closed edge has no ends to stop at: the part is the way round
/// it the branch runs, and may run past its parameter's end. `None` where these are fewer than
/// two points of the edge.
fn covered(
    c: &Curve,
    span: Extent1d,
    bd: &Bound<'_>,
    tol: f64,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, Halt> {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut on = 0;
    for s in [span.min(), span.max()] {
        if let Some(t) = foot_near(bd.curve, Some(&bd.over), c.point(s), reach, budget, stop)? {
            (lo, hi) = (lo.min(t), hi.max(t));
            on += 1;
        }
    }
    // Both ends on a closed edge: the branch runs one way round it or the other, as its
    // middle says, and past the edge's own end where that lies between.
    if on == 2
        && let Some(turn) = round(bd, tol)
    {
        let middle = c.point(span.min().midpoint(span.max()));
        let m = foot_near(bd.curve, Some(&bd.over), middle, reach, budget, stop)?;
        return Ok(m.map(|m| {
            if lo <= m && m <= hi {
                (lo, hi)
            } else {
                (hi, lo + turn)
            }
        }));
    }
    // No end of the branch on the edge: it does not stop short along it.
    if lo > hi {
        return Ok(None);
    }
    for t in [bd.over.min(), bd.over.max()] {
        if foot_near(c, Some(&span), bd.curve.point(t), tol, budget, stop)?.is_some() {
            (lo, hi) = (lo.min(t), hi.max(t));
        }
    }
    Ok((lo < hi).then_some((lo, hi)))
}

/// The parameter of `p`'s foot on `on` when it lies within `tol` of `p`. With `within`, the
/// foot is on that part of `on` alone: where the whole curve's lies past it (an analytic edge's
/// curve runs on), the nearer end of the part, which is no closer than the part is. A NURBS
/// curve's foot is its certified search's ([`Curve::invert_within`]), charged to `budget`; an
/// analytic curve's is a closed form and charges nothing.
fn foot_near(
    on: &Curve,
    within: Option<&Extent1d>,
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Halt> {
    match on.invert_within(p, within, budget, stop) {
        Ok(inv) => {
            let foot = inv.foot();
            let (at, distance) = match (inv, within) {
                (Inversion::Outside(_), Some(part)) => {
                    let [lo, hi] =
                        [part.min(), part.max()].map(|t| (t, (on.point(t) - p).length()));
                    if hi.1 < lo.1 { hi } else { lo }
                }
                _ => (foot.at, foot.distance),
            };
            Ok((distance <= tol).then_some(at))
        }
        Err(CurveError::Exhausted(_)) => Err(Halt::Exhausted),
        Err(CurveError::Stopped) => Err(Halt::Cancelled),
        // A refused inversion is no answer to "is there a foot within `tol`": the pair stays
        // open, as a refused gap does in `sd` (PF1227).
        Err(_) => Err(Halt::Enclosure),
    }
}

/// `parts` less `[lo, hi]`.
fn cut(parts: &[(f64, f64)], lo: f64, hi: f64) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(parts.len() + 1);
    for &(a, b) in parts {
        if hi <= a || b <= lo {
            out.push((a, b));
            continue;
        }
        if a < lo {
            out.push((a, lo));
        }
        if hi < b {
            out.push((hi, b));
        }
    }
    out
}

/// A point's score ([`Pair::score`]).
struct Scored {
    /// The score.
    v: Ivl,
    /// The slack its Lipschitz bound needs.
    slack: f64,
    /// Each scored face's boundary edge found nearest.
    near: [Option<usize>; 2],
    /// The upper end of the foot's depth where it is scored ([`Pair::foot_depth`]), whose
    /// Lipschitz bound needs no slack.
    foot: Option<f64>,
}

/// The most uv cells [`Pair::beyond_flat`] reads for one piece: a bound on the work, not a
/// tolerance (a corner's cells halve toward it about twenty times at a resolution of `1e-5`
/// on a part of size ten, a few cells a level).
const FLAT_CELLS: usize = 400;

/// A face read as its plane or cylinder ([`Pair::beyond_flat`]): how its normals lean, and
/// the face's normal and trim bounds ([`Pair::flat_bounds`]) once found.
type FlatRead = (Lean, OnceCell<Option<(Option<f64>, f64)>>);

/// The direction a face read at a smooth joint leans from ([`Pair::beyond_flat`]).
#[derive(Clone, Copy, Debug)]
enum Lean {
    /// A NURBS face read as its plane: the plane's unit normal, its surface's normals bounded
    /// against it over the whole face.
    Plane(Vec3),
    /// A face read as a cylinder (row PF2992): the radial direction at the shared corner,
    /// the surface's normals bounded against it cell by cell.
    Cylinder(scx_surface::Cylinder),
}

/// What a piece's points are scored against.
#[derive(Clone, Copy)]
enum Target {
    /// `min(sd_a, sd_b)`: a point of the intersection.
    Both,
    /// The `sd` of face `k` (0 for `a`, 1 for `b`): a point of the other face's boundary.
    Against(usize),
}

/// A span of a curve to score, and its pcurve where it is a face's boundary edge.
#[derive(Clone, Copy)]
struct Item<'a> {
    curve: &'a Curve,
    s0: f64,
    s1: f64,
    target: Target,
    uv: Option<&'a Curve2>,
    /// How far the true crossing's score may lie from the curve's: zero for an exact
    /// curve, three times its certificate for a traced branch (module doc).
    claim: f64,
    /// A traced branch's pcurves on the two faces and each one's residual against it.
    branch: Option<(&'a [Curve2; 2], [f64; 2])>,
    /// A traced crossing's tighter bound away from the nodes it ends at (row PF2491,
    /// [`Away`]): a piece whose box is clear of its balls claims three times that bound in
    /// place of `claim` ([`Item::claim_over`]).
    away: Option<Away>,
    /// A shared vertex this item's touch score is held below, with its radius, wider than
    /// [`kept`]'s where the item is tangent there to a face's rim ([`Pair::tangent_hold`]);
    /// none for the crossing. A second one where the item passes two vertices a fan holds
    /// ([`Pair::fan_hold`]).
    hold: [Option<(Point3, f64)>; 2],
}

impl<'a> Item<'a> {
    /// A span of an exact intersection curve, scored against both faces.
    const fn on(curve: &'a Curve, s0: f64, s1: f64) -> Self {
        Self {
            curve,
            s0,
            s1,
            target: Target::Both,
            uv: None,
            claim: 0.0,
            branch: None,
            away: None,
            hold: [None; 2],
        }
    }

    /// What a piece of this item with box `bx` claims (row PF2491): where the item's branch
    /// holds a tighter bound away from its nodes and the box is clear of every ball about
    /// them, three times that bound, for the same reason as the whole bound's three
    /// ([`claim_of`]: the true point within the bound of the piece's point, that point
    /// within it of each surface, so the feet differ by twice it and the scores by three
    /// times it); else the item's own claim.
    fn claim_over(&self, bx: &[Ivl; 3]) -> f64 {
        let [x, y, z] = bx;
        self.away
            .and_then(|a| a.outside(Point3::new(x.lo, y.lo, z.lo), Point3::new(x.hi, y.hi, z.hi)))
            .map_or(self.claim, |w| claim_of(w).min(self.claim))
    }
}

/// Where the short-cut in uv reads a piece of an item in a face's uv.
#[derive(Clone, Copy)]
enum Chart<'a> {
    /// The face is a plane: the feet of the piece's points, its box projected on the
    /// plane's frame.
    Plane(&'a Frame),
    /// Both faces lie on one surface in one parameterization: the piece's pcurve.
    Pcurve(&'a Curve2),
}

impl Chart<'_> {
    /// The uv cell holding the piece `[t0, t1]` of `curve` (of its pcurve on the one
    /// surface); `None` when it cannot be enclosed.
    fn cell(self, curve: &Curve, t0: f64, t1: f64) -> Option<Extent2d> {
        match self {
            Self::Plane(f) => {
                let [x, y, z] = boxed(curve.enclose_over(t0, t1));
                let o = f.origin();
                let d = [x - Ivl::from(o.x), y - Ivl::from(o.y), z - Ivl::from(o.z)];
                let dot = |a: Vec3| {
                    let [dx, dy, dz] = d;
                    dx * Ivl::from(a.x) + dy * Ivl::from(a.y) + dz * Ivl::from(a.z)
                };
                let (u, v) = (dot(f.x().as_vec()), dot(f.y().as_vec()));
                // The inverter's own rounding: a few ulps of the coordinates.
                let grow = 16.0
                    * f64::EPSILON
                    * [u.lo, u.hi, v.lo, v.hi, o.x, o.y, o.z]
                        .iter()
                        .fold(1.0, |m: f64, c| m.max(c.abs()));
                Extent2d::from_bounds(u.lo - grow, v.lo - grow, u.hi + grow, v.hi + grow)
            }
            Self::Pcurve(pc) => {
                let c = pc.enclose_over(t0, t1);
                Extent2d::from_bounds(c.x.lo, c.y.lo, c.x.hi, c.y.hi)
            }
        }
    }
}

/// A scored piece, in the search's heap by its upper bound.
struct Piece {
    upper: f64,
    /// What this piece claims ([`Item::claim_over`]).
    claim: f64,
    /// The lower end read at the piece's middle, its item's claim taken off.
    lower: f64,
    item: usize,
    s0: f64,
    s1: f64,
    /// The farther of the piece's one-sided distances to the boundary edge found nearest on
    /// each face ([`Pair::beside`]), where both were read: no point of the piece lies further
    /// than this from either face's boundary ([`Pair::futile`]).
    edges: Option<f64>,
}

impl PartialEq for Piece {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Piece {}

impl PartialOrd for Piece {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Piece {
    // The largest upper bound first; ties by item and start, the lowest first, so the
    // order is the same on every run.
    fn cmp(&self, other: &Self) -> Ordering {
        self.upper
            .total_cmp(&other.upper)
            .then_with(|| other.item.cmp(&self.item))
            .then_with(|| other.s0.total_cmp(&self.s0))
    }
}

/// How a search ended.
#[derive(Debug)]
enum Outcome {
    Clean,
    Over { witness: Point3, depth: Bracket },
    Open { depth: Bracket, why: Why },
}

/// Why a score could not be had.
#[derive(Clone, Copy, Debug)]
enum Halt {
    Exhausted,
    Cancelled,
    Enclosure,
}

impl From<BodyqError> for Halt {
    fn from(e: BodyqError) -> Self {
        match e {
            BodyqError::Exhausted { .. } => Self::Exhausted,
            BodyqError::Cancelled => Self::Cancelled,
            _ => Self::Enclosure,
        }
    }
}

/// The pair's faces, their boundaries and the inner searches' width.
struct Pair<'a> {
    body: &'a Brep,
    faces: [Face<'a>; 2],
    bounds: [Vec<Bound<'a>>; 2],
    caps: [f64; 2],
    width: f64,
    allowed: f64,
    /// [`settles`] at the pair's largest claim.
    settles: f64,
    /// What every score is lifted by: zero for the crossing, twice the allowance for the
    /// touch (module doc), whose threshold `-allowed` is then the allowance.
    offset: f64,
    /// The shared vertices a touch's score is held below (with their radii, [`kept`]); none
    /// for the crossing.
    kept: Vec<(Point3, f64)>,
    /// The vertices both faces use ([`corners`]): no crossing point scores more than its
    /// distance from one plus its gap.
    corners: Vec<Corner>,
    /// How far the bands' dropped tube end runs reach from each corner (in the order of
    /// `corners`; none where nothing was traced): the least a ball there reaches, in the
    /// search as before the asks (row `PF1983`), so a branch the asks traced in a run is
    /// decided by the ball that sized its hole.
    runs: Vec<f64>,
    /// How far each laid shared edge's two trims lie from it (`band::Banded::trims`), which
    /// [`corner::local`] reads in place of the edge's recorded accuracy where smaller.
    trims: band::Trims,
    /// The largest claim of the pair's traced branches, the one [`corner::local`]'s ball is
    /// sized against.
    claim: f64,
    /// What the geometry at each corner proves ([`corner::local`]), found the first time a
    /// piece near one is not settled.
    locals: OnceCell<Vec<Local>>,
    /// Each NURBS face read as its plane (module doc, "Flat faces as their planes"): that
    /// plane's unit normal, and the face's normal and trim bounds ([`Self::flat_bounds`]),
    /// found the first time a piece asks ([`Self::beyond_flat`]). None for any other face.
    flat: [Option<FlatRead>; 2],
}

impl Pair<'_> {
    /// Whether every item is proved to score no more than the allowance in uv (see the
    /// module doc): its ends within the allowance of a boundary end of a face it is scored
    /// against cut off, and the rest in cells that lie outside such a face. `false` sends
    /// the pair to the search in space. One unit per end cut and per cell asked;
    /// [`Halt::Exhausted`] when the budget runs out.
    fn outside(&self, items: &[Item<'_>], budget: &mut Budget) -> Result<bool, Halt> {
        // Each face's boundary ends: points of its boundary, from which no point lies
        // further inside it than from them.
        let ends: [Vec<[Ivl; 3]>; 2] = self.bounds.each_ref().map(|bs| {
            bs.iter()
                .flat_map(|b| [(b.curve, b.over.min()), (b.curve, b.over.max())])
                .map(|(c, t)| boxed(c.point_over(Ivl::new(t, t))))
                .collect()
        });
        for it in items {
            // The faces whose `sd` bounds the item's score, and their charts.
            let scored: &[usize] = match it.target {
                Target::Both => &[0, 1],
                Target::Against(0) => &[0],
                Target::Against(_) => &[1],
            };
            // The allowance left once the item's claim is taken off it.
            let allowed = self.allowed - it.claim;
            if allowed < 0.0 {
                return Ok(false);
            }
            let mut charts: Vec<(Face<'_>, Chart<'_>)> = Vec::with_capacity(2);
            for &k in scored {
                let Some(&face) = self.faces.get(k) else {
                    return Ok(false);
                };
                let own = it
                    .branch
                    .and_then(|(pcs, r)| Some((pcs.get(k)?, *r.get(k)?)))
                    .filter(|&(_, r)| r <= allowed)
                    .map(|(pc, _)| pc);
                let chart = match (face.surface(), it.uv, own) {
                    (Surface::Plane(p), _, _) => Chart::Plane(p.frame()),
                    (s, Some(pc), _) if self.faces.iter().all(|f| f.surface() == s) => {
                        Chart::Pcurve(pc)
                    }
                    (_, _, Some(pc)) => Chart::Pcurve(pc),
                    _ => continue,
                };
                charts.push((face, chart));
            }
            if charts.is_empty() {
                return Ok(false);
            }
            let near: Vec<[Ivl; 3]> = scored
                .iter()
                .filter_map(|&k| ends.get(k))
                .flatten()
                .copied()
                .collect();
            let s0 = match Self::trim(it.curve, (it.s0, it.s1), true, &near, allowed, budget)? {
                Some(t) => t,
                None => it.s0,
            };
            let s1 = match Self::trim(it.curve, (s0, it.s1), false, &near, allowed, budget)? {
                Some(t) => t,
                None => it.s1,
            };
            if s0 >= s1 {
                continue;
            }
            let mut cells = vec![(s0, s1)];
            let mut asked = 0;
            while let Some((t0, t1)) = cells.pop() {
                if asked == UV_CELLS {
                    return Ok(false);
                }
                asked += 1;
                budget.charge(1).map_err(|_| Halt::Exhausted)?;
                let mut inside = true;
                let mut out = false;
                for (face, chart) in &charts {
                    let side = chart
                        .cell(it.curve, t0, t1)
                        .and_then(|cell| face.side_of_cell(cell));
                    match side {
                        Some(UvSide::Outside) => out = true,
                        Some(UvSide::Inside) => {}
                        Some(UvSide::Near) | None => inside = false,
                    }
                }
                if out {
                    continue;
                }
                let m = 0.5 * (t0 + t1);
                if inside || !(t0 < m && m < t1) {
                    return Ok(false);
                }
                cells.push((m, t1));
                cells.push((t0, m));
            }
        }
        Ok(true)
    }

    /// The end of `span` of `curve` at its start (`from_start`) or its end, when that end
    /// lies within the allowance of one of `ends`: the parameter that cuts off the longest
    /// end piece (halving from the whole span) every point of which lies within the
    /// allowance of that end, and so reaches no further into the face it bounds. One unit
    /// when an end is near. `allowed` is the allowance less the item's claim.
    fn trim(
        curve: &Curve,
        (s0, s1): (f64, f64),
        from_start: bool,
        ends: &[[Ivl; 3]],
        allowed: f64,
        budget: &mut Budget,
    ) -> Result<Option<f64>, Halt> {
        let t = if from_start { s0 } else { s1 };
        let p = boxed(curve.point_over(Ivl::new(t, t)));
        let Some(x) = ends
            .iter()
            .map(|x| (boxes_far(&p, x), x))
            .filter(|(d, _)| *d <= allowed)
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, x)| x)
        else {
            return Ok(None);
        };
        budget.charge(1).map_err(|_| Halt::Exhausted)?;
        let mut h = s1 - s0;
        while h > 0.0 {
            let (a, b) = if from_start {
                (s0, s0 + h)
            } else {
                (s1 - h, s1)
            };
            if a.partial_cmp(&b) != Some(Ordering::Less) {
                break;
            }
            if boxes_far(&boxed(curve.enclose_over(a, b)), x) <= allowed {
                return Ok(Some(if from_start { b } else { a }));
            }
            h *= 0.5;
        }
        Ok(None)
    }

    /// The signed distance from `p` to face `k`'s boundary, `p`'s distance from the face's
    /// surface, and the boundary edge found nearest where it may lie near enough to settle
    /// `p`'s piece ([`settles`]).
    fn sd(
        &self,
        k: usize,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Ivl, f64, Option<usize>), Halt> {
        self.sd_foot(k, p, budget, stop)
            .map(|(signed, gap, beside, _)| (signed, gap, beside))
    }

    /// [`Self::sd`], and `p`'s foot on face `k`'s surface (in its uv box) with where it lies
    /// against the face.
    fn sd_foot(
        &self,
        k: usize,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Ivl, f64, Option<usize>, FaceUv), Halt> {
        let Some(face) = self.faces.get(k) else {
            return Err(Halt::Enclosure);
        };
        let foot = face_uv(self.body, face.id(), p, budget, stop)?;
        let (signed, lo, nearest) = self.signed(k, p, foot.side, budget, stop)?;
        // `p` lies `lo` or more from every edge, so no edge that far settles its piece; with
        // its side decided and its foot this near, cutting does. Otherwise the edge is asked.
        let cut = matches!(foot.side, Some(UvSide::Inside | UvSide::Outside))
            && 2.0 * foot.gap.mm() <= self.allowed;
        let beside = nearest.filter(|_| !cut || lo <= self.settles);
        Ok((signed, foot.gap.mm(), beside, foot))
    }

    /// The distance from `x` to face `k`'s boundary edges, signed by `side` (where `x`'s foot
    /// lies against the face's region), its lower end unsigned, and the edge found nearest.
    fn signed(
        &self,
        k: usize,
        x: Point3,
        side: Option<UvSide>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Ivl, f64, Option<usize>), Halt> {
        let p = x;
        let (Some(bounds), Some(&cap)) = (self.bounds.get(k), self.caps.get(k)) else {
            return Err(Halt::Enclosure);
        };
        let mut order: Vec<(f64, usize)> = bounds
            .iter()
            .enumerate()
            .map(|(i, b)| (box_lower(p, &b.bx), i))
            .collect();
        order.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        let mut nearest = None;
        let (mut lo, mut hi) = if bounds.is_empty() {
            (cap, f64::INFINITY)
        } else {
            (f64::INFINITY, f64::INFINITY)
        };
        for (lb, i) in order {
            if lb >= hi {
                // Every edge left is at least `lb` away.
                lo = lo.min(lb);
                break;
            }
            let Some(b) = bounds.get(i) else {
                continue;
            };
            let r = match point_curve_gap(p, b.curve, &b.over, Aim::Width(self.width), budget, stop)
            {
                Ok(r) => r,
                Err(GapError::Undecided {
                    reached,
                    why: Short::Precision,
                }) => reached,
                Err(GapError::Undecided {
                    why: Short::Exhausted(_),
                    ..
                }) => return Err(Halt::Exhausted),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(Halt::Cancelled),
                Err(_) => return Err(Halt::Enclosure),
            };
            lo = lo.min(r.lower().max(lb));
            if r.upper() < hi {
                hi = r.upper();
                nearest = Some(i);
            }
        }
        let signed = match side {
            // No boundary edge (every edge a seam or collapsed): the face is its whole
            // surface, and a foot on a seam is as deep as any.
            _ if bounds.is_empty() => Ivl::new(lo, hi),
            Some(UvSide::Inside) => Ivl::new(lo, hi),
            Some(UvSide::Outside) => Ivl::new(-hi, -lo),
            Some(UvSide::Near) | None => Ivl::new(-hi, hi),
        };
        Ok((signed, lo, nearest))
    }

    /// The depth of `p`'s foot in plane face `k` (module doc, "Coincident surfaces", row
    /// PF2399): the signed distance from the orthogonal projection `q` of `p` on the plane to
    /// the face's boundary, widened by `q`'s rounding. `None` where face `k` is not a plane.
    /// The projection is 1-Lipschitz, so the depth is as `sd` on the plane: the piece's bound
    /// adds its reach and no slack.
    fn foot_depth(
        &self,
        k: usize,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Ivl>, Halt> {
        let Some(face) = self.faces.get(k) else {
            return Err(Halt::Enclosure);
        };
        let Surface::Plane(plane) = face.surface() else {
            return Ok(None);
        };
        // The projection itself, not the foot clamped to the face's uv box.
        let scx_surface::Closest::One(foot) = plane.closest(p) else {
            return Err(Halt::Enclosure);
        };
        let o = plane.frame().origin();
        // `uv` is two dot products of `p - O`, `q` is `O` plus the frame's axes scaled by
        // them: each rounded by a few ulps of `|p - O| + |O|`.
        let e = 16.0 * f64::EPSILON * ((p - o).length() + o.to_vec().length());
        let (s, _, _) = self.signed(k, foot.point, face.contains_uv(foot.at), budget, stop)?;
        Ok(Some(Ivl::new(s.lo - e, s.hi + e)))
    }

    /// The score of `p` for `target`, the slack its Lipschitz bound needs, each scored
    /// face's boundary edge found nearest, as [`Self::sd`] gives it, and the upper end of
    /// the foot's depth where it is scored ([`Self::foot_depth`]), whose Lipschitz bound
    /// needs no slack.
    fn score(
        &self,
        p: Point3,
        target: Target,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Scored, Halt> {
        let mut foot = None;
        let (v, slack, near) = match target {
            Target::Both => {
                let (sa, ga, na) = self.sd(0, p, budget, stop)?;
                let (sb, gb, nb) = self.sd(1, p, budget, stop)?;
                (
                    Ivl::new(sa.lo.min(sb.lo), sa.hi.min(sb.hi)),
                    2.0 * ga.max(gb),
                    [na, nb],
                )
            }
            Target::Against(k) => {
                let (mut s, g, n, on) = self.sd_foot(k, p, budget, stop)?;
                // Only a point within the allowance of face `k`'s surface is scored (module
                // doc, "Coincident surfaces", PF2399): `g`, the foot's distance, is at least
                // `p`'s from the surface, so within it `p` is proved scored; past it, nothing
                // is known below.
                // On a plane the point is scored by its foot's depth in the face too (module
                // doc, "Coincident surfaces", PF2399 slice 2): the least of the two.
                if self.offset == 0.0
                    && self.kept.is_empty()
                    && g > 0.0
                    && let Some(f) = self.foot_depth(k, p, budget, stop)?
                {
                    s = Ivl::new(s.lo.min(f.lo), s.hi.min(f.hi));
                    foot = Some(f.hi);
                } else if self.offset == 0.0 && self.kept.is_empty() && g > 0.0 {
                    // On a curved face the foot's depth only lowers the score's lower end
                    // (module doc, "Coincident surfaces", PF2547): the foot map is not
                    // 1-Lipschitz there, so the upper end, which the piece's bound grows
                    // from, stays `p`'s own `sd`, which is at least the least of the two.
                    // perf: one more boundary distance per point scored against a curved
                    // face of a coincident pair.
                    let (f, _, _) = self.signed(k, on.point, on.side, budget, stop)?;
                    s = Ivl::new(s.lo.min(f.lo), s.hi);
                }
                if self.offset == 0.0 && round_up_by(g) > self.allowed {
                    s = Ivl::new(f64::NEG_INFINITY, s.hi);
                }
                let mut near = [None; 2];
                if let Some(x) = near.get_mut(k) {
                    *x = n;
                }
                (s, 2.0 * g, near)
            }
        };
        Ok(Scored {
            v: self.lifted(p, v),
            slack,
            near,
            foot,
        })
    }

    /// `v`, the score at `p`, held below `p`'s distance from each [`Self::kept`] vertex less
    /// its radius (1-Lipschitz, as the score is) and lifted by [`Self::offset`]: as it is for
    /// the crossing.
    #[inline]
    fn lifted(&self, p: Point3, v: Ivl) -> Ivl {
        if self.kept.is_empty() && self.offset == 0.0 {
            v
        } else {
            self.lifted_touch(p, v)
        }
    }

    /// [`Self::lifted`] for the touch, out of the crossing's way.
    #[cold]
    #[inline(never)]
    fn lifted_touch(&self, p: Point3, v: Ivl) -> Ivl {
        let (mut lo, mut hi) = (v.lo, v.hi);
        for &(q, r) in &self.kept {
            let d = (p - q).length();
            // Rounded both ways by a few ulps of the distance.
            let e = 8.0 * f64::EPSILON * (d + r);
            lo = lo.min(d - r - e);
            hi = hi.min(d - r + e);
        }
        Ivl::new(lo, hi) + Ivl::from(self.offset)
    }

    /// An upper bound on the score over the piece `[s0, s1]` of `curve`: no point of it
    /// lies further from face `k`'s boundary than from its edge `near[k]`, so the one-sided
    /// Hausdorff distance from the piece to that edge bounds `sd_k` over the piece. Where the
    /// piece runs beside an edge (a crossing at the allowance) this is the distance to the
    /// edge, not the piece's length; `INFINITY` where it cannot be had. The distance is asked
    /// against the allowance less the item's `claim`, which the caller adds to it, and once
    /// where both faces' nearest is one edge.
    fn beside(
        &self,
        curve: &Curve,
        (s0, s1): (f64, f64),
        near: [Option<usize>; 2],
        claim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, Option<f64>), Halt> {
        let Some(over) = Extent1d::new(s0, s1) else {
            return Ok((f64::INFINITY, None));
        };
        // Rounded down, so that the claim added back stays within the allowance. A claim past
        // the allowance settles nothing at any distance.
        let left = (self.allowed - claim) * (1.0 - 4.0 * f64::EPSILON);
        let allowance = if claim > 0.0 && left > 0.0 {
            left
        } else {
            self.allowed
        };
        let aim = Aim::Decide {
            allowance,
            width: self.width,
        };
        let mut best = f64::INFINITY;
        let mut asked = None;
        // Each face's distance read, for [`Self::futile`]: one edge both faces' nearest is
        // a boundary edge of both, so its distance holds for both.
        let mut each: [Option<f64>; 2] = [None; 2];
        for (k, n) in near.iter().enumerate() {
            let Some(b) = n.and_then(|i| self.bounds.get(k)?.get(i)) else {
                continue;
            };
            if asked.replace(b.edge) == Some(b.edge) {
                let prev = each.first().copied().flatten();
                if let Some(x) = each.get_mut(k) {
                    *x = prev;
                }
                continue;
            }
            // A circle's piece beside a circular edge: the closed-form bound the boolean
            // decides a circle along a circular edge by (`circle_gap`, PF1179), exact but for
            // its rounding, so two coplanar discs overlapping by the coincidence reach are read
            // as touching, as the boolean built them, where the search's bracket would still
            // straddle the allowance at its width. Within the allowance over the whole piece,
            // its angles inside the edge: the gap to the circle where the edge is the whole
            // circle, else the allowance itself. Otherwise the search below decides.
            if let (Curve::Circle(ca), Curve::Circle(cb)) = (curve, b.curve)
                && circle_on_arc(ca, over, cb, b.over, allowance)
            {
                let whole = b.over.max() - b.over.min() >= core::f64::consts::TAU;
                let d = if whole {
                    arc_gap(ca, over, cb)
                } else {
                    allowance
                };
                best = best.min(d);
                if let Some(x) = each.get_mut(k) {
                    *x = Some(d);
                }
                continue;
            }
            match curve_curve_gap(curve, &over, b.curve, &b.over, aim, budget, stop) {
                Ok(r)
                | Err(GapError::Undecided {
                    reached: r,
                    why: Short::Precision,
                }) => {
                    best = best.min(r.upper());
                    if let Some(x) = each.get_mut(k) {
                        *x = Some(r.upper());
                    }
                }
                Err(GapError::Undecided {
                    why: Short::Exhausted(_),
                    ..
                }) => return Err(Halt::Exhausted),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(Halt::Cancelled),
                // A refused gap leaves the pair open, as in `sd` (PF1227).
                Err(_) => return Err(Halt::Enclosure),
            }
        }
        let edges = match each {
            [Some(x), Some(y)] => Some(x.max(y)),
            _ => None,
        };
        Ok((best, edges))
    }

    /// Whether no point of the boundary piece `[s0, s1]` of item `it` (scored against face
    /// `k`, a NURBS face read as its plane) has its nearest point of face `k`'s surface inside
    /// the face (module doc, "Flat faces as their planes", continuing boundaries): the piece
    /// then scores nothing. `false` where that is not proved.
    ///
    /// The argument. Let `n` be the plane's unit normal, `S` the face's surface over its uv
    /// box and `t` the most angle between `S`'s normal line and `n` there
    /// (`Surface::normal_angle_over`). The nearest point `x` of `S` to a point `p` of the
    /// piece lies within `R` of it: the least, over the ends of the face's boundary edges, of
    /// the farthest point of the piece's box from the end, plus the largest lift of the
    /// face's trims from their edges (`gaps::trim_bound`; an end's trim point is a point of
    /// `S`). Where `x` lies inside the uv box, `p - x` is along `S`'s normal at `x`, so along
    /// any unit direction `d` across `n` (`|d . n|` carried for the rounding) `|d . (p - x)|`
    /// is at most `R (sin(t) + |d . n|)`. The uv box is cut into cells (at most
    /// [`FLAT_CELLS`]); a cell is cleared where its points are all farther than `R` from the
    /// piece's box, its range along `d` (`Surface::along`, certified) lies farther than that
    /// bound from the piece's (its hull points', `Curve::hull_points`) for `d` the direction
    /// from the shared corner nearest `p` toward `p` or the one across it in the plane, or it
    /// holds no point of the face (`Face::side_of_cell`). Where every cell is cleared, `x` is
    /// on the uv box's rim or outside the face: never inside it. Then `sd_k(p)`, at most the
    /// distance to `x`, is at most `p`'s distance from the surface, and a point scored at all
    /// lies within the allowance of the surface: it scores within the allowance, never a
    /// crossing, and no tie at the allowance is left to cut down to (a boundary that runs on
    /// past a shared corner along the face's own edge). Work: one unit per cell; the first
    /// time for the face, its normal angle (one unit per piece of it) and its uses' lifts
    /// (`gaps::lift`, its own work).
    ///
    /// A face read as a cylinder (row PF2992, [`Lean::Cylinder`]) is proved the same way
    /// with `n` the cylinder's radial direction at the corner and `t` bounded cell by cell
    /// (`Surface::normal_angle_over` over the cell): the bound on `|d . (p - x)|` holds for
    /// any unit `n` and the normals at `x` alone, so a cell's own bound clears it. A cell
    /// whose normals reach across `n` is not cleared by direction. Work: a normal angle per
    /// cell read, in place of the face's one.
    #[allow(clippy::too_many_arguments)]
    fn beyond_flat(
        &self,
        k: usize,
        it: &Item<'_>,
        (s0, s1): (f64, f64),
        p: Point3,
        bx: &[Ivl; 3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Halt> {
        let (Some(Some((lean, cell))), Some(face), Some(bounds)) =
            (self.flat.get(k), self.faces.get(k), self.bounds.get(k))
        else {
            return Ok(false);
        };
        let Some(uv) = face.uv_box() else {
            return Ok(false);
        };
        let Some(at) = self
            .corners
            .iter()
            .map(|c| c.at)
            .min_by(|x, y| (p - *x).length().total_cmp(&(p - *y).length()))
        else {
            return Ok(false);
        };
        // A piece that reaches the corner holds points beside it in every direction, and one
        // that comes nearer the corner than its own width holds points whose nearest points
        // lie about as near the corner: its cells would be cut toward the corner to the
        // floats' precision. Such a piece is cut finer first.
        if box_lower(at, bx) <= 2.0 * box_far(p, bx) {
            return Ok(false);
        }
        // The direction the normals are bounded against: the plane's normal, or the
        // cylinder's radial direction at the corner.
        let n = match lean {
            Lean::Plane(n) => *n,
            Lean::Cylinder(c) => {
                let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
                let v = at - o;
                let Some(r) = (v - z * v.dot(z)).normalized() else {
                    return Ok(false);
                };
                r.as_vec()
            }
        };
        let u = p - at;
        let Some(w) = (u - n * u.dot(n)).normalized() else {
            return Ok(false);
        };
        let w = w.as_vec();
        let Some(w2) = n.cross(w).normalized() else {
            return Ok(false);
        };
        let w2 = w2.as_vec();
        let Some((pts, err)) = it.curve.hull_points(s0, s1) else {
            return Ok(false);
        };
        // The face's normal bound and its trims' lift, found once.
        let found = if let Some(x) = cell.get() {
            *x
        } else {
            let whole = matches!(lean, Lean::Plane(_)).then_some(n);
            let x = self.flat_bounds(*face, whole, uv, budget, stop)?;
            let _ = cell.set(x);
            x
        };
        let Some((sin, lift)) = found else {
            return Ok(false);
        };
        let end = bounds
            .iter()
            .flat_map(|b| [(b.curve, b.over.min()), (b.curve, b.over.max())])
            .map(|(c, t)| boxes_far(bx, &boxed(c.point_over(Ivl::new(t, t)))))
            .fold(f64::INFINITY, f64::min);
        let r = (Ivl::from(end) + Ivl::from(lift)).hi;
        let iv = |v: Vec3| [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)];
        let dot = |a: [Ivl; 3], b: [Ivl; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        // Each direction's range over the piece, and its lean along `n` (with the rounding):
        // a nearest point inside a cell may lie no farther from the piece along it than `r`
        // times the cell's normals' sine against `n` plus that lean. `sin` is a float's sine,
        // faithfully rounded: the whole face's for a plane, else each cell's own.
        let across = [w, w2].map(|d| {
            let di = iv(d);
            let spread = err * (d.x.abs() + d.y.abs() + d.z.abs());
            let (lo, hi) = pts
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                    let x = dot(di, iv(q.to_vec()));
                    (lo.min(x.lo - spread), hi.max(x.hi + spread))
                });
            let lean = Ivl::from(4.0 * f64::EPSILON) + Ivl::from(dot(di, iv(n)).mag());
            (d, lo, hi, lean)
        });
        let mut cells = vec![uv];
        let mut asked = 0;
        while let Some(c) = cells.pop() {
            spend(budget, stop)?;
            asked += 1;
            if asked > FLAT_CELLS {
                return Ok(false);
            }
            let Some(cb) = face.surface().box_over(c) else {
                return Ok(false);
            };
            let cbx = [
                Ivl::new(cb.min().x, cb.max().x),
                Ivl::new(cb.min().y, cb.max().y),
                Ivl::new(cb.min().z, cb.max().z),
            ];
            if boxes_lower(bx, &cbx) > r {
                continue;
            }
            // The cell's normals' sine against `n`: the face's, or the cell's own (none where
            // they reach across `n`: the cell is then not cleared by direction).
            let sin_c = match sin {
                Some(s) => Some(s),
                None => match face
                    .surface()
                    .normal_angle_over(c, n, &mut |_| false, budget, stop)
                {
                    Ok(Some([_, hi])) if hi < FRAC_PI_2 => Some(fmath::sin(hi)),
                    Ok(Some([lo, _])) if lo > FRAC_PI_2 => Some(fmath::sin(PI - lo)),
                    Err(SurfaceError::Exhausted(_)) => return Err(Halt::Exhausted),
                    Err(SurfaceError::Stopped) => return Err(Halt::Cancelled),
                    Ok(_) | Err(_) => None,
                },
            };
            let mut apart = false;
            if let Some(sin_c) = sin_c {
                for &(d, lo, hi, lean) in &across {
                    let reach = (Ivl::from(r) * (Ivl::from(sin_c) + lean)).hi;
                    let Some(along) = face.surface().range_along(d, c) else {
                        return Ok(false);
                    };
                    let gap = (Ivl::from(lo) - Ivl::from(along.hi))
                        .lo
                        .max((Ivl::from(along.lo) - Ivl::from(hi)).lo);
                    if gap > reach {
                        apart = true;
                        break;
                    }
                }
            }
            if apart || face.side_of_cell(c) == Some(UvSide::Outside) {
                continue;
            }
            let m = c.mid();
            let halves = |lo: f64, mid: f64, hi: f64| [(lo, mid), (mid, hi)];
            if !(c.x_min() < m.x && m.x < c.x_max() && c.y_min() < m.y && m.y < c.y_max()) {
                return Ok(false);
            }
            for (x0, x1) in halves(c.x_min(), m.x, c.x_max()) {
                for (y0, y1) in halves(c.y_min(), m.y, c.y_max()) {
                    if let Some(q) = Extent2d::from_bounds(x0, y0, x1, y1) {
                        cells.push(q);
                    }
                }
            }
        }
        Ok(true)
    }

    /// For a NURBS face read as its plane of unit normal `n` ([`Self::beyond_flat`]; every use
    /// a pcurve on a curve edge, [`read_as`]): a bound on the sine of the most angle between
    /// its surface's normal line and `n` over `uv`, and the largest certified lift of its
    /// uses' trims from their edges (`gaps::trim_bound`). With no `n` (a face read as a
    /// cylinder, bounded cell by cell), no sine, and the lift alone. `None` where either is
    /// not found: a normal across the plane's or not enclosed, or a lift not bounded.
    fn flat_bounds(
        &self,
        face: Face<'_>,
        n: Option<Vec3>,
        uv: Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Option<f64>, f64)>, Halt> {
        let sin = match n.map(|n| {
            face.surface()
                .normal_angle_over(uv, n, &mut |_| false, budget, stop)
        }) {
            None => None,
            Some(Ok(Some([_, hi]))) if hi < FRAC_PI_2 => Some(fmath::sin(hi)),
            Some(Ok(Some([lo, _]))) if lo > FRAC_PI_2 => Some(fmath::sin(PI - lo)),
            Some(Err(SurfaceError::Exhausted(_))) => return Err(Halt::Exhausted),
            Some(Err(SurfaceError::Stopped)) => return Err(Halt::Cancelled),
            // No bound: a normal across the plane's, or none enclosed.
            Some(Ok(_) | Err(_)) => return Ok(None),
        };
        let zone = self.body.resolution().zone().mm();
        let mut lift = 0.0f64;
        for u in face.uses() {
            let Some(b) = crate::gaps::trim_bound(u, core::iter::empty(), zone) else {
                return Ok(None);
            };
            lift = lift.max(b);
        }
        Ok(Some((sin, lift)))
    }

    /// An upper bound on `sd_k` over the piece `[s0, s1]` of an intersection item, from a
    /// plane face `k` it lies wholly outside of (row PF1931): `-L`, `L` a certified lower
    /// bound on the distance from every point of the piece to every boundary edge of the
    /// face. `None` where no plane face gives one.
    ///
    /// The argument. The piece is connected, and each of its points lies within `c` (its
    /// curve's own bound, a third of its claim) of the face's plane: the item is an
    /// intersection curve, on both surfaces to within its bound. On a plane the foot is the
    /// orthogonal projection, which moves continuously along the piece, and the face's
    /// boundary in uv is the pcurves, whose images lie within `acc` of the edges: the largest
    /// of the face's uses' allowances, which the gaps prove (`gaps::allowance`, row
    /// `PF2744`). A face with a collapsed edge's use or a point use gives no bound: that
    /// use's image lies near a vertex, not near a curve `L` reads ([`pcurves_on_curves`]).
    /// A foot that met a pcurve would put its point within `c + acc` of an edge;
    /// with `L > c + acc` no foot meets the boundary, so every foot lies on the side of the
    /// region the middle's foot does. Where that side is proved outside (the certified
    /// point-in-face test at the middle; undecided gives no bound), every point of the piece
    /// is outside the face, its `sd_k` is minus its distance from the boundary, at most `-L`.
    ///
    /// `L` per edge: for a line edge, the piece's hull points ([`Curve::hull_points`])
    /// projected on a direction `w` across the line, toward the piece's middle, in outward
    /// interval arithmetic. Any `x` lies at least `(w.(x - o) - |w.d| |x - o| / |d|) / |w|`
    /// from the line through `o` along `d` (the part of `w` along the line is at most
    /// `|w.d| / |d|`), the edge is part of that line, and the hull holds the piece, so the
    /// least over the hull points, less each point's rounding along `w`, bounds the piece.
    /// For any other edge, the distance between the piece's box and the edge's.
    fn outside_plane(
        &self,
        it: &Item<'_>,
        (s0, s1): (f64, f64),
        p: Point3,
        bx: &[Ivl; 3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Halt> {
        if !matches!(it.target, Target::Both) {
            return Ok(None);
        }
        let mut best: Option<f64> = None;
        let mut hull: Option<Option<(Vec<Point3>, f64)>> = None;
        for k in 0..2 {
            let (Some(face), Some(bounds)) = (self.faces.get(k), self.bounds.get(k)) else {
                continue;
            };
            if !matches!(face.surface(), Surface::Plane(_)) || bounds.is_empty() {
                continue;
            }
            // Each pcurve's image lies within its use's reach of its edge (`gaps` proves the
            // lift to it): the zone where no bound is recorded, never 0 (row `PF2744`). The
            // face's accuracy leaves out the uses an edge's record holds, so it is not read.
            // A collapsed edge's use, or a point use, has no curve in `bounds` its image lies
            // near, so such a face gives no bound here.
            if !pcurves_on_curves(*face) {
                continue;
            }
            let zone = self.body.resolution().zone().mm();
            let acc = face
                .uses()
                .fold(0.0f64, |m, u| m.max(crate::gaps::allowance(u, zone)));
            let c = it.claim / 3.0;
            let need = (Ivl::from(c) + Ivl::from(acc)).hi;
            let mut least = f64::INFINITY;
            for b in bounds {
                let l = match b.curve {
                    Curve::Line(line) => {
                        let h = hull.get_or_insert_with(|| it.curve.hull_points(s0, s1));
                        match h {
                            Some((pts, err)) => line_apart(line, pts, *err),
                            None => 0.0,
                        }
                    }
                    _ => boxes_lower(bx, &b.bx),
                };
                least = least.min(l);
                if least <= need {
                    break;
                }
            }
            if least <= need {
                continue;
            }
            let foot = face_uv(self.body, face.id(), p, budget, stop)?;
            if foot.side == Some(UvSide::Outside) {
                best = Some(best.map_or(-least, |x: f64| x.min(-least)));
            }
        }
        Ok(best)
    }

    /// What the geometry at each shared corner proves (`corner`), found once.
    #[cold]
    fn locals(&self) -> &[Local] {
        self.locals.get_or_init(|| {
            let (Some(ba), Some(bb)) = (self.bounds.first(), self.bounds.get(1)) else {
                return Vec::new();
            };
            self.corners
                .iter()
                .enumerate()
                .map(|(i, k)| {
                    corner::local(
                        self.body,
                        self.faces,
                        self.faces.map(Face::surface),
                        [ba, bb],
                        k.vertex,
                        k.gap,
                        self.allowed,
                        self.claim,
                        self.runs.get(i).copied().unwrap_or(0.0),
                        &self.trims,
                    )
                })
                .collect()
        })
    }

    /// The corner a piece the search stopped on lies in the ball of, where the faces are
    /// tangent there and not separated (`corner`): the undecided pair's cause.
    fn tangent_corner(&self, items: &[Item<'_>], pc: &Piece) -> Option<VertexId> {
        let it = items.get(pc.item)?;
        let q = it.curve.enclose_over(pc.s0, pc.s1);
        let bx = [q.x, q.y, q.z];
        self.locals.get()?.iter().find_map(|l| match *l {
            Local::Tangent { vertex, at, r } if box_far(at, &bx) + pc.claim / 3.0 <= r => {
                Some(vertex)
            }
            _ => None,
        })
    }

    /// A piece the search would settle at the allowance that cutting still decides: part
    /// of its true points lie in a ball where the faces meet only near the corner
    /// (`corner`), and that part scores the inner bound, not the certificate's width.
    fn reaches_ball(&self, items: &[Item<'_>], pc: &Piece) -> bool {
        let Some(it) = items.get(pc.item) else {
            return false;
        };
        let q = it.curve.enclose_over(pc.s0, pc.s1);
        let bx = [q.x, q.y, q.z];
        let c = pc.claim / 3.0;
        self.locals.get().is_some_and(|ls| {
            ls.iter()
                .any(|l| matches!(*l, Local::Ball { at, r, .. } if box_lower(at, &bx) + c < r))
        })
    }

    /// Whether piece `pc` of an item claiming `claim` is held at its own certificate's width
    /// (module doc, "A traced branch is a fitted curve", row PF2446): its curve's own bound
    /// `claim / 3` is past the allowance, its middle reads no depth (its lower end at most
    /// zero), and its upper end lies within the width its two ends, both read on it, leave,
    /// `NEAR allowed + 2 claim`.
    ///
    /// No cut of such a piece scores at or under the allowance unless it reaches a shared
    /// corner's ball (asked by the caller): with neither face a plane, every bound
    /// [`Self::piece`] takes is the claim added to a distance, the corner's `c = claim / 3`
    /// added to one, or the ball's (a plane face's [`Self::outside_plane`] takes a distance off
    /// the claim, so a pair with one is left to the global rule); so cutting it never makes
    /// the pair clean, and its own bracket is no narrower for it. The
    /// global rule holds it instead to the width the best lower end's piece leaves, which for
    /// a tight piece elsewhere (claim `2e-8` against this piece's `4.3e-3`, shell/26766's
    /// cylinder against the round's offset beside their tangent edge) the piece never meets:
    /// it ran to [`PIECES`], 275 s. The crossing only (no lift, no kept vertices).
    fn held(&self, pc: &Piece, claim: f64) -> bool {
        self.offset == 0.0
            && self.kept.is_empty()
            && claim / 3.0 > self.allowed
            && !self
                .faces
                .iter()
                .any(|f| matches!(f.surface(), Surface::Plane(_)))
            && pc.lower <= 0.0
            && pc.upper <= NEAR * self.allowed + 2.0 * claim
    }

    /// Whether no cut of piece `pc` can score its upper end at or under the allowance, nor
    /// its lower end past it (row PF2747), so cutting it can decide nothing: a crossing piece
    /// whose claim is past the allowance by more than the piece's distance from both faces'
    /// boundaries, away from every shared corner's reach. The search sets such a piece aside
    /// uncut ([`Self::search`]); it holds the pair open, as a piece settled at the allowance.
    ///
    /// The argument. Let `H` be `pc`'s [`Piece::edges`]: every point of the piece's curve lies
    /// within `H` of an edge of each face, so its `sd` on either face is at least `-H` (`sd`
    /// is the distance to the face's boundary edges, signed by the side), and at most `H`.
    /// A cut's claim is at least `C`, the item's claim, or its claim away from the nodes
    /// where it has one ([`Item::claim_over`]), whichever is less. Each bound
    /// [`Self::piece`] takes on a cut is then past the allowance where `C - H` is:
    /// - the score's `v.hi + far + slack + claim`, `v.hi >= -H`, `far`, `slack >= 0`;
    /// - [`Self::beside`]'s distance plus the claim;
    /// - [`Self::outside_plane`]'s `-L + claim`, `L` a lower bound on the cut's distance
    ///   from the plane face's boundary, at most `H`;
    /// - a shared corner's `box_far + gap + c` (`c` a third of the claim), at least `pc`'s
    ///   box's nearest distance from the corner (the cut's points lie in it) plus `gap` plus
    ///   `C / 3`, checked past the allowance here;
    /// - a corner's recorded accuracy and a corner's ball (`corner`) apply only to a cut
    ///   within them, which no cut is where `pc`'s box's nearest distance plus `C / 3` is past
    ///   them, checked here.
    ///
    /// No other bound applies to a crossing item (`Target::Both`) with no hold, no kept
    /// vertex and no offset (the distance floor is a boundary item's). And a cut's lower end
    /// `v.lo - claim` is past the allowance only where its score is past `C + allowed`, more
    /// than `H`, which no point of the piece scores. So the cut's bracket straddles the
    /// allowance whatever its length: its certificate's width, not the piece's, holds it.
    fn futile(&self, items: &[Item<'_>], pc: &Piece) -> bool {
        let (Some(h), Some(it)) = (pc.edges, items.get(pc.item)) else {
            return false;
        };
        if self.offset != 0.0
            || !self.kept.is_empty()
            || !matches!(it.target, Target::Both)
            || it.hold.iter().any(Option::is_some)
        {
            return false;
        }
        let least = it
            .away
            .map_or(it.claim, |a| claim_of(a.within).min(it.claim));
        let past = |x: f64| x * (1.0 - 4.0 * f64::EPSILON) > self.allowed;
        if !past(least - h) {
            return false;
        }
        let q = it.curve.enclose_over(pc.s0, pc.s1);
        let bx = [q.x, q.y, q.z];
        if !bx.iter().all(|c| c.is_finite()) {
            return false;
        }
        let c = least / 3.0 * (1.0 - 4.0 * f64::EPSILON);
        let corners = self.corners.iter().all(|k| {
            let d = box_lower(k.at, &bx);
            past(d + k.gap + c)
                && k.recorded
                    .is_none_or(|r| (d + c) * (1.0 - 4.0 * f64::EPSILON) > r)
        });
        corners
            && self.locals().iter().all(|l| match *l {
                Local::Ball { at, r, .. } => {
                    (box_lower(at, &bx) + c) * (1.0 - 4.0 * f64::EPSILON) > r
                }
                _ => true,
            })
    }

    /// The piece `[s0, s1]` of item `i`: its lower bound and witness, and its upper bound.
    fn piece(
        &self,
        items: &[Item<'_>],
        i: usize,
        s0: f64,
        s1: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, Point3, Piece), Halt> {
        let Some(it) = items.get(i) else {
            return Err(Halt::Enclosure);
        };
        // The unit covers the midpoint and the hull box of `[s0, s1]` below: the box reads
        // every span the piece crosses, but the pieces of one halving level cross each span
        // once, so a curve of `n` spans adds about `n` reads a level, `n log n` in all, to the
        // units the pieces charge (PF1434).
        spend(budget, stop)?;
        let m = 0.5 * (s0 + s1);
        let p = it.curve.point(m);
        let Scored {
            v,
            slack,
            near,
            foot,
        } = self.score(p, it.target, budget, stop)?;
        let v = it
            .hold
            .iter()
            .flatten()
            .fold(v, |v, &(at, r)| held_below(v, p, at, r, self.offset));
        let q = it.curve.enclose_over(s0, s1);
        let bx = [q.x, q.y, q.z];
        if !bx.iter().all(|c| c.is_finite()) {
            return Err(Halt::Enclosure);
        }
        // A traced branch's claim widens both bounds (module doc); zero on exact curves. A
        // piece clear of the balls about a crossing's nodes claims the branch's bound away
        // from them (row PF2491).
        let claim = it.claim_over(&bx);
        let mut lower = v.lo - claim;
        let far = box_far(p, &bx);
        let mut upper = v.hi + far + slack;
        // The foot's depth is 1-Lipschitz on its own (`foot_depth`), and the score is at
        // most it.
        if let Some(f) = foot {
            upper = upper.min(f + far);
        }
        upper += claim;
        // A piece near a vertex both faces use: no true crossing point scores more than its
        // distance from the vertex plus the vertex's reach, and the true point lies within
        // the curve's own bound `c` (a third of its claim) of the piece's box (module doc,
        // "Shared corners", row PF1213).
        if self.offset == 0.0 {
            let c = claim / 3.0;
            for k in &self.corners {
                let at = (box_far(k.at, &bx) + k.gap + c) * (1.0 + 4.0 * f64::EPSILON);
                upper = upper.min(at);
            }
            // A piece whose true points all lie within a shared vertex's recorded accuracy
            // of its point (its box, grown by the curve's own bound `c`) meets the faces
            // where the vertex is: that is the vertex's, not a crossing, as a touch within a
            // vertex's reach is ([`kept`]; row PF2491: the op that made the vertex records
            // the node run of a crossing pair tangent there in its accuracy). The recorded
            // accuracy only, never the zone's floor, which would take the whole allowance.
            if self
                .corners
                .iter()
                .filter_map(|k| Some((k.at, k.recorded?)))
                .any(|(at, r)| (box_far(at, &bx) + c) * (1.0 + 4.0 * f64::EPSILON) <= r)
            {
                upper = f64::NEG_INFINITY;
                lower = f64::NEG_INFINITY;
            }
            // Inside a ball where the faces are proved to meet only near the corner, every
            // true crossing point scores at most the inner disc's bound (`corner`).
            if upper > self.allowed && matches!(it.target, Target::Both) && claim > 0.0 {
                for l in self.locals() {
                    if let Local::Ball { at, r, inner } = *l
                        && box_far(at, &bx) + c <= r
                    {
                        upper = upper.min(inner);
                    }
                }
            }
        }
        // A boundary piece wholly off face `k`'s surface by more than the allowance is not
        // scored (module doc, "Coincident surfaces", PF2399): its distance is at least the
        // surface's certified distance floor from the piece's middle (over the face's uv box)
        // less the box's reach from it.
        if self.offset == 0.0
            && upper > self.allowed
            && let Target::Against(k) = it.target
            && let Some(face) = self.faces.get(k)
        {
            let reach = box_far(p, &bx);
            let want = self.allowed + reach;
            if let Some(floor) = face
                .surface()
                .distance_floor(p, face.uv_box().as_ref(), want)
            {
                let d = floor - reach - 4.0 * f64::EPSILON * (floor.abs() + reach);
                if d > self.allowed {
                    upper = f64::NEG_INFINITY;
                }
            }
        }
        // A boundary piece beyond a flat face past a corner both faces use, where the face's
        // own boundary runs on (module doc, "Flat faces as their planes", continuing
        // boundaries): no point of it has its nearest point of the surface inside the face,
        // so it scores nothing.
        // perf: up to `FLAT_CELLS` cells (a box, two ranges and a side each) per such piece
        // still over the allowance, and once per face its normal angle and its trims' lifts;
        // for a face read as a cylinder (PF2992), a normal angle per cell read instead.
        if self.offset == 0.0
            && upper > self.allowed
            && let Target::Against(k) = it.target
            && self.beyond_flat(k, it, (s0, s1), p, &bx, budget, stop)?
        {
            upper = f64::NEG_INFINITY;
            lower = f64::NEG_INFINITY;
        }
        // Only a piece that would be cut asks the finer bound, and only below a finding.
        let mut edges = None;
        if self.offset == 0.0 && upper > self.allowed && lower <= self.allowed {
            let (beside, each) = self.beside(it.curve, (s0, s1), near, claim, budget, stop)?;
            upper = upper.min(beside + claim);
            edges = each;
        }
        // A piece wholly outside a plane face, apart from its boundary (row PF1931).
        if self.offset == 0.0
            && upper > self.allowed
            && lower <= self.allowed
            && let Some(off) = self.outside_plane(it, (s0, s1), p, &bx, budget, stop)?
        {
            upper = upper.min(off + claim);
        }
        Ok((
            lower,
            p,
            Piece {
                upper,
                claim,
                lower,
                item: i,
                s0,
                s1,
                edges,
            },
        ))
    }

    /// The crossing's verdict over `items`: the short-cut in uv first, the search in space
    /// where it does not settle every item. A halt outside the search leaves the pair open,
    /// `[0, inf)`.
    fn verdict(
        &self,
        items: &[Item<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Outcome, CheckError> {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let open = |why| {
            Ok(Outcome::Open {
                depth: whole(),
                why,
            })
        };
        match self.outside(items, budget) {
            Ok(true) => return Ok(Outcome::Clean),
            Ok(false) => {}
            Err(Halt::Cancelled) => return Err(CheckError::Cancelled),
            Err(Halt::Exhausted) => return open(Why::Exhausted),
            Err(Halt::Enclosure) => return open(Why::Enclosure),
        }
        self.search(items, self.allowed, budget, stop)
    }

    /// Whether the shells touch (module doc): each of `points` scored alone (one unit each),
    /// then the search over `items`, every score lifted by [`Self::offset`]. A point whose
    /// bracket holds the threshold leaves the pair open when nothing else touches.
    /// The hold of a touch item that is a line or an ellipse tangent at a shared vertex to a
    /// circle bounding one plane face (row `PF2062`): the item within the circle's plane, its
    /// foot of the vertex within the vertex's radius `r_v` ([`kept`]), tangent to the circle
    /// there. A slid silhouette wall meets a disc's rim so (a plane wall in a line, a
    /// cylinder slid along its axis in its plane section, an ellipse), and the item stays
    /// within the allowance of the disc for about `sqrt(2 R' a)` from the vertex, past `r_v`,
    /// `R'` the radius of the relative curvature `1 / R - kappa` (`kappa` the item's at the
    /// vertex, towards the circle's centre; zero for a line): the contact is the vertex's,
    /// not a touch. The hold's radius is `r_v + sqrt(b (2R' + b))`, `b = 3 r_v`, plus
    /// `2 allowed` as [`kept`]'s.
    ///
    /// Inside the hold the item's distance from the circle's centre grows away from the
    /// vertex: for a line by its foot's geometry; for an ellipse it is proved
    /// ([`EllipseAt::grows_from`]), so no second contact of the item lies within the hold.
    /// Past the hold the search scores the item as any other.
    ///
    /// Held only where that face, near the vertex, is the disc: every boundary edge of it
    /// ending at the vertex is an arc of that circle, every other one lies past the hold's
    /// radius (its box), and the item's points at that radius either side are outside the
    /// face. Any other item, an isolated point or a curved face's rim keeps [`kept`]'s
    /// radius, so a second touch near the vertex is still found. One unit per face edge
    /// boxed is not charged (the boxes are the bounds'); the side test asks [`Self::sd`].
    fn tangent_hold(
        &self,
        it: &Item<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point3, f64)>, Halt> {
        if !matches!(it.target, Target::Both) || it.claim > 0.0 {
            return Ok(None);
        }
        let plane = |f: &Face<'_>| matches!(f.surface(), Surface::Plane(_));
        // A line between two planes (PF2062 as first built), or an ellipse beside a plane.
        let line = match it.curve {
            Curve::Line(line) if self.faces.iter().all(plane) => {
                let Some(u) = line.direction().normalized() else {
                    return Ok(None);
                };
                Some((line.origin(), u.as_vec()))
            }
            Curve::Ellipse(_) if self.faces.iter().any(plane) => None,
            _ => return Ok(None),
        };
        for &(q, rv) in &self.kept {
            // The item's foot of the vertex and its unit tangent there; an ellipse's place.
            let (foot, u, bend) = match (line, it.curve) {
                (Some((o, u)), _) => (o + u * (q - o).dot(u), u, None),
                (None, Curve::Ellipse(e)) => {
                    let Some(at) = EllipseAt::of(e, q) else {
                        continue;
                    };
                    (at.p, at.u, Some(at))
                }
                _ => continue,
            };
            if (foot - q).length() > rv {
                continue;
            }
            for (k, bounds) in self.bounds.iter().enumerate() {
                if bend.is_some() && !self.faces.get(k).is_some_and(plane) {
                    continue;
                }
                let ends_at = |b: &Bound<'_>| {
                    [b.over.min(), b.over.max()]
                        .iter()
                        .any(|&t| (b.curve.point(t) - q).length() <= rv)
                };
                let mut circle = None;
                let mut fits = true;
                for b in bounds.iter().filter(|b| ends_at(b)) {
                    match (b.curve, circle) {
                        (Curve::Circle(c), None) => circle = Some(*c),
                        (Curve::Circle(c), Some(c0)) => {
                            let same = (c.frame().origin() - c0.frame().origin()).length() <= rv
                                && (c.radius().mm() - c0.radius().mm()).abs() <= rv;
                            fits &= same;
                        }
                        _ => fits = false,
                    }
                }
                let (true, Some(c)) = (fits, circle) else {
                    continue;
                };
                let (centre, n, big_r) =
                    (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm());
                // The relative curvature's radius: an ellipse bending towards the centre less
                // than the circle, or away from it.
                let rel = match &bend {
                    None => big_r,
                    Some(at) => {
                        let k = if at.normal.dot(centre - foot) > 0.0 {
                            at.kappa
                        } else {
                            -at.kappa
                        };
                        let gap = 1.0 / big_r - k;
                        if gap.is_nan() || gap <= 0.0 {
                            continue;
                        }
                        1.0 / gap
                    }
                };
                // In the circle's plane and tangent to it, each within `r_v`.
                let rho = (centre - foot - u * (centre - foot).dot(u)).length();
                let b = 3.0 * rv;
                let r = rv + (b * (2.0 * rel + b)).sqrt();
                if !r.is_finite()
                    || (foot - centre).dot(n).abs() > rv
                    || u.dot(n).abs() * r > rv
                    || (rho - big_r).abs() > rv
                {
                    continue;
                }
                // An ellipse lies in that plane, and its distance from the centre grows away
                // from the vertex over the whole hold.
                if let Some(at) = &bend
                    && !(at.in_plane(centre, n, rv)
                        && at.grows_from(centre, rv, r + 2.0 * self.allowed))
                {
                    continue;
                }
                // Nothing else of the face within the hold.
                if bounds
                    .iter()
                    .any(|e| !ends_at(e) && box_lower(q, &e.bx) <= r)
                {
                    continue;
                }
                // The face is the disc there: the item's points at the radius lie outside it.
                let mut outside = true;
                for side in [-1.0, 1.0] {
                    let p = match &bend {
                        None => foot + u * (side * r),
                        Some(at) => at.along(side * r),
                    };
                    let (sd, _, _) = self.sd(k, p, budget, stop)?;
                    outside &= sd.hi < 0.0;
                }
                if outside {
                    return Ok(Some((q, r + 2.0 * self.allowed)));
                }
            }
        }
        Ok(None)
    }

    fn touch(
        &self,
        items: &[Item<'_>],
        points: &[(Point3, f64)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Outcome, CheckError> {
        let open = |why| Outcome::Open {
            depth: whole(),
            why,
        };
        // Each item's tangent hold, if any (rows PF2062, PF2077 [`wedge`] and PF2206
        // [`fan`]); the points keep [`kept`]'s radii.
        let mut own = Vec::with_capacity(items.len());
        for it in items {
            let hold = match self
                .tangent_hold(it, budget, stop)
                .and_then(|h| match h {
                    Some(h) => Ok(Some(h)),
                    None => self.wedge_hold(it, budget, stop),
                })
                .and_then(|h| match h {
                    Some(h) => Ok([Some(h), None]),
                    None => self.fan_hold(it, budget, stop),
                }) {
                Ok(h) => h,
                Err(Halt::Cancelled) => return Err(CheckError::Cancelled),
                Err(Halt::Exhausted) => return Ok(open(Why::Exhausted)),
                Err(Halt::Enclosure) => [None; 2],
            };
            own.push(Item { hold, ..*it });
        }
        let items = &own[..];
        let mut held = None;
        for &(p, claim) in points {
            stop.check().map_err(|_| CheckError::Cancelled)?;
            if budget.charge(1).is_err() {
                return Ok(open(Why::Exhausted));
            }
            let v = match self.score(p, Target::Both, budget, stop) {
                Ok(s) => s.v,
                Err(Halt::Cancelled) => return Err(CheckError::Cancelled),
                Err(Halt::Exhausted) => return Ok(open(Why::Exhausted)),
                Err(Halt::Enclosure) => {
                    held.get_or_insert(Why::Enclosure);
                    continue;
                }
            };
            if v.lo - claim > self.allowed {
                return Ok(Outcome::Over {
                    witness: p,
                    depth: whole(),
                });
            }
            if v.hi + claim > self.allowed {
                held.get_or_insert(Why::AtAllowance);
            }
        }
        let searched = if items.is_empty() {
            Outcome::Clean
        } else {
            self.search(items, self.allowed, budget, stop)?
        };
        Ok(match (searched, held) {
            (Outcome::Clean, Some(why)) => open(why),
            (o, _) => o,
        })
    }

    /// The largest score over `items`, against `allowed` (see the module doc).
    fn search(
        &self,
        items: &[Item<'_>],
        allowed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Outcome, CheckError> {
        let mut heap = BinaryHeap::new();
        // The highest lower bound found, and its point.
        let mut best: Option<(f64, Point3)> = None;
        let floor = |b: Option<(f64, Point3)>| b.map_or(f64::NEG_INFINITY, |x| x.0);
        // The claim of the piece the best lower bound was read on.
        let mut best_claim = 0.0_f64;
        let claim = |pc: &Piece| pc.claim;
        let bracket = |lo: f64, hi: f64| {
            let lo = lo.max(0.0);
            Bracket::new(lo, hi.max(lo)).unwrap_or_else(whole)
        };
        let halted = |h: Halt, lo: f64, hi: f64| match h {
            Halt::Cancelled => Err(CheckError::Cancelled),
            Halt::Exhausted => Ok(Outcome::Open {
                depth: bracket(lo, hi),
                why: Why::Exhausted,
            }),
            Halt::Enclosure => Ok(Outcome::Open {
                depth: bracket(lo, f64::INFINITY),
                why: Why::Enclosure,
            }),
        };
        for (i, it) in items.iter().enumerate() {
            match self.piece(items, i, it.s0, it.s1, budget, stop) {
                Ok((lo, p, pc)) => {
                    if lo > floor(best) {
                        best = Some((lo, p));
                        best_claim = pc.claim;
                    }
                    heap.push(pc);
                }
                Err(h) => return halted(h, floor(best), f64::INFINITY),
            }
        }
        // The highest piece set aside as [`Self::futile`]: never cut, it holds the pair open.
        let mut aside: Option<Piece> = None;
        loop {
            stop.check().map_err(|_| CheckError::Cancelled)?;
            // The top of the bracket: the highest piece left to cut, or set aside. Only the
            // heap's top feeds the width rule and the hold below (gh-review-1): a piece set
            // aside is never cut, so settling on it while another item's piece above the
            // allowance is still being cut could hide that item's deep crossing (`Over`).
            let head = heap.peek();
            let top = head
                .map_or(f64::NEG_INFINITY, |p| p.upper)
                .max(aside.as_ref().map_or(f64::NEG_INFINITY, |a| a.upper));
            if let Some((lo, witness)) = best
                && lo > allowed
            {
                return Ok(Outcome::Over {
                    witness,
                    depth: bracket(lo, top),
                });
            }
            let lo = floor(best);
            if top <= allowed {
                return Ok(Outcome::Clean);
            }
            // Nothing left to cut is past the allowance, so nothing can raise a lower end past
            // it; a piece set aside holds the pair open ([`Self::futile`]), its upper end in
            // the bracket's top.
            if let Some(a) = aside.as_ref()
                && head.is_none_or(|pc| pc.upper <= allowed)
            {
                return Ok(Outcome::Open {
                    depth: bracket(lo, top),
                    why: self
                        .tangent_corner(items, a)
                        .map_or(Why::AtAllowance, |vertex| Why::TangentCorner { vertex }),
                });
            }
            // A piece held at a tangent corner the geometry there does not separate: the
            // corner is the cause (`corner`).
            let at_corner = |why| {
                head.and_then(|pc| self.tangent_corner(items, pc))
                    .map_or(why, |vertex| Why::TangentCorner { vertex })
            };
            // The width the certificates leave: the claims of the pieces the bracket's two
            // ends were read on (module doc, "A traced branch is a fitted curve"). Read on the
            // heap's top, which is past the allowance here.
            let head_top = head.map_or(f64::NEG_INFINITY, |p| p.upper);
            let near = NEAR * allowed + head.map_or(0.0, claim) + best_claim;
            if (head_top - lo.max(0.0) <= near || head.is_some_and(|pc| self.held(pc, claim(pc))))
                && !head.is_some_and(|pc| self.reaches_ball(items, pc))
            {
                return Ok(Outcome::Open {
                    depth: bracket(lo, top),
                    why: at_corner(Why::AtAllowance),
                });
            }
            if heap.len() >= PIECES {
                return Ok(Outcome::Open {
                    depth: bracket(lo, top),
                    why: at_corner(Why::Exhausted),
                });
            }
            let Some(pc) = heap.pop() else {
                return Ok(Outcome::Clean);
            };
            // perf: a crossing piece whose certificate alone is wider than the allowance
            // past its edges' distance is not cut (row PF2747): its cuts all straddle the
            // allowance, and a tangent contact along a boss's top (`pf2747_a`) cut them with
            // an edge distance each for more than 20 minutes; set aside, the check takes 11 s.
            if self.futile(items, &pc) {
                if aside.as_ref().is_none_or(|a| pc.upper > a.upper) {
                    aside = Some(pc);
                }
                continue;
            }
            let m = 0.5 * (pc.s0 + pc.s1);
            if !(pc.s0 < m && m < pc.s1) {
                return Ok(Outcome::Open {
                    depth: bracket(lo, top),
                    why: Why::Precision,
                });
            }
            for (s0, s1) in [(pc.s0, m), (m, pc.s1)] {
                match self.piece(items, pc.item, s0, s1, budget, stop) {
                    Ok((v, p, next)) => {
                        if v > floor(best) {
                            best = Some((v, p));
                            best_claim = next.claim;
                        }
                        heap.push(next);
                    }
                    Err(h) => return halted(h, floor(best), top),
                }
            }
        }
    }
}

/// An ellipse `E(t) = o + A cos t + B sin t` at the angle `t` of a vertex (its own angle in
/// the ellipse's axes), for [`Pair::tangent_hold`] (row `PF2062`).
struct EllipseAt {
    o: Point3,
    a: Vec3,
    b: Vec3,
    t: f64,
    /// `E(t)`.
    p: Point3,
    /// The unit tangent at `t`.
    u: Vec3,
    /// The unit normal towards the centre of curvature at `t`.
    normal: Vec3,
    /// The curvature at `t`.
    kappa: f64,
}

impl EllipseAt {
    fn of(e: &scx_curve::Ellipse, q: Point3) -> Option<Self> {
        let f = e.frame();
        let (sx, sy) = (e.semi_x().mm(), e.semi_y().mm() * e.sense().sign());
        let (x, y) = (f.x().as_vec(), f.y().as_vec());
        let (a, b) = (x * sx, y * sy);
        let o = f.origin();
        let d = q - o;
        let t = fmath::atan2(d.dot(y) / sy, d.dot(x) / sx);
        let (st, ct) = fmath::sin_cos(t);
        let p = o + a * ct + b * st;
        let d1 = b * ct - a * st;
        let d2 = (a * ct + b * st) * -1.0;
        let speed = d1.length();
        let u = d1.normalized()?.as_vec();
        // The part of `E''` across the tangent, over the speed squared.
        let across = d2 - u * d2.dot(u);
        let normal = across.normalized()?.as_vec();
        let kappa = across.length() / (speed * speed);
        if !kappa.is_finite() {
            return None;
        }
        Some(Self {
            o,
            a,
            b,
            t,
            p,
            u,
            normal,
            kappa,
        })
    }

    /// The point about `s` along the tangent's way: at the angle `t + s / |E'(t)|`.
    fn along(&self, s: f64) -> Point3 {
        let (st, ct) = fmath::sin_cos(self.t);
        let speed = (self.b * ct - self.a * st).length();
        let (st, ct) = fmath::sin_cos(self.t + s / speed);
        self.o + self.a * ct + self.b * st
    }

    /// Whether the ellipse lies in the plane through `centre` with unit normal `n` within
    /// `rv`: its centre's height and its semi-axes' heights out of the plane, summed.
    fn in_plane(&self, centre: Point3, n: Vec3, rv: f64) -> bool {
        let off = (self.o - centre).dot(n).abs() + self.a.dot(n).abs() + self.b.dot(n).abs();
        off <= rv
    }

    /// Whether `|E - c|` grows away from the vertex at every point of the ellipse within
    /// `hold` of it and at least `rv` from it (row `PF2062`, widened 12-08).
    ///
    /// Let `g(tau) = (E - c) . E'` at `t + tau`, half the derivative of `|E - c|^2`: the
    /// distance grows away from the vertex where `g > 0` for `tau > 0` and `g < 0` for
    /// `tau < 0`. Each of `E'`, `E''`, `E'''` is at most `m = max(|A|, |B|)` long and
    /// `|E - c| <= |o - c| + m`, so `|g''| = |3 E' . E'' + (E - c) . E'''|` is at most
    /// `G = 3 m^2 + (|o - c| + m) m`, and `g(tau) >= g(0) + g1 tau - G tau^2 / 2` for
    /// `tau > 0`, `g1 = g'(0)` (and `-g(-tau)` likewise with `-g(0)`): a concave bound, least
    /// at an end of any interval. A point at least `rv` from the vertex has `|tau| >= rv / m`;
    /// one within `hold` has `|tau| <= pi hold / (2 b)`, `b` the lesser semi-axis (a chord
    /// over `tau` is at least `2 b sin(|tau| / 2)`, at least `2 b |tau| / pi` for
    /// `|tau| <= pi`). The bound is asked at both ends on both sides, less a slack for the
    /// rounding of `g(0)`, `g1` and `t`.
    fn grows_from(&self, c: Point3, rv: f64, hold: f64) -> bool {
        let (la, lb) = (self.a.length(), self.b.length());
        let (m, least) = (la.max(lb), la.min(lb));
        if least.is_nan() || least <= 0.0 {
            return false;
        }
        let (st, ct) = fmath::sin_cos(self.t);
        let e = self.p - c;
        let d1 = self.b * ct - self.a * st;
        let d2 = (self.a * ct + self.b * st) * -1.0;
        let g0 = e.dot(d1);
        let g1 = d1.dot(d1) + e.dot(d2);
        let reach = (self.o - c).length() + m;
        let big_g = (3.0 * m * m + reach * m) * (1.0 + 1e-12);
        let slack = 64.0 * f64::EPSILON * (reach * m + m * m);
        let lo = rv / m;
        let hi = FRAC_PI_2 * hold / least;
        if lo.is_nan() || hi.is_nan() || lo >= hi || hi > PI {
            return false;
        }
        let bound = |sign: f64, tau: f64| sign * g0 + g1 * tau - 0.5 * big_g * tau * tau - slack;
        [1.0, -1.0]
            .iter()
            .all(|&sign| bound(sign, lo) > 0.0 && bound(sign, hi) > 0.0)
    }
}

/// `v` held below `p`'s distance from `at` less `r`, lifted by `offset`, as
/// [`Pair::lifted`] holds a score below a [`kept`] vertex (row `PF2062`).
fn held_below(v: Ivl, p: Point3, at: Point3, r: f64, offset: f64) -> Ivl {
    let d = (p - at).length();
    // Rounded both ways by a few ulps of the distance.
    let e = 8.0 * f64::EPSILON * (d + r);
    Ivl::new(v.lo.min(d - r - e + offset), v.hi.min(d - r + e + offset))
}

/// A point box as three intervals.
fn boxed(p: Point3<Ivl>) -> [Ivl; 3] {
    [p.x, p.y, p.z]
}

/// An upper bound on the distance between any point of `a` and any point of `b`.
fn boxes_far(a: &[Ivl; 3], b: &[Ivl; 3]) -> f64 {
    let far = |x: Ivl, y: Ivl| (x.hi - y.lo).abs().max((y.hi - x.lo).abs());
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    let [fx, fy, fz] = [far(*ax, *bx), far(*ay, *by), far(*az, *bz)];
    let d = (fx * fx + fy * fy + fz * fz).sqrt();
    d * (1.0 + 4.0 * f64::EPSILON)
}

/// A lower bound on the distance from `p` to the box `bx`.
fn box_lower(p: Point3, bx: &[Ivl; 3]) -> f64 {
    let gap = |c: f64, i: Ivl| (i.lo - c).max(c - i.hi).max(0.0);
    let [x, y, z] = bx;
    let [gx, gy, gz] = [gap(p.x, *x), gap(p.y, *y), gap(p.z, *z)];
    let d = (gx * gx + gy * gy + gz * gz).sqrt();
    d * (1.0 - 4.0 * f64::EPSILON)
}

/// A lower bound on the distance between any point of box `a` and any point of box `b`,
/// rounded down.
fn boxes_lower(a: &[Ivl; 3], b: &[Ivl; 3]) -> f64 {
    let gap = |x: Ivl, y: Ivl| (x.lo - y.hi).max(y.lo - x.hi).max(0.0);
    let [gx, gy, gz] = [0, 1, 2].map(|i| match (a.get(i), b.get(i)) {
        (Some(&x), Some(&y)) => gap(x, y),
        _ => 0.0,
    });
    let d = (gx * gx + gy * gy + gz * gz).sqrt();
    d * (1.0 - 4.0 * f64::EPSILON)
}

/// A certified lower bound on the distance from every point of the hull of `pts` (each
/// within `err` of its exact point per coordinate) to the line `line` (module doc of
/// [`Pair::outside_plane`]); zero where none is proved.
fn line_apart(line: &scx_curve::Line, pts: &[Point3], err: f64) -> f64 {
    if pts.is_empty() || !err.is_finite() {
        return 0.0;
    }
    let (o, d) = (line.origin(), line.direction());
    let n = pts.len() as f64;
    let m = pts.iter().fold(Vec3::ZERO, |acc, q| acc + (*q - o)) * (1.0 / n);
    // Across the line toward the middle, in floating point; its part along the line is
    // bounded below in interval arithmetic, so `w` need not be exactly across.
    let w = m - d * (m.dot(d) / d.dot(d));
    let iv = |v: Vec3| [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)];
    let dot = |a: [Ivl; 3], b: [Ivl; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let (wi, di) = (iv(w), iv(d));
    let wlen = dot(wi, wi).sqrt();
    let dlen = dot(di, di).sqrt();
    if !(wlen.lo > 0.0 && dlen.lo > 0.0) {
        return 0.0;
    }
    let along = dot(wi, di).mag() / dlen.lo;
    let spread = err * (w.x.abs() + w.y.abs() + w.z.abs());
    let mut least = f64::INFINITY;
    for q in pts {
        let rel = [
            Ivl::from(q.x) - Ivl::from(o.x),
            Ivl::from(q.y) - Ivl::from(o.y),
            Ivl::from(q.z) - Ivl::from(o.z),
        ];
        let far = dot(rel, rel).sqrt().hi + 2.0 * err;
        let across = dot(wi, rel).lo - spread - (Ivl::from(along) * Ivl::from(far)).hi;
        least = least.min((Ivl::from(across) / wlen).lo);
    }
    if least.is_finite() && least > 0.0 {
        least * (1.0 - 4.0 * f64::EPSILON)
    } else {
        0.0
    }
}

/// An upper bound on the distance from `p` to any point of the box `bx`.
fn box_far(p: Point3, bx: &[Ivl; 3]) -> f64 {
    let far = |c: f64, i: Ivl| (c - i.lo).abs().max((i.hi - c).abs());
    let [x, y, z] = bx;
    let [fx, fy, fz] = [far(p.x, *x), far(p.y, *y), far(p.z, *z)];
    let d = (fx * fx + fy * fy + fz * fz).sqrt();
    d * (1.0 + 4.0 * f64::EPSILON)
}

#[cfg(test)]
mod tests {
    use scx_brep::Document;
    use scx_num::math::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_testkit::bodies::{Kind, generate};

    use super::*;

    /// Row PF2838: a NURBS face that closes exactly across one axis (a cylinder's whole turn
    /// as a NURBS image, its end rows one row bit for bit) is asked on its periodic cover: the
    /// same points over its domain, and past an end the points at the other end. Half a turn
    /// does not close and is asked as it is.
    #[test]
    fn an_exactly_closed_nurbs_face_is_asked_on_its_periodic_cover() {
        use scx_num::frame::Sense;
        let Ok(cylinder) =
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward)
        else {
            panic!("cylinder")
        };
        let cylinder = Surface::Cylinder(cylinder);
        let Some(turn) = cylinder.domain().u.period() else {
            panic!("period")
        };
        let image = |end: f64| {
            let over = Extent2d::from_bounds(0.0, 0.0, end, 3.0).unwrap_or_else(|| panic!("box"));
            Surface::Nurbs(Arc::new(
                cylinder.to_nurbs(&over).unwrap_or_else(|_| panic!("image")),
            ))
        };
        let ring = image(turn);
        let (asked, pad) = as_asked(&ring);
        assert!(matches!(asked, Cow::Owned(_)) && pad == 0.0);
        assert_eq!(asked.domain().u.period(), Some(turn));
        assert_eq!(ring.domain().u.period(), None);
        for i in 0..=8 {
            let u = turn * f64::from(i) / 8.0;
            let uv = Point2::new(u, 1.5);
            assert_eq!(asked.point(uv), ring.point(uv), "u {u}");
        }
        for u in [0.25, 1.0, 2.0] {
            let past = asked.point(Point2::new(turn + u, 1.5));
            let home = ring.point(Point2::new(u, 1.5));
            assert!((past - home).length() < 1e-12, "u {u}");
        }
        let half = image(0.5 * turn);
        assert!(matches!(as_asked(&half).0, Cow::Borrowed(_)));
    }

    /// Ruling 12-08 PF2329 S2 (c): a point inside a slanted face's axis box but away from its
    /// plane is not within reach of it. A unit block turned 45 degrees about z: for each side
    /// face, a corner of its axis box's middle section lies `d` (0.5 here) from its plane, so it is proved
    /// apart at a reach a tenth under `d` and may reach at one a tenth past it.
    #[test]
    fn a_point_in_a_slanted_faces_box_is_not_near_it() {
        let doc = Document::default();
        let Some(frame) = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 1.0, 0.0),
        ) else {
            panic!("frame")
        };
        let Ok(made) = scx_testkit::bodies::made::block(&frame, [Length::from_mm(1.0); 3], &doc)
        else {
            panic!("block")
        };
        let zone = made.body.resolution().zone().mm();
        let mut slanted = 0;
        for f in made.body.faces() {
            let pts: Vec<Point3> = f
                .uses()
                .filter_map(|u| {
                    made.body
                        .vertex(u.edge().ends()[0])
                        .map(scx_brep::Vertex::point)
                })
                .collect();
            let (Some(&o), Some(bx)) = (pts.first(), f.bounding_box()) else {
                panic!("face")
            };
            let Some(n) = pts
                .iter()
                .flat_map(|&p| pts.iter().map(move |&q| (p - o).cross(q - o)))
                .max_by(|x, y| x.length().total_cmp(&y.length()))
                .and_then(Vec3::normalized)
            else {
                panic!("normal")
            };
            if n.z.abs() > 0.5 || n.x.abs() > 0.99 || n.y.abs() > 0.99 {
                continue;
            }
            slanted += 1;
            // The corner of the box's middle section farthest from the plane.
            let z = bx.mid().z;
            let Some((c, d)) = [
                (bx.x_min(), bx.y_min()),
                (bx.x_min(), bx.y_max()),
                (bx.x_max(), bx.y_min()),
                (bx.x_max(), bx.y_max()),
            ]
            .map(|(x, y)| {
                let c = Point3::new(x, y, z);
                (c, (c - o).dot(*n).abs())
            })
            .into_iter()
            .max_by(|x, y| x.1.total_cmp(&y.1)) else {
                panic!("corner")
            };
            assert!(d > 0.4, "{}: {d}", f.id());
            assert!(!within_surface(f, c, 0.9 * d, zone), "{}: apart", f.id());
            assert!(within_surface(f, c, 1.1 * d, zone), "{}: near", f.id());
        }
        assert_eq!(slanted, 4, "four slanted sides");
    }

    /// Ruling 12-08 PF2329 S2 (pair reach): a face pair takes the records of the rim edges and
    /// vertices whose grown boxes meet the overlap of the faces' boxes, not the whole rim and
    /// not only the boundary the two share. On a unit block, the top face's edge opposite the
    /// edge it shares with a side face (and that far edge's vertices) records 2e-3 and 3e-3:
    /// the whole rim reads 3e-3, the pair reads nothing. A record on the top's edge beside the
    /// shared one, which the side face does not use, reaches the pair (it ends on the overlap);
    /// so does one on the shared edge.
    #[test]
    fn a_pair_takes_the_records_near_its_overlap_only() {
        let doc = Document::default();
        let Ok(made) =
            scx_testkit::bodies::made::block(&Frame::WORLD, [Length::from_mm(1.0); 3], &doc)
        else {
            panic!("block")
        };
        let block = made.body;
        let measured = |mm: f64| {
            let Some(acc) = Accuracy::new(Length::from_mm(mm)) else {
                panic!("accuracy")
            };
            Some(Arc::new(scx_num::cert::Recorded {
                acc,
                basis: scx_num::cert::Basis::Measured,
            }))
        };
        let Some(top) = block.faces().next() else {
            panic!("face")
        };
        let ends = |e: EdgeId| {
            let Some(edge) = block.edge(e) else {
                panic!("edge")
            };
            edge.ends()
        };
        let top_edges: Vec<EdgeId> = top.uses().map(|u| u.edge().id()).collect();
        let shared = top_edges[0];
        let Some(side) = block
            .faces()
            .find(|f| f.id() != top.id() && f.uses().any(|u| u.edge().id() == shared))
        else {
            panic!("the face across the shared edge")
        };
        let [s0, s1] = ends(shared);
        let touches = |e: EdgeId| ends(e).iter().any(|v| *v == s0 || *v == s1);
        let (Some(&far), Some(&beside)) = (
            top_edges.iter().find(|&&e| !touches(e)),
            top_edges.iter().find(|&&e| e != shared && touches(e)),
        ) else {
            panic!("a quad's edges")
        };
        assert!(
            !side.uses().any(|u| u.edge().id() == beside),
            "the side face does not use the edge beside"
        );
        let (ia, ib) = (top.id(), side.id());
        let with = |edge: Option<(EdgeId, f64)>, vertex: Option<(VertexId, f64)>| {
            let mut d = block.edit();
            if let Some((e, mm)) = edge {
                let Some(g) = d.edge_mut(e) else {
                    panic!("edge")
                };
                g.accuracy = measured(mm);
            }
            if let Some((v, mm)) = vertex {
                let Some(r) = d.vertex_mut(v) else {
                    panic!("vertex")
                };
                r.accuracy = measured(mm);
            }
            let Ok((b, _)) = d.finish(&doc) else {
                panic!("finish")
            };
            b
        };
        let near = |b: &Brep| {
            let (Some(a), Some(c)) = (b.face(ia), b.face(ib)) else {
                panic!("faces")
            };
            (
                records_near(a, c, b.resolution().zone().mm()).map(|r| r.length().mm()),
                a.rim_accuracy().map(|r| r.length().mm()),
            )
        };
        let close = |got: Option<f64>, want: f64| got.is_some_and(|g| (g - want).abs() <= 1e-12);
        // Far: the whole rim would read it, the pair does not.
        let far_v = ends(far)[0];
        let (got, rim) = near(&with(Some((far, 2e-3)), Some((far_v, 3e-3))));
        assert_eq!(got, None, "the far edge and vertex do not reach the pair");
        assert!(close(rim, 3e-3), "the whole rim reads them: {rim:?}");
        // Beside: not shared, but ending on the overlap.
        let (got, _) = near(&with(Some((beside, 2e-3)), None));
        assert!(
            close(got, 2e-3),
            "the edge beside reaches the pair: {got:?}"
        );
        // Shared edge, and a vertex of it.
        let (got, _) = near(&with(Some((shared, 2e-3)), Some((s1, 3e-3))));
        assert!(
            close(got, 3e-3),
            "the shared boundary reaches the pair: {got:?}"
        );
    }

    /// SD47 (module doc, "Asks apart"): two parallel planes `d` apart are apart at any
    /// reach under `d` and not at one past it; boxes that overlap are never apart.
    #[test]
    fn asks_are_apart_only_past_the_reach() {
        let plane = |z: f64| {
            let Some(f) = Frame::new(
                Point3::new(0.0, 0.0, z),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            ) else {
                panic!("frame")
            };
            Surface::Plane(scx_surface::Plane::new(f))
        };
        let Some(uv) = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0) else {
            panic!("box")
        };
        let (a, b) = (plane(0.0), plane(1e-3));
        assert!(boxes_apart([&a, &b], [&uv, &uv], 0.9e-3));
        assert!(!boxes_apart([&a, &b], [&uv, &uv], 1.1e-3));
        assert!(!boxes_apart([&a, &a], [&uv, &uv], 0.0));
        // Apart sideways: the second box 1.5 past the first along x.
        let Some(side) = Extent2d::from_bounds(2.5, -1.0, 3.0, 1.0) else {
            panic!("box")
        };
        assert!(boxes_apart([&a, &a], [&uv, &side], 1.4));
        assert!(!boxes_apart([&a, &a], [&uv, &side], 1.6));
    }

    /// PF1620 (module doc, "Procedural faces as their nets"): a face read on its net takes
    /// twice the net's bound on its accuracy, rounded up, and the narrow strip's room loses
    /// as much, rounded down and never below 0; with no bound both are unchanged.
    #[test]
    fn a_net_read_carries_its_bound_at_each_end() {
        assert_eq!(net_accuracy(4e-6, 0.0), 4e-6);
        assert_eq!(net_room(1e-5, 0.0), 1e-5);
        let acc = net_accuracy(4e-6, 2.5e-6);
        assert!(
            (9e-6..=9e-6 * (1.0 + 4.0 * f64::EPSILON)).contains(&acc),
            "{acc}"
        );
        let room = net_room(1e-5, 2.5e-6);
        assert!(
            (5e-6 * (1.0 - 4.0 * f64::EPSILON)..=5e-6).contains(&room),
            "{room}"
        );
        assert_eq!(net_room(1e-5, 6e-6), 0.0);
        // A draft wall's fit at half the allowance leaves no room on its net.
        assert!(net_accuracy(5e-6, 5e-6) >= 1e-5);
    }

    /// PF1632: a face's accuracy grown by its net's bound is either an accuracy or the pair
    /// is refused naming that face; it never falls back to the ungrown accuracy.
    #[test]
    fn a_bound_that_grows_no_accuracy_names_its_face() {
        let Some(acc) = Accuracy::new(Length::from_mm(1e-6)) else {
            panic!("1e-6 mm is an accuracy")
        };
        let mm = |a: Accuracy| a.length().mm();
        let Ok([a, b]) = grown([acc, acc], [0.0, 2e-6]) else {
            panic!("finite bounds grow accuracies")
        };
        assert_eq!((mm(a), mm(b)), (1e-6, 1e-6 + 2e-6));
        // A finite bound whose sum overflows, and bounds that are not lengths at all.
        let Some(big) = Accuracy::new(Length::from_mm(f64::MAX)) else {
            panic!("the largest finite length is an accuracy")
        };
        assert_eq!(grown([acc, big], [0.0, f64::MAX]), Err(1));
        assert_eq!(grown([acc, acc], [f64::NAN, 0.0]), Err(0));
        assert_eq!(grown([acc, acc], [f64::INFINITY, f64::NAN]), Err(0));
        assert_eq!(grown([acc, acc], [-1.0, 0.0]), Err(0));
    }

    /// A full cylinder's box encloses its loops outward, past the period by the rounding: the
    /// box the intersector is asked over is one its NURBS form takes (#24728's shells).
    #[test]
    fn a_whole_turn_is_asked_over_one_period() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let Some(face) = side else {
            panic!("a cylinder has a side")
        };
        let (Some(p), Some(uv)) = (face.surface().domain().u.period(), face.uv_box()) else {
            panic!("a side of a whole turn")
        };
        let long = Extent2d::from_bounds(-1e-14 * p, uv.y_min(), p * (1.0 + 1e-14), uv.y_max());
        let Some(long) = long else {
            panic!("an extent")
        };
        assert!(face.surface().to_nurbs(&long).is_err());
        let axes = band::axis_speeds(face.surface(), long);
        let cut = inner(
            face,
            face.surface(),
            long,
            axes.as_ref(),
            1e-9,
            1e-9,
            (0.0, &[]),
        );
        assert!(cut.is_some_and(|e| face.surface().to_nurbs(&e).is_ok()));
        assert!(cut.is_some_and(|e| e.x_max() - e.x_min() >= p * (1.0 - 4.0 * f64::EPSILON)));
    }

    /// A point too far from a face's edges for them to settle its piece names none to
    /// measure it against, and a point beside a rim names the rim (#24728's shells, halved
    /// by it).
    #[test]
    fn only_a_point_near_an_edge_names_it() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)));
        let (Some(side), Some(cap)) = (side, cap) else {
            panic!("a cylinder has a side and a cap")
        };
        let (Some(ba), Some(bb), Some(uv)) = (bounds(side), bounds(cap), side.uv_box()) else {
            panic!("both faces have edges")
        };
        let allowed = 1e-5;
        let pair = Pair {
            body: &body,
            faces: [side, cap],
            bounds: [ba, bb],
            caps: [side, cap].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: Vec::new(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let near = |v: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let p = side.surface().point(Point2::new(1.0, v));
            pair.sd(0, p, &mut budget, &stop).ok().map(|(_, _, n)| n)
        };
        let (lo, hi) = (uv.y_min(), uv.y_max());
        assert_eq!(near(0.5 * (lo + hi)), Some(None));
        assert_eq!(near(lo + 2.0 * allowed), Some(None));
        assert!(near(lo + 0.5 * allowed).is_some_and(|n| n.is_some()));
        // Just past the allowance an edge still settles its piece, as at the allowance.
        let past = lo + (1.0 + 0.5 * NEAR) * allowed;
        assert!(near(past).is_some_and(|n| n.is_some()));
    }

    /// Row `PF2744`: a plane face's outside bound reads its boundary as pcurves near edges'
    /// curves; a face with a collapsed edge's use (a cone's side, at its apex) is no such
    /// face, a cap is.
    #[test]
    fn a_face_with_a_collapsed_use_has_no_boundary_of_curves_alone() {
        let draft = generate(Kind::Cone, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cone is made")
        };
        let mut seen = [false; 2];
        for f in body.faces() {
            let collapsed = f
                .uses()
                .any(|u| matches!(u.edge().shape(), EdgeShape::Collapsed));
            assert_eq!(pcurves_on_curves(f), !collapsed, "{:?}", f.id());
            seen[usize::from(collapsed)] = true;
        }
        assert_eq!(seen, [true, true]);
    }

    /// Row `PF2744`: an edge or use with no record lies within the zone, not exactly. Its
    /// record reads as the zone ([`crate::gaps::stated`]), never 0, and a proof that needs the
    /// trim's distance measures the lift instead ([`crate::gaps::trim_bound`]): on a made
    /// cylinder, whose records are all absent, each bound is the measured one, far under the
    /// zone. The vertex the side and the cap share takes its gap from no seam end: the scores
    /// read only [`bounds`], which leaves seams out.
    #[test]
    fn an_unrecorded_trim_is_measured_and_a_seam_end_gives_no_corner_gap() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let zone = body.resolution().zone().mm();
        assert_eq!(crate::gaps::stated(None, zone), zone);
        assert_eq!(crate::gaps::reach_mm(None, zone), zone);
        let mut uses = 0;
        for f in body.faces() {
            for u in f.uses() {
                let e = u.edge();
                assert!(e.accuracy().is_none() && u.bound().is_none());
                if !matches!(e.shape(), EdgeShape::Curve { .. }) {
                    continue;
                }
                let Some(b) = crate::gaps::trim_bound(u, [e.accuracy(), u.bound()], zone) else {
                    panic!("a trim of {:?} is bounded", e.id())
                };
                assert!((0.0..zone).contains(&b), "{:?}: {b:e}", e.id());
                uses += 1;
            }
        }
        assert!(uses > 0);
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)));
        let (Some(side), Some(cap)) = (side, cap) else {
            panic!("a cylinder has a side and a cap")
        };
        assert!(side.uses().any(|u| seam(u.edge(), side)));
        let Some(k) = corners(&body, side, cap).into_iter().next() else {
            panic!("the side and the cap share the seam's vertex")
        };
        // The gap from the boundary edges' ends alone: those [`bounds`] holds.
        let expected = [side, cap]
            .iter()
            .flat_map(|&f| bounds(f).unwrap_or_default())
            .filter_map(|b| {
                let e = body.edge(b.edge)?;
                let at = if e.start().id() == k.vertex {
                    b.over.min()
                } else if e.end().id() == k.vertex {
                    b.over.max()
                } else {
                    return None;
                };
                let p = k.at;
                let scale = p.x.abs().max(p.y.abs()).max(p.z.abs()).max(1.0);
                Some((b.curve.point(at) - p).length() + 64.0 * f64::EPSILON * scale)
            })
            .fold(k.reach, f64::min);
        assert_eq!(k.gap, expected);
    }

    /// A piece that ends at a vertex both faces use scores no more than its distance from the
    /// vertex plus the vertex's reach and the curve's own bound, a third of its claim, however
    /// far past the allowance that claim reaches (PF1213: a traced contact at a smooth corner).
    #[test]
    fn a_piece_at_a_shared_corner_is_bounded_by_its_distance_from_it() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)));
        let (Some(side), Some(cap)) = (side, cap) else {
            panic!("a cylinder has a side and a cap")
        };
        let corners = corners(&body, side, cap);
        let Some(&Corner { at: v, gap, .. }) = corners.first() else {
            panic!("the side and the cap share the seam's vertex")
        };
        let allowed = 1e-5;
        // A traced curve into the corner whose certificate is ten allowances.
        let c = 10.0 * allowed;
        let from = v + (Point3::new(0.0, 0.0, 0.0) - v) * 0.25;
        let made = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).and_then(|k| {
            let points = [from, v].iter().map(|p| [p.x, p.y, p.z]).collect();
            NurbsCurve::new(k, points, None)
        });
        let Ok(made) = made else { panic!("a line") };
        let curve = Curve::Nurbs(made.into());
        let item = Item {
            claim: claim_of(Length::from_mm(c)),
            ..Item::on(&curve, 0.0, 1.0)
        };
        let pair = |corners: Vec<Corner>| {
            let (Some(ba), Some(bb)) = (bounds(side), bounds(cap)) else {
                panic!("both faces have edges")
            };
            Pair {
                body: &body,
                faces: [side, cap],
                bounds: [ba, bb],
                caps: [side, cap].map(span_of),
                width: NEAR * allowed * 0.25,
                allowed,
                settles: settles(allowed, item.claim),
                offset: 0.0,
                kept: Vec::new(),
                corners,
                runs: Vec::new(),
                trims: Vec::new(),
                claim: item.claim,
                locals: OnceCell::new(),
                flat: [None, None],
            }
        };
        let upper = |p: &Pair<'_>, s0: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let got = p.piece(std::slice::from_ref(&item), 0, s0, 1.0, &mut budget, &stop);
            let Ok((_, _, pc)) = got else {
                panic!("the piece is scored")
            };
            pc.upper
        };
        let len = (v - from).length();
        // The last millionth of the line: within its length, the gap and `c` of the corner.
        let s0 = 1.0 - 1e-6;
        assert!(gap < 1e-9, "the edges end at the vertex: {gap:e}");
        let bound = 1e-6 * len + gap + c;
        let with = upper(&pair(corners.clone()), s0);
        assert!(with <= bound * (1.0 + 1e-9), "{with:e} against {bound:e}");
        // Without the corner the claim, three times `c`, holds the bound past it.
        let without = upper(&pair(Vec::new()), s0);
        assert!(without >= 3.0 * c, "{without:e}");
    }

    /// Row PF2491: a traced crossing whose spans beside its node are loose (`c`, ten
    /// allowances) and tight elsewhere (`Away`, a tenth of the allowance) claims the tight
    /// bound on a piece clear of the ball about the node, and its whole one inside it. A
    /// piece inside a shared vertex's recorded accuracy, grown by its own bound, is the
    /// vertex's and scores nothing; without a record (the zone's floor only) it is scored.
    #[test]
    fn a_crossing_claims_its_bound_away_from_its_node_and_a_vertex_holds_its_node_run() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)));
        let (Some(side), Some(cap)) = (side, cap) else {
            panic!("a cylinder has a side and a cap")
        };
        let corners = corners(&body, side, cap);
        let Some(&corner) = corners.first() else {
            panic!("the side and the cap share the seam's vertex")
        };
        let v = corner.at;
        let allowed = 1e-5;
        let c = 10.0 * allowed;
        let tight = allowed / 10.0;
        let from = v + (Point3::new(0.0, 0.0, 0.0) - v) * 0.25;
        let made = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).and_then(|k| {
            let points = [from, v].iter().map(|p| [p.x, p.y, p.z]).collect();
            NurbsCurve::new(k, points, None)
        });
        let Ok(made) = made else { panic!("a line") };
        let curve = Curve::Nurbs(made.into());
        let len = (v - from).length();
        let ball = 1e-3 * len;
        let item = Item {
            claim: claim_of(Length::from_mm(c)),
            away: Some(Away {
                within: Length::from_mm(tight),
                balls: [Some((v, Length::from_mm(ball))), None],
            }),
            ..Item::on(&curve, 0.0, 1.0)
        };
        let pair = |recorded: Option<f64>| {
            let (Some(ba), Some(bb)) = (bounds(side), bounds(cap)) else {
                panic!("both faces have edges")
            };
            Pair {
                body: &body,
                faces: [side, cap],
                bounds: [ba, bb],
                caps: [side, cap].map(span_of),
                width: NEAR * allowed * 0.25,
                allowed,
                settles: settles(allowed, item.claim),
                offset: 0.0,
                kept: Vec::new(),
                corners: vec![Corner { recorded, ..corner }],
                runs: Vec::new(),
                trims: Vec::new(),
                claim: item.claim,
                // no local ball: the seam vertex is a ring's, which proves its own ball (PF2850);
                // this reads what the record alone holds
                locals: OnceCell::from(Vec::new()),
                flat: [None, None],
            }
        };
        let piece = |p: &Pair<'_>, s0: f64, s1: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let got = p.piece(std::slice::from_ref(&item), 0, s0, s1, &mut budget, &stop);
            let Ok((_, _, pc)) = got else {
                panic!("the piece is scored")
            };
            pc
        };
        let bare = pair(None);
        // Clear of the ball: the tight claim, three times `Away::within`.
        let far = piece(&bare, 0.0, 0.5);
        assert_eq!(far.claim, claim_of(Length::from_mm(tight)));
        // Reaching into the ball: the whole claim.
        let near = piece(&bare, 1.0 - 1e-4, 1.0);
        assert_eq!(near.claim, item.claim);
        assert!(near.upper > allowed, "{:e}", near.upper);
        // A record holding the piece (its box's reach from the vertex plus `c`) holds it.
        let need = 1e-4 * len + c;
        let held = piece(&pair(Some(need * (1.0 + 1e-9))), 1.0 - 1e-4, 1.0);
        assert_eq!(held.upper, f64::NEG_INFINITY);
        // One short of it does not.
        let short = piece(&pair(Some(need * (1.0 - 1e-6))), 1.0 - 1e-4, 1.0);
        assert!(short.upper > allowed, "{:e}", short.upper);
    }

    /// The first rim of a cylinder and its circle's points by the share of a turn from the
    /// rim's start.
    fn with_rim(check: impl Fn(&mut Bound<'_>, &dyn Fn(f64) -> Point3)) {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let rims = body.faces().find_map(bounds);
        let Some(mut rim) = rims.and_then(|r| r.into_iter().next()) else {
            panic!("a cylinder has a rim")
        };
        let (curve, over) = (rim.curve, rim.over);
        check(&mut rim, &|x| {
            curve.point(over.min() + x * (over.max() - over.min()))
        });
    }

    /// `n` quarter turns of the rim `at` gives the points of, from the share `from` of a turn on,
    /// as a rational quadratic: exact, and cut where a traced branch would be.
    fn quarters(at: &dyn Fn(f64) -> Point3, from: f64, n: usize) -> Curve {
        let centre = at(0.0).midpoint(at(0.5));
        let mut points = vec![at(from)];
        let mut knots = vec![0.0; 3];
        for i in 0..n {
            let (p, q) = (at(from + 0.25 * i as f64), at(from + 0.25 * (i + 1) as f64));
            points.extend([p + (q - centre), q]);
            knots.extend([(i + 1) as f64; 2]);
        }
        knots.push(n as f64);
        let weights = (0..points.len()).map(|i| if i % 2 == 0 { 1.0 } else { 0.5_f64.sqrt() });
        let made = KnotVector::new(2, knots).and_then(|k| {
            let points = points.iter().map(|p| [p.x, p.y, p.z]).collect();
            NurbsCurve::new(k, points, Some(weights.collect()))
        });
        let Ok(made) = made else { panic!("an arc") };
        Curve::Nurbs(made.into())
    }

    /// The samples' correspondence bounds a branch along its own curve between them, even
    /// from feet a hundredth of the part out of step (Newton moves each node onto it), and
    /// leaves a run only over a bow between two samples (PF806).
    #[test]
    fn a_bow_between_samples_is_the_only_unbounded_run() {
        let cubic = |bow: f64| {
            let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let pts = vec![
                [0.0, 0.0, 0.0],
                [2.0, 1.0, 0.0],
                [4.0, 1.0 + bow, 0.0],
                [6.0, 1.0, 0.0],
                [8.0, 0.0, 0.0],
            ];
            Curve::Nurbs(NurbsCurve::new(k, pts, None).unwrap().into())
        };
        let (c, tol) = (cubic(0.0), 1e-5);
        let ts: Vec<f64> = (0..FOLLOW_SAMPLES)
            .map(|i| i as f64 / (FOLLOW_SAMPLES - 1) as f64)
            .collect();
        let exact: Vec<(f64, f64)> = ts.iter().map(|&t| (t, t)).collect();
        assert!(free(&c, &c, &exact, tol).is_empty());
        let skewed: Vec<(f64, f64)> = ts
            .iter()
            .map(|&t| {
                (
                    t,
                    toward(
                        &c,
                        c.point(t),
                        (t + 0.1 * t * (1.0 - t) * (1.0 - 2.0 * t)).clamp(0.0, 1.0),
                    ),
                )
            })
            .collect();
        assert!(free(&c, &c, &skewed, tol).is_empty());
        // a bow of 5e-4 on the other curve, its middle at t = 0.5
        let runs = free(&c, &cubic(5e-4), &exact, tol);
        assert!(
            !runs.is_empty() && runs.iter().all(|r| 0.0 < r.0 && r.1 < 1.0),
            "{runs:?}"
        );
        assert!(runs.iter().any(|r| r.0 <= 0.5 && 0.5 <= r.1), "{runs:?}");
    }

    /// A curve followed along one with tens of thousands of knots is cut at each of them
    /// without nesting a call per knot, so it is bounded on a thread with a small stack and
    /// leaves no run (PF1242: the cuts recursed once per knot, and a 94-face union's check
    /// overflowed the default stack).
    #[test]
    fn a_knot_dense_curve_is_followed_on_a_small_stack() {
        const SPANS: usize = 50_000;
        let (c, on) = (dense_line(1), dense_line(SPANS));
        let pairs: Vec<(f64, f64)> = (0..FOLLOW_SAMPLES)
            .map(|i| i as f64 / (FOLLOW_SAMPLES - 1) as f64)
            .map(|t| (t, t))
            .collect();
        let runs = std::thread::Builder::new()
            .stack_size(256 << 10)
            .spawn(move || free(&c, &on, &pairs, 1e-7))
            .unwrap()
            .join()
            .unwrap();
        assert!(runs.is_empty(), "{runs:?}");
    }

    /// [`unbounded`] on an open `on`, with no limit and no stop.
    fn free(c: &Curve, on: &Curve, pairs: &[(f64, f64)], tol: f64) -> Vec<(f64, f64)> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        match unbounded(c, on, pairs, false, tol, &mut budget, &stop) {
            Ok(runs) => runs,
            Err(h) => panic!("{h:?}"),
        }
    }

    /// A line with `spans` equal knot spans, from the origin 8 along x.
    fn dense_line(spans: usize) -> Curve {
        let mut knots = vec![0.0; 2];
        knots.extend((1..spans).map(|i| i as f64 / spans as f64));
        knots.extend([1.0; 2]);
        let pts = (0..=spans)
            .map(|i| [8.0 * i as f64 / spans as f64, 0.0, 0.0])
            .collect();
        let k = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(NurbsCurve::new(k, pts, None).unwrap().into())
    }

    /// Following a knot-dense curve charges one unit a piece (PF1434): with no limit it costs
    /// a unit per knot span or more; a limit of `n` below that ends it [`Halt::Exhausted`]
    /// having charged `n + 1`, and a stop already set ends it [`Halt::Cancelled`] before any
    /// piece is bounded.
    #[test]
    fn following_a_knot_dense_curve_charges_and_stops() {
        const SPANS: usize = 4096;
        let (c, on) = (dense_line(1), dense_line(SPANS));
        let pairs: Vec<(f64, f64)> = (0..FOLLOW_SAMPLES)
            .map(|i| i as f64 / (FOLLOW_SAMPLES - 1) as f64)
            .map(|t| (t, t))
            .collect();
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        let runs = unbounded(&c, &on, &pairs, false, 1e-7, &mut all, &stop);
        assert!(matches!(runs.as_deref(), Ok([])), "{runs:?}");
        assert!(all.used() >= SPANS as u64, "{}", all.used());
        let mut short = Budget::new(100);
        let r = unbounded(&c, &on, &pairs, false, 1e-7, &mut short, &stop);
        assert!(matches!(r, Err(Halt::Exhausted)), "{r:?}");
        assert_eq!(short.used(), 101);
        stop.set();
        let mut fresh = Budget::unlimited();
        let r = unbounded(&c, &on, &pairs, false, 1e-7, &mut fresh, &stop);
        assert!(matches!(r, Err(Halt::Cancelled)), "{r:?}");
        assert_eq!(fresh.used(), 0);
    }

    /// A line followed by a knot-dense copy of it whose parameter runs unevenly (its foot of
    /// `c(t)` is `sqrt(t)`): each knot cut is put where the line comes nearest the knot's
    /// point, so every piece is bounded at once, within two units a knot span, and nothing
    /// is left unbounded. With the cut at the linear guess between the samples its end lay
    /// far off the line, each knot piece was halved [`FOLLOW_SPLITS`] times and left a run,
    /// and the limit ran out (PF2426: unlimited, over 16 minutes in a debug build).
    #[test]
    fn an_unevenly_run_knot_dense_curve_is_bounded_at_its_knots() {
        const SPANS: usize = 512;
        let c = dense_line(1);
        let mut knots = vec![0.0; 2];
        knots.extend((1..SPANS).map(|i| i as f64 / SPANS as f64));
        knots.extend([1.0; 2]);
        let pts = (0..=SPANS)
            .map(|i| i as f64 / SPANS as f64)
            .map(|s| [8.0 * s * s, 0.0, 0.0])
            .collect();
        let k = KnotVector::new(1, knots).unwrap();
        let on = Curve::Nurbs(NurbsCurve::new(k, pts, None).unwrap().into());
        let pairs: Vec<(f64, f64)> = (0..FOLLOW_SAMPLES)
            .map(|i| i as f64 / (FOLLOW_SAMPLES - 1) as f64)
            .map(|s| (s * s, s))
            .collect();
        let (mut budget, stop) = (Budget::new(2 * SPANS as u64), Stop::new());
        let runs = unbounded(&c, &on, &pairs, false, 1e-7, &mut budget, &stop);
        assert!(matches!(runs.as_deref(), Ok([])), "{runs:?}");
    }

    /// A line followed by a knot-dense copy of it that steps back along it at every other
    /// knot, by half the allowance: the feet of its knots on the line run back and forth, so
    /// a knot's foot can lie past the piece it cuts. That knot is joined to the piece's end
    /// nearest its foot, within the allowance of the line there, and every piece is bounded
    /// within two units a knot span with nothing left. With the cut at the linear guess
    /// between the samples its end lay a knot span off the line, every later knot piece was
    /// cut from that end and halved [`FOLLOW_SPLITS`] times, and the limit ran out (PF2494: a
    /// traced branch crawling into a vertex, 179M units and 18 minutes, undecided).
    #[test]
    fn a_knot_dense_curve_stepping_back_is_bounded_at_its_knots() {
        const SPANS: usize = 512;
        const TOL: f64 = 1e-7;
        let c = dense_line(1);
        let mut knots = vec![0.0; 2];
        knots.extend((1..SPANS).map(|i| i as f64 / SPANS as f64));
        knots.extend([1.0; 2]);
        let pts = (0..=SPANS)
            .map(|i| {
                let s = (i - i % 2) as f64 / SPANS as f64;
                let back = if i % 2 == 1 { 0.5 * TOL } else { 0.0 };
                [8.0 * s - back, 0.0, 0.0]
            })
            .collect();
        let k = KnotVector::new(1, knots).unwrap();
        let on = Curve::Nurbs(NurbsCurve::new(k, pts, None).unwrap().into());
        let pairs: Vec<(f64, f64)> = (0..FOLLOW_SAMPLES)
            .map(|i| i as f64 / (FOLLOW_SAMPLES - 1) as f64)
            .map(|s| (s, s))
            .collect();
        let (mut budget, stop) = (Budget::new(2 * SPANS as u64), Stop::new());
        let runs = unbounded(&c, &on, &pairs, false, TOL, &mut budget, &stop);
        assert!(matches!(runs.as_deref(), Ok([])), "{runs:?}");
    }

    /// What of `c` follows none of `rim`.
    fn beside(c: &Curve, rim: &Bound<'_>) -> Vec<(f64, f64)> {
        let Curve::Nurbs(n) = c else {
            panic!("a traced curve")
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        unshared(
            c,
            n.domain(),
            &[rim],
            1e-7,
            Some(1e-7),
            None,
            &mut budget,
            &stop,
        )
        .unwrap_or_default()
    }

    /// The length in the parameter of what is left.
    fn length(left: &[(f64, f64)]) -> f64 {
        left.iter().map(|(a, b)| b - a).sum()
    }

    /// A traced curve cut at a seam is shorter than the edge it follows: none of it is left
    /// to score, and where the edge ends first, the part past the edge's end is (#24728).
    #[test]
    fn a_curve_inside_a_shared_edge_follows_it() {
        with_rim(|rim, at| {
            let c = quarters(at, 0.25, 1);
            assert!(length(&beside(&c, rim)) < 1e-9);
            let (t0, len) = (rim.over.min(), rim.over.max() - rim.over.min());
            let Some(part) = Extent1d::new(t0 + 0.25 * len, t0 + 0.375 * len) else {
                panic!("a part")
            };
            rim.over = part;
            let past = beside(&c, rim);
            assert_eq!(past.len(), 1);
            assert!(past.iter().all(|&(a, b)| a > 0.0 && b == 1.0));
        });
    }

    /// A closed edge and the curve along it start at different points: an arc over the edge's
    /// start follows it whole, and so does a closed curve begun anywhere, both where the edge
    /// is a closed NURBS curve too. An edge that runs over a closed curve's start leaves the
    /// rest of that curve to score.
    #[test]
    fn a_curve_over_a_closed_edges_start_follows_it() {
        with_rim(|rim, at| {
            let ring = quarters(at, 0.0, 4);
            let Curve::Nurbs(n) = &ring else {
                panic!("a ring")
            };
            for nurbs in [false, true] {
                let (curve, over) = if nurbs {
                    (&ring, n.domain())
                } else {
                    (rim.curve, rim.over)
                };
                let edge = Bound {
                    curve,
                    over,
                    ..*rim
                };
                for (from, n) in [(-0.1, 1), (0.8, 3), (0.3, 4), (0.0, 4)] {
                    let left = beside(&quarters(at, from, n), &edge);
                    assert!(length(&left) < 1e-6, "{nurbs} {from} {n}: {left:?}");
                }
            }
            let (t0, len) = (rim.over.min(), rim.over.max() - rim.over.min());
            let Some(part) = Extent1d::new(t0 + 0.25 * len, t0 + 0.5 * len) else {
                panic!("a part")
            };
            rim.over = part;
            let left = beside(&quarters(at, 0.375, 4), rim);
            assert!((length(&left) - 3.0).abs() < 1e-6, "{left:?}");
        });
    }

    /// A cubic through `pts` (clamped, one span per three controls past the first).
    fn cubic(pts: Vec<[f64; 3]>) -> Curve {
        let spans = pts.len() - 3;
        let mut knots = vec![0.0; 4];
        knots.extend((1..spans).map(|i| i as f64 / spans as f64));
        knots.extend([1.0; 4]);
        let k = KnotVector::new(3, knots).unwrap();
        Curve::Nurbs(NurbsCurve::new(k, pts, None).unwrap().into())
    }

    /// Row PF1931: a traced branch parallel to a diagonal line edge 3.5e-5 to its side over
    /// 20 mm (the six-thick shell's plane/net pairs) is proved apart from the edge's line by
    /// nearly that distance, where no axis-aligned box of a piece longer than about 1e-4 is.
    #[test]
    fn a_branch_beside_a_diagonal_line_edge_is_proved_apart_by_its_hull() {
        let o = Point3::new(8.0, -80.0, 6.0);
        let d = Vec3::new(-28.0, -70.0, 0.0);
        let line = scx_curve::Line::new(o, d).unwrap();
        let u = d * (1.0 / d.length());
        let side = Vec3::new(u.y, -u.x, 0.0);
        let off = 3.508_660_47e-5;
        let at = |t: f64, h: f64| {
            let q = o + u * t + side * h;
            [q.x, q.y, q.z]
        };
        let branch = cubic((0..8).map(|i| at(-1.0 + 3.0 * f64::from(i), off)).collect());
        let (pts, err) = branch.hull_points(0.0, 1.0).unwrap();
        let l = line_apart(&line, &pts, err);
        assert!(l > 0.999 * off && l <= off, "{l:e}");
        // The whole piece's axis box reaches over the line.
        let q = branch.enclose_over(0.0, 1.0);
        assert!(q.x.lo < 8.0 && q.y.hi > -80.0);
    }

    /// The bound does not fire on a piece that crosses the edge's line (one control on the
    /// far side), nor on one that touches it.
    #[test]
    fn a_branch_crossing_or_touching_a_line_edge_is_not_proved_apart() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let line = scx_curve::Line::new(o, Vec3::new(1.0, 1.0, 0.0)).unwrap();
        let crossing = cubic(vec![
            [0.0, 1.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, 1.5, 0.0],
            [3.0, 2.0, 0.0],
            [4.0, 3.9, 0.0],
            [5.0, 4.5, 0.0],
        ]);
        let (pts, err) = crossing.hull_points(0.0, 1.0).unwrap();
        assert_eq!(line_apart(&line, &pts, err), 0.0);
        let touching = cubic(vec![
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 2.0, 0.0],
            [3.0, 4.0, 0.0],
        ]);
        let (pts, err) = touching.hull_points(0.0, 1.0).unwrap();
        assert_eq!(line_apart(&line, &pts, err), 0.0);
        // The same curve moved off the line by 0.5 across it is apart by at most that.
        let moved = cubic(vec![
            [0.0, 1.5, 0.0],
            [1.0, 1.5, 0.0],
            [2.0, 2.5, 0.0],
            [3.0, 4.5, 0.0],
        ]);
        let (pts, err) = moved.hull_points(0.0, 1.0).unwrap();
        let l = line_apart(&line, &pts, err);
        assert!(l > 0.0 && l <= 0.5 / 2.0_f64.sqrt(), "{l:e}");
    }

    /// Boxes apart along two axes are at least the diagonal of their gaps apart; boxes that
    /// meet are not proved apart.
    #[test]
    fn boxes_lower_is_the_gap_diagonal() {
        let b = |a: f64, b: f64| Ivl::new(a, b);
        let x = [b(0.0, 1.0), b(0.0, 1.0), b(0.0, 1.0)];
        let y = [b(4.0, 5.0), b(5.0, 6.0), b(0.5, 2.0)];
        let l = boxes_lower(&x, &y);
        assert!(l <= 5.0 && l > 5.0 * (1.0 - 1e-15), "{l}");
        assert_eq!(
            boxes_lower(&x, &[b(1.0, 2.0), b(0.0, 1.0), b(0.0, 1.0)]),
            0.0
        );
    }

    /// Row PF1931: [`Pair::outside_plane`] on a cylinder's cap. A segment in the cap's plane
    /// clear of the cap's rim, its middle proved outside the disc, scores at most minus its
    /// distance from the rim's box; the same segment through the middle of the disc, proved
    /// inside, gets no bound (only a middle proved outside does).
    #[test]
    fn a_piece_outside_a_plane_face_is_bounded_and_one_inside_is_not() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)));
        let (Some(side), Some(cap)) = (side, cap) else {
            panic!("a cylinder has a side and a cap")
        };
        let (Some(ba), Some(bb)) = (bounds(side), bounds(cap)) else {
            panic!("both faces have edges")
        };
        // The rim's box: flat along the cap's normal, a square across it.
        let Some(rim) = bb.first().map(|b| b.bx) else {
            panic!("the cap has a rim")
        };
        let widths = rim.map(|i| i.hi - i.lo);
        let Some(flat) = (0..3).min_by(|&i, &j| widths[i].total_cmp(&widths[j])) else {
            panic!("three axes")
        };
        let (u, w) = ((flat + 1) % 3, (flat + 2) % 3);
        let mid = rim.map(|i| 0.5 * (i.lo + i.hi));
        let r = 0.5 * widths[u];
        let at = |a: f64, b: f64| {
            let mut q = mid;
            q[u] += a;
            q[w] += b;
            q
        };
        let segment = |from: [f64; 3], to: [f64; 3]| {
            let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            Curve::Nurbs(NurbsCurve::new(k, vec![from, to], None).unwrap().into())
        };
        let allowed = 1e-5;
        let pair = Pair {
            body: &body,
            faces: [side, cap],
            bounds: [ba, bb],
            caps: [side, cap].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: Vec::new(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let bound = |c: &Curve| {
            let it = Item::on(c, 0.0, 1.0);
            let q = c.enclose_over(0.0, 1.0);
            let bx = [q.x, q.y, q.z];
            let m = c.point(0.5);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let Ok(got) = pair.outside_plane(&it, (0.0, 1.0), m, &bx, &mut budget, &stop) else {
                panic!("the bound is asked")
            };
            got
        };
        // Half a radius past the rim's box, across a fifth of it.
        let out = segment(at(1.5 * r, -0.1 * r), at(1.5 * r, 0.1 * r));
        let Some(v) = bound(&out) else {
            panic!("a piece outside the cap is bounded")
        };
        assert!(v < -0.49 * r && v >= -0.5 * r, "{v} for radius {r}");
        let inside = segment(at(-0.1 * r, 0.0), at(0.1 * r, 0.0));
        assert_eq!(bound(&inside), None);
    }

    /// Row PF2446: a branch whose certificate claims a third of its claim past the allowance
    /// (shell/26766: 4.3e-3 against 1e-5, the cylinder beside the round's offset along their
    /// tangent edge) is held at its own width once its two ends, both read on it, lie within
    /// it, even where the best lower end was read on a tight item. Here a cylinder's side
    /// against itself: a tight arc on it (claim 0) and a loose one (claim 0.01) `1e-4` off it,
    /// each 1e-7 inside the bottom rim. Before, the loose arc's top piece was held to the
    /// tight arc's width, which its distance overshoots for every cut, and cut until
    /// [`PIECES`] pieces were held.
    #[test]
    fn a_loose_branch_beside_a_tight_one_is_held_at_its_own_width() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let Some(side) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        else {
            panic!("a cylinder has a side")
        };
        let Some(ba) = bounds(side) else {
            panic!("the side has edges")
        };
        let rims: Vec<(scx_curve::Circle, Extent1d)> = ba
            .iter()
            .filter_map(|b| match b.curve {
                Curve::Circle(c) => Some((*c, b.over)),
                _ => None,
            })
            .collect();
        let [(rim, over), (other, _)] = rims[..] else {
            panic!("the side has two rims")
        };
        let f = rim.frame();
        let Some(inward) = (other.frame().origin() - f.origin()).normalized() else {
            panic!("the rims are apart")
        };
        // The rim moved `h` towards the other rim, its radius `dr` larger.
        let arc = |h: f64, dr: f64| {
            let frame = Frame::new(
                f.origin() + inward.as_vec() * h,
                f.z().as_vec(),
                f.x().as_vec(),
            );
            let r = Length::from_mm(rim.radius().mm() + dr);
            let c = frame.and_then(|g| scx_curve::Circle::new(g, r, rim.sense()).ok());
            let Some(c) = c else { panic!("an arc") };
            Curve::Circle(c)
        };
        let quarter = 0.25 * (over.max() - over.min());
        let (tight, loose) = (arc(1e-7, 0.0), arc(1e-7, 1e-4));
        let allowed = 1e-5;
        let pair = Pair {
            body: &body,
            faces: [side, side],
            bounds: [ba.clone(), ba],
            caps: [side, side].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.01),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: Vec::new(),
            claim: 0.01,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let a = over.min() + quarter;
        let items = [
            Item::on(&tight, a, a + quarter),
            Item {
                claim: 0.01,
                ..Item::on(&loose, a + quarter, a + 2.0 * quarter)
            },
        ];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = pair.search(&items, allowed, &mut budget, &stop);
        assert!(
            matches!(
                got,
                Ok(Outcome::Open {
                    why: Why::AtAllowance,
                    ..
                })
            ),
            "{got:?}"
        );
        assert!(budget.used() < 1000, "{} units", budget.used());
        // The hold's premise: no cut of the loose arc scores at or under the allowance, to
        // a sixty-fourth of its span; the tight arc's pieces do at once.
        let (lo, hi) = (a + quarter, a + 2.0 * quarter);
        for k in 0..64 {
            let w = (hi - lo) / 64.0;
            let (s0, s1) = (lo + w * f64::from(k), lo + w * f64::from(k + 1));
            let Ok((_, _, pc)) = pair.piece(&items, 1, s0, s1, &mut budget, &stop) else {
                panic!("a piece is scored")
            };
            assert!(pc.upper > allowed, "{} at {s0}..{s1}", pc.upper);
            assert!(
                pair.held(&pc, 0.01),
                "{} {} at {s0}..{s1}",
                pc.lower,
                pc.upper
            );
        }
        let Ok((_, _, pc)) = pair.piece(&items, 0, a, a + quarter, &mut budget, &stop) else {
            panic!("a piece is scored")
        };
        assert!(pc.upper <= allowed, "{}", pc.upper);
    }

    /// Row PF2062: a line in a disc's plane tangent to its rim at a vertex the faces share
    /// lies within the allowance of the disc for about `sqrt(2 R a)` from it, past the
    /// vertex's radius: the touch search reports it, and the tangent hold holds it at the
    /// vertex. A second item that truly touches the disc inside the hold's radius (a short
    /// piece within it, well inside the disc) is still reported: the hold is the tangent
    /// item's own.
    #[test]
    fn a_line_tangent_to_a_rim_at_a_shared_vertex_is_held_there_alone() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let Some(cap) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
        else {
            panic!("a cylinder has a cap")
        };
        let Some(bb) = bounds(cap) else {
            panic!("the cap has edges")
        };
        let Some((Curve::Circle(rim), at)) = bb.first().map(|b| (b.curve, b.over.min())) else {
            panic!("the cap's rim is a circle")
        };
        let (centre, n) = (rim.frame().origin(), rim.frame().z().as_vec());
        let v = rim.point(at);
        let Some(u) = n.cross(v - centre).normalized() else {
            panic!("a tangent")
        };
        let (u, big_r) = (u.as_vec(), rim.radius().mm());
        let allowed = 1e-5;
        let rv = body.resolution().zone().mm() + 2.0 * allowed;
        let pair = Pair {
            body: &body,
            faces: [cap, cap],
            bounds: [bb.clone(), bb],
            caps: [cap, cap].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 2.0 * allowed,
            kept: vec![(v, rv)],
            corners: Vec::new(),
            runs: Vec::new(),
            trims: Vec::new(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let reach = (2.0 * big_r * allowed).sqrt();
        let Ok(tangent) = scx_curve::Line::new(v, u) else {
            panic!("a line")
        };
        let tangent = Curve::Line(tangent);
        let item = Item::on(&tangent, -10.0 * reach, 10.0 * reach);
        // Without the hold, the band past the vertex's radius is a touch.
        let bare = pair.search(&[item], allowed, &mut budget, &stop);
        assert!(matches!(bare, Ok(Outcome::Over { .. })), "{bare:?}");
        let hold = pair.tangent_hold(&item, &mut budget, &stop);
        let Ok(Some((q, r))) = hold else {
            panic!("{hold:?}")
        };
        assert_eq!(q, v);
        assert!(r > reach && r < 10.0 * reach, "{r} vs {reach}");
        let held = pair.touch(&[item], &[], &mut budget, &stop);
        assert!(matches!(held, Ok(Outcome::Clean)), "{held:?}");
        // A short piece a third of the hold's radius inside the disc, across the radius
        // there: it is in the disc by far more than the allowance.
        let inward = (centre - v)
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec);
        let Some(inward) = inward else {
            panic!("inward")
        };
        let Ok(chord) = scx_curve::Line::new(v + inward * (r / 3.0), u) else {
            panic!("a line")
        };
        let chord = Curve::Line(chord);
        let second = Item::on(&chord, -r / 10.0, r / 10.0);
        let both = pair.touch(&[item, second], &[], &mut budget, &stop);
        assert!(matches!(both, Ok(Outcome::Over { .. })), "{both:?}");
    }

    /// Row PF2062 widened (12-08): an ellipse in a disc's plane tangent to its rim at a vertex
    /// the faces share, outside it (a cylinder slid along its axis meets the disc's plane so,
    /// a sphere's face slid aslant): the ellipse about the rim's centre with semi-axes `R`
    /// towards the vertex and `3 R` along the rim's tangent, whose curvature there is
    /// `R / (3R)^2`, below the rim's. It lies within the allowance of the disc for about
    /// `sqrt(2 R' a)`, `R' = 9 R / 8`, past the vertex's radius: the touch search reports it,
    /// and the hold holds it at the vertex. Still reported: an ellipse bending into the disc
    /// (curvature past the rim's, `3 R` towards the vertex and `R` along the tangent shifted
    /// to pass through it), a held ellipse with a second item truly inside the disc within
    /// the hold, and an ellipse so close to the rim (`R (1 + 1e-9)` along the tangent) that
    /// it touches it again at the far side within the reach its curvature would ask: no hold
    /// is granted there, since its distance from the centre does not grow over that reach.
    #[test]
    fn an_ellipse_tangent_to_a_rim_at_a_shared_vertex_is_held_there_alone() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let Some(cap) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
        else {
            panic!("a cylinder has a cap")
        };
        let Some(bb) = bounds(cap) else {
            panic!("the cap has edges")
        };
        let Some((Curve::Circle(rim), at)) = bb.first().map(|b| (b.curve, b.over.min())) else {
            panic!("the cap's rim is a circle")
        };
        let (centre, n) = (rim.frame().origin(), rim.frame().z().as_vec());
        let v = rim.point(at);
        let big_r = rim.radius().mm();
        let allowed = 1e-5;
        let rv = body.resolution().zone().mm() + 2.0 * allowed;
        let pair = Pair {
            body: &body,
            faces: [cap, cap],
            bounds: [bb.clone(), bb],
            caps: [cap, cap].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 2.0 * allowed,
            kept: vec![(v, rv)],
            corners: Vec::new(),
            runs: Vec::new(),
            trims: Vec::new(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let Some(radial) = (v - centre).normalized() else {
            panic!("a radial")
        };
        let radial = radial.as_vec();
        // The ellipse about `o` with semi-axis `sx` along the radial (its angle 0 at
        // `o + sx radial`) and `sy` along the tangent.
        let ellipse = |o: Point3, sx: f64, sy: f64| {
            let frame = Frame::new(o, n, radial).ok_or(()).and_then(|f| {
                scx_curve::Ellipse::new(
                    f,
                    Length::from_mm(sx),
                    Length::from_mm(sy),
                    scx_num::frame::Sense::Forward,
                )
                .map_err(|_| ())
            });
            let Ok(e) = frame else { panic!("an ellipse") };
            Curve::Ellipse(e)
        };
        let reach = (2.0 * big_r * allowed).sqrt();
        let span = |sy: f64| 10.0 * reach / sy;
        let wide = ellipse(centre, big_r, 3.0 * big_r);
        let item = Item::on(&wide, -span(3.0 * big_r), span(3.0 * big_r));
        let bare = pair.search(&[item], allowed, &mut budget, &stop);
        assert!(matches!(bare, Ok(Outcome::Over { .. })), "{bare:?}");
        let hold = pair.tangent_hold(&item, &mut budget, &stop);
        let Ok(Some((q, r))) = hold else {
            panic!("{hold:?}")
        };
        assert_eq!(q, v);
        assert!(r > reach && r < 10.0 * reach, "{r} vs {reach}");
        let held = pair.touch(&[item], &[], &mut budget, &stop);
        assert!(matches!(held, Ok(Outcome::Clean)), "{held:?}");
        // Bending into the disc: curvature `3 R / R^2` past the rim's.
        let tight = ellipse(v - radial * (3.0 * big_r), 3.0 * big_r, big_r);
        let into = Item::on(&tight, -span(big_r), span(big_r));
        let hold = pair.tangent_hold(&into, &mut budget, &stop);
        assert!(matches!(hold, Ok(None)), "{hold:?}");
        let got = pair.touch(&[into], &[], &mut budget, &stop);
        assert!(matches!(got, Ok(Outcome::Over { .. })), "{got:?}");
        // A second item truly inside the disc within the hold.
        let Some(u) = n.cross(radial).normalized() else {
            panic!("a tangent")
        };
        let Ok(chord) = scx_curve::Line::new(v - radial * (r / 3.0), u.as_vec()) else {
            panic!("a line")
        };
        let chord = Curve::Line(chord);
        let second = Item::on(&chord, -r / 10.0, r / 10.0);
        let both = pair.touch(&[item, second], &[], &mut budget, &stop);
        assert!(matches!(both, Ok(Outcome::Over { .. })), "{both:?}");
        // Nearly the rim: it touches again at the far side, inside the reach its relative
        // curvature asks; no hold, and the touch is reported.
        let near = ellipse(centre, big_r, big_r * (1.0 + 1e-9));
        let whole = Item::on(&near, -PI, PI);
        let hold = pair.tangent_hold(&whole, &mut budget, &stop);
        assert!(matches!(hold, Ok(None)), "{hold:?}");
        let got = pair.touch(&[whole], &[], &mut budget, &stop);
        assert!(!matches!(got, Ok(Outcome::Clean)), "{got:?}");
    }

    /// Row PF2077: a line through a corner of a face, leaving it outside its corner at 20
    /// degrees from one rim, lies within the allowance of the face for about `a / sin 20deg`
    /// from the vertex, past the vertex's radius: the touch search reports it, and the wedge
    /// hold, proved on the face's own distance, holds it at the vertex. A second item truly
    /// inside the face within the hold is still reported (the hold is the line's own), and a
    /// line leaving into the corner gets no hold.
    #[test]
    fn a_line_leaving_a_corner_outside_the_face_is_held_there_alone() {
        let doc = Document::default();
        let Some(frame) = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X) else {
            panic!("frame")
        };
        let Ok(made) = scx_testkit::bodies::made::block(&frame, [Length::from_mm(1.0); 3], &doc)
        else {
            panic!("block")
        };
        let body = made.body;
        let Some(face) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
        else {
            panic!("a block has a plane face")
        };
        let Some(bb) = bounds(face) else {
            panic!("the face has edges")
        };
        let Some(q) = bb.first().map(|b| b.curve.point(b.over.min())) else {
            panic!("a corner")
        };
        let allowed = 1e-5;
        let rv = body.resolution().zone().mm() + 2.0 * allowed;
        let pair = Pair {
            body: &body,
            faces: [face, face],
            bounds: [bb.clone(), bb],
            caps: [face, face].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 2.0 * allowed,
            kept: vec![(q, rv)],
            corners: Vec::new(),
            runs: Vec::new(),
            trims: Vec::new(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let Some([t1, t2]) = pair.rims_at(0, q, rv - allowed) else {
            panic!("two rims at the corner")
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let turn = |deg: f64, away: f64| {
            let (s, c) = fmath::sin_cos(deg.to_radians());
            t1 * c + t2 * (away * s)
        };
        let Ok(out) = scx_curve::Line::new(q, turn(20.0, -1.0)) else {
            panic!("a line")
        };
        let out = Curve::Line(out);
        let reach = allowed / fmath::sin(20.0_f64.to_radians());
        let item = Item::on(&out, 0.0, 100.0 * reach);
        // Without the hold, the stretch past the vertex's radius is a touch.
        let bare = pair.search(&[item], allowed, &mut budget, &stop);
        assert!(matches!(bare, Ok(Outcome::Over { .. })), "{bare:?}");
        let hold = pair.wedge_hold(&item, &mut budget, &stop);
        let Ok(Some((at, r))) = hold else {
            panic!("{hold:?}")
        };
        assert_eq!(at, q);
        assert!(r > reach && r < 100.0 * reach, "{r} vs {reach}");
        let held = pair.touch(&[item], &[], &mut budget, &stop);
        assert!(matches!(held, Ok(Outcome::Clean)), "{held:?}");
        // A short piece across the corner's bisector, a third of the hold's radius out: in the
        // face by far more than the allowance.
        let Ok(chord) = scx_curve::Line::new(q + turn(45.0, 1.0) * (r / 3.0), t1 - t2) else {
            panic!("a line")
        };
        let chord = Curve::Line(chord);
        let second = Item::on(&chord, -r / 10.0, r / 10.0);
        let both = pair.touch(&[item, second], &[], &mut budget, &stop);
        assert!(matches!(both, Ok(Outcome::Over { .. })), "{both:?}");
        // A line leaving into the corner: no hold.
        let Ok(inward) = scx_curve::Line::new(q, turn(30.0, 1.0)) else {
            panic!("a line")
        };
        let inward = Curve::Line(inward);
        let into = Item::on(&inward, 0.0, 100.0 * reach);
        let none = pair.wedge_hold(&into, &mut budget, &stop);
        assert!(matches!(none, Ok(None)), "{none:?}");
    }

    /// A boundary scored against a face of a surface the pair shares (module doc, "Coincident
    /// surfaces", row PF2399) is no crossing where it lies off that face's surface by more
    /// than the allowance, whatever its distance from the face's edges: a capped cylinder's
    /// bottom cap, as its NURBS image, against a line across the inside at half height, a
    /// radius and more off the wall, scores clean (against the cap and against the wall), and
    /// the same line moved down onto the cap, inside it, still crosses: the cut takes only
    /// what lies off the surface. From an imported pair (`StealthChanger` 26809 under the STEP
    /// Source mode) whose rim 2.4 mm off a plane was found crossing it 2.4 mm deep, and whose
    /// plane's far edges, 40 mm off the NURBS face, never settled.
    #[test]
    fn a_boundary_off_the_other_face_s_surface_is_no_crossing() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        // The caps' middles.
        let middles: Vec<(FaceId, Point3)> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .filter_map(|f| Some((f.id(), f.bounding_box()?)))
            .map(|(id, b)| (id, b.min().midpoint(b.max())))
            .collect();
        let (Some(&(bottom, low)), Some(&(_, top))) = (middles.first(), middles.get(1)) else {
            panic!("two caps")
        };
        let image = body
            .face(bottom)
            .and_then(|f| f.surface().to_nurbs(&f.uv_box()?).ok());
        let Some(image) = image else {
            panic!("the cap's NURBS image")
        };
        let mut d = body.clone().into_draft();
        if let Some(f) = d.face_mut(bottom) {
            f.surface = Surface::Nurbs(Arc::new(image));
        }
        let Ok((body, _)) = d.finish(&Document::default()) else {
            panic!("the cap as NURBS")
        };
        let (Some(cap), Some(wall)) = (
            body.face(bottom),
            body.faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_))),
        ) else {
            panic!("a cap and a wall")
        };
        let (Some(bc), Some(bw)) = (bounds(cap), bounds(wall)) else {
            panic!("both faces have edges")
        };
        let allowed = 1e-2;
        let pair = Pair {
            body: &body,
            faces: [cap, wall],
            bounds: [bc, bw],
            caps: [cap, wall].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: Vec::new(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let Surface::Cylinder(c) = wall.surface() else {
            panic!("a cylinder")
        };
        // Across the axis, half a radius long.
        let along = c.frame().x().as_vec() * (0.5 * c.radius().mm());
        let across = |at: Point3| {
            let Ok(l) = scx_curve::Line::new(at - along * 0.5, along) else {
                panic!("a line")
            };
            Curve::Line(l)
        };
        let verdict = |curve: &Curve, k: usize| {
            let items = [Item {
                target: Target::Against(k),
                ..Item::on(curve, 0.0, 1.0)
            }];
            let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
            pair.search(&items, allowed, &mut budget, &stop)
        };
        let (middle, on) = (across(low.midpoint(top)), across(low));
        for k in [0, 1] {
            let got = verdict(&middle, k);
            assert!(matches!(got, Ok(Outcome::Clean)), "{k} {got:?}");
        }
        let got = verdict(&on, 0);
        assert!(
            matches!(got, Ok(Outcome::Over { depth, .. }) if depth.lower() > allowed),
            "{got:?}"
        );
    }

    /// A boundary scored against a plane face is scored by its foot's depth in the face too
    /// (module doc, "Coincident surfaces", row PF2399 slice 2). On a unit block's top face:
    /// a line rising straight up from just inside the face's edge (its foot a tenth of the
    /// allowance in) to twice the allowance above it is clean, though its distance from the
    /// edge reaches the allowance while it is still within the allowance of the plane (by
    /// `sd` alone it was left open, [0.0051, 0.0100] at the cut's precision); a line across
    /// the face half the allowance above
    /// it still crosses, as deep as its foot. From `StealthChanger` 26809 under the STEP
    /// Source mode, whose NURBS face's rim rises over a plane face's edge so.
    #[test]
    fn a_boundary_rising_over_a_plane_face_s_edge_is_scored_by_its_foot() {
        let doc = Document::default();
        let Some(frame) = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        ) else {
            panic!("frame")
        };
        let Ok(made) = scx_testkit::bodies::made::block(&frame, [Length::from_mm(1.0); 3], &doc)
        else {
            panic!("block")
        };
        let body = &made.body;
        let Some(bb) = body.bounding_box() else {
            panic!("the block's box")
        };
        // The plane face whose normal is along `axis` (0 x, 2 z) at the box's far side.
        let far_face = |axis: usize| {
            body.faces().find(|f| {
                let Surface::Plane(pl) = f.surface() else {
                    return false;
                };
                let (o, n) = (pl.frame().origin(), pl.frame().z().as_vec());
                let (oc, nc, mid) = match axis {
                    0 => (o.x, n.x, bb.mid().x),
                    _ => (o.z, n.z, bb.mid().z),
                };
                nc.abs() > 0.99 && oc > mid
            })
        };
        let level = |f: Face<'_>| match f.surface() {
            Surface::Plane(pl) => pl.frame().origin(),
            _ => Point3::ORIGIN,
        };
        let (Some(top), Some(side)) = (far_face(2), far_face(0)) else {
            panic!("the top and a side")
        };
        let (Some(bt), Some(bs)) = (bounds(top), bounds(side)) else {
            panic!("both faces have edges")
        };
        let allowed = 1e-2;
        let pair = Pair {
            body,
            faces: [top, side],
            bounds: [bt, bs],
            caps: [top, side].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: Vec::new(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let line = |from: Point3, d: Vec3| {
            let Ok(l) = scx_curve::Line::new(from, d) else {
                panic!("a line")
            };
            Curve::Line(l)
        };
        let verdict = |curve: &Curve| {
            let items = [Item {
                target: Target::Against(0),
                ..Item::on(curve, 0.0, 1.0)
            }];
            let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
            pair.search(&items, allowed, &mut budget, &stop)
        };
        let (hi, mid) = (Point3::new(level(side).x, 0.0, level(top).z), bb.mid());
        let rise = line(
            Point3::new(hi.x - 0.1 * allowed, mid.y, hi.z),
            Vec3::new(0.0, 0.0, 2.0 * allowed),
        );
        let got = verdict(&rise);
        assert!(matches!(got, Ok(Outcome::Clean)), "{got:?}");
        let low = bb.min();
        let across = line(
            Point3::new(low.x + 0.2 * (hi.x - low.x), mid.y, hi.z + 0.5 * allowed),
            Vec3::new(0.6 * (hi.x - low.x), 0.0, 0.0),
        );
        let got = verdict(&across);
        assert!(
            matches!(got, Ok(Outcome::Over { depth, .. }) if depth.lower() > 0.2),
            "{got:?}"
        );
    }

    /// A boundary scored against a curved face is scored by its foot's depth in the face
    /// too, at the point (module doc, "Coincident surfaces", row PF2547). Beside a cylinder
    /// wall's rim: a short line 0.95 of the allowance off the wall, its foot 0.4 of it inside
    /// the rim, lies about 1.03 allowances from the rim edge in space, which proved it
    /// crossing; its foot's depth is under the allowance, so it is no longer found so. A line
    /// half the allowance off the wall three allowances inside the rim still crosses. From
    /// pt-d759922e, whose slab wall's hole edge lies 9.129e-3 off the corner's face 6 at the
    /// face's top edge and was found crossing it [9.137e-3, 2.76e-2] deep at 9.134e-3.
    #[test]
    fn a_boundary_beside_a_curved_face_s_edge_is_scored_by_its_foot() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let (Some(cap), Some(wall)) = (
            body.faces()
                .find(|f| matches!(f.surface(), Surface::Plane(_))),
            body.faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_))),
        ) else {
            panic!("a cap and a wall")
        };
        let (Some(bc), Some(bw)) = (bounds(cap), bounds(wall)) else {
            panic!("both faces have edges")
        };
        let allowed = 1e-2;
        let pair = Pair {
            body: &body,
            faces: [cap, wall],
            bounds: [bc, bw],
            caps: [cap, wall].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: Vec::new(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let Some(uv) = wall.uv_box() else {
            panic!("the wall's uv box")
        };
        let s = wall.surface();
        let u = 0.5 * (uv.min().x + uv.max().x);
        // A line along the rim's tangent through the point `off` off the wall, `inside` below
        // the rim along it, `0.2 allowed` long.
        let beside = |off: f64, inside: f64| {
            let at = Point2::new(u, uv.max().y - inside);
            let Some(n) = s.normal(at, [Approach::Above; 2]) else {
                panic!("the wall's normal")
            };
            let h = 1e-6;
            let t = s.point(Point2::new(u + h, at.y)) - s.point(Point2::new(u - h, at.y));
            let t = t * (0.2 * allowed / t.length());
            let from = s.point(at) + n.as_vec() * off - t * 0.5;
            let Ok(l) = scx_curve::Line::new(from, t) else {
                panic!("a line")
            };
            Curve::Line(l)
        };
        let verdict = |curve: &Curve| {
            let items = [Item {
                target: Target::Against(1),
                ..Item::on(curve, 0.0, 1.0)
            }];
            let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
            pair.search(&items, allowed, &mut budget, &stop)
        };
        let got = verdict(&beside(0.95 * allowed, 0.4 * allowed));
        assert!(
            matches!(got, Ok(Outcome::Clean | Outcome::Open { .. })),
            "{got:?}"
        );
        let got = verdict(&beside(0.5 * allowed, 3.0 * allowed));
        assert!(
            matches!(got, Ok(Outcome::Over { depth, .. }) if depth.lower() > allowed),
            "{got:?}"
        );
    }

    /// A piece set aside as futile does not settle the pair while another item's piece past
    /// the allowance is still being cut (row PF2747, review gh-review-1). On a cylinder's side
    /// face, P is an arc `0.7 a` outside the rim claiming `2.5 a` (futile: its cuts all
    /// straddle the allowance), and Q is a line across the rim, `3 a` deep at its inner end,
    /// exact. Q alone is `Over`; with P set aside the search must still cut Q to `Over`, not
    /// stop `Open` at the allowance because P's upper end tops the bracket.
    #[test]
    fn a_piece_set_aside_does_not_hide_a_deep_crossing() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder")
        };
        let Some(side) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        else {
            panic!("its side")
        };
        let Some(ba) = bounds(side) else {
            panic!("the side's edges")
        };
        let rims: Vec<(scx_curve::Circle, Extent1d)> = ba
            .iter()
            .filter_map(|b| match b.curve {
                Curve::Circle(c) => Some((*c, b.over)),
                _ => None,
            })
            .collect();
        let [(rim, over), (other, _)] = rims[..] else {
            panic!("two rims")
        };
        let f = rim.frame();
        let Some(inward) = (other.frame().origin() - f.origin()).normalized() else {
            panic!("the axis")
        };
        let a = 1e-5;
        let quarter = 0.25 * (over.max() - over.min());
        let (tq, tp) = (over.min() + 1.5 * quarter, over.min() + 2.5 * quarter);
        let tp1 = tp + 3.0 * a / rim.radius().mm();
        let frame = Frame::new(
            f.origin() + inward.as_vec() * (-0.7 * a),
            f.z().as_vec(),
            f.x().as_vec(),
        );
        let Some(arc) =
            frame.and_then(|g| scx_curve::Circle::new(g, rim.radius(), rim.sense()).ok())
        else {
            panic!("the arc outside the rim")
        };
        let p_arc = Curve::Circle(arc);
        let base = Curve::Circle(rim).point(tq);
        let (from, to) = (
            base + inward.as_vec() * (-5.1 * a),
            base + inward.as_vec() * (3.0 * a),
        );
        let Ok(k) = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]) else {
            panic!("knots")
        };
        let Ok(line) = NurbsCurve::new(k, vec![[from.x, from.y, from.z], [to.x, to.y, to.z]], None)
        else {
            panic!("the line across the rim")
        };
        let q = Curve::Nurbs(line.into());
        let claim = 2.5 * a;
        let pair = Pair {
            body: &body,
            faces: [side, side],
            bounds: [ba.clone(), ba],
            caps: [side, side].map(span_of),
            width: NEAR * a * 0.25,
            allowed: a,
            settles: settles(a, claim),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: Vec::new(),
            claim,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let items = [
            Item::on(&q, 0.0, 1.0),
            Item {
                claim,
                ..Item::on(&p_arc, tp, tp1)
            },
        ];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let Ok((_, _, pp)) = pair.piece(&items, 1, tp, tp1, &mut budget, &stop) else {
            panic!("P's piece")
        };
        assert!(
            pair.futile(&items, &pp),
            "P is set aside: upper {}",
            pp.upper
        );
        assert!(pp.upper > a, "P's upper end is past the allowance");
        for n in [1, 2] {
            let mut budget = Budget::unlimited();
            let got = pair.search(&items[..n], a, &mut budget, &stop);
            assert!(
                matches!(got, Ok(Outcome::Over { depth, .. }) if depth.lower() > a),
                "{n} items: {got:?}"
            );
        }
    }
    /// Two rectangles of the plane `z = 0` side by side, sharing the edge `x = 5` (an open
    /// sheet), each rewritten as the NURBS image of its plane over its box, the same uv.
    fn flat_sheet() -> (Brep, [FaceId; 2]) {
        use scx_brep::{EdgeGeom, FaceRecord, RegionId, ShellRecord, VertexId, VertexRecord};
        use scx_curve::{Curve, Line};
        use scx_num::frame::Sense;
        use scx_surface::Plane;
        let doc = Document::default();
        let mut d = scx_brep::Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let v: Vec<VertexId> = [[0.0, 0.0], [5.0, 0.0], [10.0, 0.0], [10.0, 3.0], [5.0, 3.0]]
            .into_iter()
            .chain([[0.0, 3.0]])
            .map(|[x, y]| {
                d.add_vertex(VertexRecord::new(Point3::new(x, y, 0.0)))
                    .unwrap()
            })
            .collect();
        let mut line = |a: usize, b: usize| {
            let (p, q) = (
                d.vertex(v[a]).unwrap().point(),
                d.vertex(v[b]).unwrap().point(),
            );
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(p, q - p).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            d.add_edge(EdgeGeom::new(shape, [v[a], v[b]])).unwrap()
        };
        let (e01, e14, e45, e50) = (line(0, 1), line(1, 4), line(4, 5), line(5, 0));
        let (e12, e23, e34) = (line(1, 2), line(2, 3), line(3, 4));
        let plane = Surface::Plane(Plane::new(
            Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        ));
        let f = Sense::Forward;
        let mut ids = Vec::new();
        for uses in [
            vec![(e01, f), (e14, f), (e45, f), (e50, f)],
            vec![(e12, f), (e23, f), (e34, f), (e14, Sense::Reversed)],
        ] {
            let loops = d.exact_loops(&plane, &[uses], &doc).unwrap();
            let rec = FaceRecord::new(plane.clone(), [shell, shell], loops);
            ids.push(d.add_face(rec).unwrap());
        }
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let mut d = body.clone().into_draft();
        for &id in &ids {
            let face = body.face(id).unwrap();
            let image = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
            d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(image));
        }
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        (body, [ids[0], ids[1]])
    }

    /// Row PF2832: two flat NURBS faces across a smooth joint are read as their planes, which
    /// the closed forms prove one plane, and the pair is clean by the coincident rule with
    /// nothing undecided. A NURBS face that is no plane (a cylinder's side) is not flat.
    #[test]
    fn flat_nurbs_faces_across_a_smooth_joint_are_one_plane() {
        let (body, [a, b]) = flat_sheet();
        let (fa, fb) = (body.face(a).unwrap(), body.face(b).unwrap());
        let zone = body.resolution().zone().mm();
        let (stop, mut budget) = (Stop::new(), Budget::new(1 << 20));
        assert!(matches!(
            flat(fa, zone, &stop, &mut budget),
            Some(Surface::Plane(_))
        ));
        let reach = [Accuracy::new(Length::from_mm(1e-5)).unwrap(); 2];
        let boxes = [fa.uv_box().unwrap(), fb.uv_box().unwrap()];
        let got = flat_coincident(
            [(fa, boxes[0]), (fb, boxes[1])],
            zone,
            reach,
            body.resolution(),
            &mut BTreeMap::new(),
            &stop,
            &mut budget,
        );
        assert!(
            matches!(got, Some((Intersection::Coincident(_), _))),
            "{got:?}"
        );
        let doc = Document::with_resolution(body.resolution());
        let (settings, mut scratch) = (
            scx_brep::op::Settings::new(),
            scx_brep::op::Scratch::default(),
        );
        let mut cx =
            scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let found = crate::faces_cross(&body, &mut cx).unwrap();
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{found:?}"
        );
        // A cylinder's side as its NURBS image: no plane.
        let made = scx_testkit::bodies::made::cylinder(
            &Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(1.0),
            Length::from_mm(2.0),
            &doc,
        )
        .unwrap();
        let side = made
            .body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let image = side.surface().to_nurbs(&side.uv_box().unwrap()).unwrap();
        let mut d = made.body.clone().into_draft();
        d.face_mut(side.id()).unwrap().surface = Surface::Nurbs(Arc::new(image));
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let side = body.face(side.id()).unwrap();
        assert!(flat(side, zone, &stop, &mut budget).is_none());
        // Row PF2992: read as a cylinder, it is its cylinder, and the box charted there
        // holds its points.
        let on = read_as(side, Read::Cylinder, zone, &stop, &mut budget).unwrap();
        let Surface::Cylinder(c) = &on else {
            panic!("{on:?}");
        };
        let uv = side.uv_box().unwrap();
        let held = cylinder_box(side, &on, uv).unwrap();
        for i in 0..=8 {
            for j in 0..=4 {
                let q = Point2::new(
                    uv.x_min() + (uv.x_max() - uv.x_min()) * f64::from(i) / 8.0,
                    uv.y_min() + (uv.y_max() - uv.y_min()) * f64::from(j) / 4.0,
                );
                let p = side.surface().point(q);
                let foot = c.invert(p, Some(&held));
                assert!(matches!(foot, Inversion::Inside(_)), "{q:?} {foot:?}");
            }
        }
        assert_eq!(Read::of(side.surface(), &on), Read::Cylinder);
    }

    /// Row PF3001: a net read as its plane is also proved on its partner's reading itself.
    /// Face `a` of the flat sheet against face `b` of the same sheet lifted `lift` off it:
    /// each net's own plane is proved, and at a reach of twice the zone the closed form answers
    /// that the two planes are one at either lift, but a net lifted past its bound (the zone)
    /// off its partner's plane is not read so; within it, it still is. The same for a net on
    /// a cylinder against a coaxial cylinder of a radius off by part of the zone or more.
    #[test]
    fn a_net_past_its_bound_off_its_partners_surface_is_not_read_as_it() {
        let (body, [a, _]) = flat_sheet();
        let zone = body.resolution().zone().mm();
        let doc = Document::with_resolution(body.resolution());
        let reach = [Accuracy::new(Length::from_mm(2.0 * zone)).unwrap(); 2];
        for (lift, read) in [(0.5, true), (1.5, false)] {
            let mut d = body.clone().into_draft();
            d.transform(
                &scx_num::math::Affine::translation(Vec3::new(0.0, 0.0, lift * zone)),
                &doc,
            )
            .unwrap();
            let lifted = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let (fa, fb) = (body.face(a).unwrap(), lifted.face(a).unwrap());
            let (stop, mut budget) = (Stop::new(), Budget::new(1 << 20));
            let got = flat_coincident(
                [(fa, fa.uv_box().unwrap()), (fb, fb.uv_box().unwrap())],
                zone,
                reach,
                body.resolution(),
                &mut BTreeMap::new(),
                &stop,
                &mut budget,
            );
            assert_eq!(got.is_some(), read, "lift {lift}: {got:?}");
            // Each net on its own reading, and the two readings one plane at this reach.
            let (pa, pb) = (
                flat(fa, zone, &stop, &mut budget).unwrap(),
                flat(fb, zone, &stop, &mut budget).unwrap(),
            );
            assert!(on_partner(fa, &pa, zone, &stop, &mut budget));
            assert_eq!(on_partner(fa, &pb, zone, &stop, &mut budget), read);
        }
        // A cylinder's side as its NURBS image (row PF2992's reading), against the side of a
        // coaxial cylinder whose radius is off by half the zone (on it) and by one and a half
        // (not on it); an exact face is read as itself and needs no proof.
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let side_of = |radius: f64| {
            let made = scx_testkit::bodies::made::cylinder(
                &frame,
                Length::from_mm(radius),
                Length::from_mm(2.0),
                &doc,
            )
            .unwrap();
            let id = made
                .body
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .unwrap()
                .id();
            (made.body, id)
        };
        let (made, id) = side_of(1.0);
        let side = made.face(id).unwrap();
        let image = side.surface().to_nurbs(&side.uv_box().unwrap()).unwrap();
        let mut d = made.clone().into_draft();
        d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(image));
        let net = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let net_side = net.face(id).unwrap();
        let (stop, mut budget) = (Stop::new(), Budget::new(1 << 20));
        assert!(on_partner(
            side,
            net_side.surface(),
            zone,
            &stop,
            &mut budget
        ));
        for (off, on) in [(0.0, true), (0.5, true), (1.5, false), (-1.5, false)] {
            let (other, oid) = side_of(1.0 + off * zone);
            let partner = other.face(oid).unwrap().surface().clone();
            assert_eq!(
                on_partner(net_side, &partner, zone, &stop, &mut budget),
                on,
                "radius off by {off} zones"
            );
        }
    }

    /// Row PF2832 (continuing boundaries): on the flat sheet, face `a`'s bottom edge runs on
    /// past the shared corner `(5, 0, 0)` along face `b`'s bottom edge. Scored against `b`,
    /// a piece of it just past the allowance from the corner ties there: its `sd` on `b` is
    /// at most its distance from the corner, and it lies that far from `b`'s surface, so
    /// neither bound clears it (the piece is held over the allowance, as two `scx-make`
    /// tests were). With `b` read as its plane its nearest point of `b`'s surface is proved
    /// not inside `b` and the piece scores nothing. A piece over `b` itself, and one that
    /// reaches the corner, are not cleared.
    #[test]
    fn a_boundary_running_on_past_a_shared_corner_is_no_crossing() {
        let (body, [a, b]) = flat_sheet();
        let (fa, fb) = (body.face(a).unwrap(), body.face(b).unwrap());
        let allowed = body.resolution().zone().mm();
        let (ba, bb) = (bounds(fa).unwrap(), bounds(fb).unwrap());
        let bottom = ba
            .iter()
            .find(|x| {
                let (p, q) = (x.curve.point(x.over.min()), x.curve.point(x.over.max()));
                p.y.abs() < 1e-12 && q.y.abs() < 1e-12
            })
            .unwrap();
        let read = |flat: [Option<FlatRead>; 2]| Pair {
            body: &body,
            faces: [fa, fb],
            bounds: [ba.clone(), bb.clone()],
            caps: [fa, fb].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 0.0,
            kept: Vec::new(),
            corners: corners(&body, fa, fb),
            runs: Vec::new(),
            trims: Vec::new(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat,
        };
        let items = [Item {
            target: Target::Against(1),
            uv: bottom.uv,
            ..Item::on(bottom.curve, bottom.over.min(), bottom.over.max())
        }];
        // The edge's parameter at a distance `d` from the corner along it.
        let corner = Point3::new(5.0, 0.0, 0.0);
        let at = |d: f64| {
            let (t0, t1) = (bottom.over.min(), bottom.over.max());
            let (p0, p1) = (bottom.curve.point(t0), bottom.curve.point(t1));
            let len = (p1 - p0).length();
            if (p1 - corner).length() < (p0 - corner).length() {
                t1 - (t1 - t0) * d / len
            } else {
                t0 + (t1 - t0) * d / len
            }
        };
        let piece = |pair: &Pair<'_>, d0: f64, d1: f64| {
            let (s0, s1) = (at(d0).min(at(d1)), at(d0).max(at(d1)));
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            pair.piece(&items, 0, s0, s1, &mut budget, &stop)
                .map(|(_, _, pc)| pc.upper)
                .ok()
        };
        let (d0, d1) = (allowed * (1.0 - 1e-7), allowed * (1.0 + 1e-7));
        let asked = read([None, None]);
        let upper = piece(&asked, d0, d1).unwrap();
        assert!(upper > allowed, "{upper}");
        let flat = read([None, Some((Lean::Plane(Vec3::Z), OnceCell::new()))]);
        assert_eq!(piece(&flat, d0, d1), Some(f64::NEG_INFINITY));
        // A piece that reaches the corner is not cleared here (the corner's bound holds it).
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (s0, s1) = (at(d1).min(at(0.0)), at(d1).max(at(0.0)));
        let bx = {
            let q = bottom.curve.enclose_over(s0, s1);
            [q.x, q.y, q.z]
        };
        let p = bottom.curve.point(0.5 * (s0 + s1));
        let got = flat.beyond_flat(1, &items[0], (s0, s1), p, &bx, &mut budget, &stop);
        assert!(matches!(got, Ok(false)), "{got:?}");
        // A segment over face `b`, beside the corner: its nearest points are inside `b`.
        let over = Curve::Line(
            scx_curve::Line::new(Point3::new(5.0 + 2.0 * allowed, 0.5, 0.0), Vec3::Y).unwrap(),
        );
        let inside = [Item {
            target: Target::Against(1),
            ..Item::on(&over, 0.0, 1.0)
        }];
        let q = over.enclose_over(0.0, 1.0);
        let got = flat.beyond_flat(
            1,
            &inside[0],
            (0.0, 1.0),
            over.point(0.5),
            &[q.x, q.y, q.z],
            &mut budget,
            &stop,
        );
        assert!(matches!(got, Ok(false)), "{got:?}");
    }
}
