# Solidcore bugs

This is the only catalogue of the bugs we have found in solidcore ("the pin"), and of the places where scx answers differently on purpose.

- A test, count file or research section may name a bug, and says what its own check needs. The description lives here.
- Slower-than-solidcore finds are in [13-slower-than-solidcore.md](13-slower-than-solidcore.md). Bugs in other software are in [10-bugs-in-other-software.md](10-bugs-in-other-software.md).
- "Current pin" is solidcore at commit `08ddd4cd09`. "Earlier pin" means the fault was seen at an older commit and has not been run again at the current one. Where the current source was read and still has the faulty code, the entry says so.

## How to use it

- Each entry has a slug, which never changes. Refer to one from code or a document as `bug:` followed by the slug.
- To add an entry, give it a new slug under the area it belongs to, and add its line to the index. Fill in every field. An entry needs a truth that does not come from solidcore or scx: a closed form, an independent calculation, or exact arithmetic. Without one it goes under [Suspected](#suspected).
- If the fault is fixed at a later pin, move the entry to [Fixed in solidcore](#fixed-in-solidcore) and drop its references.
- `cargo xtask solidcore-bugs` lists slugs used without an entry, and entries nothing refers to. It is run by hand and is not part of any gate.
- A refusal by solidcore is not a bug unless the input is one it claims to take.

## Index

**Wrong solids**

- [`hole-round-beside-sphere-or-cone-seam-invalid`](#hole-round-beside-sphere-or-cone-seam-invalid): a round on a hole's opening through a ball or a cone pin, with the seam turned near the opening, fails solidcore's own check or is refused, though the same part with the seam elsewhere rounds.
- [`drafted-cylinder-loses-radial-hole`](#drafted-cylinder-loses-radial-hole): drafting a drilled, rounded cylinder silently removes the hole.
- [`drafted-notch-split-low-volume`](#drafted-notch-split-low-volume): a drafted extrusion whose notch splits the section in two is too small.
- [`capsule-shell-bridges-split-dome`](#capsule-shell-bridges-split-dome): shelling a capsule whose dome is two faces fills the dome's wall with a flat bridge.
- [`chord-round-low-volume`](#chord-round-low-volume): a chord-width round between two pipes is a little too small.
- [`round-fit-inside-rolling-ball`](#round-fit-inside-rolling-ball): a round between a cylinder and a sphere is fitted up to 3.7e-5 inside the rolling-ball surface, so the body is a little too small.
- [`equal-radius-round-end-groin`](#equal-radius-round-end-groin): a round run on into a round of its own radius meets it in a sharp groin, not the corner ball.
- [`constant-law-corner-coons-patch`](#constant-law-corner-coons-patch): three rounds by constant radius laws at a block's corner meet in a Coons patch, not the corner ball.
- [`variable-law-corner-stretched-law`](#variable-law-corner-stretched-law): three variable radius laws at a block's corner are held at their vertex values and stretched over the trimmed rounds, so each round misses its asked law.
- [`thin-step-shell-cavity-too-big`](#thin-step-shell-cavity-too-big): a shell over a step thinner than about 2e-5 gets a cavity that is too big.
- [`shell-rib-at-its-width-relate-conflict`](#shell-rib-at-its-width-relate-conflict): a chamfered rib shelled open at a side by exactly its width fails in the Boolean, though thinner and thicker walls build.
- [`shell-of-hollow-body-fills-its-void`](#shell-of-hollow-body-fills-its-void): shelling a body that already has a void fills the void in.
- [`slot-loft-shell-tangent-corner-ends-refused`](#slot-loft-shell-tangent-corner-ends-refused): a slot lofted to a circle and shelled open at its bottom is built by solidcore with the right corners; scx refuses it by name, where it used to build the cavity's corners off the truth.
- [`distance-angle-chamfer-foot-on-tangent-plane`](#distance-angle-chamfer-foot-on-tangent-plane): a distance-and-angle chamfer beside a curved face ends on the face's tangent plane, not on the face.
- [`chamfer-section-straight-fallback`](#chamfer-section-straight-fallback): where no chamfer of the asked sizes fits the faces' curves, the pin builds one measured on the straight section instead.
- [`turned-over-chamfers-at-a-seam-built-together`](#turned-over-chamfers-at-a-seam-built-together): a slot's rim and a post's foot chamfered together come out too big where the post's seam meets them.
- [`chamfer-wedge-at-link-middle`](#chamfer-wedge-at-link-middle): a chamfer along a curved rim changes with where the face's seam splits the rim, and with how the rim's curve is parametrised.
- [`blend-end-wall-by-order-round-the-vertex`](#blend-end-wall-by-order-round-the-vertex): where a blend ends at two walls, the answer depends on the order of the edges round the vertex, so a body and its mirror image differ.
- [`round-end-past-step-gains-volume`](#round-end-past-step-gains-volume): a round ending on a notched step comes out bigger than the body it rounds.
- [`blend-end-through-a-hollow-crosses-itself`](#blend-end-through-a-hollow-crosses-itself): a chamfer that ends across a closed hollow leaves the hollow whole, so the body crosses itself.
- [`blend-split-spoke-caps-by-body-history`](#blend-split-spoke-caps-by-body-history): two rounds ending apart at an opening's corner get other faces, or a refusal, when the same body was read back from its record.
- [`blend-separate-ends-turned-fit-short`](#blend-separate-ends-turned-fit-short): two foot blends ending apart at an opening's corner fit a little short of the rim once the body is turned off the world axes.
- [`part-island-under-removed-lump-placed-outside`](#part-island-under-removed-lump-placed-outside): the part of a body that leaves out a lump puts a lump nested inside it in the outside.
- [`torus-block-boolean-volume`](#torus-block-boolean-volume): a box met with, or less, a large torus whose tube crosses it gives a body of the wrong volume.
- [`near-tangent-boolean-wrong-solid`](#near-tangent-boolean-wrong-solid): booleans of bodies that almost touch give a wrong volume or area.
- [`near-parallel-boxes-union-and-intersection-swapped`](#near-parallel-boxes-union-and-intersection-swapped): two boxes a few microradians apart get a union smaller than either and an intersection bigger than either.
- [`crossed-cylinders-near-miss-seam-check-fails`](#crossed-cylinders-near-miss-seam-check-fails): two equal cylinders whose axes cross 1.2e-5 apart give an intersection and differences that fail solidcore's own check.
- [`boxes-a-hair-apart-difference-empty`](#boxes-a-hair-apart-difference-empty): the difference of two boxes whose faces lie up to 1e-5 apart comes back empty, losing a slab as thick as the resolution.
- [`thin-lens-intersection-empty`](#thin-lens-intersection-empty): the intersection of two balls that barely overlap comes back empty.
- [`near-touch-union-two-lumps`](#near-touch-union-two-lumps): the union of two balls that barely overlap comes back as two separate balls.
- [`sub-resolution-lump-refused-where-the-pin-empties`](#sub-resolution-lump-refused-where-the-pin-empties): the intersection of two cubes that share only a wedge thinner than the resolution comes back empty (scx refuses it on purpose).
- [`step-operator-axis1-without-axis2`](#step-operator-axis1-without-axis2): a STEP transformation operator with `axis1` along +Y and no `axis2` is indeterminate in the standard; scx takes the pin's `axis3` x `axis1` so the item is placed.
- [`shelf-gap-merged-past-tolerance`](#shelf-gap-merged-past-tolerance): a union closes a gap up to 2e-5, twice the coincidence tolerance.
- [`round-just-past-a-split-leaves-gaps`](#round-just-past-a-split-leaves-gaps): a round whose contact is just past a split of its cylinder gives a body that fails solidcore's own check.
- [`grazing-drill-first-invalid`](#grazing-drill-first-invalid): a drill that grazes a rim gives an invalid body when it is the first operand.
- [`turned-step-union-invalid`](#turned-step-union-invalid): a union with a step of 2e-5 in a turned frame gives an invalid body.
- [`wall-chamfer-hair-gap-invalid`](#wall-chamfer-hair-gap-invalid): a chamfer that leaves a 3e-5 gap to the next wall gives an invalid body.
- [`as-wide-rim-chamfer-just-past-edge-invalid`](#as-wide-rim-chamfer-just-past-edge-invalid): a chamfer on a sloped basin's rim, 5e-5 wider than the rim, gives an invalid body.
- [`round-over-a-crease-gets-a-sliver-face`](#round-over-a-crease-gets-a-sliver-face): a round that ends across the crease of two others gets an extra two-edged face, and the body is invalid.
- [`boss-on-chamfered-corner-dropped`](#boss-on-chamfered-corner-dropped): chamfering a corner that a boss stands on removes the boss without a word.
- [`pocket-corner-on-chamfer-line-non-manifold`](#pocket-corner-on-chamfer-line-non-manifold): a chamfer whose face reaches a pocket's corner gives a body that touches itself along an edge.
- [`body-minus-itself-is-invalid-empty`](#body-minus-itself-is-invalid-empty): subtracting a body from itself gives a body solidcore's own check rejects.
- [`point-in-solid-wrong-near-boundary`](#point-in-solid-wrong-near-boundary): points clearly outside a solid, but close to it, are called inside.
- [`loft-sheet-crosses-itself`](#loft-sheet-crosses-itself): a lofted sheet whose sections run against each other is built as a face that crosses itself.
- [`slid-edge-self-crossing-unchecked`](#slid-edge-self-crossing-unchecked): an edge slid along a direction it crosses itself along is built as a sheet that crosses itself.
- [`curved-face-slid-both-ways-unchecked`](#curved-face-slid-both-ways-unchecked): a curved face slid so that it crosses itself both ways is built as an invalid body, or refused where a rim's tangent runs along the slide.
- [`turned-side-wall-left-unswept`](#turned-side-wall-left-unswept): a box's side wall turned one way about an axis off its plane is built with the box's own volume and fails solidcore's own check.
- [`loft-crosses-its-own-end`](#loft-crosses-its-own-end): a loft whose second section is far to the side and close above the first comes out with its walls through its own end face.
- [`loft-shape-depends-on-place`](#loft-shape-depends-on-place): a loft through a circle and squares has another shape when it is moved.
- [`crease-read-at-three-parameters`](#crease-read-at-three-parameters): a lofted sheet with a 20 degree crease is made one face, because the crease is looked for at three points.
- [`loft-connector-no-edge-on-soft-column`](#loft-connector-no-edge-on-soft-column): a loft connector between two points of smooth sections gives no edge if the loft already pairs them.
- [`loft-leave-creases-circles`](#loft-leave-creases-circles): an end angle or strength on a loft through circles creases its walls inside one face.
- [`loft-wall-of-no-area-on-a-shared-side`](#loft-wall-of-no-area-on-a-shared-side): a loft between sections that share a side, or part of one, fails outright or builds a face of no area that its own check fails.
- [`edge-sweep-overlaps-its-own-face`](#edge-sweep-overlaps-its-own-face): an edge turned in place over its own face gives a body with two faces lying on each other.
- [`creased-bar-turned-refused`](#creased-bar-turned-refused): a drafted (creased) bar turned 280 degrees about an axis beside it is refused with an internal status, though the pin's swept volume takes any body bounded by planes turned short of a whole turn.
- [`kept-hole-in-rim-band-loses-void`](#kept-hole-in-rim-band-loses-void): a hole kept in a rim round's band is built with the volume of the round without the hole.
- [`concave-band-boss-lost`](#concave-band-boss-lost): a boss standing in a concave round's band, taller than the round's fill, is lost.
- [`foot-round-over-drilled-strip-refused`](#foot-round-over-drilled-strip-refused): a concave round rolling over a drilled strip onto the next round is refused (TrimLeaks) though the part builds to a closed form.
- [`law-corner-at-seam-zone-lost`](#law-corner-at-seam-zone-lost): a rolling-ball law round whose law corner falls on a closed edge's seam loses the corner ball's zone there (5 faces where the union of balls has 6).
- [`concave-fill-hole-filled`](#concave-fill-hole-filled): a hole under a concave round's fill is filled in.
- [`kept-boss-below-support-plane-lost`](#kept-boss-below-support-plane-lost): a boss in a round's band that reaches below the plane it stands on is lost: the round is built as if it were not there.
- [`law-round-on-closed-rim-invalid`](#law-round-on-closed-rim-invalid): a varying radius law round on a cylinder's closed rim gives a body that fails solidcore's own check and is far too small.
- [`fillet1019-feature-body-volume-low`](#fillet1019-feature-body-volume-low): the feature body of `fillet1019`'s three rounds (and of its top round alone) is 4.1e-7 (1.4e-6) too small, though the base matches.
- [`sheet-sweep-mitre-past-line-end`](#sheet-sweep-mitre-past-line-end): an open sheet sweep whose corner's mitre plane passes the far end of the next line inside the section gives an unsewn sheet, though its walls turn inside out there.
- [`pinched-profile-turned-loses-its-holes`](#pinched-profile-turned-loses-its-holes): a revolve of a profile whose loops touch at a point passes its check but leaves the holes out; its translate sweep along an arc fills them.
- [`lobe-profile-extruded-inside-out`](#lobe-profile-extruded-inside-out): a square drawn as one loop with a disc touching its corner from outside extrudes to a body that passes its check with the disc's volume taken away, negative.
- [`pin-merges-resolvable-lens`](#pin-merges-resolvable-lens): a round whose rail crosses the edge it runs beside merges the two edges from their shared vertex to the crossing, losing the thin face between them, though it is wider than the coincidence.
- [`chamfer-notch-past-narrow-end-face`](#chamfer-notch-past-narrow-end-face): a chamfer wider than the small corner cut it ends on is capped on that cut's plane carried on, which notches the boss beyond the cut.
- [`pocket-under-a-hair-of-top-torn-or-dropped`](#pocket-under-a-hair-of-top-torn-or-dropped): a pocket whose tool's top edge lies a hair under the plate's top is returned as a body that is neither a manifold nor touching solids, or the pocket is dropped whole.
- [`oblique-sweep-runs-into-its-return`](#oblique-sweep-runs-into-its-return): a disc swept leaning along a path that comes back behind its start is built and passes the check, though its start runs into the returning tube.
- [`oblique-skin-rounds-joint-crease`](#oblique-skin-rounds-joint-crease): a disc swept leaning along a free-form path whose curvature jumps at a joint comes out a little too small or too big: the skin rounds off the crease the walls have there.
- [`offset-in-past-profile-no-effect`](#offset-in-past-profile-no-effect): a revolved parabola's wall offset inward, where the offset wall must run on past the profile's ends to meet its neighbours, is answered as having no effect and the body is left as it was.
- [`coons-spline-fold-missed-by-grid`](#coons-spline-fold-missed-by-grid): a control-net edit of a shallow dart-shaped plane face builds a folded face; raising its reflex corner gives a negative volume.
- [`sheet-sweep-drops-leg-along-path`](#sheet-sweep-drops-leg-along-path): an L-shaped chain swept along a straight spline, in a plane a hair off holding the path, comes back as the band of one leg: the other leg, along the path, is dropped with no error.
- [`tilted-touch-cut-fails-check`](#tilted-touch-cut-fails-check): a hole tilted a ten-millionth of a radian into a block's side, where untilted it would touch the side along a line, cuts the block into a body that fails solidcore's own check.

**Wrong intersections, projections and sections**

- [`curve-on-surface-false-overlap`](#curve-on-surface-false-overlap): a line that crosses or just misses a curved surface is reported as lying on it.
- [`spindle-torus-closest-point-local-minimum`](#spindle-torus-closest-point-local-minimum): the closest point on a self-crossing torus can be on the wrong part of it.
- [`near-tangent-line-cone-crossing-error`](#near-tangent-line-cone-crossing-error): a line that crosses a cone twice, very close together, is reported as an error.
- [`oblique-section-drops-to-constant-height`](#oblique-section-drops-to-constant-height): an oblique section of a cylinder can be projected onto it as a flat circle.
- [`plane-cone-touch-off-the-cone`](#plane-cone-touch-off-the-cone): a plane section near a cone's apex reports a touch point that is not on the cone.
- [`coaxial-surfaces-misclassified`](#coaxial-surfaces-misclassified): coaxial surfaces that touch are called crossing, or coincident where they only overlap.
- [`boundary-range-ratio-drops-shared-edge`](#boundary-range-ratio-drops-shared-edge): a side two NURBS patches share exactly is dropped from their intersection, leaving one touch point.
- [`flat-contact-misread`](#flat-contact-misread): a NURBS patch touching a plane to fourth order is answered with nothing, or a line of such contact with two touch points.
- [`odd-order-crossing-line-off-and-doubled`](#odd-order-crossing-line-off-and-doubled): a wall crossing a cylinder along a line where their normals are parallel is placed up to 7e-5 off the line, and in one operand order traced twice.
- [`rim-graze-point-dropped`](#rim-graze-point-dropped): a plane face whose side just touches a sphere's equator gets no intersection, though the faces meet at that one point.
- [`antiparallel-planes-called-coincident`](#antiparallel-planes-called-coincident): two parallel planes facing opposite ways are called the same plane, however far apart.
- [`best-fit-plane-ignores-points-below`](#best-fit-plane-ignores-points-below): a set of points bent below its plane passes as planar.
- [`profile-crossing-missed-when-nearly-parallel`](#profile-crossing-missed-when-nearly-parallel): two profile lines crossing at a very small angle are treated as parallel.
- [`self-crossing-loop-given-a-turn`](#self-crossing-loop-given-a-turn): a loop that crosses itself is read as a simple counter-clockwise one.
- [`flush-contact-without-overlap`](#flush-contact-without-overlap): two faces in one plane count as in contact even where they do not overlap.
- [`ray-along-box-never-leaves`](#ray-along-box-never-leaves): a line running along a box but outside it is said never to leave it.
- [`crossing-of-a-large-box-lost`](#crossing-of-a-large-box-lost): a line through a single point of a large box is said to miss it.

**Hidden lines**

- [`hidden-line-sliver-missed`](#hidden-line-sliver-missed): a short visible or hidden stretch of a curved edge is missed.

**Files in and out**

- [`step-units-guessed`](#step-units-guessed): a STEP file with missing, conflicting or odd units is read at the wrong size without a word.
- [`step-offset-past-curvature`](#step-offset-past-curvature): a STEP offset surface that passes its basis's centre of curvature, and so folds, is read as a surface.
- [`part21-grammar-accepted-or-garbled`](#part21-grammar-accepted-or-garbled): the STEP text reader accepts text the grammar forbids, and garbles some it allows.
- [`iges-surface-altered-on-read`](#iges-surface-altered-on-read): reading an IGES spline surface can change its shape.
- [`iges-empty-header-string-0h`](#iges-empty-header-string-0h): the IGES writer writes an empty author or organization as `0H`, which is not an IGES string.
- [`faceted-import-short-vectors`](#faceted-import-short-vectors): small parts in a faceted import get wrong sweeps, arcs and half spaces.
- [`record-round-trip-drifts`](#record-round-trip-drifts): saving and reading a body again and again keeps changing the record.
- [`inside-out-void-shells-counted-as-material`](#inside-out-void-shells-counted-as-material): a record whose void shells are turned inside out has its voids counted as material.

**Meshes**

- [`display-mesh-folds`](#display-mesh-folds): the display mesh of a rounded tube under a flange folds back on itself 2835 times.
- [`mesh-fold-keeps-overlapping-faces`](#mesh-fold-keeps-overlapping-faces): a mesh folded back in one plane converts to a body with two faces lying on each other.
- [`dimple-near-pole-mesh-fold`](#dimple-near-pole-mesh-fold): a ball dimpled a hair from its cutter's pole meshes with a triangle folded over at the pole, or not at all.
- [`grid-thinned-chord-not-held`](#grid-thinned-chord-not-held): a face whose lattice passes 150 000 points is thinned to that and meshed, with the chord no longer held.
- [`loft-display-mesh-misses-chord-and-angle`](#loft-display-mesh-misses-chord-and-angle): a fuselage loft meshed at chord 0.1 has triangles up to 0.109 off the face, and the display angle of 20 deg is missed by a triangle whose corner normals turn 84 deg.

**Curves and surfaces**

- [`blend-extended-growth-over-interior-knots`](#blend-extended-growth-over-interior-knots): a blend continued past a foot claims a bound that the continued net breaks when the net has a knot inside its section.
- [`spline-tangent-backwards-at-cusp`](#spline-tangent-backwards-at-cusp): a spline's tangent at a cusp points backwards or is zero.
- [`spline-degree-raise-unstable`](#spline-degree-raise-unstable): raising the degree of a spline with clustered knots gives a very different curve.
- [`spline-split-across-a-break`](#spline-split-across-a-break): a knot inserted into, or a split of, a spline with a break runs across the break.
- [`spline-span-off-by-a-piece`](#spline-span-off-by-a-piece): a parameter within 1e-12 of a knot can be given the wrong piece of a spline.
- [`spline-surface-accepts-nonsense`](#spline-surface-accepts-nonsense): a spline surface can be built from NaN weights, NaN knots or infinite points.
- [`curve-built-from-no-direction`](#curve-built-from-no-direction): lines, circles and ellipses are built from sizes and directions that define none.
- [`perspective-derivatives-wrong`](#perspective-derivatives-wrong): derivatives of a curve under a perspective map are wrong.
- [`surface-jet-one-sided-at-seam`](#surface-jet-one-sided-at-seam): a surface's derivatives on its seam are those of the wrong side.
- [`degenerate-row-test-depends-on-position`](#degenerate-row-test-depends-on-position): whether a spline surface has a collapsed edge depends on where it is.
- [`planar-region-accepts-crossing-loops`](#planar-region-accepts-crossing-loops): a planar region can be built from loops that bound no region.
- [`loft-pairing-band-misses-walk-end`](#loft-pairing-band-misses-walk-end): a loft finds no way to pair two outlines that can be paired.
- [`thicken-refuses-far-side-of-creased-cut`](#thicken-refuses-far-side-of-creased-cut): a sheet ending at one side of a creased seam is refused, though its mirror image is thickened.
- [`rim-refused-where-seam-is-at-its-cusp`](#rim-refused-where-seam-is-at-its-cusp): a slot's rim is refused where the post's seam is at its end, though its mirror image is blended.
- [`round-refused-just-past-a-crease`](#round-refused-just-past-a-crease): a round is refused at radii from 0.41745 to 0.4175, and built just below and just above.
- [`spine-skin-derivative-per-spine-parameter`](#spine-skin-derivative-per-spine-parameter): a skin along a spine changes shape when only the spine is reparametrised.
- [`surface-join-ignores-second-knots-across`](#surface-join-ignores-second-knots-across): joining two surfaces whose knots across the joint differ moves the second one off itself.
- [`deform-kept-tangent-turns-end-over`](#deform-kept-tangent-turns-end-over): moving a spline's end while asking for the tangent it already has turns the end over.
- [`deform-rational-end-tangent-weighted`](#deform-rational-end-tangent-weighted): moving a rational spline's end with a tangent asked gives another tangent.
- [`spline-corner-side`](#spline-corner-side): the closest point of a control spline at a corner gets its side from whichever span was searched first.
- [`check-folds-from-closed-net`](#check-folds-from-closed-net): the surface check calls a closed spline surface folded wherever its control net turns back, though the surface does not.
- [`curve-check-end-pair-reads-start-pair`](#curve-check-end-pair-reads-start-pair): the curve check's test for coincident last control points reads the first pair, so it never fails on its own.
- [`straight-seam-zero-speed-radius`](#straight-seam-zero-speed-radius): the curve check fails a straight line on its radius at a stopped tangent end, though a line has no curvature.
- [`line-bezier-box-from-its-ends`](#line-bezier-box-from-its-ends): the box of one straight Bezier span is the box of its ends, though a quartic or higher span can run past them.
- [`fill-point-foot-on-first-grid-patch`](#fill-point-foot-on-first-grid-patch): the general fill measures and holds a point at the foot on the patch nearest on a coarse grid, not at the point's nearest foot, so it reports a miss of 0.12 where its fill passes within 2.1e-6 and refines for nothing.
- [`g2-setback-fill-hooks`](#g2-setback-fill-hooks): a curvature-continuous setback fill's boundary on a face crosses its rounds' rail lines toward the rounded edge and turns back (a hook), 0.22 r at the default setback.
- [`g2-fill-bulges-past-planes`](#g2-fill-bulges-past-planes): a G2 corner patch on a convex box corner, set back 11 to 15 at r 5, reaches up to 1.3e-3 past the box's planes inside its trim.
- [`loft-share-creases-simple-knots`](#loft-share-creases-simple-knots): a loft through smooth spline sections whose knots nearly agree moves them to a shared mean, leaving triple knots where the skin creases between the sections.

**Solver, boxes and queries**

- [`global-solver-reads-wrong-objects`](#global-solver-reads-wrong-objects): the global solver's maximum, ray and parameter answers are wrong for some set-ups.
- [`point-before-voxel-grid-goes-to-last-cell`](#point-before-voxel-grid-goes-to-last-cell): a point just before a voxel grid is put in its last cell, not its first.
- [`distance-to-skew-box-assumes-square`](#distance-to-skew-box-assumes-square): the distance from a point to a skewed box is wrong.
- [`axis-of-two-close-boxes-lost`](#axis-of-two-close-boxes-lost): the axis between two nearby boxes is always +z when they are close.
- [`perspective-box-called-disjoint`](#perspective-box-called-disjoint): a box seen in perspective is said to be off-screen when it is not.
- [`point-outside-box-called-inside`](#point-outside-box-called-inside): a point outside a 2-D box on one axis is accepted if it is on the edge of the other.
- [`box-sentinels-lose-far-coordinates`](#box-sentinels-lose-far-coordinates): boxes and domains beyond a built-in "large number" are wrong.
- [`fin-top-round-refused-between-sizes-it-builds`](#fin-top-round-refused-between-sizes-it-builds): a fin top's round on a tube is refused as too large at 0.93, naming 0.8577 as the largest that fits, though 0.9 and 0.95 build to the closed form.
- [`band-cut-foreign-sections`](#band-cut-foreign-sections): the check that a blend would cut the part in pieces refuses a chamfer from ball sections far off its edge, on its faces' extensions.

**Low-level numbers**

- [`unit-of-extreme-vector`](#unit-of-extreme-vector): the unit vector of a very long or non-finite vector is zero or NaN, with no error.
- [`utilities-overflow-silently`](#utilities-overflow-silently): distances, feet and intersections of points, lines and planes overflow silently.
- [`non-finite-input-answered`](#non-finite-input-answered): NaN and infinite inputs get an ordinary-looking answer.
- [`nan-depends-on-argument-order`](#nan-depends-on-argument-order): whether a NaN survives a maximum, a minimum or a box depends on the order of the arguments.
- [`interval-overflow-passes-exclusion`](#interval-overflow-passes-exclusion): an interval that overflows becomes NaN, so a test meant to rule something out passes wrongly.
- [`small-arcs-lose-accuracy`](#small-arcs-lose-accuracy): arcs, fillet centres and unit directions in 2-D are refused or wrong for small or thin input.
- [`conic-evaluation-through-degrees`](#conic-evaluation-through-degrees): points on circles and ellipses lose digits as the angle grows.
- [`bernstein-roots-inexact-and-repeated`](#bernstein-roots-inexact-and-repeated): roots of a Bernstein polynomial lose digits, repeat or come out of order.
- [`polynomial-roots-miscounted`](#polynomial-roots-miscounted): quadratic, cubic and quartic equations get the wrong number of roots near double roots.
- [`sin-cos-reduction-by-point-tau`](#sin-cos-reduction-by-point-tau): the certified sine and cosine reduce by the double nearest a quarter turn as if it were exact, so an enclosure can miss the truth.

**Differences by choice**

- [`no-round-join`](#no-round-join): offset walls come back sharp.
- [`mitred-round-turn`](#mitred-round-turn): a round turning a sharp corner is mitred by default.
- [`closing-round-to-tolerance`](#closing-round-to-tolerance): a round that closes to a point at its end is good to the tolerance, not to rounding.
- [`coil-overlapping-itself`](#coil-overlapping-itself): a coil whose turns overlap.
- [`bevelled-chamfer-corner`](#bevelled-chamfer-corner): a chamfer's corner is bevelled, not mitred.
- [`blend-end-on-squarer-wall`](#blend-end-on-squarer-wall): a round under an overhanging block ends on one plane at each end, but not on the same one.
- [`curved-end-cap-own-face`](#curved-end-cap-own-face): a blend's end cap on a curved end face is a face of its own on the same surface.
- [`variable-round-law`](#variable-round-law): a variable-radius round differs from the benchmark's closed form by 1.7e-5 to 9.3e-5.
- [`zero-offset-refused`](#zero-offset-refused): an offset of zero is an error in solidcore and does nothing in scx.
- [`resolution-sized-features`](#resolution-sized-features): what happens below the resolution `c`.
- [`touch-measured-by-gap-or-radius`](#touch-measured-by-gap-or-radius): when two spheres touch.
- [`section-answered-in-another-form`](#section-answered-in-another-form): sections and coaxial pairs given as general curves.
- [`spline-limits-narrower`](#spline-limits-narrower): what a spline may be.
- [`rounding-of-spline-derivatives`](#rounding-of-spline-derivatives): the last digits of spline derivatives and enclosures.
- [`reversed-surface-domain`](#reversed-surface-domain): the domain of a reversed spline surface.
- [`ellipse-parameter-at-seam`](#ellipse-parameter-at-seam): the parameter of a point on an ellipse's seam.
- [`empty-polygon-area`](#empty-polygon-area): the area of a polygon with no points.
- [`part21-hex-case`](#part21-hex-case): the case of binary values in a STEP file.
- [`unbounded-cylinder-height-precision`](#unbounded-cylinder-height-precision): heights on an unbounded cylinder or cone.
- [`polygon-cell-pitch`](#polygon-cell-pitch): the pitch of a grid of odd-sided polygon cells.
- [`edge-tolerance-depends-on-routine`](#edge-tolerance-depends-on-routine): an edge's tolerance depends on which routine made its trim.
- [`cliff-overflow-round-into-wall-refused`](#cliff-overflow-round-into-wall-refused): a convex round over a cliff whose rail runs on into a wall is refused, though its own rule builds it.
- [`step-round-past-its-face-at-a-reflex-corner-refused`](#step-round-past-its-face-at-a-reflex-corner-refused): a round wider than the face it rolls on, meeting a smaller round at a reflex corner, is refused, though the body has a closed form.
- [`fin-top-round-refused-at-seam-section`](#fin-top-round-refused-at-seam-section): a fin top's round of 0.93 on a tube whose seam lies in the fin's side is refused, though it has a closed form.
- [`pin-extension-from-stored-extent`](#pin-extension-from-stored-extent): the feature executive refuses an extension distance of 0 or 0.001, though the distance only sizes its working extension.
- [`pin-every-face-empty-base`](#pin-every-face-empty-base): taking every face of a body off gives an empty body in solidcore and a refusal in scx.
- [`tangent-strip-removal-refused`](#tangent-strip-removal-refused): removing a flat strip beside a large round is refused, though the round runs on to close it.
- [`groove-own-patch-past-seam-refused`](#groove-own-patch-past-seam-refused): a groove about a drum's rim taken off, its wall rim closed by its own patch and the top run on, is refused once the band passes the torus's outer equator before it meets the top.
- [`hemisphere-thickened-by-its-radius`](#hemisphere-thickened-by-its-radius): a half sphere sheet thickened toward its centre by exactly its radius is refused in solidcore and is the half ball in scx.
- [`chamfer-corner-together-fill`](#chamfer-corner-together-fill): a peg's front edge and concave arc chamfered in one call: solidcore fills the corner with one patch, scx chamfers the front edge first.
- [`check-passes-non-manifold-vertex`](#check-passes-non-manifold-vertex): solidcore's full check passes a body whose faces round a vertex fall into two pieces; scx's check names the vertex.
- [`delete-reach-from-old-face`](#delete-reach-from-old-face): a deleted feature's neighbour given a reach: solidcore extends the neighbour's surface by it past its sides, scx measures the growth in space from the face as it stood.
- [`strip-refused-above-resolution`](#strip-refused-above-resolution): a blend leaving a strip of the body 2e-5 to 7e-5 high, over the resolution, is refused in solidcore and built in scx.
- [`one-torus-cut-twice-kept-as-two-faces`](#one-torus-cut-twice-kept-as-two-faces): two sweep cuts whose walls are pieces of one torus, meeting along a line with no crease, leave two faces in solidcore and one in scx.
- [`loft-comb-to-circle-crosses-itself`](#loft-comb-to-circle-crosses-itself): a ruled loft from a comb outline to a circle is built, and passes the check, though its walls pass through each other.
- [`loft-land-on-conic-misses-foot`](#loft-land-on-conic-misses-foot): the loft's pairing lands a point on a high-weight conic a quarter of a unit off the conic, though the point lies on it.
- [`sub-resolution-wall-pinched-to-four-fins`](#sub-resolution-wall-pinched-to-four-fins): a cut leaving a wall thinner than the resolution between two voids along a line: solidcore closes the wall into an edge of four fins, a body touching itself; scx refuses it.
- [`wall-round-just-past-face-end-carried`](#wall-round-just-past-face-end-carried): a round whose ball would touch a face just past its end: the pin carries the face on (within its 0.5 degree angle tolerance) and cuts the round off at the end, scx rolls the ball on the end.
- [`pin-round-refuses-past-trace-domain`](#pin-round-refuses-past-trace-domain): a round wider than both its faces is refused in solidcore once the ball's contact leaves the trace's capped domain; scx builds the body it builds below that size.
- [`thread-end-beside-crease-faces-cross`](#thread-end-beside-crease-faces-cross): a shaft cut by right- and left-hand thread grooves, its end a hair (1.3e-6 to 1.4e-6) above the flanks' crease: solidcore reads the end's section along the crease and builds a body whose faces cross; scx refuses it as thinner than the resolution.

- [`mitre-rails-cross-behind-refused`](#mitre-rails-cross-behind-refused): two rounds of unequal radii mitred at an obtuse corner, whose rails cross behind the vertex along one of them, are refused, though the turn is valid.
- [`split-ruling-chamfer-one-cone-face`](#split-ruling-chamfer-one-cone-face): an equal chamfer on a cone's ruling split in two leaves two cone faces in solidcore and one in scx, at the same volume.
- [`g2-turn-refused`](#g2-turn-refused): two curvature-continuous rounds turning at a sharp edge are refused in solidcore, though their mitre is valid; scx builds the mitre.
- [`u-rim-roll-on-across-a-seam`](#u-rim-roll-on-across-a-seam): a round along the whole rim of a U slot cut through a block rounded all over, whose ball rolls from the slot's inner corner rounds onto the block's rounds, is refused (fillet corner error) though it is valid; scx builds it.
- [`near-coincident-conics-meet-not-overlap`](#near-coincident-conics-meet-not-overlap): two conics closer than the resolution give their crossings as meets in scx and one overlap in solidcore.
- [`inside-round-fill-not-counted-breaks-through`](#inside-round-fill-not-counted-breaks-through): an outer round over a thin wall, with the inside corner rounded in the same blend, is refused for breaking through where the inside round meets another round, ends on an oblique face or runs skew to it, though the inside round fills what the outer one opens.
- [`crossing-bands-refused-ridge-valid`](#crossing-bands-refused-ridge-valid): rounds or chamfers whose bands cross on a wall thinner than both (R1 both sides of a 1.26 wall, 0.8 chamfers crossing by 0.024 at a ring's corners) are refused, though the blends meeting at a ridge are a valid body.
- [`region-overlap-past-resolution-read-as-touch`](#region-overlap-past-resolution-read-as-touch): a planar cut whose edge reaches 1.4 resolutions into a panel past its edge leaves a notch that deep in scx; solidcore reads the two edges as touching and leaves the panel whole.

- [`seam-split-blend-face`](#seam-split-blend-face): a blend running on across a closed support's seam is split into two faces there, though its surface runs on smoothly.

**Suspected**

- [`oblique-g2-corner-weight`](#oblique-g2-corner-weight): a curvature-continuous corner where the edges meet at different angles may be slightly off.
- [`tray-fillet-volume-low`](#tray-fillet-volume-low): a filleted tray may lose 1.4e-4 of its volume.
- [`rotating-sweep-silhouette`](#rotating-sweep-silhouette): the outline of a body sweeping along a turning path may be wrong.
- [`seam-angle-peak-missed`](#seam-angle-peak-missed): the largest angle across a seam may be too small.
- [`spline-foot-lost-on-stacked-runs`](#spline-foot-lost-on-stacked-runs): a closest point on a spline surface with stacked parallel runs may be lost.
- [`spline-fit-short-chord`](#spline-fit-short-chord): a spline fitted to points very close together may get all its inner parameters at zero.
- [`extend-sliver-names-parameter`](#extend-sliver-names-parameter): a mirror extension refused for a sliver span names an extension parameter as the distance that works.
- [`tee-union-volume-high`](#tee-union-volume-high): the union of two crossing cylinders of radius 2 and 1.5 is 3.3e-5 too big in volume.
- [`bands-meet-between-stations`](#bands-meet-between-stations): the size named for rounds whose bands meet may be too large to build.
- [`signed-pivot-mirror-pairs`](#signed-pivot-mirror-pairs): the least angle to turn one curve about a pivot until it touches another may be taken at a pair that does not touch.
- [`signed-angle-candidates-only`](#signed-angle-candidates-only): the least bearing from one curve to another is taken over the tangencies and break ends only, so it is too large where the curves cross in view.
- [`slant-run-out-far-past-vertex-fails`](#slant-run-out-far-past-vertex-fails): a round whose rail ends on its side edge's line far past the vertex fails, though nearer ends build.
- [`cone-wall-round-curves-fail-check`](#cone-wall-round-curves-fail-check): a round along a cone's ruling whose rail leaves the cone is built at the right volume but fails the pin's own check.
- [`meridian-crossing-turned-into-a-folded-surface`](#meridian-crossing-turned-into-a-folded-surface): an edge turned about an axis whose distance and height together come back to an earlier pair is swept into a surface that passes through itself.
- [`g2-block-shell-inside-its-curvature-refused`](#g2-block-shell-inside-its-curvature-refused): a convex block rounded G2 and r1 along its top, shelled inward by less than its least radius of curvature, is refused `Collapses`.
- [`drafted-spline-wall-ruled-past-its-fold`](#drafted-spline-wall-ruled-past-its-fold): a cubic drafted inward past its least radius of curvature gets a ruled wall to its trimmed top, not the drafted wall cut at its ridge.

## Wrong solids

### `tilted-touch-cut-fails-check`

**A hole tilted a ten-millionth of a radian into a block's side, where untilted it would touch the side along a line, cuts the block into a body that fails solidcore's own check.**

- Input: a block 31 x 29 x 10 less a cylinder of radius 25, 12 long from (18.5, 4, -1), its axis (0, sin t, cos t), t = 1e-7 and 1e-6 (the hole tangent to the back side y = 29 at t = 0, tilted into it; linemeet-review-1 p10, row `PF3189`).
- Truth: the hole passes the side by t (z + 1) at height z, 1e-7 to 1.1e-6 over the block, so the exact cut is two posts apart; every point of the block's side moves less than the resolution (1e-5) from the untilted touch, which leaves the two posts meeting along the line x = 18.5, y = 29. Either answer bounds no vertex further than the tilt from the exact one; a body whose own check fails is neither.
- solidcore (ba1011fe0d, probe through solidcore_ops, `boolean` then `check(All)`): built, 10 faces, check fails `SmBrep::Test #82 Tolerance: Vertex tolerance is too wide to excuse by clearance (offset=0.0297, tolerance=0.02)` (t = 1e-6: offset 0.0283) and `AssertValid skipped: ValidatePointers failed`. Untilted, moved 1e-7 either way, or tilted 1e-5: built and valid. Tilted -1e-7 (away): built, 8 faces, valid. The tilted op costs 7.48 G instructions against 84.7 M untilted.
- scx: tilted by up to a tenth of the zone, refused `ThinnerThanResolution`, as the untilted touch is (Brett's 12-10 sub-resolution ruling (a) and (c); the touch itself stays refused until the four-fin answer, `PF3057`). Before `PF3189` it built the two posts apart through an opened mouth, Full not clean. Test: `crates/scx-boolean/tests/tilted_touch_split.rs`.
- Evidence: research 88, "PF3189 as built".
- Seen: current pin.

### `edge-sweep-overlaps-its-own-face`

**An edge turned in place over its own face gives a body with two faces lying on each other.**

- Input: a box of side 5 at the origin. The four edges of its bottom face are turned 90° about the z axis through the origin by `non_manifold_rotational_sweep`, with the region B-rep given and no merge.
- Truth: the edge along x from the origin sweeps the quarter disc of radius 5 about the origin in the plane z = 0. That disc lies inside the bottom face, the square [0, 5]², over its whole area of 25π/4. A valid body cannot hold two faces that cover the same area.
- solidcore: writes the four swept faces beside the box without cutting them. Each has the area 25π/4, and the pin's test reads them back as faces of a body. Two of them lie over the bottom face.
- scx: `sweep_selected` refuses with `Boolean(Unsupported(NonManifold))`, because the sector's fin cannot be ordered against the bottom face's at the edge (the two leave in one direction and bend alike). The edges that are not in a plane through the axis are `SweepSolidUnsupported::TurnedEdge`.
- Evidence: the pin's `solidcore/tests/precise_area_holds_its_accuracy.rs`, `quarter_annuli_hold_every_requested_accuracy`; `crates/scx-make/tests/sweep_selected.rs`, `an_edge_turned_over_its_own_face_is_refused`; research 88, "local-make port slice 22 as built".
- Seen: current pin.

### `part-island-under-removed-lump-placed-outside`

**The part of a body that leaves out a lump puts a lump nested inside it in the outside.**

- Input: four nested tetrahedra make five shells. Lump A has a cavity. Lump B sits in A's cavity and has a cavity of its own. Lump C sits in B's cavity. The part asked for is A and C, without B.
- Truth: C lies inside A's cavity by construction, because every point of C is inside A's inner shell (the tetrahedra are scaled copies about nested points). So C's outer shell belongs in A's cavity, and the outside holds A's outer shell alone.
- solidcore: `Brep::part(&[A, C])` in `solidcore-record` `brep/part.rs` gives four regions:
  - the infinite region with shells `[0, 1]`, which are A's outer shell and C's outer shell;
  - A with `[0, 2]`;
  - C with `[1]`;
  - A's cavity, a void, with `[2]` alone.
  The record passes its own `validate`. The cause: the pin looks only at the void directly around a kept lump (B's cavity, which is not in the part) and otherwise falls back to the outside.
- scx: `Brep::part` follows the containers up to the nearest kept space, so C sits in A's cavity.
- Evidence: the pin run on that record (a scratch test in a copy of the pin, not kept), research 88 "io port slice 5 as built" and "io port slice 6 as built"; `crates/scx-boolean/tests/lumps.rs`, `a_lump_under_a_removed_one_stays_in_the_cavity_around_it`.
- Seen: current pin.

### `drafted-cylinder-loses-radial-hole`

**Drafting a drilled, rounded cylinder silently removes the hole.**

- Input: a cylinder with a rounded rim and a radial hole of radius 0.5 at z 59, through the round. The side is drafted by 0.5°.
- Truth: volume 73,333.642, from drafting the plain cylinder and drilling it afterwards.
- solidcore: a closed, valid-looking solid of volume 73,340.867 with no hole in it, and no error. Drafted by 3° it gives 64,086.644 where the truth is 64,081.411.
- scx: refuses (`AtSeam`, when the round is made again).
- Evidence: `crates/scx-offset/tests/draft_rounded_rim.rs`, `a_radial_hole_in_the_round_is_never_lost`; research 88, "PF678 as built".
- Seen: current pin.

### `drafted-notch-split-low-volume`

**A drafted extrusion whose notch splits the section in two is too small.**

- Input: the 10 x 4 rectangle with a V notch from the top, (6, 4) to (5, 1) to (4, 4), extruded 1 with the walls drafted 45° inward (`DraftCorner::Curvature`). The notch's tip meets the base at height 1 / (1 + √10), and two parts go on.
- Truth: volume 22.495725, in closed form: the section's area is quadratic in the height below the split and, for each part, above it (`notched_volume` in the test).
- solidcore: a solid of volume 21.651562 with 9 faces, and no error.
- scx: 22.495725, 10 faces (seven walls, the base and an end cap per part).
- Evidence: `crates/scx-difftest/tests/diff/t_taper.rs`, case `v-notch-splits`; research 88, "make-primitives port slice 3 as built".
- Seen: current pin.

### `capsule-shell-bridges-split-dome`

**Shelling a capsule whose dome is two faces fills the dome's wall with a flat bridge.**

- Input: a cylinder of radius 5 and height 10 under a half ball, the dome split into a band and a cap at z = 12. It is shelled 1 inward and opened at both dome faces.
- Truth: 124π (the solid's 250π + 250π/3, less its cavity). It is also the answer when the dome is one face.
- solidcore: 106π, about 15% too little. Its own test `a_capsule_whose_open_dome_is_two_faces_still_shells_with_its_rim_bridged` asserts this number. #25032 fixed only the one-face dome.
- scx: 124π for one face, for two, and for a dome split down to its base or through its top.
- Evidence: `crates/scx-offset/tests/shell_open_smooth.rs`, `a_dome_in_two_faces_opens_as_one_does` and `a_dome_split_down_to_its_base_opens_as_one_does`; research 74 §90.
- Seen: current pin.

### `chord-round-low-volume`

**A chord-width round between two pipes is a little too small.**

- Input: a pipe of radius 20 and length 240 with a branch of radius 8 up from its axis to 75, and a round 3 wide between its rails where they meet (#25171).
- Truth: volume 312773.063434. The round's part, 39.642704, is integrated over the exact round and the strips of cylinder under it, from no body.
- solidcore: 312773.035762, short by 0.0277, or 7.0e-4 of what the round adds. The body passes its own check.
- scx: 312773.063434, within 2e-8 of the truth.
- Evidence: `crates/scx-offset/tests/pin_move_pm1_8c.rs`, `a_pipe_with_a_chord_rounded_branch_shells_inward`; research 88, "PF742 as built".
- Seen: current pin.

### `round-fit-inside-rolling-ball`

**A round between a cylinder and a sphere is fitted up to 3.7e-5 inside the rolling-ball surface, so the body is a little too small.**

- Input: SolidCraft's fuzz `atomic_commands` seed 2, body `b27` (the pin's `tangent_rollover` tests), edge 28 (an R3 convex cylinder round about x = 3, z = 4.5 meeting a radius-10 spherical pocket about (2.5, 50, 0)) rounded r 1.0 alone (`blend_ordered`).
- Truth: volume 5574.282840088. The balls' centres are in closed form (2 from the cylinder's axis and 11 from the sphere's centre; on the plane z = 7.5 where the ball rolls over, on z = 6.5 and 11 from the centre). The truth is solidcore's own body with each round face moved onto the true surface: the integral over the face of its distance off the true surface (Gauss-Legendre per knot span, converged to 2e-10), from no scx code.
- solidcore: 5574.282822720 (the same at 1e-9 and 1e-12), short by 1.74e-5. Its main round is a rational spline whose sections are exact arcs but whose fit along the edge lies inside the true surface by 2.3e-6 on average over 7.5125 mm², and by up to 3.70e-5, more than the body's tolerance 2e-5. Its rolled-over piece is within 3.9e-8.
- scx: 5574.282840083, within 5e-9 of the truth; every point of its round meshed at 0.01 lies on the true surface within the face's recorded accuracy.
- Evidence: `crates/scx-difftest/tests/diff/t_past_end.rs`, `the_r1_round_lies_on_the_rolling_balls_and_holds_the_true_volume`; research 88, "PF1816 as built".
- Seen: pin 303f928276.

### `equal-radius-round-end-groin`

**A round run on into a round of its own radius meets it in a sharp groin, not the corner ball.**

- Input: a block 36 by 16 by 20 with a notch along y through its bottom (x 0 to 16, 6 high, top corners rounded 2.5); the notch's outline rounded 1 on the front and back faces, then its two straight bottom edges rounded 1 (#22150's `bottom_notch_edges_fillet_at_matching_radius_between_outline_fillets`).
- Truth: over each outline round's end arc on the bottom face the ball's centre is fixed on that round's axis (its offset collapses there), so the round is that ball, tangent to the straight round and to the outline round. In each of the four unit corner cubes it leaves an eighth of the ball, `pi/6`. Taken by the second rounds: `28 (1 - pi/4) + pi/3` = 7.056048, a closed form.
- solidcore: 6.483777411997 taken, the closed form of the straight rounds' cylinders run on to the front and back faces and crossing the outline rounds' cylinders, `24 (1 - pi/4) + 4/3`: each corner keeps the two cylinders' common part, `2/3`, with a sharp groin. The body passes its own check; the pin's test asks only that material is taken.
- scx: the same as solidcore, 6.483777411795 (parity, row PF1094 for the ball).
- Evidence: `crates/scx-blend/tests/notch_equal_rounds.rs`; research 88, "blend-feet port slice 26 as built".
- Seen: current pin.

### `constant-law-corner-coons-patch`

**Three rounds by constant radius laws at a block's corner meet in a Coons patch, not the corner ball.**

- Input: the 10 mm block's three edges at one vertex, each rounded by a linear rolling-ball radius law from 1 to 1 (`FilletSession::prepare_variable_radius_edges`, `FilletLaw::linear`).
- Truth: a law that does not vary is one radius, so the three rounds are cylinders of radius 1 and the corner is the ball of radius 1 that rolls into the vertex. Taken off: `27 (1 - pi/4) + 1 - pi/6` = 6.270650813 (each round's section `1 - pi/4` along the 9 mm past the corner's unit cube, and that cube less the ball's eighth), a closed form. The same three edges asked by radius 1 give it in the pin too.
- solidcore: 6.291339894 taken, 10 faces. Its variable-radius solver does not make the analytic corner (`MakeAnalyticCornerSurface` returns false for it) and fills the corner with a Coons patch, 0.33% more taken than the ball.
- scx: the closed form, the radius corner (a constant radius law is read as its radius, `Size::law`, row PF1244).
- Evidence: `crates/scx-blend/tests/law_turn.rs` `three_constant_laws_at_a_corner_are_the_radius_corner`; research 88, "PF fixes 17 slice 1 as built".
- Seen: current pin (pf15's probe, 12-05).

### `variable-law-corner-stretched-law`

**Three variable radius laws at a block's corner are held at their vertex values and stretched over the trimmed rounds, so each round misses its asked law.**

- Input: the 10 mm block's three edges at one vertex, each rounded by a linear rolling-ball radius law from 1 at the vertex to 2 at the far end (`FilletSession::prepare_variable_radius_edges`, `FilletLaw::linear`, all fixes); also 2 to 1.
- Truth: each round's ball at distance `t` along its edge has the asked radius `1 + t/10`. At the corner the three rounds end on the ball tangent to all three faces whose radius is also each law's at its station, `r = 1 + r/10`, so `r = 10/9`, and the corner is that ball's sphere, tangent to each cone along a parallel. Taken off: 14.8312, matched to about 1e-4 by a point quadrature of the asked laws' balls that is independent of the blend (the midpoint rule on 0.02, 0.01 and 0.005 mm cells gives 14.8149, 14.8253 and 14.8291, converging on it). For 2 to 1: `r = 20/11`, 13.5806.
- solidcore: 13.973521539 taken (15.873364064 for 2 to 1), 10 faces. It finds the corner with each law held at its vertex value (`SmTemporaryRadiusChange`, a corner calculated as constant radius), so each round is trimmed 1 mm along its edge at radius 1. It then runs the law from 1 there to 2 at the far end: the rail at `x = 5.5` stands at radius 1.5 where the asked law gives 1.55. The corner is filled with a bicubic Coons patch (`create_corner_blend_on_faces`).
- scx: the asked laws up to the trim and the end ball's sphere (`scx_blend::law_ball`, row PF1244). Where the end balls differ (1 to 2, 1 to 2 and 2 to 3: solidcore takes 21.668875594, its rounds ending 2 mm and 1 mm along their edges on its held radii), scx ends each round where its rail crosses its neighbour's on the asked laws (2.1212 along x and y, 1.2121 down z, closed form `2.1/0.99` and `1.2/0.99`) and fills the corner with solidcore's four-sided Coons patch on those ends (`scx_blend::law_coons`): 23.447173 taken, 10 faces, inside the bounds of a point quadrature of the asked laws with the corner zone left free (21.152 to 26.451). The corner patch itself is not unique, so only the rounds are truth here.
- A constant radius beside variable laws is held the same way (ledger-blend-53, 12-06). `[1, 6]`, `[1, 6]` and a constant 2: the truth is the ball of radius 2 (`1 + t/2 = 2` at 2) and its sphere; solidcore takes 53.103340948 with a Coons patch on its held radii 1, 1, 2, scx 65.848506 (the sphere, matched by the point quadrature). `[1, 5]`, `[1, 5]`, constant 2.5: solidcore 44.634588580, scx 56.282814 (Coons on the asked laws, inside its quadrature bounds). Of 120 random three-law corners solidcore builds 39 and of 60 with one constant leg 27, every one with 3 or 4 sides; under the asked laws most of them end apart on two or three faces (five- or six-sided corners).
- Rails ending apart on two or three faces (ledger-blend-60, 12-06): `[1, 1.5]`, `[1, 2]`, `[1.5, 2.5]` ends each round at the farther of its crossings (1.6080, 1.6162, 1.1616 along x, y and down z), a five-sided corner; solidcore takes 15.921412613 with a four-sided patch on its held radii, scx 17.441456 (the n-sided fill tangent to the three cones and the faces, `scx_blend::law_hole`), inside the asked laws' quadrature bounds 15.657 to 18.632. `[1, 2]`, `[2, 1]`, `[1.5, 1.5]`: solidcore refuses (`ExecutiveStepFailed`, valid input), scx 15.064994, inside 12.296 to 17.359.
- Evidence: `crates/scx-blend/tests/law_turn.rs` `three_variable_laws_ending_on_one_ball_are_its_sphere`, `three_variable_laws_with_end_balls_apart_meet_a_coons_corner`, `law_corners_with_rails_apart_on_two_faces_take_the_n_sided_fill`; research 88, "blend-rounds3 slice 1 as built", "blend-rounds4 slice 1 as built", "ledger-blend-53 slice 2 as built", "ledger-blend-60 port slice 1 as built".
- Seen: pin 303f928276 (blend-rounds3's probe, 12-06).

### `thin-step-shell-cavity-too-big`

**A shell over a step thinner than about 2e-5 gets a cavity that is too big.**

- Input: the closed shell of a stepped boss (the body of #25159), with a step `s` between its two tops.
- Truth: the closed-form volume.
- solidcore: for `s` up to 2e-5 the cavity is too big by 0.5 `s` at wall 0.5 and by 0.18 `s` at wall 0.9. It is exact at walls 1.0 and 1.2, and from 2.1e-5 up.
- scx: right for every `s` over its coincidence distance of 1e-5 (PF744). Up to that it may read the two tops as one, and is then out by at most `s` times the area that moves.
- Evidence: `crates/scx-offset/tests/pin_move_pm1_8c.rs`, `a_stepped_boss_shells_to_its_step_at_every_wall`; research 88, "PF744 as built".
- Seen: current pin.

### `shell-rib-at-its-width-relate-conflict`

**A chamfered rib shelled open at a side by exactly its width fails in the Boolean, though thinner and thicker walls build.**

- Input: a 20 x 20 x 14 base with a rib 1 wide along its x = 0 side up to z = 20, chamfered from (0, 19) to (1, 20) in x, z, 20 long in y (#16395, 5710). Shelled inward by a wall `t`, open at the outer side x = 0 or at the rib's inner side x = 1.
- Truth: the closed form. The cavity is the base's with the rib's below the chamfer's inset while `t < 1`; from `t = 1` the rib holds none. At `t = 1` it is 5710 - 18 x 19 x 12 = 1606 open at x = 0, and 5710 - 18 x 18 x 12 = 1822 open at x = 1, where the rib's walls meet and shut the base's cavity off as an enclosed void.
- solidcore: builds 0.4, 0.5, 0.9 and 2 at the truth. At exactly 1, open at either side, it fails in `boolean::topology_intersector::p1::relate` with `RelateConflict` on an edge where the rib's offset walls meet in one plane. Why was not traced. No pin test shells this rib at 1.
- scx: builds every wall, 1 included, at the truth (relative 1e-9).
- Evidence: `crates/scx-offset/tests/pin_move_pm1_3b.rs`, `a_chamfered_rib_shelled_open_at_a_side_is_its_closed_form`; research 88, "offset-loops port slice 2 as built".
- Seen: current pin.

### `distance-angle-chamfer-foot-on-tangent-plane`

**A distance-and-angle chamfer beside a curved face ends on the face's tangent plane, not on the face.**

- Input: a 45° chamfer where a ball meets a plate, on a hemisphere's rim, or on a capped frustum.
- Truth: closed-form volumes. Ball on plate, by the second distance: 1552.99397. Hemisphere: 248.05368 by the first distance, 213.87539 by the second.
- solidcore: the second foot is off the surface. Relative volume errors run from 2e-3 to 5e-1 over the 13 benchmark cases.
- scx: right, or refuses (`AngleNotHeld`) where the angle cannot be held along the edge.
- Evidence: `crates/scx-blend/tests/chamfer_angle.rs`; research 74 §79; research 80, "BL30 as built".
- Seen: pin 303f928276 and earlier. Fixed in the pin at #25592 (pin ba1011fe0d): a distance on a face that curves in the section is measured along it, and the angle against the tangent at the foot. scx ports that (`crate::chamfer_section`, row `PF2094`); see [`chamfer-section-straight-fallback`](#chamfer-section-straight-fallback) for where the two still part.

### `chamfer-section-straight-fallback`

**Where no chamfer of the asked sizes fits the faces' curves, the pin builds one measured on the straight section instead.**

- Input: a chamfer whose faces' section is exactly a circle or a line (pin #25592's `exact_section`), at sizes for which the chamfer's line misses the curved face, or its feet fold past each other, or a setback is longer than the face's circle is across. The solver's own case: a flat face beside one curving away at curvature 10, a distance with an angle of 0.5 (`crates/scx-blend/src/chamfer_section.rs`, `sizes_with_no_chamfer_on_the_section_are_not_refused_here`).
- Truth: there is no chamfer of those sizes measured on the faces: the line from the first foot at the asked angle never meets the second face's circle.
- solidcore: `chamfer_section::offsets` gives `NoChamfer` and `prepare_chamfers_along` falls back to the straight section's offsets, so the body has a chamfer whose distances are not the ones asked (and, at a distance and angle, whose angle is not either).
- scx: refuses by name: `SizeError::AngleMissesFace` where the line misses the face, `SizeError::NoSectionChamfer` otherwise (coordinator ruling, 12-08, on `PF2094`).
- Evidence: the unit test above; the t_fillets cases that part are listed in its DIFFERS block under `PF2094` once the re-pin to ba1011fe0d lands.
- Seen: pin ba1011fe0d.

### `shell-notch-wall-ends-at-step`

**Shelling a rounded rim cut by a notch, open at the top, leaves the wall beside the notch thinner than asked under the opening.**

- Input: a cylinder of radius 1.5 and height 4, its top rim rounded 0.3, less the notch `|x| <= 0.18, 1.32 <= y <= 1.68, z >= 2.5`, shelled 0.15 inward with the top open and extended joins (#26798, solidcraft #26773).
- Truth: 6.35172185512 (closed form by z slices, the pin's own test's hand value, recomputed in scx's test). The cavity is the intersection of the faces' insets: the notch's back wall inset `y <= 1.17` runs on through the step from the round's inset (radius 1.2, z 3.85) up to the opening.
- solidcore: 6.3501179371. Its merge ends the back wall's inset at z = 3.85, so the sliver `y > 1.17, r < 1.2, 3.85 <= z <= 4` (0.00160392) stays in the cavity, and the wall there is under 0.15 thick. Its own test takes either value.
- scx: right (6.351721855122, to 1e-12), through the feature split (the rounded cup's inset less the notch grown by the wall).
- Evidence: `crates/scx-offset/tests/crossing_lenses.rs`, `a_notch_through_a_round_under_the_open_top_shells_to_its_closed_form`.
- Seen: current pin.

### `shell-of-hollow-body-fills-its-void`

**Shelling a body that already has a void fills the void in.**

- Input: a 20 x 20 x 20 box with a 6 x 6 x 6 cube void at its centre (the box less the cube 7 <= x, y, z <= 13), shelled 1 inward and opened at its top.
- Truth: 2140. The outer wall is 20^3 - 18 x 18 x 19 = 1844, and the void's wall is 8^3 - 6^3 = 296 (the void grows by 1 each way, its old faces still bound it). Shelled 2 inward: 3392 + 784 = 4176; shelled 1 outward: 2164 + 152 = 2316.
- solidcore: 2356, 4392 and 2380. Each is the truth plus the volume of the void the true result keeps (216, 216 and 4^3 = 64), and the result has 17 faces, not 23: the void's six faces are dropped and its wall is a solid block (`solidcore_ops::offset::shell`, PF1051 probe 12-06).
- scx: refuses by name (`ShellWhy::Shells`), never a body.
- Evidence: `crates/scx-offset/tests/offset_shell.rs`, `a_hollow_body_shelled_again_is_refused_by_name`.
- Seen: current pin.

### `turned-over-chamfers-at-a-seam-built-together`

**A slot's rim and a post's foot chamfered together come out too big where the post's seam meets them.**

- Input: the slot and post of #24691 (a bar 20 wide and 10 high with a half round end, its other end running tangentially into a post of radius 10). The rims meet the foot at two cusps, (25, ±10, 10). All four top edges are chamfered in one call. Two bodies are wrong: the post's wall in two faces, with an edge between them down each cusp, and the wall in one face with its seam down the cusp at y = -10.
- Truth: the volume with the seam elsewhere, a closed form but for one numerical integral: 16230.653924441 for equal chamfers of 1. A seam does not change the solid.
- solidcore, equal chamfers of 1 on all four: 16234.139541423 on both of those bodies, 2.1e-4 too big, and its own check passes them. On the wall in two faces by two distances: 16258.663748 for 1/0.5 and 16258.430745 for 0.5/1, where its body with the seam on the far side gives 16256.919616 and 16257.218277. With the wall in one face and the seam on the far side, or down the cusp at y = +10, it gives the truth.
- solidcore, the two rims and the end's arc alone: the truth, 16220.360346449, on the wall in two faces, but refused (`NoRoom`) on the wall in one face with its seam down y = -10. With the seam down y = +10 it builds the same blend. Where a turn is refused, its source builds the convex and the concave chamfer together instead. On the one-face wall the refusal of the first turn is measured. On the two-face wall that the second turn is refused is inferred from the result, not traced.
- scx: the truth on every one of these bodies. Where the seam is the wall's own it is turned away from the cusp. Where a notch leaves it nowhere to go, the blend is refused, and the edges are never built together.
- Evidence: `crates/scx-blend/tests/turned_over_sides.rs`, `a_wall_in_two_faces_is_chamfered_as_one`, `a_seam_down_a_cusp_is_turned_out_of_the_way` and `a_refused_turn_is_refused`; research 88, "PF915 as built".
- Seen: current pin.

### `chamfer-wedge-at-link-middle`

**A chamfer along a curved rim changes with where the face's seam splits the rim, and with how the rim's curve is parametrised.**

- Input: the cylinder of radius 5 and height 12 under the ridge roof (two planes through y = 0, z = 8, slopes 0.6 each side), its side a NURBS face with the seam at angle `s`; the whole rim chamfered 1 in one call. The ridge's two ends are sharp corners, so each plane's rim is its own tangent chain; the seam splits one of them in two.
- Truth: the same solid for every `s` (528.3185307 before the chamfer), so the same chamfer. A chamfer's sizes become fixed offsets at one wedge per chain (research 80, `BL54a`), so its truth is the unsplit rim's: the pin's own body with the seam at a ridge end (`s` = 0 or 180), 501.910445313506.
- solidcore (ba1011fe0d, probe): the wedge is read at each edge's parameter middle and the chain takes the narrowest, so the seam's vertex moves it: 508.578126 at `s` = 30 or 150, 507.374545 at 60 or 120, 506.609530 at 75 or 105, 506.019328 at 85 or 95, 505.697201 at 90, 501.910445 at 0 or 180 (1.3% apart); at 10, 170, -10 and within 2 of the ridge it refuses. The rim is one rational quadratic split at the seam, so the middles are not the angular ones: 14.468 and 104.468 degrees at `s` = 30.
- scx: the same rule, on an exact ellipse whose parameter is the angle, so the middles are 15 and 105 degrees: 508.539069 at 30 (-7.7e-5 from the pin), 507.272174 at 60 (-2.0e-4, and Full check undecided). Read at the pin's middle points instead, scx gives the pin's bodies to 9e-9 (508.578121533, 507.374543075, Full-clean): the gap is the curves' parametrisation, not the wedge code.
- Evidence: research 88, "PF2953 (a) as found".
- Seen: current pin.

### `blend-end-wall-by-order-round-the-vertex`

**Where a blend ends at two walls, the wall it ends on depends on the order of the edges round the vertex, so a body and its mirror image differ.**

- Input: the body of `report-chamfer-slanted-side-front-upright-corner`, a slab whose leaning front (5 back over 20 up) and 4 x 4 top chamfer meet in an edge that ends at the corner (10, -7.9, 29) of an upright, where the upright's walls x = 10 and y = -7.9 meet. The edge is chamfered by 1 or rounded by 1, as the body is, turned by 90° about z, tilted, and mirrored in x or in y.
- Truth: mirroring a body mirrors its blend, so the volume cannot change. With the blend ended on x = 10, the wall nearer square to the edge, it is 32611.2 less the section's area times the edge's length `L = 4 √(2 + 1/16)`, and with `cos θ = (5/√425)/√2`, θ the angle between the two faces' normals, the section is `sin θ / 2` for the chamfer and `tan(θ/2) - θ/2` for the round: 32608.37027334515 and 32610.385777676845.
- solidcore, chamfer: 32608.370273345146 as it is, turned and tilted; refused (status 1001) mirrored in x or in y.
- solidcore, round: 32610.385777676842 as it is, 32610.485429176617 mirrored in y, 1.0e-1 mm³ more. It ends that one on the wall y = -7.9. With neither side edge lying along the other's wall, its rule (`finish_nx1_end`) takes the first of the two in the order round the vertex, and its test for the squarer wall (`squarest_end_face`) is not asked.
- A second body, the side leaning the other way: a slab whose back side leans in by 1 in 4 under its top edge, the same 4 x 4 top chamfer and an upright flush with the top edge, volume 35400.533333333. Its edge at the corner (10, 17.9, 29) is chamfered by `d`. Ended on x = 10, the volume is 35399.825902 at 0.5, 35397.703607 at 1 and 35389.214427 at 2. solidcore gives exactly these for the body mirrored in x or in y. As it is, and turned by 180° about z, it gives 35399.904567 at 0.5, 0.079 mm³ more (it ends on y = 17.9), and refuses 1 and 2 (status 1001).
- A third body, #25137's: `chamfered_notch(4.8)` (crates/scx-blend/tests/pin_fixes_ng11.rs), whose side chamfer's lower edge at x = ∓2.4, z = 23 is rounded alone. At the notch's inner corner the side and back chamfers, the notch side and the back wall meet, and neither side edge lies along the other's end face. Ended on the back wall y = 17.6, the squarer face, the round takes `2.4 A - W` (its section `A` over the edge and one end's give-back `W`): 0.0382528 at 0.5, 0.1513189 at 1 and 0.4815016 at 1.8. It builds valid at 2 (0.5917391) and 2.1 (0.6509000). solidcore gives exactly these on the x = 2.4 side (a run of the pin on both sides). On the x = -2.4 side it ends on the back chamfer, carried on below the edge across the wall, and takes 0.0370909, 0.1420243 and 0.4272955. There its rails cross from r = 2.4 / (√5 - 1) = 1.9416, so R2 and R2.1 are refused `TooLarge` (`CornersTakeWholeEdge`), naming 1.9016408 (pin #25137, `rail_ends_cross_fit`). scx needs neither that refusal nor its fit: on the squarer wall the rails do not cross.
- The second body's edge rounded by 1 instead, the top cut back to a 4-deep drop (row PF1984): ended on x = 10, the squarer wall, the round takes the prism between x = 10 and x = 14, 0.814222323155. solidcore ends it on y = 17.9, run on past x = 10 to x = 8.83 and cut by that plane carried down below the top: it takes 0.714570823 and keeps the round's part on the near side of y = 17.9, so a square edge stays along the chamfer from the corner to (13.416, 17.9, 25.584), 4.8 of the edge's 5.74 (probe at 303f928276). scx takes the prism (`short_end.rs`, `a_back_leaning_in_ends_its_round_on_the_squarer_wall`).
- scx: the truth for both bodies in every position. It ends on the squarer wall. That rule is scx's own, not solidcore's. Two walls equally square both cut the blend.
- Evidence: `crates/scx-blend/tests/cap_on_end_face.rs`, `crates/scx-blend/tests/short_end.rs` (`either_side_of_an_upright_side`), `crates/scx-blend/tests/pin_fixes_ng11.rs` (`a_round_on_a_notch_sides_chamfered_lower_edge_ends_on_the_squarer_wall_either_side`); research 88, "PF922 as built" and "ledger-blend-1 slice 2".
- Seen: current pin.

### `turned-back-end-by-curve-kind`

**Where a convex round's rail runs past its end face's edge into a lobe of its face under a face the end face runs on into smoothly, whether the end is cut on the end face's plane or carried across that face depends on the curve kind of the face's edge at the end, not on the geometry.**

- Input: #3462's slot beside a rounded riser (`crates/scx-blend/tests/end_short_of_face.rs`): a 16 x 5 x 8 box with a 3 x 5 x 2.5 riser whose foot is rounded 2 (concave), and a slot whose wall x = -10.4505 leaves a 0.4505 strip of top before that round. The slot wall's front edge is rounded `r` (convex). Past 0.4505 the front rail crosses the strip's front edge line past its end W = (-10, 48, 8), inside the front face's lobe under the foot round. #23834's rib (`tests/rib_top_round.rs`) is the same end.
- Truth: the strip and the foot round are one smooth surface at W, and a convex round takes material off up to the body's surface: its rail ends on the foot round's edge and its end is cut by the foot round and the strip in turn, taking the foot round's sliver above the round. 1.717029418 at r = 1 (the round's section (1 - pi/4) r^2 along the height 8, 1.716814693, and a sliver of 2.147e-4 by quadrature). A concave round adds material only up to the end face's plane (#15767's arm, `tests/arm_foot_corner.rs`).
- solidcore: tries its #15767 end (`rail_passes_side_edge_end`) first, which cuts on the end face's plane. It applies only where it proves every edge of the face clear of the segment from W to the rail's end, and it proves only lines and B-splines. Here the front face's edge at W is the foot round's arc, a circle, so it is not proved, and the pin carries the cut across the foot round (#23834): the truth. Where that edge is a B-spline (a plane-torus intersection), the same convex end would be proved clear and cut on the plane instead, leaving the sliver (read from the code; no such case is recorded).
- scx: decides by geometry (row `PF1863`, `scx_blend::turned_back::end_face_runs_on`): a convex round that is not a chamfer, whose end face runs on into the face beyond within the kernel's angle tolerance at W, carries the cut across it for every curve kind; otherwise the plane cut (`crate::turned_back`). It matches the pin on #3462 and #23834.
- Evidence: `crates/scx-blend/tests/end_short_of_face.rs`, `crates/scx-blend/tests/rib_top_round.rs`; the pin's `blend_room.rs` #3462 and `blend.rs` #23834 tests and `tangent_rollover.rs` #15767 tests; research 88, "ledger-blend-1 slice 3" and "ledger-blend-7 slice 1".
- Seen: current pin.

### `unseeded-fit-names-less-than-it-builds`

**A lone round of a plate's side top edge past the plate's thickness is built at one size and refused at a larger one, the refusal naming a size below the one it built.**

- Input: pin #10843's plate (`crates/scx-blend/tests/overflow_first.rs`, `rounded_plate(1.1)`): a 60 x 40 plate 1.1 thick with corner arcs of radius 8. The front side's top edge alone (y = -20) is rounded `r`.
- Truth: the round runs on straight past both smooth vertices into the corners' cylinders and is cut at the plate's bottom. It takes the round's section at each y times the plate's length along x there: 14.732229049 at 1.2, 17.304625293 at 1.3 (a quadrature, `front_run_on`).
- solidcore: builds 1.2 (14.732229049). Refuses 1.3 `TooLarge` 1.09 (no `why`), a size below the 1.2 it builds.
- scx: builds both to the quadrature within 1e-8, and on to 2.
- Evidence: `a_plate_s_side_or_arc_alone_at_or_past_its_thickness_builds`; research 88, "ledger-blend-1 slice 6".
- Seen: current pin.

### `blend-end-through-a-hollow-crosses-itself`

**A chamfer that ends across a closed hollow leaves the hollow whole, so the body crosses itself.**

- Input: the body of `blend-end-wall-by-order-round-the-vertex` with a closed hollow, the box from (9.9, -7.8, 28.5) to (10.1, -7.6, 28.7), inside the corner the chamfer cuts. The wall the chamfer ends on, x = 10, runs through the middle of the hollow. The edge is chamfered by 1.5.
- Truth: the chamfer opens the hollow's half beyond x = 10. It takes 6.366884973415 (a prism between two planes) less that half's 0.004 off 32611.192: 32604.829115026585.
- solidcore: 32604.825115026582. The hollow's own faces are unchanged and stand partly outside the solid. The same at 3.
- scx: refuses (`geom_end_plane`).
- Evidence: `crates/scx-blend/tests/cap_on_end_face.rs`; research 88, "PF922 as built".
- Seen: current pin.

### `blend-split-spoke-caps-by-body-history`

**Two rounds ending apart at an opening's corner get other faces, or a refusal, when the same body was read back from its record.**

- Input: the pin's post-foot plate (`post_foot_blends_stop_at_a_through_cut_corner`, `post_foot_blends_at_a_triangular_opening`): a post on a plate, a square or right-triangular opening through the plate at the post's corner, the two foot edges that end at the opening rounded or chamfered together by a size short of 5, so that each floor spoke ends inside the opening's rim edge. Each body once as the pin's Booleans leave it and once written to its record and read back.
- Truth: the two bodies are the same shape (same faces, same volume), so their blends are one shape: the plate and post less the opening, with the section along both 10-long foot edges (for the triangle at 4.2: 13126.4 chamfered, 13025.711527953381 rounded). Each cap is flush with the opening's wall across it, so the cap and the wall are one plane.
- solidcore, read back: the closed-form volume, both caps in their walls, the vertex between the walls gone: square 15/39/25 (faces/edges/vertices) at 2, 3, 4.2 and 4.99; triangle 14/36/23 at the same sizes.
- solidcore, as its Booleans leave it: square 16/41/26 at 2 and 4.2, the first cap a face of its own beside its wall, the same volume; triangle refused (`CornerUnsupported`) at 4.2.
- scx: both caps in their walls (the read-back answer) and the closed-form volume for both orders of the edges; one body, so one answer.
- Evidence: `crates/scx-blend/tests/separate_ends.rs` (`caps_on_split_spokes_are_both_built_into_their_walls`); research 88, "PF1018 as built".
- Seen: current pin.

### `blend-separate-ends-turned-fit-short`

**Two foot blends ending apart at an opening's corner fit a little short of the rim once the body is turned off the world axes.**

- Input: the pin's post-foot plate with its square opening (a 10 x 10 post on a 50 x 50 x 4 plate, a 5 x 5 opening through the plate at the post's corner), turned 30 degrees about z. The two foot edges are rounded or chamfered together.
- Truth: turning changes nothing. The largest size is the rim's length, 5. A chamfer of 5 is 13150 and a round of 2 is 12917.168146928.
- solidcore, square: round 2 at 12917.168146928205, chamfer 5 at 13150, and asked 6, `TooLarge` naming 5.
- solidcore, turned: round 2 at 12917.168146928208. Chamfer 5 is refused, and asked 6, round or chamfer, `TooLarge` names 4.99994 (`RailLeavesFace`). Its exact read of the corner's vertices (`resolved_vertex`, #21240) takes only planes square to a world axis. The turned body goes to the placed-polygon path, which loses 6e-5.
- scx: reads every face in the sweep's own frame with the body's tolerances. Turned, it builds as square: chamfer 5 and round 2 at the closed form, and asked 6, it names 5 to 1e-9.
- Evidence: `crates/scx-blend/tests/separate_ends.rs` (`a_turned_post_foot_blends_as_the_square_one`); research 88, "blend-corners3 port slice 2 as built".
- Seen: current pin.

### `near-tangent-boolean-wrong-solid`

**Booleans of bodies that almost touch give a wrong volume or area.**

- Input: 12 near-tangent families, among them small cubes, a cylinder raised or slid by about 1.5e-5, two boxes a hair apart, and grazing cylinders; also the union of two micron-sized balls.
- Truth: closed-form volumes and areas.
- solidcore: the small-cube family is off by 1e-2 to 1 in volume. The raised and slid cylinders are off by 4e-3 to 2e-2 in area, the grazing cylinders by 1e-5, and the micron balls by 5e-6.
- scx: right on these. The thin lens, the one exception, has [its own entry](#thin-lens-intersection-empty).
- Evidence: research 74 §75.2 and §75.3 (case by case).
- Seen: earlier pin.

### `near-parallel-boxes-union-and-intersection-swapped`

**Two boxes a few microradians apart get a union smaller than either and an intersection bigger than either.**

- Input: two boxes of 4.565119349038742 x 9.907169657794112 x 2.600177689307876. One stands in the world frame. The other's corner is at (3.836136085189068e-5, -2.4741115411508474e-5, 2.6918562464617324e-5), its x axis is (0.9999999999717433, 7.083279657678758e-6, 2.51805193544373e-6), its y axis (-7.083263052395317e-6, 0.9999999999531703, -6.594443218241515e-6), and its z axis their cross product.
- Truth: exact rational arithmetic on the twelve planes. Each box holds 117.599307364931, the intersection 117.598002851733 and the union 117.600611878130.
- solidcore: the union comes back as 117.598002851733 with 12 faces and the intersection as 117.600611878148 with 28, in both orders, and its own check passes both. One difference holds 0.001304513217, which is right, and the other is refused (status 1001).
- scx: refuses all of them (`LooseSection`).
- Evidence: research 88, "PF940 as built".
- Seen: current pin.

### `crossed-cylinders-near-miss-seam-check-fails`

**Two equal cylinders whose axes cross 1.2e-5 apart give an intersection and differences that fail solidcore's own check.**

- Input: two capped cylinders of radius 3.663962852026617 and length four times that, one along x centred at the origin, the other along y centred at (0, 0, 1.243810145078653e-5). This is `near-steinmetz-e1b24bcd75f17656` in the brep-conformance suite.
- Truth: the intersection's volume, 262.332388443124, by integrating its square sections, and its area, 214.793980491802, by integrating each wall's width inside the other cylinder. Both are independent of either kernel.
- solidcore: all seven results have the right volume to 2.5e-10, and the areas are within 4e-6. The union is valid both ways. The intersection both ways, the moved intersection and both differences fail its check: `SmFace::Test` #36, "Face Near missing Seam".
- scx: builds all seven with the right volume to 1.7e-10, and the areas are within 6.1e-6. Its check finds nothing wrong. Two radial-order pieces at the near-tangent places are left undecided because the piece limit runs out.
- Evidence: `crates/scx-boolean/tests/crossed_cylinders.rs`, `equal_cylinders_whose_axes_just_miss`; research 88, "PF943 as built".
- Seen: current pin.

### `boxes-a-hair-apart-difference-empty`

**The difference of two boxes whose faces lie up to 1e-5 apart comes back empty, losing a slab as thick as the resolution.**

- Input: two axis-aligned boxes. In `near-coincident-boxes-c9bc03df1c67d591` (brep-conformance), a is at the origin with size (2.0683647993048684, 6.27166055122219, 5.314753654122437), and b is at (1e-7, 1e-7, 2e-7) with size (2.0683746993048686, 6.27166040122219, 5.314753454222437). In `-dbdf7af7224bb68e`, a has size (1.9031915264055976, 9.951704303429239, 3.3088075536634225), and b is at (-1e-10, 2e-7, -1e-9) with size (1.9031815265055976, 9.951704053429237, 3.3088073546634225).
- Truth: the boxes' overlap, from their intervals. For c9bc, a - b is 7.6e-6 mm³ and b - a is 3.333e-4 mm³, a slab 1e-5 thick on b's far x face. For dbdf, a - b is 3.346e-4 mm³, a slab 1e-5 thick, and b - a is 2.2e-8 mm³.
- solidcore: both differences, in both cases, come back empty with no error, so the slab is lost. Its union and its common each return the first operand, the same body for both operations (c9bc: 68.943419771742 with a first, 68.943745519751 with b first). These are within the resolution times the area (1.1e-3), so they are right to the stated accuracy.
- scx: the union and the common in either order build one box within 7.6e-6 of the truth, with a clean check. The differences are refused, `ThinnerThanResolution`: a solid thinner than the resolution would be lost (research 74 §106 `MR1q`, research 88 `BB1`).
- Also: `-b2a6bedeadac7d2e` (b at (1e-6, 5e-8, -1e-7); a - b is 1.647e-4 mm³, b - a is 2.0e-6 mm³) and `-fc7ea200423beafb` (b at (-1e-8, -1e-8, 0); a - b is 2.274e-4 mm³, b - a is 5.1e-7 mm³). solidcore returns empty differences there too, and the first operand for the union and the common. scx builds the union and the common of each in either order within the resolution over the area of the truth, Full-check clean, and refuses the differences (`ThinnerThanResolution`) as above (research 88, "PF1019 as built", "PF1574 as built", "PF1019 remainder").
- Evidence: `crates/scx-boolean/tests/boxes_a_hair_apart.rs`, `blocks_a_hair_apart_unite_and_meet_within_the_resolution` and `blocks_apart_by_the_resolution_itself`; research 88, "PF941 slice 1 as built" and "PF941 slice 2".
- Seen: current pin.

### `thin-lens-intersection-empty`

**The intersection of two balls that barely overlap comes back empty.**

- Input: two balls of radius 5 overlapping by 1e-6.
- Truth: a lens of volume 7.853981e-12 and area 3.141593e-5 (closed form).
- solidcore: an empty result, reported as success.
- scx: refuses (`ThinnerThanResolution`).
- Evidence: `crates/scx-boolean/tests/thin_lens.rs`; research 74 §75.3 and §77.
- Same class (PF1115, 12-05): the #25023 notch (a torus of radii 1.8 and 0.6 less an r 0.07 notch whose wall crosses the seam meridian at d = 1e-6 and 5e-6, the meridian 8.93e-6 off the wall between its crossings). solidcore builds the sliver beside the seam, no wider than the coincidence. scx refuses (`ThinnerThanResolution`). Evidence: `crates/scx-boolean/tests/seam_hair.rs`.
- Same class (PF2681, 12-06): a radius 3 pin through a radius 3 hole in a 5 deep plate, its axis 1e-7 to 1e-5 off the hole's. The truth is a crescent at most that wide, `5 (pi r^2 - lens)`, 3e-6 to 3e-4 mm³. solidcore returns an empty common part. scx refuses (`ThinnerThanResolution`). `scx_boolean::interference` answers Touch below the zone. Evidence: `crates/scx-boolean/tests/pin_in_hole.rs`.
- Seen: earlier pin; current pin for PF2681.

### `near-touch-union-two-lumps`

**The union of two balls that barely overlap comes back as two separate balls.**

- Input: two balls of radius 5, their centres `10 - o` apart, `o` = 1e-6, 5e-6 and 9e-6, united; and a ball of radius 5 sunk `o` into the top of a 20 x 20 x 10 block (its pole at the touch), united. Either order.
- Truth: one solid (closed form): the balls cross in a circle of radius `sqrt(5 o - o^2/4)`, 2.236e-3 at 1e-6, through which they are joined; the volume is two balls less the lens (`2 pi h^2 (3r - h) / 3`, `h = o / 2`).
- solidcore (ba1011fe0d, probe): two regions of solid, two shells, each a whole ball, volume 1047.1975511965975 (two balls), its own check valid. At `o` = 2e-5 it builds the one solid.
- scx: one solid, welded (W2-1, `scx_boolean::weld`): the touch is replaced by the closed curve where the two surfaces, each moved half the reach out of its material, cross, and the lens and crevice inside it are classified into the other operand. The volume is the exact union's within 1e-9 relative, the body clean under the full check and its contract. The weld's edge records a bound on the distance from its curve to each surface (half the reach plus the closed form's rounding; a bound, not a measure), so the result carries a band that deep round the neck. The crevice it closes is named by a `FeatureRemoved` (closed) warning on the welded faces and recorded as a removal of area at most `pi r_weld^2` with the bound area x resolution (PF2819 plan A). Welded only strictly under the resolution: at `o` equal to it (as in #21104, a cylinder sunk by the resolution on its seam) the touch is kept as before. A gap of `o`, or an exact touch, stays two solids. Line contacts: a cylinder lying along a plane within the resolution (an overlap up to it, an exact touch or a gap strictly under it), where the pin builds two lumps too (a cylinder of radius 5 and height 10 beside a block's face at gaps -1e-5 to 1e-5: three regions, volume 6785.398163397449, the two summed, probe at ba1011fe0d), is closed along the mouth where the surfaces part by the zone (PF2957): one solid, the crevice recorded `Closed`, the volume the exact union's plus at most the bound (`crates/scx-boolean/tests/line_join.rs`). Two cylinders along a line build as before (PF2995). Test: `crates/scx-boolean/tests/thin_lens.rs`, `a_union_overlapping_under_the_resolution_at_a_point_is_welded_into_one_solid`.
- Evidence: research 88, "W2-1 as built".
- Seen: current pin.

### `shelf-gap-merged-past-tolerance`

**A union closes a gap up to 2e-5, twice the coincidence tolerance.**

- Input: a shelf shifted by `d` from a pocket wall, `d` from 1.01e-5 to 2e-5.
- Truth: volume `3968 − 36d`, with the gap left open.
- solidcore: volume 3968 at every probed `d` up to 2e-5, and the right volume at 2.01e-5. At exactly 2e-5 it refuses (status 1001) with the operands swapped, and in both orders when turned in space.
- scx: keeps the gap: 15 faces, 36 edges, 24 vertices.
- Evidence: research 88, "PF48/PF49 as built".
- Seen: current pin.

### `round-just-past-a-split-leaves-gaps`

**A round whose contact lies just past a straight split of its cylinder gives an invalid body.**

- Input: the plate and cylinder of #15934 (a plate 20 x 6 x 11 at y from 4 to 10, a cylinder of radius 5 about the origin), the corner at (3, 4) rounded 2.5, with the cylinder's split 2.5e-5 or 5e-5 from the ball's contact line.
- Truth: volume 2174.948769105242 (closed form), in a valid body, wherever the split is.
- solidcore: that volume, in a body with 5 and 7 failures in its own check: gaps of 2.49e-5 and 4.99e-5 between edges and vertices, where the tolerance is 2e-5. The check also finds 1 failure with the split 1.5e-5 from the contact, and 2 with it 1e-5 short of it. It passes with the split on the contact, 1e-5 past it, and from 1e-4 on.
- scx: the volume, in a valid body, for a split more than the tolerance past. A split nearer than that is refused.
- Evidence: `crates/scx-blend/tests/past_split.rs`, `a_split_at_the_contact_is_refused`; research 88, "PF899a as built".
- Seen: current pin.

### `grazing-drill-first-invalid`

**A drill that grazes a rim gives an invalid body when it is the first operand.**

- Input: a ball of radius 2 cut flat at z = 1.2, and a drill of radius 0.19 whose wall passes the seam vertex of the cut's rim by 0.5e-5 to 1.5e-5. The drill is the first operand of the union, the common part or the cut.
- Truth: the closed-form volume, in a valid body. The ball-first union and common part are the same solids.
- solidcore: the right volume, in a body with 3 failures in its own check, upright and turned. With the ball first the same solid passes.
- scx: exact and valid, but for the refusals at one resolution (PF605).
- Evidence: research 88, "PF605, the design to start from".
- Seen: current pin.

### `turned-step-union-invalid`

**A union with a step of 2e-5 in a turned frame gives an invalid body.**

- Input: a 20 x 20 x 10 block with two 2 x 2 bosses side by side, 2 and 2.00002 tall, all turned about a skew axis before the unions, the block first.
- Truth: volume 4016.00008, 13 faces, 30 edges, 20 vertices.
- solidcore: the right volume with 13 faces, 28 edges and 18 vertices, and 3 failures in its own check. Every shell of it is refused (`Argument`). Upright, or with the operands swapped, it is valid.
- scx: the exact solid in both frames and both orders.
- Evidence: research 88, "PF605, the design to start from".
- Seen: current pin.

### `wall-chamfer-hair-gap-invalid`

**A chamfer that leaves a 3e-5 gap to the next wall gives an invalid body.**

- Input: a wall chamfer ending 3e-5 short of its neighbour.
- Truth: the closed-form solid with the thin strip left.
- solidcore: a body its own check rejects.
- scx: the exact solid.
- Evidence: research 80, "BL59 as built".
- Seen: earlier pin.

### `as-wide-rim-chamfer-just-past-edge-invalid`

**A chamfer on a sloped basin's rim, 5e-5 wider than the rim, gives an invalid body.**

- Input: the case `1080-chamfer-sloped-basin-1-mm-rim-as-wide-as-the-rim` (a slab less a degree-1 loft, rim from (20, 1) to (80, 50) at z = 30), with the chamfer's leg 1 + 5e-5 in place of 1.
- Truth: the exact chamfer runs 5e-5 past the rim's front edge, so the old front edge is cut and a short notch, about 2.4e-5 long, is left at each end (x = 20 and x = 80, y = 0): 12 faces, 30 edges and 20 vertices, volume 144511.66879247606. The volume falls smoothly with the leg, about 4.324e-4 for each 1e-5 (scx's figures at 3e-5, 4e-5, 5e-5 and 1e-4), and solidcore's own volumes at 3e-5 and 4e-5 agree with scx's to 3e-8. At 1e-3 scx and solidcore give the same body to every printed digit.
- solidcore: 16 faces, 37 edges and 23 vertices, volume 144511.66879247103, and its own check fails. At legs 1 + 4.9e-5 and below it keeps the old front edge within its body tolerance of 2e-5 and gives 12, 28, 18, valid; at 1 + 1e-4 it refuses (NoRoom); at 1 + 1e-3 it gives the truth.
- Cause: not traced. At 5e-5 the front edge lies 1.97e-5 from the chamfer's plane, just inside the 2e-5 tolerance, so it is likely the switch between keeping the edge and cutting it.
- scx: the truth.
- Evidence: research 88, "PF838b as built".
- Seen: current pin.

### `round-over-a-crease-gets-a-sliver-face`

**A round that ends across the crease of two others gets an extra two-edged face, and the body is invalid.**

- Input: a box 60 x 40 x 20, its top edge at y = 40 rounded by 5, then its top edge at x = 60 by 3, then the upright edge at (60, 40) by r, with r from 0.4257 to 0.427.
- Truth: 9 faces, 21 edges and 14 vertices. The round ends across the two top rounds, and the crease between them meets it once on its way. What comes off is 0.618223212 at r = 0.426 and 0.621168661 at 0.427, by two independent integrals (one over the plan, one over the height) that agree to 1e-9.
- solidcore: 10 faces, 23 edges and 15 vertices. The tenth face has two edges, both between the point where the crease crosses the round, (59.99998, 39.57797, 17.01053) at r = 0.426, and the point where it passes y = 40 - r, 0.0098 further on. Its own check fails with one fault, `Loop Orientation: Face Loop has bad orientation`. The volume is right to 1e-9. At r = 0.4256 and below (down to 0.41752) the body is 9, 23, 16 and valid, and from 0.4271 up it is 9, 21, 14 and valid.
- Cause: not traced. Its end is cut by the global merge, which intersects the round's sheet with the whole body.
- scx: the truth.
- Evidence: `crates/scx-blend/tests/bend_ends.rs`, `an_upright_round_runs_on_into_the_top_round`; research 88, "PF947 as built".
- Seen: current pin.

### `boss-on-chamfered-corner-dropped`

**Chamfering a corner that a boss stands on removes the boss without a word.**

- Input: a block 20 × 20 × 10 with a boss 1 × 1 × 5 on its top, from (0.5, 0.5) to (1.5, 1.5). The upright edge at (0, 0) is chamfered by 5.
- Truth: the chamfer takes the prism under the line x + y = 5, volume 125, and nothing above the top. The boss, volume 5, then stands on nothing: the answer is two solids of 3880 in all, or a refusal.
- solidcore: the chamfered block alone (7 faces, 15 edges, 10 vertices), with no boss and no error.
- scx: refuses (`RollWhy::Loose`).
- Evidence: `crates/scx-blend/tests/end_section.rs`, `a_boss_only_on_the_corner_is_refused`; research 88, "PF819 as built".
- Seen: current pin.

### `pocket-corner-on-chamfer-line-non-manifold`

**A chamfer whose face reaches a pocket's corner gives a body that touches itself along an edge.**

- Input: a block 20 × 20 × 10 with a pocket 4 × 4 in its top, 5 deep, from (2.5, 2.5). The upright edge at (0, 0) is chamfered by 5.
- Truth: the chamfer's plane x + y = 5 holds the pocket's upright edge at (2.5, 2.5), z from 5 to 10. The material beside that edge has no thickness there, so four faces meet along it and no manifold solid exists.
- solidcore: a body of 12 faces, 28 edges and 18 vertices, with the pocket's edge lying loose in the chamfer's face, and no error. A pocket that crosses the line is refused as too large.
- scx: refuses as `RollWhy::Blocked` at every depth (until PF902 the trim's Boolean could not place the pocket's upright edge when the pocket was half as deep as the edge is long).
- Evidence: `crates/scx-blend/tests/end_section.rs`, `a_chamfer_that_opens_a_pocket_is_refused`; research 88, "PF819 as built".
- Seen: current pin.

### `body-minus-itself-is-invalid-empty`

**Subtracting a body from itself gives a body solidcore's own check rejects.**

- Input: a block minus the same block, and a cylinder minus the same cylinder.
- Truth: the empty set.
- solidcore: an empty body for which its `is_manifold_solid` is false.
- scx: a valid empty result.
- Evidence: `pin_defects::slice`, recipes `block-minus-itself` and `cylinder-minus-itself`; research 72 §14.13.
- Seen: current pin.

### `point-in-solid-wrong-near-boundary`

**Points clearly outside a solid, but close to it, are called inside.**

- Input: 37 of the 68 T12 recipes, each asked about some 1,300 points. `c` is the resolution.
- Truth: the recipe's exact point test. Only points certain to be on one side count.
- solidcore: 4 to 52 points per recipe on the wrong side, all within 1.5·√3·`c` of the boundary. Most lie 2`c` outside a face and are called in.
- scx: right on all of them.
- Evidence: `pin_defects::slice` (its `Classification` findings); research 72 §14.13.
- Seen: current pin.

### `loft-sheet-crosses-itself`

**A lofted sheet whose sections run against each other is built as a face that crosses itself.**

- Input: `loft_sheet` at degree 1 through the line from (0, 0, 0) to (10, 0, 0) and the line from (10, 0, 5) to (0, 0, 5).
- Truth: the sheet is flat and shaped like a bow tie. Its rulings all pass through (5, 0, 2.5), so it is no face, and its signed area is 0.
- solidcore: returns a body of one face with an area of 7e-15. Its own check finds two faults in it.
- scx: refuses it (`LoftRefusal::Folded`).
- Evidence: `scx-make/tests/loft_sheet.rs::bad_sections_are_refused`; research 88, "PF123 slice 1 as built".
- Seen: current pin.

### `slid-edge-self-crossing-unchecked`

**An edge slid along a direction it crosses itself along is built as a sheet that crosses itself.**

- Input: a wire of the cubic Bezier through the control points (0, 0, 0), (3, 3, 0), (-1, 3, 0), (2, 0, 0), slid 3 along +z (`non_manifold_sweep` with the edge selected, with and without merging).
- Truth: the curve's `y = 9 t (1 - t)` and `x = 9 t - 21 t^2 + 14 t^3` take the same values at the two parameters with `t (1 - t) = 1/7`, `t = (1 -+ sqrt(3/7)) / 2`, both at (1, 9/7). Seen along z the curve crosses itself there, so its extrusion crosses itself along the whole ruling x = 1, y = 9/7, z in [0, 3]: no face.
- solidcore (303f928276, probe by ledger-sweep-10): builds one face, and its own check at `CheckLevel::Level2` reports no failure. Cause: `check_curve_sweep` (`trans_sweep_geometry.rs`) asks only whether the curve's tangent lies along the slide anywhere; nothing asks whether the curve meets itself seen along the slide.
- scx: refuses it (`SweepSolidUnsupported::SlidEdge`): a slid edge is built only where it is proved one way across its chord, a convex chain of conics, or simple span by span seen along the slide (`sweep_selected::slid_form`).
- Evidence: `crates/scx-make/tests/sweep_selected.rs::a_wire_that_crosses_itself_seen_along_the_slide_is_named`; research 88, ledger-sweep-9 slice 2 and ledger-sweep-10 slice 1.
- Seen: current pin.

### `curved-face-slid-both-ways-unchecked`

**A curved face slid so that the slide crosses it one way on one part and the other way on another is built as an invalid body, or refused where a rim's tangent runs along the slide.**

- Input: `non_manifold_sweep` of a cylinder's whole wall (radius 2, height 4, axis z, `create_cylinder`) slid by (3, 1, 2); the same wall slid by (3, 0, 0), square to its axis; a sphere of radius 2 slid 3 up.
- Truth: the swept set is the union of what the face's two parts sweep, cut where `n . v` changes sign (its characteristic: here the two rulings square to the slide's part across the axis). With the body, the aslant slide fills `24 pi + 16 sqrt(10) - (2 / sqrt(10)) int_0^sqrt(10) L(s) ds` (about 112.80; `L` the area of the lens of two discs of radius 2 at distance `s`), and the slide square to the axis by `d` fills `h (pi R^2 + 2 R d)` (every height's section is the disc's stadium).
- solidcore (303f928276, probe by ledger-sweep-10): aslant it builds 17 faces from the face, its slid copy and its edges' walls without cutting the face, volume 50.2655 (the cylinder's own), and its own `CheckLevel::Level2` check reports 18 failures. Square to the axis and the sphere slid up it refuses `CurveTangentToSweep` (a rim circle's, or the seam's, tangent lies along the slide), though the swept set is plain.
- scx: a face on a cylinder, cone or sphere not proved one way is cut on its characteristic and each way's pieces sweep their own solid, kept as overlapping cells with the body (`sweep_selected::cut_pieces`): the cylinder and the frustum slid square to their axes build at the closed forms, and so does the cylinder slid aslant (PF2021: 112.80170636, the closed form to 1e-14; its rims' oblique extrusions are met in closed form). Where a piece's wall would be another procedural or NURBS surface (a cone's rims slid aslant), and a face with a pole (the sphere), it refuses `SweepSolidUnsupported::CurvedSlide` before building anything.
- Evidence: `crates/scx-make/tests/sweep_selected.rs::a_curved_face_slid_across_its_axis_is_cut_on_its_silhouette`, `a_cylinder_wall_slid_aslant_is_its_closed_form`; research 88, ledger-sweep-11 slice 1, ledger-sweep-13 slice 1.
- Seen: current pin.

### `turned-side-wall-left-unswept`

**A box's side wall turned one way about an axis off its plane is built with the box's own volume and fails solidcore's own check.**

- Input: `non_manifold_rotational_sweep` of the 10 mm cube's (`create_box` at the origin) side face `y = 10`, turned by -1 and by -2 rad (-57.2958 and -114.5916 degrees) about the line through (0, 5, -3) along x.
- Truth: about the axis the face is the segment `dy = 5`, `dz` from 3 to 13, at radii `sqrt(34)` to `sqrt(194)`. The crossing rate `(p - o) . (n x a) = -(z + 3)` keeps one sign over the face, so every point crosses its plane one way, and a negative turn carries it away from the cube: each radius sweeps an arc of `|t| r` once, and the union fills `1000 + 10 |t| (194 - 34) / 2 = 1000 + 800 |t|`, 1800 and 2600.
- solidcore (303f928276, pin probe by ledger-sweep-12): builds 17 faces, volume 1000.0 (the cube's own) at both turns, and its own `CheckLevel::Level2` check reports 4 failures.
- scx: builds the face, its turned copy and its edges' surfaces of revolution (`sweep_selected::turn_piece`, brepmake7 slice 2) at the closed form for both turns.
- Evidence: `crates/scx-make/tests/sweep_selected.rs::a_side_wall_turned_one_way_away_from_the_cube_fills_its_annular_sector`; research 88, ledger-sweep-12 slice 2.
- Seen: current pin.

### `loft-crosses-its-own-end`

**A loft whose second section is far to the side and close above the first comes out with its walls through its own end face.**

- Input: `loft` through squares, each (x, y, side, z) by its low corner. Three: (0,0,10,0), (8,1,8,2), (8,0,10,10), degree 2. Four: the same and (20,0,10,11), degree 3.
- solidcore: volumes 754.2556 and −864.1528. Its full check reports no failure on either.
- Truth, three squares: the walls dip to z = −0.0304, below the first square's plane, and come back up through that square. Every slice of the body is one or two squares, whose corners are polynomials. In all 39 slices taken between z = −0.030 and 0 the two outlines cross. scx's full check of the same body proves three walls through the end face, at least 0.374, 0.374 and 2.396 deep.
- Truth, four squares: scx's full check of the same body proves three walls through the first end face, at least 0.924, 0.924 and 3.827 deep, and two opposite walls through each other, at least 1.478 deep; four pairs of walls next to each other it leaves undecided. The slices agree, as samples: outlines cross in 39 of 39 below the first plane (down to z = −0.4605) and in 31 of 39 above the last (up to z = 13.884, the last square being at 11).
- Cause: `SectionPlanes::reach` keeps the chord-length skin when the skin at the planes' heights has control points farther out sideways, whether or not the first crosses itself.
- scx: refuses both (`LoftRefusal::BackThroughEnd`). At the planes' heights every slice is one square (635.4167 and 848.1536), but that skin swings past the sections' box, which the pin's #24030 says no loft may do. Evidence: `crates/scx-make/tests/loft_slab_tp.rs`, `lofts_that_would_cross_their_own_ends_are_refused`. Current pin. The same proof refuses the #15863 ovals at 4 off centre, which the pin builds through their first end face.

**Lofts whose sections go back down** (row PF964) cross their own ends the same way, and two come out inside out.

- Input: `loft` through circles on parallel planes, at least one plane at or below the one before: the eight such cases of the conformance suite's `invalid-calls`, 17eb9ab401c50c5b, be02ce1d3175b30b, 02d7c7e79581069e, a3310817e2a505b9, 6fefa8cf170fae92, 6ef578551aac7049, d25e408b3a5dad3a and 2247d636ea61bbf3. Also five squares, each (x, y, half side, height) of its centre: (0.0628, −3.5622, 2.3156, 0), (3.3121, −0.5796, 5.6389, 4.1540), (−0.0385, 2.0569, 5.2397, 5.4236), (1.1716, 1.6496, 2.1569, 1.2687), (3.4517, 1.6753, 5.1091, −2.0174), full digits in the test.
- solidcore: builds all nine, and its own check at `CheckLevel::All` reports no failure on any. Two are inside out: 6ef578551aac7049 has the volume −16.710409351422445 and d25e408b3a5dad3a −82.77350082159795. The squares have 234.6552.
- Truth: scx's full check proves faces crossing in 17eb9ab401c50c5b, be02ce1d3175b30b, 6ef578551aac7049, d25e408b3a5dad3a and 2247d636ea61bbf3, and folds in 17eb9ab401c50c5b, 6fefa8cf170fae92 and d25e408b3a5dad3a. 02d7c7e79581069e and a3310817e2a505b9 are good solids (their last step goes back inside the wall). The squares' shell is proved inside out by the plane of its lowest cap, which has the whole shell on one side, and its volume is +234.655 to within 0.002 by the quadrature: a shell that does not cross itself cannot be both.
- Cause: the loft turns no section round. Its walls follow the sections wherever they go, and the volume's sign is not looked at.
- scx: builds the circles with the same walls, right side out (6ef578551aac7049 encloses +16.710409351422445; the crossings stay, and the full check finds them), and refuses the squares by name (`loft_inside_out`) whichever way round it makes them. Evidence: `crates/scx-make/tests/loft_back.rs`. Current pin.

### `loft-shape-depends-on-place`

**A loft through a circle and squares has another shape when it is moved.**

- Input: `loft`, degree 2, through a square of half side 2, a circle of radius 2 in four quarter arcs 10 above it and a square of half side 6 another 6 above, with the first at z = 60, 0, −8, −16 and 1000.
- Truth: moving the sections moves the body, so its volume is one number.
- solidcore: 395.4360, 395.4360, 386.6919, 394.7064 and 378.0388.
- Cause: the chord lengths between sections are measured between control points in homogeneous coordinates (`dist_cpt_cpt_homo`). Where two sections' weights differ, that length changes with the distance from the origin.
- scx: measures between the points themselves, and has 391.0115763086 at all five. Evidence: `crates/scx-make/tests/loft_slab_tp.rs`, `a_loft_is_the_same_wherever_it_stands`; `loft_runs.rs`, `runs_of_other_weights_are_the_same_wherever_they_stand`. Current pin.

### `crease-read-at-three-parameters`

**A lofted sheet with a 20 degree crease is made one face, because the crease is looked for at three points.**

- Input: `loft_sheet` at degree 1 through four cubics with control points (0, 0), (3, a), (7, -a), (10, 0), a = 1, 4, 2 and 0, at heights 0, 3, 10 and 12.
- Truth: the sections lie at y = 3at(1 - t)(1 - 2t). At t = 1/4 the sheet rises by 0.28125 for each mm of height below the second section and falls by 0.0804 above it, so it turns by 20.3 degrees there. It turns by 11.1 degrees at the third.
- solidcore: one face over all four sections. `find_knots_by_max_continuity` compares the two sides at t = 0, 1/2 and 1, where every section has y = 0. The area is right (128.7141716583673).
- scx: three faces that meet at the creases, with the same area. `NurbsSurface::cuts` proves that the directions agree for every t, or cuts.
- Evidence: `scx-make/tests/loft_sheet.rs::free_form_sections_hold_the_pin_s_areas`.
- Seen: current pin.

### `loft-connector-no-edge-on-soft-column`

**A loft connector between two points of smooth sections gives no edge if the loft already pairs them.**

- Input: `match_loft_section_runs` and `loft_runs` of the closed Catmull-Rom spline through (20, 0), (12, 14), (-6, 16), (-18, 3), (-10, -13), (9, -12) and its copy at half size 10 above, each one drawn curve. Two connectors: the start of span 0 to the start of span 0, and the start of span 2 to the start of span 2.
- Truth: a connector is a point on every section the walls must join, and a vertex of its section that ends a run (the pin's own description). Two connectors on a smooth section make two walls.
- solidcore: one wall, whose one edge is at span 0. It still shows both connectors as edges. With the second connector's upper point moved by 0.0001 of its span there are two walls, with an edge along each connector.
- Cause: `match_runs` first matches without the connectors, and keeps that match if every connector runs through a column of its vertices (`matched_columns`). That counts columns inside a run, which are no edges.
- scx: two walls either way. Only an edge the loft already has makes a connector change nothing.
- Evidence: `scx-make/tests/loft_connectors.rs::a_connector_on_a_smooth_runs_vertex_is_an_edge`; research 88, "PF123 slice 3 as built".
- Seen: current pin.

### `loft-leave-creases-circles`

**An end angle or strength on a loft through circles creases its walls inside one face.**

- Input: `loft_leaving` of two circles of radius 0.8 at z = 0 and z = 2, both ends at -20 degrees and strength 1.2 (the mild loft of the pin's `a_loft_whose_end_angle_and_strength_fold_its_walls_is_refused`).
- Truth: the loft is turned about the axis into itself, so its wall is a surface of revolution, smooth everywhere.
- solidcore: one wall face whose normals either side of each of the circle's double knots (u = 0.25, 0.5, 0.75) differ: by 0 on the sections, 0.055 rad at a tenth of the height and 0.18 rad (about 10 degrees) half way. Its check passes; it does not look for a crease inside a face.
- Cause: `turned_field` turns each control point's homogeneous field about the section's tangent at that point's own place. A quarter's middle point, its end and the next quarter's middle lie on one line in the circle, but their turned fields do not, so the derivative across the sections jumps at the knot.
- scx: the same surface (volume 2.9306740147105375 against the pin's 2.9306740147105366), kept for parity; `scx_check` reports the crease (`Crease`, Sampled). PF980 mends the field.
- Evidence: `scx-make/src/loft/leave.rs::a_leave_creases_a_circle_at_its_knots_as_the_pin_does`; research 88, "PF123 slice 4 as built".
- Seen: current pin.

### `kept-boss-below-support-plane-lost`

**A boss in a round's band that reaches below the plane it stands on is lost: the round is built as if it were not there.**

- Input: the 40 x 30 x 20 block with a hook on its top, the union of the boxes 18..22 x 3..5 x 20..25 (a post), 18..22 x -4..3.5 x 23..25 (an arm over the front) and 18..22 x -4..-2 x 15..23.5 (a drop in front of the front face, clear of it by 2, reaching 5 below the top); the front top edge rounded 8 (`solidcore_ops::blend::blend`, `Blend::Round`). The post's footprint lies in the round's band on the top (y 0..8).
- Truth: the block less its round (`24000 - 40 * 64 (1 - pi/4)`) plus the hook (160) plus the column between the top and the round under the post's footprint (`4 (16 - [w/2 sqrt(64 - w^2) + 32 asin(w/8)]` from 3 to 5, 8.833161858), a closed form: 23619.452460156.
- solidcore: builds a solid of 7 faces that its check passes, of volume 23450.619298297, which is the rounded block alone: the hook is gone. With the drop ending at z 21, above the top, it keeps the hook (23571.452460156, the closed form).
- scx: refuses it as `Consumed` (a boss is not kept where its faces reach below the support's plane), and keeps the hook ending above the plane at the closed form (`crates/scx-blend/tests/keep_features.rs`, `a_hook_reaching_below_its_support_s_plane_is_refused_not_lost`, `an_overhanging_hook_is_kept_whole`).
- Evidence: a run of the pin and research 88, "blend-session10 port slice 2 as built".
- Seen: current pin (`303f928276`).

### `law-round-on-closed-rim-invalid`

**A varying radius law round on a cylinder's closed rim gives a body that fails solidcore's own check and is far too small.**

- Input: a cylinder of radius 20 and height 10, its top rim (one closed edge) rounded by the cross-section radius law of degree 2, knots 0 0 0 1 1 1 and radii 3 4 3 from the rim's vertex at angle 0 (`solidcore_ops::blend::fillet_variable_from`); also with a hole or a boss of radius 0.5 about (0, 18) in the round's band.
- Truth: each section square to the rim lies in a plane through the axis, the spandrel of the law's radius `3 + 2 u (1 - u)` (`u` the angle over a turn) there, so the cylinder less its round is `4000 pi` less the spandrels turned about the axis at their centroids, angle by angle (Pappus): 12277.351955881 (Simpson's rule); with the hole or boss the column between the top and the round under the disc out or in (12276.021340752, 12279.162933405).
- solidcore: builds a body of 4 faces and volume 8432.345644218 in all three cases, which its check does not pass (`check(CheckLevel::All)` not valid).
- scx: the closed form to 1e-9, the feature kept (`crates/scx-blend/tests/keep_features.rs`, `features_in_a_rim_law_round_s_band_are_kept`).
- Evidence: a run of the pin and research 88, "blend-session10 port slice 1 as built".
- Seen: current pin (`303f928276`).

### `kept-hole-in-rim-band-loses-void`

**A hole kept in a rim round's band is built with the volume of the round without the hole.**

- Input: a cylinder of radius 20 and height 10 with a hole of radius 0.5 about (18.5, 0) from z = 8 up through its top, the top rim rounded 3 (the ring 17..20 of the top is the round's band, the hole's footprint 18..19 lies inside it).
- Truth: the cylinder less its rim round (the spandrel revolved about its centroid, Pappus) less the hole's part below the round's surface z = 7 + sqrt(9 - (rho - 17)^2), integrated over the hole's disc: 12330.552071411532.
- solidcore: builds a solid of 6 faces that its check passes, of volume 12331.793665161726, which is the rounded cylinder without the hole (12331.793665161722) to 4e-12, though the hole's wall and floor are among its faces.
- scx: keeps the hole (`R0` ∩ `B`), at the closed form to 1e-9 (`crates/scx-blend/tests/keep_features.rs`, `a_hole_in_a_rim_round_s_band_is_kept`).
- Evidence: a run of the pin (`fillet_edges`, r 3) and research 88, "blend-session3 port slice 1 as built".
- Seen: current pin.

### `concave-band-boss-lost`

**A boss standing in a concave round's band, taller than the round's fill, is lost.**

- Input: the 40 x 30 x 20 block with a step 40 x 10 x 10 on its front half; a boss of radius 0.5 and height 2 about (20, 12) on the top; the step's foot (y = 10, z = 20) rounded 3. The fill's surface over the boss is z = 23 - sqrt(9 - (13 - y)^2), at most 20.17, so the boss stands 1.8 through it.
- Truth: a concave round only adds material: the step, its fill (40 x the spandrel) and the boss's part above the fill, 28078.682879143245 (closed form, the fill over the boss's disc by Simpson's rule).
- solidcore: 28077.256661176911 with 9 faces, the step and its fill alone: the boss is gone. A hole of the same footprint under the fill is filled in, with the same volume.
- scx: keeps the boss (`R0` ∪ (`B` ∩ `C`)), at the closed form to 1e-9 (`crates/scx-blend/tests/keep_features.rs`, `a_boss_in_a_concave_round_s_band_stands_through_it`). A boss the fill covers in part stands through it by the same rule (ruled 12-05; `a_boss_the_concave_fill_covers_in_part_stands_through_it`, bosses about (20, 10.8) h 2 and (20, 10.6) h 1). The hole under the fill: [`concave-fill-hole-filled`](#concave-fill-hole-filled).
- Evidence: a run of the pin (`fillet_edges`, r 3) and research 88, "blend-session3 port slice 1 as built".
- Seen: current pin.

### `concave-fill-hole-filled`

**A hole under a concave round's fill is filled in.**

- Input: the 40 x 30 x 20 block with a step 40 x 10 x 10 on its front half; a hole of radius 0.5 about (20, 12) from z = 18 up through the top; the step's foot (y = 10, z = 20) rounded 3. The fill covers the band y 10..13 of the top, so it covers the hole's mouth.
- Truth: the round re-applied with the hole kept leaves either a closed cavity (the hole 2 deep under the fill, sealed) or no hole open to the outside; neither is the hole kept. The step and fill with the sealed hole is 28077.256661176911 - pi 0.25 2 = 28075.68586985; with the hole filled, 28077.256661176911.
- solidcore: 28077.256661176911 with 9 faces: the step and its fill alone, the hole's volume under the fill lost without a word.
- scx: refuses `Kept { SealedCut { edge, cut } }`, naming the asked edge and the hole's wall and floor (ruled 12-05: a sealed void is not the kept feature, and filling it loses the feature silently). `crates/scx-blend/tests/keep_features.rs`, `a_hole_in_a_concave_round_s_band_is_refused`.
- Evidence: a run of the pin (`fillet_edges`, r 3) and research 88, "blend-session3 port slice 1 as built" and "blend-session4 port slice 1 as built".
- Seen: current pin.

### `round-end-past-step-gains-volume`

**A round whose end meets a notched step comes out bigger than the body it rounds.**

- Input: a block 40 x 20 x 10 less a step from x = 20 to 41, y = -1 to `a` and z = 10 - `b` to 11, with (`a`, `b`) = (1, 2) or (2, 1). The front top edge (y = 0, z = 10, x from 0 to 20) is rounded at radius 1.5, 2.5 or 3 and ends on the step's wall x = 20.
- Truth: a convex round only removes material, so the result is at most the block's 7960. The round's section sits inside the block over its whole 20 length, so the result is 7960 - 20 (1 - pi/4) 1.5^2 = 7950.342917 (closed form).
- solidcore: builds 7980.685835 for (1, 2) and 7970.342917 for (2, 1), 20.7 and 10.3 above the unrounded block. At radius 2.5 and 3, where both rails run past the step's side edges, it also builds, and each is above the bound 7960 - 20 (1 - pi/4) r^2 that any round of the edge must meet, since the section lies inside the block over the whole 20: 7946.349541 and 7922.743339 for (1, 2) (13.2 and 1.4 over), 7953.174770 and 7941.371669 for (2, 1) (20.0 over at both). Its own check passes all six (PF1127).
- Cause: not found.
- scx: 7950.342917352886 at radius 1.5 for both, Solid. At 2.5 and 3 it refuses `PastSideEdge` with the least fit, 1, and keeps that refusal: the pin's bodies there are wrong too.
- Evidence: `crates/scx-blend/tests/run_out.rs::both_rails_past_their_side_edges_name_the_least_fit`; research 88, "blend-corner-ends port slice 4 as built".
- Seen: current pin.

### `fillet1019-feature-body-volume-low`

**The feature body of `fillet1019`'s three rounds is 4.1e-7 too small, though the base matches.**

- Input: the feature-executive fixture `fillet_group_fillet1019_rb23`: `fillet1019` (a frustum of four walls drafted in from the 50.8 square over height 25.4, its bottom, corner and top edges rounded 5.08), with faces 3, 6 and 8 as one feature, base `ExtendSurface`, feature `FromOtherBrep`.
- Truth: the feature body is the frustum less the body. The frustum is `4 (W^3 - top^3) / (3 t)` = 59980.767954. The body is the frustum less the three rounds' gaps with their overlaps put back (the gap integrals of the pin's own model in `issue_3218_defeature_limits.rs`, midpoint rule converged to 2e-8 at 2e6 steps): 59314.638854, so the feature is 666.129100.
- solidcore: base 59980.767954 (matches), feature 666.128826, 2.7e-4 (4.1e-7 relative) under. Its body volume (59314.639148, recorded on the rb11 script) is 2.9e-4 over. The cause is not traced: either the pin's mass accuracy on the rounds' spline faces, or its feature body's geometry.
- scx: the input's certified volume is 59314.638854 and its feature body (`separate`'s `filled`) is 666.129100, both within 1e-9 of the truth. The replay judges the feature by the truth.
- The same on the top round alone (`single_face_fillet1019_8`, face 8 as the feature): truth base (the body with the top round off) 59513.607463, feature 198.968609 (the top gap less its overlap with the corner gap, `v8 - v68` of the model; 198.968583 at 2e4 steps, 198.968608 at 2e5, 198.9686087 at 2e6). solidcore: base 59513.607477 (matches to 2.4e-10), feature 198.968329, 2.8e-4 (1.4e-6 relative) under; its base less its feature is again 59314.639148, the same over-large body volume. scx: feature 198.968609, within 1e-9 of the truth.
- The same on the corner round alone (`single_face_fillet1019_6`, face 6 as the feature; built by scx since defeature4 slice 1): no closed form of the base is recorded, but the bases agree (scx 59428.7774264, solidcore 59428.7774824, 9.4e-10 relative). solidcore's feature is 114.1383557, its base less 59314.6391267, the same over-large body volume (2.7e-4 over the truth 59314.638854); scx's feature is 114.1385725, its base less the true body. The replay row stays `features_differ` (no truth for this base).
- Evidence: `crates/scx-difftest/tests/diff/t_defeature_replay.rs` (`fillet1019`, `fe_feature_truth`); research 88, "blend-misc12 slice 1 as built" and "defeature1 slice 1 as built".
- Seen: current pin (the recorded golden volume).

### `creased-bar-turned-refused`

**The swept volume of brep-bench's creased bar turned 280 degrees about `z` is refused with `Status(1001)`.** Input: the convex polyhedron with corners `a u + b v + h n` for `h` in {-4, 0, 4}, `a` from `10 + |h| tan 2` to `13 - |h| tan 2`, `|b| <= 2 - |h| tan 2`, `u = (1, 0, 0)`, `v = (0, cos 20, -sin 20)`, `n = (0, sin 20, cos 20)` (volume 88.385869), `solidcore_ops::swept_volume` with `Motion::Turn` about the `z` axis through the origin by 280 degrees. No vertex is on the axis and the turn is short of a whole one, so the pin's own refusals (`OnAxis`, `WholeTurn`) do not apply.
- The truth: the body is convex, so each section square to the axis is a convex polygon and the swept solid's section is the area that polygon sweeps; integrated over height between the corners' heights (no kernel call, `scx-make sweep_turn_planes::convex_slice_truth`) it is 1609.881864.
- The current pin refuses with `Error::Status(1001)` after 43.6G instructions (a pin probe of `swept_volume`, research 88 "boolean29 port slice 1 as built").
- scx (`scx_make::sweep_solid`, the turn route, row PF1560) builds it, `Class::Solid`, volume 1609.8818635 to 1e-7 of the truth (`scx-make sweep_turn_planes::the_creased_bar_turned_is_the_slice_truth`).

Evidence: a pin probe at the current pin `303f928276`.

### `sheet-sweep-mitre-past-line-end`

**SolidCraft's open sheet sweep gives an unsewn sheet of seven faces where a corner's mitre plane passes the far end of the next line inside the section, though the line's walls turn inside out there.**

- Input: `sweep_sheet` of the arched chain, (0, 0)-(0, 4) then a half circle over the top through (1.5, 5.5) to (3, 4), on the plane through the origin with x along x and y along (0, -1, 0.1) / sqrt 1.01 (tilted 0.1 from the path, facing back). The path: up to (0, 0, 5), a corner, over to (0, -5, 5), then a quarter about x through (0, -5, 0) on, tangent to the line.
- The truth: the chain is carried rigidly, turned a quarter about x at the corner. A chain point at `y` along the frame (its x part aside) lies `y / m` below the line `over` and `0.1 y / m` on along it from the line's start (`m = sqrt 1.01`). The corner's mitre plane meets that point's line `0.9 y / m` on from the carried section, and the square end plane, where the quarter starts tangent, `5 - 0.1 y / m` along. The line's wall between them is `5 - y / m` long: negative for `y > 5 m = 5.025`. The arched chain reaches `y = 5.5`, so the line's walls turn inside out for the points past `5.025`, and the walls of the runs on either side cross: no embedded sheet exists (closed form). The bent chain (0, 0)-(0, 4)-(3, 4) on the same path stays clear (`y` at most 4) and the application builds it right: 6 faces, 10 free edges, 53.931618336, the truth by closed form.
- The application gives 7 faces and 22 edges, 14 of them free, area 47.725664647 (less than the bent chain's, whose section is shorter).
- scx (`scx_make::sweep_open`) refuses it `Refusal::MitresMeet`, as it refuses the bent chain on the closed square path facing back, where the application gives no faces either (`scx-make sweep_open::a_tilted_chain_along_arcs_and_round_closed_paths_is_revolved`).

Evidence: a probe of the application's `sweep_sheet` at pin `303f928276` (research 88, "kc-make10 slice 1 as built").

### `torus-block-boolean-volume`

**A box met with, or less, a large torus whose tube crosses it gives a body of the wrong volume.**

- Input: the box `[-10, 18] x [-7.9, 17.9] x [29, 65]` and the solid torus of core radius 200 and tube 50 about the upright axis through `(-240, 17.9, 29)` (`create_torus` at the origin, moved by `Axis2Placement` to that point, `z` up), met with `boolean_intersection`.
- The truth: the box's part within 50 of the core circle, integrated over `y` and `z` with each `x` run exact (the tube's section at height `z` is the ring between `R - s` and `R + s`, `s = sqrt(50^2 - (z - 29)^2)`): 13751.7306 (midpoint rule 400, 800, 1600 per side: 13751.7403, .7331, .7312; Richardson .7306). The torus alone is right (9869604.401 = `2 pi^2 R r^2`).
- The pin (303f928276, probe, `brep_volume`): 15611.209. The box less the torus centred at `(260, 17.9, 29)` (its tube's outer side through `(10, 17.9, 29)`) is 21527.255, truth 22515.882 (26006.4 less the meeting 3490.518 by the same integral). With core 100, and with a chamfer wedge joined to the box first, the same: 22092.536 against scx 22721.991 (no independent integral for that one).
- scx (`scx_boolean::boolean`, `scx_make::torus`): 13751.730632 for the meeting, at the truth; the bodies with the wedge at scx's 22721.991 (core 100).

Evidence: pin probe at 303f928276 by ledger-blend-67 (research 88, "ledger-blend-67 port slice 2 as built"); scx-blend tests/short_end.rs `a_torus_as_the_end_face_at_the_short_end` (the bodies, rounds checked by an independent integral).

### `pin-merges-resolvable-lens`

**A round whose rail crosses the edge it runs beside merges the two edges from their shared vertex to the crossing, losing the thin face between them, though it is wider than the coincidence.**

- Input: the cubic strip of `rails_off_faces` (outer radius 10, wall `w`, height `h`, its corners cubic), its top inner edge rounded by `r` with the round rolling over the inner wall: `w 3 h 1 r 3`.
- Truth: the round's top rail crosses the strip's inner top edge at a small angle on the top plane, so from their shared vertex to the crossing the two bound a lens of the top face, at each end of the strip. A certified one-sided Hausdorff distance (`scx_surface::curve_curve_gap`) puts a point of one edge more than the two edges' reaches summed (2e-5) from the other, about 4.2e-5 at the widest: the lens is a face of the exact geometry, not one edge held twice.
- solidcore: builds the volume scx builds (to 7e-9) with 5 faces, 11 edges and 8 vertices: each lens's two edges made one, the face between them gone.
- scx: builds 13 curve edges, the two lenses kept, Class::Solid and clean under the Full check. A lens under the coincidence (`w 1.2 h 1.2 r 1.2`, under 2e-5 wide all along) is no face at the document's resolution, and the Boolean collapses it (PF2204): there scx has the pin's 5 faces and 11 edges. A count or rig row differing here is this recorded difference, not a gap.
- Evidence: pin probe of the two cases (face, edge and vertex counts; a scratch crate, not kept); `crates/scx-blend/tests/rails_off_faces.rs`, `a_cubic_strip_s_top_edge_rounded_off_the_top_rolls_over_its_inner_wall`.
- Seen: current pin.

### `chamfer-notch-past-narrow-end-face`

**A chamfer wider than the small corner cut it ends on is capped on that cut's plane carried on, so the cap notches the boss beyond the cut.**

- Input: SolidCraft's `hell_with_a_chamfer` (Chamfer5), reduced in `crates/scx-blend/tests/hell_chamfer.rs`. A bar `|y| <= 10`, `0 <= z <= 20`, from `x = -60` to a half disc of radius 10 about the origin. Its `-x` corners are cut 3 at 45 degrees, from `(-60, -10)` to `(-63, -7)` and the mirror, onto a boss `|y| <= 7` out to `x = -73`. The bottom outline past the cuts (two lines and the half disc's arc) is chamfered 8 (equal distances).
- Truth: the chamfer is its triangular section (legs 8 on the bottom and on the side) swept along the edges. At the corner cut `E` the section is wider than `E` (3 against 8), so it runs on across `E` until `E` ends, at its far bottom vertex `(-63, -7, 0)`; there the face beyond `E` is the boss's side `y = -7`, along the run-out, so the cap is the plane `x = -63` square to the edge. The cap is the flat triangle `(-63, -7, 0)`, `(-63, -7, 5)`, `(-63, -2, 0)`, which is SolidCraft's front-plane triangle `(-62.83, -6.69, 0)`, `(-62.83, -6.69, 5)`, `(-62.83, -1.69, 0)` in its design's frame. With `s = y + 10`, the material taken past `x = -60` at each end is the section within the body between `x = -60` and `x = -63`: `int_0^3 s (8 - s) ds + 3 int_3^8 (8 - s) ds = 27 + 75 / 2 = 129 / 2`. The whole removed volume is `32 * 120 + 32 (10 pi - 8 pi / 3) + 2 * 129 / 2` (Pappus round the half disc, the section's area 32).
- solidcore: caps the chamfer on `E`'s plane `x + y = -70` carried on (SMLib's Nx1 end on the extended end face). That plane runs through the boss, and the cap notches it on the bottom to `x = -68`, so each end takes `int_0^8 s (8 - s) ds = 256 / 3`: `125 / 6` more than the chamfer's own section reaches, out of the boss no edge of the chain touches.
- scx: the chamfer runs on across `E` and is capped where `E` ends (row PF2702, `crates/scx-blend/src/narrow_end.rs`, called from the crease trim's end cut). Rule: the face `F` beyond `E` at that vertex must be one plane square to the support `E`'s edge runs along, or leaning back over it (a face bevelling that support is another blend ending on `E`, which meets this one past `E`: the pin's cut stands, as for the cube's top chamfers past its upright ones); then (1) where `F` crosses the run-out, the cap lies flush on `F`, provided its plane stays past the end vertex's section plane across the section (`d |n . t| >= s_max sqrt(1 - (n . t)^2)`, `d` the run-out to the vertex, `s_max` the section's widest span); (2) otherwise the cap is the plane through that vertex square to the edge; (3) otherwise the pin's cut on `E`'s plane stands. The HC1 shape takes (2), `129 / 2` per end. A narrower boss (`|y| <= 4`) leaves the bar's front `x = -63` as `F` and takes (1), the same answer; that front turned by `theta` about `(-63, -7)` takes (1) with `129 / 2 + (125 / 6) tan(theta)` per end.
- Evidence: `hell_chamfer.rs`, `a_chamfer_wider_than_its_end_face_runs_on_across_it_to_a_flat_cap`, `..._is_capped_flush_on_the_square_front_face_past_it`, `..._is_capped_on_the_turned_front_face_past_it`, `a_straight_chamfer_wider_than_its_end_faces_runs_on_to_flat_caps_at_both_ends`; research 88, "chamfer-beyond-pin slice 1 as built". Beyond the pin by the SolidCraft owner's ruling (12-10).
- Seen: current pin.

### `pocket-under-a-hair-of-top-torn-or-dropped`

**A pocket whose tool's top edge lies within the resolution under the plate's top face: solidcore returns a body that is neither a closed manifold nor closed touching solids, or drops the pocket altogether.**

- Input: a plate `[0, 10]^2 x [0, 5]` less a prism swept along `-y` from `y = 7` to `y = 3`: (a) the block `(3, 2 - t0) (7, 2 - t1) (7, 5 - t1) (3, 5 - t0)` in `x, z`, its top `t0` under the plate's top at `x = 3` and `t1` at `x = 7`, with `t0 = 5e-6, t1 = 1.5e-5`; (b) the ridge `(3, 2) (7, 2) (5, 5 - 5e-6)`.
- Truth: each exact body is one manifold solid with a closed cavity under a wall `t0` (`5e-6`) thick at the line nearest the top, of volume `500 - 48` (a) and `500 - 8 (3 - 5e-6)` (b). By construction. Under the resolution (1e-5) that wall is thinner than the resolution between the outside and the cavity.
- solidcore: (a) builds 12 faces, 24 edges, lost volume `48.00016`, `brep_is_closed_manifold` false and `brep_is_closed_touching_solids` false, check at Level 2 clean; (b) builds the plate untouched (lost volume 0): the pocket is gone. The neighbouring inputs build the exact manifold (`t0 = 2e-6, t1 = 3e-5`; ridge `1e-7` and `2e-5`) or open the pocket (`t0 = 9e-6, t1 = 1.1e-5`, lost `48.00016`).
- scx: refuses both `ThinnerThanResolution`, under the PF506 ruling (docs/04, 12-03; `sub-resolution-wall-pinched-to-four-fins`): before PF2740 it closed the wall into an edge of four fins along the near edge (a body touching itself where the exact one is a manifold wall). A top within the resolution of the plate's top everywhere is a film, not a wall, and builds as the pocket opened (as solidcore does for `t0 = 2e-6, t1 = 8e-6`); an edge on the top builds the touching body (`BO31b`); past the resolution, the closed cavity. Test: `crates/scx-boolean/tests/tilted_film.rs`.

Evidence: a probe of the current pin on the inputs above (12-10); research 88, "PF2740 as built". Seen at pin `ba1011fe0d`.

### `oblique-sweep-runs-into-its-return`

**A disc swept leaning along a path that comes back behind its start is built and passes the check, though its start runs into the returning tube.**

- Input: cs-review-1's back-loop: up the y axis 10, a half turn of radius 5 about (5, 10, 0), down x = 10 to y = 5 - d, a quarter turn of radius 5 back to y = -d, and along y = -d to x = -10 (lines and arcs, or as four cubic spans); a disc of radius r on the plane through the origin of normal (sin 60, cos 60, 0) (60 degrees off square to the start tangent, turned about the path's binormal); r 0.5 d 0.55 and r 1 d 1.1; swept rigidly from where it lies (the rotation-minimising frame), capped.
- Truth: the start disc's point r (cos 60, -sin 60, 0) lies at y = -r sin 60 (-0.433, -0.866), within r of the returning run's axis y = -d (0.117 and 0.234 off), so the start cap lies inside the returning tube and the walls cross (scx's Full check finds `FacesCross` near (0.17, -0.30, 0) for r 0.5). Square to the path (theta 0) the start disc stays at y = 0, d - r clear of the tube, and both build clean. The carried volume pi r^2 L cos 60 counts the overlap twice.
- solidcore (ba1011fe0d, probe of `solidcore_ops::sweep::curve_sweep`, `SweepFrame::Follow`, `profile_at_path_start`): builds all four (r 0.5: 21.2497 exact path, 20.8846 spans; r 1: 85.8628, 84.2424, each pi r^2 L cos 60 within the path's length), and `CheckLevel::All` passes on each.
- scx: refuses `Refusal::MeetsItself` between the start and the return, on both routes (`scx_make::sweep::clear`, PF2805). Tests: `crates/scx-make/tests/sweep_along.rs` and `crates/scx-paths/tests/path_sweep.rs`, `an_oblique_profile_that_would_meet_itself_where_the_path_comes_back_is_refused`.
- Evidence: research 88, "PF2805 as built" and "PF2825 as built".
- Seen: current pin.

### `oblique-skin-rounds-joint-crease`

**A disc swept leaning along a free-form path whose curvature jumps at a joint comes out a little too small or too big: the skin rounds off the crease the walls have there.**

- Input: a disc of radius r on the plane through the path's start with normal (cos theta, sin theta, 0) (theta off square to the start tangent +x, turned about the path's binormal z), swept rigidly from where it lies (`SweepFrame::Follow`, `profile_at_path_start`) along an S-curve of two arcs of radius 5 turning 90 or 170 degrees left, then as far right, each arc as cubic spans of at most 90 degrees (the arcs' usual 4/3 tan(phi / 4) cubics); r = 0.9 x 5 cos theta, theta 50, 70, 85; also a line of 3 run on into such an arc.
- Truth: carried rigidly by the rotation-minimising frame with its centroid on the path, the disc sweeps pi r^2 L cos theta (L the path's length), since its normal keeps its part cos theta along the tangent. The same path as lines and arcs gives that to 1e-14 on both kernels. The walls are not smooth across the joint: the carrying turn kappa B jumps with the curvature there, so a point w of the disc changes its speed by kappa B x w, which has a part along the disc's normal for a disc not square to the path. The true walls crease along the joint's section, and the exact sweep's walls meet there on an edge.
- solidcore (ba1011fe0d, probe of `solidcraft_kernel_solidcore::sweep_point_path_with`, plain `SweepControl`): skins the joined path as one surface across the joint and rounds the crease. Volume off by -2.5e-6, -5.8e-6, -2.4e-5 (90 degrees, theta 50, 70, 85) and -1.9e-5, -4.3e-5, -1.8e-4 (170 degrees). A circle's two cubic spans turning one way (no jump) are right to 7e-8.
- scx: cuts the skin at each joint where the curvature jumps enough for the crease to matter (`scx_paths` path_sweep `Walk::creased`, `Loft::with_corners`), and gives pi r^2 L cos theta to 3e-11 on these. Before PF2847 it rounded the crease too (-1.9e-5, -4.4e-5, -1.8e-4 at 90 degrees). Test: `crates/scx-paths/tests/path_sweep.rs`, `an_oblique_profile_is_cut_where_the_path_s_curvature_jumps`.
- The open chain's sheet too (`sweep_sheet_point_path_with`, a line and a circle chain, theta 70, r 1.54, along the S-curve of two rho 5 quarters and along a line of 3 into one): the pin's S-curve ring is one face, +2.0e-5 in area, and its S-curve band is refused by SMLib's check (an edge 1.3e-3 off its surface); the line into the quarter is -7.4e-7 (band) and +2.7e-8 (ring). scx cuts the sheet the same way (PF2862, `scx_make::loft::loft_sheet_with_corners`): within 1e-9, a face per span (it was -4.4e-5 to +7.3e-5, one face, before). Test: `an_oblique_chain_is_cut_where_the_path_s_curvature_jumps`.
- Evidence: research 88, "PF2847 as built" and "PF2862 as built"; the probes of cs-review-2 (12-11).
- Seen: current pin.

### `offset-in-past-profile-no-effect`

**A revolved parabola's wall offset inward, where the offset wall must run on past the profile's ends to meet its neighbours, is answered as having no effect and the body is left as it was.**

- Input: the quadratic Bezier (2,0) (4,2) (2,4) (the parabola `x = 2 + y - y^2/4`) closed by lines through (1,4) and (1,0), revolved a full turn about y (77.911497809); its curved wall offset by -0.25 (`offset_faces`).
- Truth: 59.769971152334: pi times the integral of `x^2 - 1` over `y` from 0 to 4 under the parabola offset 0.25 toward the axis, `P(t) - 0.25 n(t)`, continued past its ends (it runs from `t` = -0.184 to 4.184); Gauss-Legendre over 500 and 2000 panels agree to every digit. Outward (+0.25) the same integral gives 97.737589613253, which the pin builds (97.737589012).
- solidcore (ba1011fe0d, probe): `Err(NoEffect)`.
- scx: the wall is a procedural revolution; it is continued along its generator by a quarter of its span each way, then offset as the revolution of its offset meridian, which meets both end planes: built to the truth within 1e-8 relative. Test: `crates/scx-local/tests/move_faces.rs`, `a_revolved_parabola_wall_offset_in_runs_on_past_its_ends`.
- Evidence: research 88, "PF2964 as built"; umbrella-scan-1 (PF2959).

### `slot-loft-shell-tangent-corner-ends-refused`

**A slot lofted to a circle and shelled open at its bottom: solidcore builds it with the cavity's corners on the truth; scx refuses it by name, where before row PF2409 it built the corners off the truth.**

- Input: the loft of `crates/scx-offset/tests/shell_slot_loft.rs` (`slot_to_circle`: the slot from (-20, 0) to (20, 0), 20 wide, on z = 0, to the circle of radius 8 on z = 20, each segment a section of its own), shelled inward 1 or 0.5 with the bottom open (`Join::Extend`).
- Truth: each cavity corner edge is where the two walls' inward offsets meet, continued along their end tangents (Ruled) past the corner ruling, where the offsets part. It is worked independently of both kernels from the walls alone: each wall's offset and its one-sided tangent across the ruling, met level by level by Newton's method (`ruled_meet` in that test file).
- solidcore (ba1011fe0d, probe of `solidcore_ops::shell`): builds t = 1 (volume 2229.107755) with its corner edges within 3.3e-5 of the Ruled meet. It refuses t = 0.5 and t = 2.
- scx: before PF2409 (main to 12-11), it built t = 1 and 0.5 with the walls continued Natural past the corner rulings. The volumes are within 5e-7 of the integrated ones, which cannot tell the corners apart, but the cavity's corner edges are 0.9e-3 to 3.6e-3 off the Ruled meet at t = 1, and 2.2e-4 to 8.2e-4 off at t = 0.5: a wrong solid. Since PF2409 the parted sides go on Ruled. The slot's lines meet its arcs tangentially, so at each corner ruling's bottom end the walls' offsets meet tangentially, below the open bottom and off both walls. scx-ssi does not make the section through that tangent contact (Unresolved at 0.5, Stalled at 1), so the shell refuses `OffsetError::TangentEndOutside` at the edge and its tangent end, with the section's refusal as its source. It builds once PF2941 makes that section. The joined loft (`slot_to_circle_joined`, walls tangent all along the rulings) builds, its corners within 1e-5 of the Ruled meet. Tests: `a_slot_to_circle_loft_shells_open_at_its_bottom_is_refused_at_its_tangent_corner_ends`, `the_joined_loft_s_cavity_corners_lie_on_the_ruled_meet`.
- Evidence: research 88, "offset-extend-tangent-3 slice A as built"; the probes of offset-extend-tangent-2 (12-11).
- Seen: current pin.

### `coons-spline-fold-missed-by-grid`

**A control-net edit of a shallow dart-shaped plane face builds a folded face; raising its reflex corner gives a negative volume.**

- Input: the prism on (0, 0), (4, 0), (t, t), (0, 4), 1 high, for 1.6 < t < 2 (t = 1.7, 1.8, 1.95); `move_face_cvs` on its top, one corner raised 1.
- Truth: the top's Coons spline is the bilinear patch of its corners, whose Jacobian at the reflex corner (t, t) is `8 t - 16 < 0`: the patch folds there, so the face is not a regular surface and the edited body is not a valid solid. Its signed volume is the area `4 t` plus a twelfth of the Jacobians at the raised corner and its two neighbours (closed form; 7.7333 at t = 1.7 with the reflex corner raised).
- solidcore (ba1011fe0d, probe of `solidcore_ops::surface_cvs::move_face_cvs`): its fold test (`face_spline_sheet`, the normal at a 5 by 5 grid of the box) misses the fold, so every edit builds and its check passes; raising the reflex corner gives -7.733333333 at t = 1.7 and -8.266666667 at t = 1.8 (the closed form's magnitude, the wrong sign).
- scx: the patch's normal at each corner of its net is decided from three net points (`scx_make::editable` `corner_faces_away`); a corner facing away by more than the zone refuses `EditableUnsupported::Folds` without sampling. Tests: `crates/scx-make/tests/editable_sheet.rs` `a_shallow_dart_whose_patch_folds_at_its_reflex_corner_is_refused`, `crates/scx-local/tests/net_edit_plane.rs` `a_shallow_darts_folded_spline_is_refused_and_a_convex_one_builds`.
- Evidence: research 88, "PF2987 review fixes as built".
- Seen: current pin.

### `sheet-sweep-drops-leg-along-path`

**An L-shaped chain swept along a straight spline, in a plane a hair off holding the path, comes back as the band of one leg: the other leg, along the path, is dropped with no error.**

- Input: SolidCraft's `sweep_sheet_point_path_with`, the chain (-1, 0)-(0, 0)-(0, -1) on the plane through the origin with x = X and y = (0, 1e-10, 1) (normalised), along the spline through (0, 0, 0), (0, 0, 5), (0, 0, 10) (straight, length 10); row `PF3158`.
- Truth: the first leg, square to the path, sweeps a band of area 10; the second leg runs along the path to 1e-10, so its wall is a strip 1e-10 wide from z = -1 to z = 10 (area 1.1e-9, closed form): an edge at any tolerance, not a face, and a part of the asked sheet that no valid sheet can hold (its stretch below z = 0 is a dangling edge).
- solidcore (ba1011fe0d, probe through SolidCraft's adapter): one face, area 10.000000000, its check passing: the second leg is gone, and nothing says so. Along the polyline (0, 0, 0)-(0, 0, 5) the same chain is refused (SMLib status 1001).
- scx: refused by name, as the plane holding the path exactly is: `Refusal::Placement` along the spline, `LawFault::Crossing` along the line (`scx_make::collapsed_wall`); before PF3158 it built a two-face sheet with the 1e-10 strip that failed the Full check. Tests: `crates/scx-paths/tests/path_sweep.rs` `an_l_chain_a_hair_off_holding_the_tangent_is_refused`.
- Evidence: research 88, "PF3158 as built".
- Seen: current pin.

### `loft-wall-of-no-area-on-a-shared-side`

**A loft between two sections in planes through a common line that share a side, or part of a side, on that line: solidcore fails with a bare status where the sides are the same, and builds a face of no area, which its own check fails, where one is shorter.**

- Input: a 20 x 10 rectangle on XY from the origin along x, lofted (degree 1) to the same rectangle on XY turned 45 degrees about X (SolidCraft's `a_loft_between_sections_sharing_an_edge_on_their_planes_common_line_is_a_wedge`, T-156); the same to two half discs of radius 10 sharing their diameter from the origin to (20, 0); and the 20 x 10 rectangle to a 15 x 10 one on the turned plane (scx `sc_b13::loft` tests, row `PF3059`).
- Truth: the wedge, `20 * 1/2 * 10 * 10 * sin 45` = 707.10678118655 (each cross-section across x the triangle of sides 10, 45 degrees apart); the half-disc wedge, `1/2 sin 45 * 4000 / 3` = 471.40452079103; for the 15 x 10 one, 618.71843353823 by the divergence theorem over the four ruled walls (Gauss-Legendre, exact for the bilinear walls), the wall on the x axis of no area, so no face of a valid body unless the caps' sides are split where the shorter one ends.
- solidcore (ba1011fe0d, probe of `solidcore_ops::sweep::loft`): the wedge and the half-disc wedge refused `Status(1001)`; the 15 x 10 one built, volume 618.7184335382291, 6 faces, with `SmTrimmingTools` tests 3 and 4 failing ("Face Loop has bad orientation", "Face Loop has zero area") in its own check. Two triangles sharing one corner build right (166.666666666667, check clean).
- scx: the wedges built, Full clean, the shared side's wall collapsed onto the edge the caps share (polygons through `loft::flat`'s polyhedron, curved sections through the skin with the shared corners one vertex each); the 15 x 10 one refused by name (`LoftRefusal::Folded`) before any body is made. Building it split is a post-parity row.
- Evidence: research 88, "PF3059 as built".
- Seen: current pin.

## Wrong intersections, projections and sections

### `curve-on-surface-false-overlap`

**A line that crosses or just misses a curved surface is reported as lying on it.**

- Input: three kinds. A line across a cylinder of radius 0.302; a line almost tangent to a sphere of radius 1.0217; a segment cutting a sphere of radius 1.65 along a chord of about 0.25.
- Truth: two crossings, no points, and two crossings (independent interval solver).
- solidcore: one overlap each time, off the surface by 2.57e-4, 6.62e-4 and 4.6e-3. The likely cause is a fixed on-surface tolerance of 0.001 (judged, not proved).
- scx: right.
- Evidence: research 64 §5.3, which has the first two inputs in full; research 63 §4.13.
- Seen: earlier pin.

### `spindle-torus-closest-point-local-minimum`

**The closest point on a self-crossing torus can be on the wrong part of it.**

- Input: a random point and a torus whose tube is wider than its ring: R 1.3558, r 2.4325, and R 1.1456, r 2.0119.
- Truth: distances 0.81314 and 0.45222 (closed form).
- solidcore: distances 1.40730 and 1.47287, each a local minimum.
- scx: right.
- Evidence: `KNOWN_TORUS` in `crates/scx-pin-record/tests/pin_project.rs`.
- Seen: current pin.

### `near-tangent-line-cone-crossing-error`

**A line that crosses a cone twice, very close together, is reported as an error.**

- Input: a nearly tangent line and a cone whose crossings are 1.1e-8 apart.
- Truth: two crossings (independent solver).
- solidcore: the error `no intersection was found`.
- scx: both crossings.
- Evidence: `KNOWN_TANGENT_LINES` in `crates/scx-pin-record/tests/pin_geom_truths.rs`; research 64 §5.3 has the input.
- Seen: current pin.

### `oblique-section-drops-to-constant-height`

**An oblique section of a cylinder can be projected onto it as a flat circle.**

- Input: a gently tilted ellipse on a cylinder, 28 of 240 random arcs.
- Truth: the exact curve in the cylinder's parameters.
- solidcore: a straight parameter curve at the start point's height. The projection runs at a 3-D tolerance of 10, and takes a gentle tilt for none.
- scx: the exact curve.
- Evidence: `t_pcurve::oblique_cylinder_pcurve`; research 63 §4.14.
- Seen: earlier pin.

### `plane-cone-touch-off-the-cone`

**A plane section near a cone's apex reports a touch point that is not on the cone.**

- Input: a plane touching the cone at its apex, where the apex is outside the cone's extent (15 inputs).
- Truth: no intersection.
- solidcore: a tangent point off the bounded cone.
- scx: no intersection.
- Evidence: `pin_defects::ssi_section_by_plane`; research 63 §5.6.
- Seen: current pin (counts from an earlier one).

### `coaxial-surfaces-misclassified`

**Coaxial surfaces that touch are called crossing, or coincident where they only overlap.**

- Input: a sphere touching a cylinder along its equator (27 inputs); two equal cylinders on one axis (46 inputs).
- Truth: a tangent circle; a coincident region over the shared height.
- solidcore: a transversal circle; tangent arcs along the overlap, or the whole surface.
- scx: right.
- Evidence: `pin_defects::ssi_coaxial`; research 63 §5.7.
- Seen: current pin (counts from an earlier one).

### `boundary-range-ratio-drops-shared-edge`

**A side two NURBS patches share exactly is dropped from their intersection, leaving one touch point.**

- Input: the two toe faces of the PF1035 tee beads at leg 22 (`crates/scx-weld/tests/beads.rs`, `pf1035_branch_beads_leg_22_unite`). The first face's min-u side is the second's max-u side: the straight toe edge from (39.32, 10, 0) to (14.98, 13.25, 0).
- Truth: the edge lies on both patches, within 4e-11 at every station sampled (v = 0 to 1), by an independent evaluation of the two nets. It is a tangent curve of the intersection.
- solidcore: `find_boundary_start_points_under` (`surface_intersector/p3.rs`) solves the second face's max-u side against the first face and gets the whole side as one range, with deviations 1.692e-10 and 8.769e-14 at its ends. Each is clamped to at least `EFF_ZERO` (1e-12), so the ratio is 169. That is over the rule's 100 ("deviation changes too much"), and the side is skipped. Only the touch at (14.98, 13.25) is left, and the trace of a crossing curve runs along the edge within about 1e-4 from 38.84 to 35.51, where it ends at the boundary.
- scx: the edge is a `Tangent` stretch, with each pcurve's distance computed. Crossing curves that run into it end at a node there, and the stretch is split. Both end deviations are at rounding, and the rule reads them as even. The pair as a whole is still refused (row PF1053): the crossing curve's span at (38.845, 10.035), where the normals are 0.025° apart, does not certify.
- Evidence: research 88, "PF1053 step 2 as built"; the pin's solve of that side, run directly from a dump of the two faces.
- Seen: current pin.

### `flat-contact-misread`

**A NURBS patch touching a plane to fourth order is answered with nothing, or a line of such contact with two touch points.**

- Input: the plane z = 0 as a bilinear patch over [-0.5, 1.5] x [-0.5, 1.5], against (1) the biquartic Bezier patch z = (x - 1/2)^4 + (y - 1/2)^4 over the unit square, and (2) the quartic-by-linear strip z = (x - 1/2)^4, 0 <= y <= 1. Each net's control heights are +-1/16 (the Bernstein coefficients of (x - 1/2)^4).
- Truth: closed form. (1) touches the plane at (1/2, 1/2, 0) alone; (2) along the segment x = 1/2, z = 0, 0 <= y <= 1. At both the relative curvature form is zero, so neither surface's curvatures tell a touch from a curve of contact.
- solidcore: `global_surface_intersect_with_partial` at tolerance 5e-6, in either order: (1) no curve and no point; (2) two `Touching` points, at (0.49998, 0, 0) and (0.49998, 1, 0), the line's ends on the strip's sides. Where the pin's trace meets such a point, `adv_compute_singularity_point` (`intersect/adv_surface_intersector.rs`) calls it a tangent point or a coincidence, a curve of one point, whatever the contact beyond it.
- scx: (1) right: one touch at (1/2, 1/2, 0), certified, in either order (the flat valley's box holds every critical point and is shallow; row PF1072; `crates/scx-ssi/tests/survey.rs`, `an_isolated_contact_of_order_four_is_a_touch`). (2) right, sampled: `intersect_sampled` answers the segment as one tangent curve from side to side, owing `TangentTrace`, the same bits in either order; `intersect` refuses it, `ssi_singular` (`DegenerateForm`), as it has no proof of a curve of contacts (`a_contact_of_order_four_along_a_line_is_refused_certified_and_traced_sampled`). The pin's tangent pass cannot trace it for two reasons. Its probe circle (radius 2e-3 model sizes) lies inside the band where the surfaces are within the tolerance (about the fourth root of the tolerance wide), so it sees a coincident patch. And its corrector's damping floor of 1e-12 stalls each solve about 1e-3 off the line, so the march stops halfway along.
- Evidence: research 88, "ssi port slice 5 as built", "ssi port slice 7 as built" and "ssi port slice 8 as built"; the pin run directly on the two pairs.
- Seen: current pin.

### `antiparallel-planes-called-coincident`

**Two parallel planes facing opposite ways are called the same plane, however far apart.**

- Input: any two planes with opposite normals.
- Truth: no intersection unless the distance is zero.
- solidcore: coincident.
- scx: right.
- Evidence: `pin_defects::gu_intersect_two_planes`.
- Seen: current pin.

### `best-fit-plane-ignores-points-below`

**A set of points bent below its plane passes as planar.**

- Input: points whose largest distances from the best-fit plane are on the negative side.
- Truth: the largest absolute distance.
- solidcore: the gap is the largest signed distance, so points below the plane count for nothing. The same fit drives the pseudo-box built from points, whose box can then be far from tight.
- scx: right.
- Evidence: `pin_defects::gu_best_fit_plane`, `ps_set`, `ps_tight_about`, `ps_with_normal`.
- Seen: current pin.

### `profile-crossing-missed-when-nearly-parallel`

**Two profile lines crossing at a very small angle are treated as parallel.**

- Input: two lines whose cross product is within 1e-14 of the product of their lengths.
- Truth: one crossing.
- solidcore: none, or the ends of an overlap that is not there.
- scx: the crossing, seen on lines as little as 1e-9 apart.
- Evidence: research 74 (profile crossings); solidcore `prism/profile/crossing.rs`, `line_line`.
- Seen: current pin by reading the source.

### `self-crossing-loop-given-a-turn`

**A loop that crosses itself is read as a simple counter-clockwise one.**

- Input: A(0, 0), B(1e-3, 0), C(0.3, 0.9), D(−0.1995, −7e-7), E(0.2005, 7e-7), F(0.25, −0.8).
- Truth: edge DE crosses AB (exact signs), so the loop has no turn.
- solidcore: a counter-clockwise turn. A crossing is ignored if its signed areas are within 1e-9 of the size squared, which is large against a short edge.
- scx: none.
- Evidence: scx test `a_short_edge_crossed_nearly_along_it_is_seen`; research 88, "PF25 as built"; solidcore `geom/curve_sweep.rs`.
- Seen: current pin (the band is still in the source).

### `flush-contact-without-overlap`

**Two faces in one plane count as in contact even where they do not overlap.**

- Input: two coplanar, opposed faces side by side.
- Truth: no contact.
- solidcore: tests one face's centroid against the other's plane, and never asks whether the faces overlap.
- scx: asks.
- Evidence: `crates/scx-bodyq/tests/flush_contact.rs`.
- Seen: earlier pin.

### `ray-along-box-never-leaves`

**A line running along a box but outside it is said never to leave it.**

- Input: a line parallel to both pairs of sides, starting outside the box.
- Truth: the line is never in the box.
- solidcore: the same answer as for a line inside, `None`.
- scx: tells the two apart.
- Evidence: `crates/scx-frames/tests/corners.rs`, `a_line_along_a_slab_never_leaves_it_and_along_both_never_leaves`; solidcore `query/section_corners.rs`.
- Seen: current pin by reading the source.

### `crossing-of-a-large-box-lost`

**A line through a single point of a large box is said to miss it.**

- Input: an infinite line touching a 2-D box at one point, with large coordinates.
- Truth: one point (exact arithmetic).
- solidcore: no intersection; rounding loses it.
- scx: the point.
- Evidence: `pin_truths::e2_intersect_with_infinite_line`.
- Seen: current pin.

### `odd-order-crossing-line-off-and-doubled`

**A wall crossing a cylinder along a line where their normals are parallel is placed up to 7e-5 off the line, and in one operand order traced twice.**

- Input: the cubic Bezier wall `x = 10 - y^2 / 20 + c y^3` (`y = -3 + 7.1 u`) extruded 20 along `z`, against the cylinder of radius 10 about `z` over 1 radian each side of `x`, at tolerance 1e-6, `c = +-0.01`.
- Truth: on the cylinder `x = 10 - y^2 / 20 - y^4 / 8000 - ...`, so the gap is `c y^3 + y^4 / 8000 + ...`: one crossing line `x = 10, y = 0`, where the normals are parallel (a crossing of the third order), 20 long.
- solidcore: `global_surface_intersect` gives a `Tangent` curve whose points stand up to 6.9e-5 (`c = 0.01`) and 5.7e-5 (`c = -0.01`) from `y = 0`, where the gap is below the rounding. With the cylinder first and `c = 0.01`, it gives two `Tangent` curves, the second running back over the first.
- scx: the closed extrusion route places the line at the simple zero of the gap's second derivative, `y = 0` to 1e-12, one `Tangent` line in either order (row PF2036). Before PF2036 it was a `Transversal` line 2.6e-5 off.
- Evidence: `scx-ssi` `tests/tangent.rs::a_wall_extruded_along_a_cylinder_crossing_it_to_an_odd_order_is_one_tangent_line`; a pin probe of the same pair (`Surface::global_surface_intersect`, both orders).
- Seen: pin 303f928276.

## Hidden lines

### `rim-graze-point-dropped`

**A plane face whose side just touches a sphere's equator gets no intersection, though the faces meet at that one point.**

- Input: the unit sphere about the origin, whole, against the face of the plane `z = 0` over `x` in `[1, 5]`, `y` in `[-5, 5]` (the pr28313 probe's tan-out), at tolerance 1e-6.
- Truth: the plane holds the equator `x^2 + y^2 = 1`, and the face the part of it with `x >= 1`: the one point `(1, 0, 0)`, on the face's side.
- solidcore: `global_surface_intersect` (its default route) gives no curves, either order. Its `ssi` route gives two `Crossing` curves 1.5e-4 long each side of the point, their far ends 1.1e-8 outside the face.
- scx: one touch at `(1, 0, 0)` in every pairing of NURBS and analytic sides (rows PF2112, PF2111).
- Evidence: `scx-ssi` `general::tests::field::an_equator_touching_a_faces_side_is_one_touch`; a pin probe of the same pair (`solidcore_ssi::intersect`, `Engine::Port` and `Engine::Ssi`, both orders).
- Seen: pin 303f928276.

### `hidden-line-sliver-missed`

**A short visible or hidden stretch of a curved edge is missed.**

- Input: a face that turns towards the viewer within a 32nd of an edge.
- Truth: the exact turning points on the edge.
- solidcore: samples each curved edge at 32 points, and loses a sliver of 1.4% of a rim.
- scx: exact.
- Evidence: research 74 §43; `crates/scx-hlr/src/outline.rs`; solidcore `hlr.rs`.
- Seen: earlier pin. The 32 samples are still in the current source.

## Files in and out

### `step-units-guessed`

**A STEP file with missing, conflicting or odd units is read at the wrong size without a word.**

- Input: a file with no length unit, two length units, several uncertainties, or an SI base unit that is neither metre nor radian.
- Truth: ISO 10303: the units are the file's, and a file without them has no size.
- solidcore: takes millimetres and radians, the last unit, the last uncertainty, and a factor of 1.
- scx: refuses or reports it, and takes the largest uncertainty.
- Evidence: `t_p21.rs` (`PinUnits`); research 74 §23; solidcore `solidcore-step/src/units.rs`.
- Seen: current pin.

### `step-offset-past-curvature`

**A STEP offset surface that passes its basis's centre of curvature, and so folds, is read as a surface.**

- Input: an `OFFSET_SURFACE` 2.5 in (against STEP's normal) of the ellipse 9 by 4 extruded along z, over the angles -1 to 2 (solidcore's own test `offset_of_a_spline_is_its_certified_offset`).
- Truth: the ellipse's radius of curvature at the ends of its major axis is `4^2 / 9 = 16 / 9 < 2.5` (closed form), so the offset passes the centre of curvature at angle 0 and folds there; the file's `self_intersect .F.` is wrong too.
- solidcore: `swept::offset` takes the kernel's certified offset of the sweep's spline, which bounds the distance from `S + d N` but not the fold, and reads the folded surface.
- scx: refuses it, `Offset(Definition(SelfIntersecting))` (the fold check of `scx_surface::Offset`); 2.5 out and 1.5 in build.
- Evidence: `crates/scx-step/src/geom/swept_truth.rs`, `an_offset_of_an_extruded_ellipse_is_its_certified_offset`; research 88, "io5 port slice 2 as built"; solidcore `solidcore-step/src/topology/swept.rs` (`spline_offset`).
- Seen: current pin (source read).

### `part21-grammar-accepted-or-garbled`

**The STEP text reader accepts text the grammar forbids, and garbles some it allows.**

- Input: `#n=();`, `B(1,2)` and `B()` as typed values, `.A-B.` as an enumeration, `\PA\\S\a` in a string.
- Truth: the ISO 10303-21 grammar. The first four are errors and the string is `á`.
- solidcore: accepts the first four, and leaves the string as written.
- scx: refuses them, and decodes the string.
- Evidence: `pin_defects::p21_empty_complex`, `p21_typed_many`, `p21_typed_none`, `p21_enum_dash`, `p21_page_latin`.
- Seen: current pin.

### `iges-surface-altered-on-read`

**Reading an IGES spline surface can change its shape.**

- Input: an IGES 128 surface with a break or with surplus end knots.
- Truth: the surface the file defines.
- solidcore: "repairs" it by averaging control points, and reads only a prefix of arrays that are too long.
- scx: keeps the surface, or refuses.
- Evidence: `pin_defects::iges_128_surface`; research 63 §2.7 (NS5).
- Seen: current pin.

### `iges-empty-header-string-0h`

**The IGES writer writes an empty author or organization as `0H`, which is not an IGES string.**

- Input: an IGES export whose header has no author or no organization (global fields 21 and 22).
- Truth: IGES 5.3's string form is a Hollerith count of at least one; a field with no value is left null (two delimiters together), which a reader takes as the field's default (none).
- solidcore: the export's `holl` (crates/kernel-solidcore `iges_out.rs`) writes `0H` for an empty string, though its own colour writer leaves an empty name out for this reason.
- scx: writes a null field for every empty string (`scx_iges` `text::holl`); the author and organization read back empty and the fields after them keep their places. Test: `crates/scx-iges/tests/iges.rs`, `an_empty_author_or_organization_is_a_null_global_field`.
- Evidence: research 88, "PF2975 as built".
- Seen: current pin (source read).

### `faceted-import-short-vectors`

**Small parts in a faceted import get wrong sweeps, arcs and half spaces.**

- Input: a sweep direction shorter than 1e-12; an arc through three points whose cross product is under 1e-12; a half space with a normal that is not of unit length.
- Truth: the direction, the arc and the plane do not depend on scale.
- solidcore: a sweep up to 1e12 times too long or with no volume; a chord in place of the arc; a wrong answer to whether the half space is square to its prism.
- scx: right at any scale.
- Evidence: research 88, "LP2-B1"; solidcore `faceted_exchange/decode_geometry.rs`.
- Seen: current pin by reading the source.

### `record-round-trip-drifts`

**Saving and reading a body again and again keeps changing the record.**

- Input: 474 exported bodies.
- Truth: the second trip should write what the first did.
- solidcore: 86 are equal on the second trip, 226 settle later, and 154 still change after six. Plane origins move by up to 105 mm within their plane. Mass stays within 1.1e-14, so the solid is right and the record is not stable.
- scx: the fault was measured on solidcore only.
- Evidence: [issues-as-filed/j-record-round-trip-not-stable.md](research/issues-as-filed/j-record-round-trip-not-stable.md) (#21927, open when last looked at).
- Seen: earlier pin.

### `inside-out-void-shells-counted-as-material`

**A record whose void shells are turned inside out is taken as it is, and the voids are counted as material in the volumes the pin reports.**

- Input: the feature-executive fixture `Platte` (upstream `extended_surface_9_Platte`), a plate with four cylindrical voids of radius 2.1 and length 18 (record regions 2-5, shells 1-4). Each void's faces are marked forward, but their natural normals point out of the void and into the material. The record's own convention is that closed-shell normals point out of the material.
- Truth: each void is `pi 2.1^2 18` = 249.379625, so the four take 997.518499 off the plate. scx's opened input is 1309476.821192 (certified mass, the voids subtracted). With the face-80 pocket filled by the pin's own feature volume 25909.642982 (which holds no void), the base is 1335386.464174.
- solidcore: its base volume is 1337381.501173. That is 1995.036999 over the truth, exactly `8 pi 2.1^2 18`, the four voids added instead of taken off (the pin's base less that is the truth to 1e-9).
- scx: under `Trust::Heal`, `scx_import_sc::open` reverses each closed shell found inside out in place (its faces' sides swapped, every id kept, a `ShellReversed` warning on the shell). Under `Trust::Exact` it refuses `Orientation(Inward)`. The replay judges the case by the truth (`FE_TRUTH`). scx then refuses the defeature itself (`Delete:NeighbourCount`), so the base is not compared yet.
- Evidence: `crates/scx-difftest/tests/diff/t_defeature_replay.rs` (`FE_TRUTH`), `crates/scx-import-sc/tests/open.rs`; research 88, "blend-misc12 slice 1 as built".
- Seen: current pin (the recorded golden volume).

## Meshes

### `display-mesh-folds`

**The display mesh of a rounded tube under a flange folds back on itself 2835 times.**

- Input: the body of `report-round-branch-tube-under-flange-ledge` after its four rounds of 1, with a diagonal of 163.2. It is meshed at `MeshTolerance::display`, a chord with a turning angle of 20°, for chords from 0.02 to 0.002 of the diagonal.
- Truth: no two triangles side by side are over 171.9° apart. The body's faces are smooth, and its sharpest edge is a knife edge of 16°, where the normals are 164° apart.
- solidcore: 2835 pairs over 171.9° apart, in 16,888 triangles at 0.02 to 0.005 and 16,960 at 0.002, with no error and no face named as over its tolerance. With the chord alone it has none.
- scx: none, at the display setting or with the chord alone.
- Evidence: the mesh oracle of `scx-testkit` (`mesh::violations`) on both meshes; research 88, "PF905 as built".
- Seen: current pin.

### `mesh-fold-keeps-overlapping-faces`

**A mesh folded back in one plane converts to a body with two faces lying on each other.**

- Input: the pin's #24237 test `coplanar_triangles_facing_opposite_ways_stay_separate_faces`. It is a pyramid on the concave quadrilateral (0, 0, 0), (5, 8, 0), (10, 0, 0), (5, 2, 0), apex (5, 4, 6), its base split along the outside diagonal. So the triangle (0, 0, 0), (10, 0, 0), (5, 2, 0) lies inside the base triangle and faces the other way.
- Truth: the solid is the pyramid on the quadrilateral, of area 30 (closed form), so the volume is 60. Its boundary is 5 faces, the base being the quadrilateral. No point of the base plane outside the quadrilateral is on the solid.
- solidcore: 6 faces. The base triangle (area 40) and the fold (area 10) are kept as faces that overlap over the fold's 10 mm2, facing opposite ways. The volume is right (60), but the boundary is not the solid's: the fold's area is in two faces and in neither side of the solid.
- scx: 5 faces, volume 60. The fold cancels exactly against its host. A fold not proved exact is refused `FoldedFace` (`crates/scx-mesh/tests/faceted.rs`, `coplanar_triangles_facing_opposite_ways_stay_separate_faces`, `a_fold_not_exactly_in_its_hosts_plane_is_refused`).
- Evidence: the pin's own test assertions (6 faces, volume 60) and the closed form; research 88, "PF fixes 3 slice 1 as built".
- Seen: current pin, by its test.

### `dimple-near-pole-mesh-fold`

**A ball dimpled a hair from its cutter's pole meshes with a triangle folded over at the pole, or not at all.**

- Input: brep-bench `singular/ball-dimpled-a-hair-from-its-cutters-pole`: a ball r 10 at the origin less a ball r 0.8 at distance 10.4, height 5.501, turned 120 deg about z. The small ball's pole lies 80 nm inside the large one, so the dimple's rim passes about 0.1 um from it. Meshed by chord alone at 5e-5 of the box's diagonal (the brep-bench runner's), 0.01, 0.1 and 1.
- Truth: the dimple is part of the small sphere, smooth, with its normal pointing into the small ball everywhere, so no triangle of it faces the other way.
- solidcore: at 0.01 and 0.1 one triangle of the dimple, with a corner at the pole, faces out of the small ball (1 of 200 and 1 of 23), with no error and no face named over its tolerance. At the runner's chord the dimple is left unmeshed ("its pcurve is 0.0185 mm off the edge"), and at 1 it is left unmeshed ("boundary winds around the surface").
- scx: meshed at every chord, with no violation and the volume within the chord's bound (PF1558, `scx-boolean lens_near_pole::ball_dimpled_a_hair_from_its_cutters_pole_meshes_at_every_chord`).
- Evidence: a pin probe of `solidcore_tess::plan` at each chord, each triangle on the small sphere tested against the sphere's normal at its centroid; the mesh oracle of `scx-testkit` on scx's mesh; research 88, "tess-pole1 port slice 1 as built".
- Seen: pin `303f928276`.

### `grid-thinned-chord-not-held`

**A face whose lattice would pass 150 000 points is thinned to that many and meshed, recording `Cap::GridThinned` but not holding the chord.**

- Input: brep-bench `sweep/helical-pipe-forty-turns`, a pipe swept forty turns along a helix, meshed at the runner's chord of 2.5e-4; its wall is a NURBS face of about 300 000 lattice points a turn (11.2M in all).
- Truth: the closed-form volume of the pipe, and the sag of a triangle against the face: a mesh at chord c is within c of the face everywhere.
- solidcore (`ba1011fe0d`): `grid::thin` cuts the grid to `MAX_FACE_GRID` (150 000 points) after `uv::divide` has chosen its lines (at most `MAX_LINES`, 8192), and records `Cap::GridThinned`. The mesh is built, with no error, but its triangles are far longer than the chord asked, so the sag is over it and nothing in the answer says which bound holds.
- scx: the lattice is bounded by the work budget and the `u32` index (`u32::MAX / 4` points), not by a cap; the face is meshed at its chord (57 s and 3.5 GB for the forty-turn pipe), or refused as `TessError::Exhausted` when the budget runs out, or `FaceTooFine` past the index. The slowdown against the pin is SD286.
- Evidence: scx-tess grid.rs `a_lattice_of_more_than_four_million_points_is_laid`, `a_lattice_past_the_budget_is_refused_without_laying_past_it`; scx-make tests/helix_tess.rs; research 88, "PF2432 as built". Row PF2432.
- Seen: current pin, by its source.

### `loft-display-mesh-misses-chord-and-angle`

**A fuselage loft meshed at chord 0.1 has triangles up to 0.109 off the face, and the display angle of 20 deg is missed by a triangle whose corner normals turn 84 deg.**

- Input: the aircraft fuselage of PF2872, a closed loft (degree 3 along it) through 28 sections of 120 cubic pieces each, stations 360 to 985 mm; its skin is one NURBS face. Meshed by `solidcore_tess::plan` by chord alone at 0.1 and 0.0625, and with the display angle (`MeshTolerance::display`, 20 deg).
- Truth: the distance of each triangle's points (each triangle cut 4 to 6 times each way) from the pin's own skin surface, its foot found by scx's certified inversion (`Surface::invert`); the turn of the surface normal between a triangle's corners. A mesh at chord c is within c of the face everywhere; under an angle bound the normal turns at most the angle across a triangle.
- solidcore (`ba1011fe0d`): at chord 0.1, 24 302 triangles; the worst lies 0.1094 off the face and 17 lie past 0.1. At chord 0.0625, 33 184 triangles; the worst lies 0.0879 off and 8 lie past 0.0625. With the display angle the counts are 24 800 and 33 192 and the worst deviations the same; one triangle's corner normals turn 83.9 deg (the face's facet leans 71.8 deg from the surface there, where the skin bends at under 1 mm radius). Its sizing (`mesher::size`, `mesher::uv::divide`) and its triangle check (`mesher::sag`) read the sag at a few sample points, so nothing holds it between them.
- scx: every triangle is held to the chord by its proved bound (worst bound 0.09997 at chord 0.1, 0.0625 at 0.0625); the deviation measured the same way is at most 0.084 and 0.053. scx gives more triangles for it (PF2872 compares the counts).
- Evidence: a pin probe of `solidcore_tess::plan` that writes the mesh and the skin surface, read back by an scx probe that measures each triangle as above; research 88, "PF2872 slice 1 as built". Row PF2872.
- Seen: pin `ba1011fe0d`.

## Curves and surfaces

### `deform-kept-tangent-turns-end-over`

**Moving a spline's end while asking for the tangent it already has turns the end over.**

- Input: `BSplineCurve::deform_to_end_point_targets` with a specified tangent parallel to the curve's own at that end, in the same sense.
- Truth: the end region needs no turn; the least rotation taking a direction to itself is the identity, so the region is only translated.
- solidcore: builds the "from" and "to" frames with the same arbitrary second axis and negates the "to" one, a half-turn about the tangent. The end region is turned over: its curvature points the other way, though the tangent is the one asked.
- scx: the least rotation, none here (`crates/scx-curve/src/deform.rs`).
- Evidence: by reading `nurbs/b_spline_curve_n_lib.rs` (`make_unit_ortho_into`, `start_to_y = -start_to_y`); `crates/scx-curve/tests/blend_deform.rs`, `the_tangent_it_has_keeps_the_end_region`.
- Seen: current pin, by reading.

### `deform-rational-end-tangent-weighted`

**Moving a rational spline's end with a tangent asked gives another tangent.**

- Input: `BSplineCurve::deform_to_end_point_targets` on a rational curve whose first two (or last two) weights differ, with a specified tangent.
- Truth: the end tangent of a rational curve is along `P1 - P0` of the points themselves (its derivative is `w1/w0 p (P1 - P0)`).
- solidcore: reads the current tangent from the homogeneous points (`drop_w`, `w1 P1 - w0 P0`), so the rotation it makes starts from the wrong direction and the end's new tangent is not the one asked.
- scx: reads it from the points (`crates/scx-curve/src/deform.rs`).
- Evidence: by reading `nurbs/b_spline_curve_n_lib.rs`; `crates/scx-curve/tests/blend_deform.rs`, `a_rational_curve_gets_the_tangent_asked`.
- Seen: current pin, by reading.

### `spline-tangent-backwards-at-cusp`

**A spline's tangent at a cusp points backwards or is zero.**

- Input: a spline with a zero first derivative at the parameter asked (17 inputs).
- Truth: the direction from the first non-zero exact derivative.
- solidcore: a fallback whose sign depends on which half of the domain the parameter is in.
- scx: right.
- Evidence: `pin_defects::curve_nurbs_tangent`; research 63 §3.11.
- Seen: current pin.

### `spline-degree-raise-unstable`

**Raising the degree of a spline with clustered knots gives a very different curve.**

- Input: clustered knots, for curves and surfaces.
- Truth: the same curve, evaluated in exact rationals.
- solidcore: off by 2 to 1e32, with zero or negative weights.
- scx: exact to rounding.
- Evidence: `pin_defects::nurbs_elevate_exact`, `nurbs_surface_elevate`; research 87, QK12b.
- Seen: current pin.

### `spline-split-across-a-break`

**A knot inserted into, or a split of, a spline with a break runs across the break.**

- Input: a spline with an interior knot of multiplicity degree + 1.
- Truth: the two pieces either side, which do not join.
- solidcore: builds a curve across the gap.
- scx: refuses, or keeps the pieces.
- Evidence: `pin_defects::nurbs_insert_knot`, `nurbs_split`.
- Seen: current pin.

### `spline-span-off-by-a-piece`

**A parameter within 1e-12 of a knot can be given the wrong piece of a spline.**

- Input: a spline with knots closer together than 1e-12.
- Truth: the piece the parameter is in.
- solidcore: an absolute 1e-12 moves the ends past such knots.
- scx: compares the knots themselves.
- Evidence: `crates/scx-nurbs/src/knots.rs`.
- Seen: earlier pin.

### `spline-surface-accepts-nonsense`

**A spline surface can be built from NaN weights, NaN knots or infinite points.**

- Input: any of these.
- Truth: there is no such surface.
- solidcore: builds it, and later answers are NaN.
- scx: refuses.
- Evidence: `pin_defects::nurbs_surface_new`, `nurbs_surface_from_homogeneous`; research 63 §2.7.
- Seen: current pin.

### `curve-built-from-no-direction`

**Lines, circles and ellipses are built from sizes and directions that define none.**

- Input: a line with a zero or non-finite direction, a segment between two equal points, a circle of infinite radius, any ellipse or other conic radii.
- Truth: there is no such curve.
- solidcore: a NaN line; the X axis over [0, 0] for the segment; a conic of any size.
- scx: refuses.
- Evidence: `pin_defects::curve_line_new`, `curve_line2_new`, `curve_line_through`, `curve_circle_new`, `curve_circle2_new`, `curve_ellipse_new`, `curve_ellipse2_new`; the table in `crates/scx-curve/src/error.rs`.
- Seen: current pin.

### `perspective-derivatives-wrong`

**Derivatives of a curve under a perspective map are wrong.**

- Input: a curve mapped by a projective matrix, and its first and higher derivatives.
- Truth: the quotient rule.
- solidcore: projects each derivative as if it were a vector at the point already projected. A spline surface mapped by such a matrix has each point divided by its own row.
- scx: the quotient rule.
- Evidence: `crates/scx-curve/src/projected.rs`, `crates/scx-nurbs-surface/src/edit.rs`; research 86, IN3.
- Seen: earlier pin.

### `surface-jet-one-sided-at-seam`

**A surface's derivatives on its seam are those of the wrong side.**

- Input: a periodic surface evaluated exactly on its seam.
- Truth: the closed-form derivatives.
- solidcore: its spline clamps to the last piece and gives that side's value.
- scx: right.
- Evidence: research 63 §4.6.
- Seen: earlier pin.

### `degenerate-row-test-depends-on-position`

**Whether a spline surface has a collapsed edge depends on where it is.**

- Input: a small row of control points near the origin, or a collapsed row away from it.
- Truth: the row's own extent.
- solidcore: compares the largest absolute coordinate, so it flags the first and misses the second.
- scx: uses the extent, and clears the row where the surface is proved regular (its normal vanishes nowhere), so an off-surface row pinches nothing (PF2123: the smooth loft through circles of radii 20, 10, 20 has its middle row on the axis; the pin passes it only because that point is 20 from the origin).
- Evidence: `crates/scx-surface/src/health.rs`; research 88, "PT44" and "check-loft-1 slice 1".
- Also (PF2543, accepted for parity 12-09): the rechart's Duffy pole chart at a corner whose two tangents are parallel and of equal length (every singular corner of SolidCraft's subdivision fits) has a first row of point size that is not the collapsed pole side; scx's Full check flags it (`DegenerateRow`, Sampled SurfaceHealth), the pin builds the same chart and passes it only by this test. `scx-make` `tests/rechart.rs` names the finding; a regular chart for that corner is PF2551.
- Seen: earlier pin.

### `planar-region-accepts-crossing-loops`

**A planar region can be built from loops that bound no region.**

- Input: loops that cross or touch, a hole outside the outer loop or inside another hole, arcs whose ends are on different circles.
- Truth: not a region.
- solidcore: builds it.
- scx: refuses.
- Evidence: `crates/scx-planar/src/error.rs`.
- Seen: earlier pin.

### `loft-pairing-band-misses-walk-end`

**A loft finds no way to pair two outlines that can be paired.**

- Input: outlines where the matching run ends away from its middle.
- Truth: a pairing that exists, by construction.
- solidcore: the search band is centred on the run's middle and leaves the end outside, so no pairing is found.
- scx: finds it.
- Evidence: `settle` in `crates/scx-make/src/loft/pair.rs`; research 75, MK9.
- Seen: earlier pin.

### `thicken-refuses-far-side-of-creased-cut`

**A sheet that ends at the far side of a creased seam is not thickened, though its mirror image is.**

- Input: half of a drop-shaped wall. The wall's section is the cubic with control points (0, 0), (20, 30), (-20, 30), (0, 0), closed with a corner at its cut, and it is 10 high. The half is u in [0.5, 1], thickened by 0.5 to either side.
- Truth: 10(L/2 ± θ/8), with L = 26.8519943 the half section's length and θ = 2.1587989 the angle it turns through: 136.9584703 on the outside of the bend and 131.5614730 on the inside. The other half, u in [0, 0.5], is its mirror image and has the same two volumes.
- solidcore: builds u in [0, 0.5] (136.9584307 and 131.5614411) and refuses u in [0.5, 1] both ways with `LoopGapUncertified`. Called on the shell executive (`shell_brep`), not through the ops `thicken`.
- scx: the same fault. It builds u in [0, 0.5] (136.9584607 and 131.5614668) and refuses u in [0.5, 1] both ways, as a `LoopOpen` defect, or as `Sheet(Wall)` where the net carries a period.
- Evidence: research 88, PF812 and PF814 under "PF717 as built", from probes that were not kept as tests.
- Seen: current pin.

### `rim-refused-where-seam-is-at-its-cusp`

**A slot's rim is refused where the post's seam is at its end, though its mirror image is blended.**

- Input: the slot and post of #24691 (a bar 20 wide and 10 high with a half round end, its other end running tangentially into a post of radius 10), the post's wall one face with its seam down the cusp (25, -10). The rim at y = -10 is blended alone by 1.
- Truth: the seam does not change the solid, and the body is its own mirror image in y = 0. What comes off is the section over 50: 25 for the chamfer and 50(1 - π/4) = 10.730091830 for the round, so 16258.185307180 and 16272.455215350 are left.
- solidcore: both are refused, `NoRoom(RailLeavesFace)`, at (25, -10, 10). With the seam down (25, 10) instead, the mirror image of this rim (the one at y = 10) is built at the truth, and so is either rim with the seam away from its cusp.
- Cause: `tangent_end_rib` reads the rib's two ends on the post's cylinder one at a time. The end on the seam is read as u = 0 and the other, just short of the seam, as u = 58.18 of 62.83. The first guesses along the rib are then spread over the whole way round, and no station solves (`RibStationNotSolved`). In the mirror image the other end is at u = 4.65, so u = 0 is the right side. The correction was tried in a copy of the code only: with the seam's end read as 62.83 there, both blends build at the truth.
- scx: the truth for both.
- Evidence: `crates/scx-blend/tests/bend_ends.rs`, `a_slots_rim_runs_out_wherever_the_posts_seam_is`; research 88, "PF936 as built".
- Seen: current pin.

### `round-refused-just-past-a-crease`

**A round is refused at radii from 0.41745 to 0.4175, and built just below and just above.**

- Input: the box of `bug:round-over-a-crease-gets-a-sliver-face`, its upright edge rounded by r from 0.41745 to 0.4175. The round's edge on the wall x = 60 reaches the second top round at r = 5 - sqrt(21) = 0.4174243.
- Truth: the same solid as just above the band. 0.593474906 comes off at r = 0.4175, by the same two integrals.
- solidcore: refused at 0.41745, 0.41747 and 0.4175, "Fillet Solver Error: Unable to Process Rollover". 0.41744 (9 faces, 20 edges, 13 vertices) and 0.41751 (9, 22, 15) are built, and are valid.
- Cause: `find_rollover_side_edge` finds no side edge at the start of the interval in which the rail rolls over (`RolloverIntervalNotAtEdge`, index 0). Here the rail's end is 2.6e-5 to 7.6e-5 past the vertex. Why that is too near was not traced.
- scx: builds 0.41746 to 0.4175 at the truth, to 2.7e-7. It refuses 0.41743, which solidcore builds, to 0.41745.
- Evidence: `crates/scx-blend/tests/bend_ends.rs`, `an_upright_round_runs_on_into_the_top_round`; research 88, "PF947 as built".
- Seen: current pin.

### `surface-join-ignores-second-knots-across`

**Joining two surfaces whose knots across the joint differ moves the second one off itself.**

- Input: two biquadratic 4 x 3 nets, `P[i][j] = (i, y0 + j, 0.3 i^2 + 0.1 i (y0 + j))` with `y0` 0 and 2, so they meet along `y = 2`. Their knots along the joint are `[0, 0, 0, 0.5, 1, 1, 1]` and `[0, 0, 0, 0.2, 1, 1, 1]`. They are joined along v with tolerance 1e-6.
- Truth: the joined surface's second half is the second surface. The distance was found by solving for the second surface's parameters in double precision, independently of both kernels.
- solidcore: the second half is up to 0.0486 off the second surface. `nurbs::srf_tool::p3::join` checks only the net sizes and degrees across the joint, then puts the second surface's rows on the first surface's knots.
- scx: `NurbsSurface::joined` refuses the pair (`LinesUnpaired`). A caller makes the knots compatible first.
- Evidence: a probe of the pin's `join` on these nets; research 88, "surface port slice 3 as built".
- Seen: current pin.

### `spline-corner-side`

**At a corner of a control spline (a polyline's vertex, or a knot held `degree` times), the side of the query the pin's `bspline_closest` reports follows whichever of the two spans meeting there it searched first.** Its signed distance takes the tangent of the span its best point came from. Where the two spans' tangents put the query on opposite sides, the answer flips with the order its boxes sort in. The query is then in the corner's normal cone, outside the bend: on the right of a left turn, so the distance is negative there.
- Example: the open uniform degree-1 spline through (-5.575, -4.112) (-1.388, -9.244) (9.693, -2.215) (-0.232, -3.410) (9.615, -6.526) (-7.991, 4.233) (5.294, 0.515) (-6.714, 7.122), queried at (7.351, 1.229). The foot is the vertex (5.294, 0.515), where the line turns left by about 150 degrees. The pin gives +2.177204; the truth is -2.177204.
- Of 3000 random splines (degrees 1 to 9, open, closed and given knots), 17 feet at corners differ in sign only; the other 2983 agree to 1e-9 with the same gradient flag.
- scx (`scx_curve::planar_closest::bspline_closest`) reads both tangents at a corner foot and takes the side outside the bend where they disagree (`a_corner_foot_is_outside_the_bend`). Where they agree, the answer is the pin's.

Evidence: a pin probe of `curve::fit_projection::bspline_closest` on those 3000 cases and research 88, "sketch2 port slice 1 as built". Current pin.

### `check-folds-from-closed-net`

**The surface check (`SmBSplineSurface` test 5) calls a spline surface folded wherever its control net turns back by more than 170 degrees and the surface closes in either direction, or an interior control line zigzags; it never asks the surface.** A net is not its surface. (1) A sleeve of the unit cylinder: a rational circle along U (closed), lifted along V by the cubic Bezier of the heights 0, 2, 1, 3. Every line along V turns back 180 degrees at its middle steps, yet `dz/dv = 3 (6 v^2 - 6 v + 2) > 0`, so the sleeve rises everywhere and does not fold. solidcore: `net_doubles_back` is true, since the net turns back and is closed (`closed_row || closed_col` skips its refinement), so test 5 fails. (2) The pipe of radius 8 along the twisted cubic of brep-bench `spline/pipe-on-twisted-cubic` (`scx_paths::sweep_point_path`, the pin's curve sweep): the rational circle's corner rows lie `8 sqrt 2 = 11.3` from the path, past its least radius of curvature 10.28, so they turn back; the wall, 8 from the path, does not. Its volume and area are the closed forms to 1e-7 (2560 pi, 768 pi). (3) The flat bicubic sheet whose every U line has the controls 0, 2, 1.5, 3 (`x' = 3 (2 - 5 t + 4.5 t^2) > 0`): the pin keeps the flag because the zigzag is on interior lines. Truth: (1) and (3) from their closed derivatives, (2) from Pappus and the path's curvature. scx (row `PF1532`): a net test 5 flags is cleared where `NurbsSurface::certify_unfolded` proves the surface turns back nowhere (its normal vanishes nowhere, Bernstein bounds per patch, and it does not reverse across a `C0` knot line or a seam). A surface that does fold keeps the flag: the sleeve over heights 0, 3, -2, 1 (`S_v = 0` at v = 1/4, 3/4) and a sheet reversing across a `C0` knot (`scx-surface health::tests`). The pin's sweep itself was not probed (it lives in the app's kernel crate); (1) and (3) are its check's own code read on surfaces it takes as they are.

Evidence: research 88, "check10 slice 1 as built" (PF1532). Current pin.

### `spine-skin-derivative-per-spine-parameter`

**A skin along a spine with the spine's derivatives held (`create_skin_spine`, `NL_ENDDER` and `NL_ALLDER`) changes shape when only the spine is reparametrised.** The held derivative is the spine's `C'(t)` scaled by the column's control distance over the spine distance: a derivative per spine parameter. The skin's own parameter across the profiles is chord length on the profiles' control net (`param_values`), so the two agree only when the spine's parameter happens to run like the skin's.
- Input: seventeen rational circles of radius 1 placed on the frames of a half circle of radius 3, skinned at degree 3 with the derivative at every profile (`NL_ALLDER`); the half circle once on `[0, 1]`, once the same curve on `[0, 0.5]`, profiles at the same points.
- Truth: the placed profiles are the torus's meridians, so the skin must lie on the torus to its own interpolation error whatever the spine's parameter (the same points and directions in space).
- solidcore: 1.9e-5 off the torus for the spine on `[0, 1]`, 2.46e-3 on `[0, 0.5]` (the held derivatives are halved).
- scx: multiplies by the station map's slope `dt/dv` (spine parameter steps over skin parameter steps, over the same neighbours as the distances), so the derivative is per skin parameter: 5.2e-6 off the torus on `[0, 1]`, `[0, 0.5]` and `[0, 4]` alike (with the derivatives at the ends only, 6.0e-5 on all three, against the pin's 1.7e-4 on `[0, 1]`) (`crates/scx-surface/src/spine_skin.rs`, `the_held_derivative_does_not_depend_on_the_spines_parameter_scale`). A spine running against the profiles' order has its derivative turned with it.
- Evidence: by reading `nurbs/srf_adv/p1.rs` (`create_skin_spine`: `tangents`, `der0`, `der_k` from `spine.derivs`, times `factor`); the scx port gave the pin's figures before the fix. Row PF1733.
- Seen: current pin, by reading.

### `blend-extended-growth-over-interior-knots`

**The pin's bound on a blend continued past a foot is not a bound when the net has a knot inside its section.** `surface::extend::blend::blend_extended` continues the net Natural across `t` and grows the blend's bound `eps` by `T_m(x)`, `m` the section's degree plus the net's degree in `t` and `x = |2 te - t0 - t1| / (t1 - t0)` over the whole source range `[t0, t1]`. Chebyshev's extremal property holds for one polynomial on `[t0, t1]`. With an interior knot `tk` the gap is a piecewise polynomial, and Natural continues only the last piece, which is bounded on `[tk, t1]` alone; past `t1` it can grow as `T_m` over that shorter range. The pin never checks the net's knots down `t`.
- The truth: the definition past the foot is the ball's circle in closed form, the rational quadratic arc (weights 1, cos 45 degrees, 1) about the leader at the definition's `t`; the pin's definition points agree with it to 1.3e-15, and the continued net's distance from it is read point by point.
- The pin (303f928276, probe on its `round_blend(1, true)` round of radius 2, the net's `v` knot `0.99` inserted exactly and its `t = 1` row moved `1e-4`, the blend's bound set to the sound `1.41e-4`; extended Ruled past `VMax`): asked `0.2`, it claims `8.17e-4`, and the continued net lies `6.14e-3` from the definition (7.5 times the claim); asked `0.05`, it claims `3.20e-4` against `7.51e-4`. With the knot at `0.9` the claim held (`7.83e-4` against `2.84e-4`). The source's sampled gap was `1.0e-4`, under the bound given.
- Reach: `ProceduralBlend::create` takes the net it is given, so a read record's net with knots down `t` reaches it. Whether the pin's own constructions make such a net was not checked.
- scx: refuses by name (`BlendSurface::across_to`, `NotExtendable`, "a net of more than one span down v"). A sound bound would use the last piece's range `[tk, t1]` (and the earlier pieces' gaps at `tk`), which is post-parity work.

Evidence: pin probe (ledger-surface-4, 303f928276); research 88 "ledger-surface-4 port slice 1 as built".

### `curve-check-end-pair-reads-start-pair`

**The curve check's test 4 (coincident last control points) reads the first pair, so it never fails on its own.**

- Input: a B-spline curve, not degenerate, whose last two control points coincide and whose first two do not (`BSplineCurve::assert_valid_with`, test 4, "coincident end control points").
- Truth: the curve's speed at its end is `p / (t_n+p - t_n) |P_n - P_n-1|` (clamped end), zero when the last pair coincides: the curve has no tangent at its end, the fault test 4 names, as test 3 names it at the start.
- solidcore: tests the end pair to enter the test, then tests and reports the start pair's distance (`ok = !is_zero_to_tol(start_cpt_dist, ...)`, with the start pair's values; the port keeps it, "upstream tests and reports the start pair's values here"). With the start pair apart, test 4 passes; the end is still caught later by test 14 (the radius below the tolerance at the end), unless that end is a tangent end.
- scx: test 4 reads the end pair, with the same tangent-end rule as test 3 (`ShapeTest::EndPoles`, `crates/scx-curve/src/shape_check.rs`); accepted 12-06 (nurbs port slice 2).
- Evidence: by reading `nurbs/b_spline_curve/p3.rs` (`assert_valid_with`, "check for end ControlPoint coincidence"); `crates/scx-curve/tests/shape_check.rs`, `coincident_end_points_fail_tests_3_and_4`.
- Seen: current pin, by reading.

### `straight-seam-zero-speed-radius`

**The curve check fails test 14 (radius) at a tangent zero-speed end of a straight curve, though a line has no curvature.**

- Input: a straight B-spline curve whose first two control points coincide, used as a cylinder's seam ruling, so both uses' faces are tangent at the start and the start is a tangent zero-speed end (WR-668: test 3 is passed over).
- Truth: the curve is a line reparametrised to stop at its start; its curvature is 0 everywhere and its radius unbounded, so no radius falls below the tolerance anywhere on it.
- solidcore: `zero_speed_radius_stretch` reads the radius growth from `C'' x C'''`, which is 0 on a line, so it gives no stretch, and the sampled radius solution at the stopped end stands: test 14 fails there (a false positive).
- scx (row `PF2421`, blend-rails-9 slice 1, ruling 12-09 radius): at a tangent zero-speed end the stretch does not clear, the radius is read by its limit along the curve (`ShapeCheck::limit_start`), `3 |A'|^3 / (w^2 |A' x A'''|)`; on a line `A' x A'''` is 0, so the limit is unbounded and the curve has no findings. `scx-check curve_shape::a_seam_s_coincident_start_poles_are_a_tangent_end` holds it (it asserted the Radius finding until then).
- Evidence: scx-check's test, built on the same curve the pin's rule reads; the pin's `zero_speed_radius_stretch` read at the current pin.
- Seen: current pin, by reading.

### `line-bezier-box-from-its-ends`

**The box of one straight Bezier span is the box of its two ends, though the span can run past them.**

- Input: `BSplineCurve::calculate_bounding_box` (`CalculateBoundingBox`) on a curve of one Bezier span that `is_line` takes for a line, whose control points run past its end points along the line. `is_line` reads four samples, at thirds of the span: evenly spaced along the line, the tangents parallel to it in either sense. A quadratic or cubic that passes is `t` itself and stays between its ends; a quartic need not. Example: the quartic Bezier on `0, 7/4, -2, 9/4, 1` along x, `x(t) = t - 27 t (t - 1/3) (t - 2/3) (t - 1)`.
- Truth: the example is `0, 1/3, 2/3, 1` at the thirds, so `is_line` takes it, but it runs out to x = 1.22140 near t = 0.9024 (the root of `x'(t)` there), past its end at x = 1, so the box of its ends does not hold it.
- solidcore: returns the box of the points at the interval's ends; `assert_valid_with` sizes its tolerances (tests 11, 12, 14) from that box's diagonal.
- scx: sizes them from the control points' box (one span of degree 2 or 3: its two halves' control points, as the pin's non-line case), which holds the curve (`crates/scx-curve/src/shape_check.rs` `box_diagonal`, `crates/scx-curve/src/cubic.rs`). Equal to the pin's for every quadratic or cubic line and wherever a span's control points lie between its ends.
- Evidence: by reading `nurbs/b_spline_curve/p2.rs` (`calculate_bounding_box_onto`, "if line then recompute from start,end"); the closed form above.
- Seen: current pin, by reading.

### `fill-point-foot-on-first-grid-patch`

**The general fill measures and holds a point at the foot on the patch nearest on a coarse grid, not at the point's nearest foot, so it reports a miss of 0.12 where its fill passes within 2.1e-6 and refines for nothing.**

- Input: the general fill (`fill_iso::iso_fill`, G0 through points) of two loops.
  - A cylinder's end (radius 10, 20 high) through an 8 x 8 grid of 64 guides on the dome `21 - r^2 / 64`.
  - A five-sided window in a cylinder of radius 10 through `(10.5, 0, 20)`, half a millimetre out from the wall at the window's middle.
- Truth: the distance from each point to the pin's own patches. It is found from the 24 x 24 grid's nearest sample on every patch, followed by Gauss-Newton on that patch, and the least over the patches is taken.
- solidcore: `nearest` takes the patch of the nearest grid sample, then runs Gauss-Newton only on that patch, clamped to its square.
  - The dome at 8 x 8 spans: the pin reports a guide 0.119 off its fill, but the fill passes every guide within 2.14e-6 (tolerance 2e-5). The pin halves to 16 x 16 spans (1412 free points against 388) and stops there at 4.23e-6. Its volume is 6401.2360006818.
  - The window, where the point sits by the centre that all five patches share: the pin's grid sample is the centre, so it takes patch 0. Gauss-Newton there stops on the patch's edge (v = 1), 9.19e-6 from the point. The nearest foot is inside the next patch, 8.83e-6 away. Each round's point row is written at that foot, so the fill differs. Its volume is 12592.1030332365.
- scx: runs Gauss-Newton on every patch and takes the nearest foot (`scx_make::patch::iso::nearest`, ledger-fill-1).
  - The dome stops at 8 x 8 spans with every guide within 1.27e-6, volume 6402.5234 (2.0e-4 over the pin's).
  - The window stops at 2 x 2 spans as the pin does, with the point within 8.75e-6, volume 12591.5468 (4.4e-5 under the pin's).
  - Each fill passes its points and meets its tolerances. The volumes differ only because a fill through a few points is not unique.
  - With the pin's `nearest` in scx, the dome came out 6400.828 (6.4e-5 under the pin's) and the pentagon top no longer matched the pin.
- Evidence: scx-surfacing tests/fill.rs `a_cylinder_end_passes_through_4_and_64_guides`; scx-repair tests/g1_window.rs `a_five_sided_window_patched_through_a_point_at_g0_and_g1` (row PF2022, ledger-fill-2 slice 3, probe of the pin's `iso_fill` printing both feet each round).
- Seen: pin 303f928276.

### `g2-setback-fill-hooks`

**A curvature-continuous setback fill's boundary on a face crosses its rounds' rail lines toward the rounded edge and turns back (a hook), 0.22 r at the default setback.** Three G2 rounds (EqualArea) at a box's corner, set back `s` on each edge. On each face the fill runs from one round's rail end to the other's. SolidCraft showed the hook on a NodeCraft part (PF2073).
- Truth: a round's rail is a straight line on its face, and the face keeps the side of it away from the rounded edge. The fill's boundary on the face runs between two points on those lines inside the convex corner they bound, so a fair boundary stays on the kept side of both lines and turns one way.
- Cause: the pin moves each round's section into the fill at the round's own speed (`blend_setback.rs`, about line 2624, lambda = spoke / speed). The first three rows of each setback patch run that far along the rail, while the rows after them come from the interior map. Where the spoke is longer than the rail's room before the other rail's line (`s - r` on a box), the interior map's corner lies past the rails' crossing and the boundary hooks round it.
- Pin (303f928276, probe of `fill_hole_counted` on the box corner, the spring curve per half): r 2 at s 2.5, 3, 4, 6, 10 crosses by 0.552, 0.449, 0.318, 0.095, 0, with one inflection in each half below s 10. r 5 at 2.5 times those setbacks: 1.379, 1.122, 0.796, 0.237, 0. Unequal radii 1.5, 2, 2.5: 0.885 down to 0.027.
- scx: caps each round's speed at the exact room along its rails, `min(spoke, room)`, on faces whose rails bound a convex corner. Hull rows keep each setback patch's side column on the kept side of both rails (dual QP where least squares misses them). The boundary then never crosses and does not inflect, and the seams stay proved G2. Where room >= spoke the fill is unchanged, bit for bit. The cost is deeper saddles at and below the default setback (research 88, "g2-hook-1 slice 1 as built"; row PF2143). Volumes leave the pin's: the block corner r 1 993.626 against 993.918, and r 2 974.760 against 977.099.

Evidence: `crates/scx-blend/tests/g2_hook.rs`; `t_fillets` DIFFERS (`cov-fillet-g2-mixed-corner#0`, `cov-fillet-g2-oblique-three-edge-corner#3`); research 88, "g2-hook-1 slice 1 as built". Current pin (303f928276, probed).

### `g2-fill-bulges-past-planes`

**A G2 corner patch filling a convex box corner reaches past the box's planes inside its trim, up to 1.3e-3 mm.** The 60 x 40 x 20 block with the three edges at (60, 40, 20) rounded r 5, the corner set back `s` on each edge, left open and filled by the matched G2 fill (the pin's SolidCraft `fillet_g2_corners`: `fillet_setback_open`, then `corner_g2::corner_patch`, `fill_matched`; in scx `blend_open`, then `patch_loop`).
- The truth: the body is convex, so every face of it lies on the inner side of every plane of the box. The patch meets each plane tangentially along its seam there, so it reaches past none of them, up to rounding.
- The pin (303f928276; SolidCraft's own test `corner_g2_tests::a_long_setback_keeps_the_g2_patch_inside_the_box`, run unchanged): that test fails. Measured on the patch's exact Bezier pieces within its trim, the patch is past the box by 5.8754e-4 at `s` 11, 1.2838e-3 at 12, 3.3512e-6 at 13, 6.4904e-6 at 14, 2.7516e-4 at 15 and 6.861e-6 at 7.5. The worst point is beside a hole corner where a round's section lands on a plane, inside the G2 fade (`FADE_SHARE`). Likely cause: the fill is a least-squares height field read only at its stations, and inside the fade nothing holds the sign of its curvature across the plane's seam.
- scx: the same figures (SolidCraft measured 5.9e-4, 1.3e-3, 3.4e-6, 6.5e-6 and 2.8e-4 on scx's patch). The hole boundary and the fill are the pin's. Recorded and accepted for parity. The fix (row PF2211, tier L, with the fill research PF2047) needs the fill to keep that sign, for example hull rows like PF2143's.

Evidence: `crates/scx-surfacing/tests/g2_corner_stitch.rs` `a_long_setback_keeps_the_g2_patch_inside_the_box_planes` (ignored, PF2211); pin probe of the SolidCraft test at 303f928276.

### `loft-share-creases-simple-knots`

**A loft through smooth (C2) spline sections whose knots of different sections nearly agree moves them to their mean, so each becomes a triple knot and the skin is only C0 there, creased between the sections.**

- Input: SolidCraft's 28-section fuselage (sections at stations 360 to 985, each a closed cubic spline through 121 points, fitted as 120 Bezier pieces joined as one drawn curve, `loft_runs` with tangent joints). Rebuilt with `scx_planar::spline::fit_beziers` the column's knots are bit-equal to SolidCraft's capture.
- Truth: every section is a C2 cubic spline, and each keeps its own shape on its own parameter, so all its knots stay simple when the column's curves are brought to one knot vector (inserting the other sections' knots changes no curve). A skin through C2 curves on one knot vector with simple knots is C2 along the sections: there is no crease.
- solidcore (current pin, probe of `loft_runs` on the same Bezier pieces): the column has 3532 knots, 118 of them triple and 9 double. `unify_column` moves breaks of different sections within `near` (here 1e-6 in parameter) to their mean without asking whether the break is smooth in its own curve; moved, the spans either side are stretched by different factors, so the knot cannot be removed again and stays at full multiplicity. The sections stay G1 at those knots, but their speed ratios differ from section to section, so the skin creases between them (SolidCraft measured up to 0.0046 degrees; 144 joints lost parametric C2).
- scx before PF2889: the same (3523 knots, 118 triple). scx now moves only a break of full multiplicity in its own curve (to the mean, or onto held breaks beside it); a simple or partial knot is held, and moves only to meet held knots a rounding away (`REMOVAL` roundings of 1, as sections of one shape placed apart give). The fuselage column has 3313 knots, all simple: 210 fewer control points per section (3309 against 3519), no C0 knot line, and its closest control points 2.1e-3 apart (1.5e-4 before).
- Evidence: `scx-make/src/loft/runs.rs` tests `near_simple_knots_of_other_sections_are_held_and_stay_simple`, `held_knots_a_rounding_apart_are_one_simple_knot`, `a_free_corner_moves_onto_a_held_knot_beside_it`; research 88, "PF2889 as built".
- Seen: current pin (probed).

## Solver, boxes and queries

### `global-solver-reads-wrong-objects`

**The global solver's maximum, ray and parameter answers are wrong for some set-ups.**

- Input: a projected maximum; a ray fired at a tree; a solution with objects of different kinds.
- Truth: direct evaluation.
- solidcore: the maximum starts from 1e20 and finds no solution. The ray takes its order from the wrong tree's children and fails. The parameter count uses the first object's kind for all of them, and answers object 0, axis 0 past the end.
- scx: right.
- Evidence: `pin_defects::gsolve_projected_maximize`, `gsolve_rayfire`; `t_gsolve::sol_object_for_parameter`.
- Seen: current pin for the first two, earlier pin for the third.

### `point-before-voxel-grid-goes-to-last-cell`

**A point just before a voxel grid is put in its last cell, not its first.**

- Input: `(-5, 2, 0.5)` in a unit grid with 4 cells a side.
- Truth: cell `(0, 3, 2)`, with the point clamped to the grid.
- solidcore: `(3, 3, 2)`, from a negative number cast to an unsigned one. Grids near the limit of `f64` also get infinite cell ends.
- scx: right.
- Evidence: `pin_defects::ht_voxels`; `truth_tv14.rs` in `scx-algo`, `a_point_before_the_box_is_in_the_first_voxel`; research 83 §9.
- Seen: current pin.

### `distance-to-skew-box-assumes-square`

**The distance from a point to a skewed box is wrong.**

- Input: a pseudo-box whose axes are not square.
- Truth: the distance to the parallelepiped.
- solidcore: treats its faces as square.
- scx: right.
- Evidence: `pin_defects::pb_point_queries`.
- Seen: current pin.

### `axis-of-two-close-boxes-lost`

**The axis between two nearby boxes is always +z when they are close.**

- Input: two boxes 1e-8 apart along x.
- Truth: +x.
- solidcore: +z. It compares a squared length with a length, so offsets below 1e-6·√scale count as none.
- scx: +x. Found from the EC1/EC2 research by @N3MI.
- Evidence: `pin_defects::e3_pair`; scx test `cone_axis_of_a_small_offset`; research 80, EC2b.
- Seen: current pin.

### `perspective-box-called-disjoint`

**A box seen in perspective is said to be off-screen when it is not.**

- Input: a box reaching the viewer's plane, so its image is unbounded.
- Truth: the image is unbounded and meets the view.
- solidcore: a bounded or NaN box, hence "disjoint".
- scx: unbounded.
- Evidence: `pin_defects::pb_project`, `pb_project_disjoint`.
- Seen: current pin.

### `point-outside-box-called-inside`

**A point outside a 2-D box on one axis is accepted if it is on the edge of the other.**

- Input: a point beyond the box in x, with y on the box's boundary.
- Truth: outside.
- solidcore: inside to tolerance, and mapped into the domain.
- scx: outside.
- Evidence: `pin_defects::e2_point_tol`, `e2_point_map_to_domain`; research 83 §10.
- Seen: current pin.

### `box-sentinels-lose-far-coordinates`

**Boxes and domains beyond a built-in "large number" are wrong.**

- Input: coordinates past 1e20, or domains past 1234567.
- Truth: exact arithmetic.
- solidcore: boxes started at ±1e20 lose coordinates beyond it; a domain past ±1234567 has its ends swapped. The middle of the box [1e20, 1e20] is given as 2e20.
- scx: no such numbers.
- Evidence: `pin_defects::pb_bounding`, `domain_working`, `e2_mid`; `pin_truths::e1_hull` and the other `hull` entries.
- Seen: current pin.

### `band-cut-foreign-sections`

**The check that a convex blend would cut the part in pieces (`BandCutsThePart`) refuses a chamfer from ball sections far off its edge.**

- Input: the fillets case `21937-chamfer-slot-edge-tangent-chain-into-groove-round-1-2` call 2. A 1.2 chamfer runs along the slot wall's tangent chain (edges 29, 25 and 35). Edge 25 is the wall plane meeting an R1 convex round, and the chain's ball is 0.8817.
- Truth: a section of the band is a ball touching both faces near the edge, continued along it. On edge 25 no ball of 0.8817 touches the wall plane and the round's cylinder near the edge. The ball's centre must lie 0.8817 inside the wall and within 0.1183 of the cylinder's axis, and that axis crosses the wall plane at the edge's end V. So the band has no section on edge 25 that cuts the part. Edges 29 and 35 keep material at every section.
- solidcore (current pin ba1011fe0d, instrumented probe): states on edge 25 are `--------------------------CCCCCC`. The six "cut" sections are balls centred near (1.83, -10.48, 3.18), 0.8817 off the wall and 0.1183 off the axis but 3.3 to 3.6 from the edge's point, 2.6 down the axis: balls on the faces' far extensions, wholly outside the part. Its foreign-section guard (`leave_foreign_sections_unjudged`, T-4812) compares a cut only with kept sections on the same edge, and edge 25 has none, so the run stands. With edge 29 kept beyond, it refuses too large, fitting 0.9597791, a bisection on those far balls.
- scx: the band check (`scx_blend` `band_cut`, row PF1258) judges a run with no kept section on its edge against the kept section of the chain's link across that end (reach about 1.25 on edge 29 here). These far balls are then not the band's, and nothing is judged a cut. scx's certified station solve does not find them anyway. The case goes on to the blend and is refused by name there (`blend_unrolled NotLine`, the crease roll over a curved edge). The pin's refusal kind and fit are not reproduced, on purpose (ruled 12-09).
- Evidence: scx-blend `band_cut::tests::a_run_with_no_kept_section_is_judged_against_the_kept_link_across_the_chain`; fillets_count row `21937-chamfer-slot-edge-tangent-chain-into-groove-round-1-2#2`.
- Seen: current pin.

## Low-level numbers

### `unit-of-extreme-vector`

**The unit vector of a very long or non-finite vector is zero or NaN, with no error.**

- Input: a vector whose squared length overflows (components past about 1e154), or one that is not finite.
- Truth: the direction without overflow; none for a non-finite vector.
- solidcore: zero or NaN, answered as success. A mirror becomes the identity, a rotation becomes a scaling, and a frame keeps a non-finite origin.
- scx: scales first, and refuses non-finite input.
- Evidence: `pin_defects::v3_normalized`, `v2_normalized`, `v3_make_unit_ortho_vectors`, `tr_reflection`, `tr_rotation`, `tr_into_plane_frame`, `tr_orthonormal_frame`, `tr_axis_squared_frame`, `axis_along_own_axes`, `box_extent_along`, `plane_offset_square_to`, `offset_quad`, `tf_mirror_simple`, `frame_new`.
- Seen: current pin.

### `utilities-overflow-silently`

**Distances, feet and intersections of points, lines and planes overflow silently.**

- Input: coordinates near the ends of the `f64` range. Projecting `[2e-308, 1e300, 0]` to the plane y = 1 leaves y at 1e-5.
- Truth: exact arithmetic.
- solidcore: 0, NaN or infinity as an answer.
- scx: right, or refuses.
- Evidence: `pin_defects::gu_line_closest_point`, `gu_line_point_distance`, `gu_point_project_to_plane`, `gu_line_line_closest_point`, `gu_line_plane_intersect`, `gu_line_plane_intersect_uv`, `gu_intersect_three_planes`, `gu_segment_point`, `gu_triangle_decomposition`, `gu_parallelogram_cross_vectors`.
- Seen: current pin.

### `non-finite-input-answered`

**NaN and infinite inputs get an ordinary-looking answer.**

- Input: an infinite line against a box, an infinite or NaN period, a non-finite matrix, basis or offset, a list with a NaN in it, a scale that underflows to zero.
- Truth: there is no answer, or the one exact arithmetic gives.
- solidcore: a clipped line, an empty list or a whole interval, NaN eigenvalues, a NaN basis kept, a list left unsorted, and "undecided" for the zero scale.
- scx: refuses, or gives the exact answer.
- Evidence: `pin_defects::e3_intersect_line`, `e3_line_hit_count`, `pb_intersect_line`, `e1_intersect_periodic`, `mx_eigen`, `pb_basis`, `pb_expand_union`, `e1_point_inversion`, `tr_concat`, `gu_sort`, `tr_is_regular`.
- Seen: current pin.

### `nan-depends-on-argument-order`

**Whether a NaN survives a maximum, a minimum or a box depends on the order of the arguments.**

- Input: a NaN among the values. Related: a negative scale leaves an interval upside down.
- Truth: the same answer in either order.
- solidcore: a comparison that is false for NaN keeps whichever came first.
- scx: one rule for every order.
- Evidence: `pin_truths.rs`: `max2`, `min2`, `max3`, `min3`, `max4`, `min4`, `scaled_zero_of_each`, `scaled_zero_n`, `e1_hull`, `e1_expanded`, `e1_hull_value`, `e2_hull`, `e2_hull_point`, `e2_expand_scale`, `e2_expanded_vec`, `e3_hull`, `e3_hull_point`, `e3_expand`, `pe_values`, `pe_set_min_max`, `pe_pair`; `crates/scx-num/tests/truth_oracles.rs`.
- Seen: current pin.

### `interval-overflow-passes-exclusion`

**An interval that overflows becomes NaN, so a test meant to rule something out passes wrongly.**

- Input: wide intervals whose product or sum overflows.
- Truth: an interval that contains every result.
- solidcore: NaN ends.
- scx: infinite ends.
- Evidence: `pin_defects::r_wide`; research 79, TE0.
- Seen: current pin.

### `small-arcs-lose-accuracy`

**Arcs, fillet centres and unit directions in 2-D are refused or wrong for small or thin input.**

- Input: short chords, small triangles, nearly parallel sides. One is (1, 0), (1e-13, 1), (1e-6, 1e-6), whose arc sweeps 3.1415886535859934.
- Truth: exact integers and rationals.
- solidcore: fixed floors of 1e-9 and 1e-12 and plain `f64` conditioning. The example is off by 1.7e-10 relative, and others are wrong in the first digit. 49 arcs take the long way round for the short, or the reverse. Inputs where the exact decision is right and solidcore is wrong: 181 for `three_point_circle_2d` (105 by the area floor, 27 by the chord floor, 49 long or short), 791 for `arc_third_point_2d`, 115 for `tangent_arc_centre_2d`, 113 for `circumcentre_2d`, 103 for `unit_between_2d`, 78 for `left_normal_between_2d`, 71 for `bisector_centre_2d`, 16 for `unit_2d` and 5 for `is_square_to_radius_2d`.
- scx: right to rounding.
- Evidence: `pin_defects::three_point_circle_2d`; `pin_arc.rs` (`unit_2d`, `unit_between_2d`, `left_normal_between_2d`, `tangent_arc_centre_2d`, `bisector_centre_2d`, `is_square_to_radius_2d`, `circumcentre_2d`, `arc_third_point_2d`). Every input is listed in `docs/research/79-data/sk2-better.tsv`.
- Seen: current pin.

### `conic-evaluation-through-degrees`

**Points on circles and ellipses lose digits as the angle grows.**

- Input: a circle or ellipse at a large parameter.
- Truth: the radian angle in double-double.
- solidcore: turns the angle into degrees, folds it and turns it back. At t = 1e5 the point is off by about 1e-11 of the radius, and derivatives carry a rounded π/180 for every order.
- scx: within six roundings.
- Evidence: `conic_defects!` in `pin_defects.rs` (`curve_circle_point`, `curve_circle_jet`, `curve_ellipse_point`, `curve_ellipse_jet` and the 2-D ones).
- Seen: current pin.

### `bernstein-roots-inexact-and-repeated`

**Roots of a Bernstein polynomial lose digits, repeat or come out of order.**

- Input: coefficients `[1e-12, -0.2545316193327256]`; or a root exactly at a split point.
- Truth: `1e-12 / 0.2545316193337256` = 3.928784968318077e-12 for the first; one root, in order, for the second.
- solidcore: 3.9287849503636535e-12, wrong by 1.4e-8 relative, because 64 halvings stop too soon. The second gives `[0.5, 0.5, 1.0]`.
- scx: right.
- Evidence: `pin_defects::bern_roots`, `bern_roots_shapes`, `bern_roots_known`.
- Seen: current pin.

### `polynomial-roots-miscounted`

**Quadratic, cubic and quartic equations get the wrong number of roots near double roots.**

- Input: clustered and nearly double roots.
- Truth: exact root counts and enclosures.
- solidcore: roots missed or invented, digits lost, order not ascending. 2,750 differences were checked against exact roots.
- scx: right; all 34 recorded failures pass.
- Evidence: research 71 (summary and §5); research 87, QK11.
- Seen: earlier pin. One case, #22595, has since been fixed in solidcore.

### `sin-cos-reduction-by-point-tau`

**The certified sine and cosine reduce by the double nearest a quarter turn as if it were exact, so an enclosure can miss the truth.**

- Input: `blend::fillet_section::interval::sin_cos_certified` of the point angle `FRAC_PI_2` (the double nearest pi/2). It subtracts `quadrant * (TAU / 4)` with `TAU` the double, taken as a point interval, but the double `TAU` lies 2.449e-16 below 2 pi, so each quadrant is reduced by 6.12e-17 too little. Here the remainder is exactly 0, and the cosine comes back as the point 0.
- Truth: the closed form. `cos(fl(pi/2)) = pi/2 - fl(pi/2) = 6.123233995736766e-17` to the digits shown, which the pin's enclosure `[0, 0]` leaves out. At larger quadrants the miss grows as `quadrant * 6.12e-17`, unless the product's outward rounding happens to cover it.
- solidcore: the enclosure misses the truth by up to `quadrant * 6.12e-17`. It is used by the sheet-metal development (`develop/edge.rs` `Pose::at` and the edge spans, `develop/spiral.rs`), whose certified bounds are far wider, so no wrong result has been seen.
- scx: the interval `Trig::sin_cos` (scx-num `trig.rs`) takes each end's correctly rounded sine and cosine, widened, and widens the quadrant test, so its enclosure holds the truth; scx-sheetmetal's `Pose::at` and edge spans use it.
- Evidence: by reading at pin 303f928276 (no pin probe run); research 88 "sheetmetal slice 3".
- Seen: pin 303f928276.

## Differences by choice

Neither answer is wrong, or the two were not asked the same thing.

### `loft-land-on-conic-misses-foot`

**The loft's pairing lands a point on a high-weight conic a quarter of a unit away from the conic, though the point lies on it.** The pin uses this landing only in its pairing cost, where it asks no closer answer on purpose (its placement search, `nearest_closely`, is a separate path); filed here as a difference by choice.

- Input: a loft section segment that is the conic from (0, 0) through the apex (1, 2) to (2, 0), of middle weight 7 (length 4.0712). The point to land is the one at 0.75 of its length, (1.541737, 0.908777), at rational parameter 0.943665.
- Truth: the point is on the conic, so its foot is itself, at distance 0. This holds by construction and is confirmed by the nearest of 20001 evenly spread points of the conic.
- solidcore: `Side::land` (`sweep/loft_sections.rs`) takes `nearest`'s chord rule: the nearest point of the 8 chords through the points at parameters k / 8. On a weight-7 conic the parameter's speed varies by about w², so the last chord is far from the arc. It answers parameter 0.914429, the point (1.427470, 1.129954), 0.248951 from the point it was given. That parameter, point and tangent feed the pairing's cost. The code comment says "a cost needs it no closer". The point at 0.5 of the length lands exactly.
- scx: `Free::rational_nearest` finds the exact foot from the roots of the quartic `(N - q W) . (W² P')` (`scx_algo::bernstein_roots`) and lands at the point itself.
- Evidence: `scx-make` `loft::free::tests::a_held_conic_s_nearest_point_is_its_nearest` and `cuts_of_a_held_conic_land_at_their_shares_of_the_length`. Research 88, "loft1 port slice 2 as built". The solidcore figures come from recomputing its chord rule on this input; its binary was not run.
- Seen: pin 303f928276 source.

### `no-round-join`

**Offset walls come back sharp.** solidcore's offset has no option for a rounded join, so a rounded shell or thicken cannot be asked for, and it gives the sharp one. Against rounded truths that reads as a relative volume error of 1.0e-2 on `thicken/angle-bracket-rounded`, 4.3e-2 on `shell/box-open-top-outward` and 2.5e-3 on `shell/l-block-open-top`. scx builds round joins for shells and refuses them for thicken (`JoinWhy::Round`). Evidence: research 74 §90 and §95. Current pin.

### `mitred-round-turn`

**A round turning a sharp corner is mitred by default.** solidcore's default mitres the turn, which cuts `(1 − π/4)(5/3 − π/2)r³` deeper per corner than a rolling ball. scx's default follows the ball where it can. On the L prism the ball gives V 177.42388661871328 and A 198.60735976900786, and the mitre gives V 177.3827387166889 and A 198.66813185602746. solidcore can be asked for the ball as well. The cases `every-pocket-rim-edges-r2`, `every-pocket-rim-edges-r5-as-deep-as-pocket` and `every-pocket-floor-and-rim-edges-r2` give the mitred volume as their truth; `t_fillets` holds scx to the ball's (20911.749780915474, 20425.847214063833 and 20994.522664680597). solidcore's own `Turn::Auto` gives the ball's at r 2 and r 5 (20911.749780915474 and 20425.847214063826, PF2594). Before PF2594, scx kept the mitre at r 5 because of a leave it read past both turns' reach. Evidence: `crates/scx-blend/tests/l_prism_turn.rs`; research 88, "PF505 as built". Current pin.

### `closing-round-to-tolerance`

**A round that closes to a point at its end is good to the tolerance, not to rounding.** In the cases `report-fillet-concave-arc-and-front-top-edge-together-solver-residues`, at radius 2, 5 and 7, a concave round ends in a point where it rolls over a convex one. solidcore's volumes are 8.5e-5, 4.9e-4 and 1.3e-3 mm³ under an independent integral (9584.0539953, 9484.8707744 and 9368.9535799), which is 1.4e-7 of the body at most. scx's are within 2e-6. The step that loses it was not traced. Evidence: `fillets_count.txt`; research 88, "PF901 group 8 as built". Current pin.

### `coil-overlapping-itself`

**A coil whose turns overlap.** A rectangle from radius 5.438810721799221 to 6.438810721799221, 1.662592294022045 high, screwed two turns at pitch 0.5489166581800072 covers some places twice. The sweep covers itself, and the conformance suite it comes from expects a refusal. solidcore builds the union of the turns on purpose (#24205; 30 faces, volume 82.521678695893, which is the closed form `pi (R^2 - r^2)(height + pitch)`) and does not say that they overlap. scx builds the union of such coils too, this one included since PF969 (82.52167869589, 42 faces: the walls are split in more pieces than the pin's). Evidence: research 88, "PF656 as built", "PF940 as built" and "PF969 as built"; scx-make `screw::three_copies_over_the_height_in_two_turns_build_their_union`. Current pin.

### `bevelled-chamfer-corner`

**A chamfer's corner is bevelled, not mitred.** Eight `wr657` rows of `offset_replay_count.txt` read `differs` because solidcore's chamfer bevels the corner and the test's mitres it. The two bodies offset are different. Evidence: research 81. Current pin.

### `blend-end-on-squarer-wall`

**A round under an overhanging block ends on one plane at each end, but not on the same one.** The box `[-50, 50] x [-25, 25] x [0, 10]` stands under a block that flares out from its top outline by 52° (#23767). One edge between the two is rounded by 2. Its ends are between the box's end, square to the edge, and the block's slanted end. solidcore takes the first of the two in the order round the vertex: the box's end at one end of the edge and the slanted one, extended, at the other. scx takes the squarer, the box's end, at both, so its solid does not depend on that order. Both are one plane at each end. A long edge gives 121397.037385 in scx and 121397.023878 in solidcore, a short one 121390.247989 and 121390.234482, the two long edges 121410.616178 and 121410.589164, and a chamfer of 2 on a long edge 121541.060743 and 121540.543880 (PF1374). Each is the closed form for its own ends. Where the order makes a body and its mirror image differ, it is a bug: [`blend-end-wall-by-order-round-the-vertex`](#blend-end-wall-by-order-round-the-vertex). Evidence: `crates/scx-blend/tests/pf21_e3_overhang.rs`; research 88, "PF922 as built". Current pin.

### `curved-end-cap-own-face`

**A blend's end cap on a curved end face is a face of its own, on the end face's own surface.** The fillets case `report-chamfer-slanted-side-into-upright-corner` with its upright's side `x = 10` made the cylinder of radius `R` about the line `x = 10 - R, z = 29` along y (touching `x = 10` along the chamfer's top edge); its slanted edge chamfered 1, which ends where four edges meet at `(10, 17.9, 29)` and closes on the cylinder (`finish_nx1_end`, `squarest_end_face`).
- The truth: the cap lies on the cylinder, so the cylinder's face and the cap are one smooth surface, and the edge between them bounds nothing. Both bodies take off the same volume.
- The pin (303f928276, probe): at `R` 40, 50 and 100 it takes off 2.832529801, 2.831978171 and 2.830861594, with 13, 14 and 14 faces. The cap is a separate face on a cone of half-angle 0 with the cylinder's frame and radius, across a spline edge from the cylinder's face. On the plane upright of the case the pin merges the cap into the plane's face.
- scx: the same volumes within 4e-10, one face and one edge fewer: the cap is part of the cylinder's face, as on a plane end face. Class::Solid.

Evidence: scx-blend tests/curved_upright_end.rs `a_chamfer_into_a_curved_upright_closes_on_its_cylinder_as_the_pin` (row PF1291). Current pin.

### `variable-round-law`

**A variable-radius round differs from the benchmark's closed form by 1.7e-5 to 9.3e-5.** The closed form defines the round by its cross-section, and solidcore rolls a ball. scx builds the cross-section round and refuses the ball (docs/04, BL56). Evidence: research 80, BL56; research 74 §79. Earlier pin.

### `zero-offset-refused`

**An offset of zero is an error in solidcore and does nothing in scx.** Offsets of 2 km go past solidcore's cap and are built by scx. Evidence: `offset_replay_count.txt`. Current pin.

### `hemisphere-thickened-by-its-radius`

**A half sphere sheet thickened toward its centre by exactly its radius is refused in solidcore and is the half ball in scx.** The sheet is the upper half of the sphere of radius 5, its equator open. solidcore refuses a thicken of 5 inward (`OffsetRefused { Collapses { distance -5, radius 5 } }`, #24822), as its offset is the centre, a point. scx builds the half ball, the region the sheet's normals sweep, its volume 2 pi 125 / 3 to 1e-9 and checked solid. Both refuse past the radius, naming it. Evidence: scx-offset `pf88_named::a_hemisphere_thickened_past_its_centre_is_refused_naming_its_radius`. Current pin.

### `resolution-sized-features`

**What happens below the resolution `c`.** solidcore builds a block thinner than `c`; scx refuses it (`Size`). Faces 0.1`c` and 0.5`c` apart stay separate in solidcore (7 and 8 patches) and become one in scx (6). Evidence: `pin_defects::slice`; research 72 §14.13. Current pin.

### `touch-measured-by-gap-or-radius`

**When two spheres touch.** solidcore compares the gap `r²/2` with the tolerance and scx compares the radius of the circle, so a circle of radius 1e-3 at tolerance 1e-6 is a touch in one and a crossing in the other. Evidence: research 83 §9. Earlier pin.

### `section-answered-in-another-form`

**Sections and coaxial pairs given as general curves.** solidcore answers coincident planes, cones cut through the apex and coaxial cones with a general result. It also splits at seams and leaves out pieces outside the extent in other ways. scx names the exact case. Evidence: `pin_defects::ssi_section_by_plane`, `ssi_coaxial`; research 63 §5.6 and §5.7, with counts. Current pin (counts from an earlier one).

### `spline-limits-narrower`

**What a spline may be.** solidcore refuses unclamped ends, degrees above 17 or 18, weights outside [1e-3, 100], evaluation at a domain's ends or corners, splits outside [0, 1], and Bernstein indices or parameters out of range. scx takes them. Evidence: `pin_defects::nurbs_surface_new`, `nurbs_surface_point`, `nurbs_surface_jet`, `nurbs_surface_jet4`, `nurbs_surface_eval_many`, `nurbs_surface_eval_grid`, `nurbs_point`, `nurbs_binomial`, `nurbs_bernstein`, `nurbs_bezier_split`; research 63 §2.7. Current pin.

### `rounding-of-spline-derivatives`

**The last digits of spline derivatives and enclosures.** The two sum in different orders, and solidcore's sums about the origin carry more rounding. scx's enclosures are tighter; both contain the truth. Evidence: `pin_defects::nurbs_derivs`, `curve_nurbs_jet`, `nurbs_surface_enclose_over`, `nurbs_surface_enclose_over4`, `nurbs_surface_enclose_point`, `nurbs_surface_enclose_piece`. Current pin.

### `reversed-surface-domain`

**The domain of a reversed spline surface.** solidcore reflects about the sum of the domain's ends and scx negates the parameter. The surface is the same. Evidence: `pin_defects::nurbs_surface_reversed`; research 63 §3.9. Current pin.

### `ellipse-parameter-at-seam`

**The parameter of a point on an ellipse's seam.** It may be 0 in one and a full turn in the other, or differ in the last digit (57 inputs). Evidence: `pin_defects::curve_ellipse_invert_on`. Current pin.

### `empty-polygon-area`

**The area of a polygon with no points.** solidcore fails and scx answers 0. Evidence: `pin_defects::gu_polygon_area`. Current pin.

### `part21-hex-case`

**The case of binary values in a STEP file.** solidcore keeps lower-case digits and scx writes them in upper case. Evidence: `pin_defects::p21_lower_hex`. Current pin.

### `unbounded-cylinder-height-precision`

**Heights on an unbounded cylinder or cone.** solidcore's surface runs over [−1234567, 1234567], and loses about 1e-10 in height. That is a limit of its precision, not a wrong answer. Evidence: research 63 §4.6. Earlier pin.

### `polygon-cell-pitch`

**The pitch of a grid of odd-sided polygon cells.** solidcore spaces them by width plus web, wider than one web between neighbours needs, so fewer cells fit (22 of 240 inputs). scx uses the exact pitch. Evidence: `t_cell_grid.rs`; research 86, IN9 and IN11. Earlier pin; solidcore has since moved this code out of the kernel.

### `edge-tolerance-depends-on-routine`

**An edge's tolerance depends on which routine made its trim.** The same edge gets 3.8597e-5 or 4.1805e-5. Both cover the gap. Evidence: [issues-as-filed/g-trim-raise-depends-on-caller.md](research/issues-as-filed/g-trim-raise-depends-on-caller.md). Earlier pin.

### `cliff-overflow-round-into-wall-refused`

**A convex round over a cliff whose rail runs on into a wall is refused, though its own rule builds it.** The stepped bar of WR-631 is the profile (0,0) (10,0) (10,5) (7,5) (7,10) (0,10) swept 20. Its convex edge at (10, 5) rounded by 4 runs past the 3 wide step, and its rail there would run on under the wall at x = 7. solidcore refuses it (`RoundIntoMaterial`). Its cliff overflow builds the same kind of round where the rail stays clear (radius 6 at (10, 0), radius 2 here): the body less the corner region outside the ball's circle, clipped to the faces. scx applies that rule here too and builds the body less the region `{0 <= u <= 3, 0 <= v <= 4}` outside the circle, trimmed at the wall: volume `1700 - 20 * 3.3915630998811643 = 1632.1687380023768`, the closed form of the pin's own `removed_area`. The concave round of 8 at the step's foot (7, 5) is refused by both: the ball rolled on the step's rim has its foot above the wall's top (scx `RollWhy::OffFace`). Evidence: `crates/scx-blend/tests/rails_off_faces.rs` (`the_stepped_bar_overflows_as_the_pin_builds`, `a_concave_round_past_both_rims_is_refused`); research 88, "blend-solver port slice 1 as built" and "slice 2". The same holds where the wall stands on the face as a boss astride the round's contact line (row PF1559): the 40 x 30 x 20 block with a 4 x 4 x 5 box boss at (18, 6, 20), its front top edge rounded 8. In the edge's middle the rail on the top (y 8) lies under the boss, off the top there. solidcore refuses it (`TooLarge`, 5.99, `RunsIntoMaterial`, its `!on_face` judgement in `rails_fit_their_faces_judged`: the top's edge nearest the rail's foot is the boss's concave foot). scx builds it by the same cliff-overflow rule, the round as if the boss were not there with the boss standing whole over it: the block less its round plus the boss's 80, 13 faces (`crates/scx-blend/tests/keep_features.rs`, `a_boss_astride_the_contact_line_stands_whole_over_the_round`). A wall whose foot crosses the rail partway along the edge (`Overflow::Leaves`, a boss's foot circle) stays refused as solidcore refuses it (PF1375). Current pin.

### `step-round-past-its-face-at-a-reflex-corner-refused`

**A round wider than the face it rolls on, meeting a smaller round at a reflex corner, is refused, though the body has a closed form.** The part is the step of `mixed_setback.rs`, the profile (0,0) (30,0) (30,10) (15,10) (15,20) (0,20) swept 20. Its long convex edge at (30, 10) is rounded 12, past the 10 high face below it, and its upright edge at (15, 15) is rounded 1; the concave edge between them stays sharp. solidcore refuses it (`Vertex Computation Failure`, read for row PF933). It builds the same corner where the round fits, and it builds the sloped basin's uneven corner of two unequal rounds, one wider than its strip, by crossing the two sheets. scx crosses them here too and builds the closed form: the step less each round's strip, the long round's cut at the slab's floor, less their overlap in the reflex quadrant, `8533.937672787` (`step_past_truth`). A refusal by solidcore is not a bug where it does not claim the input. This one is listed because scx answers differently on purpose. Evidence: `crates/scx-blend/tests/unequal_turn.rs` (`a_round_past_its_face_beside_a_reflex_angle_is_creased_to_the_closed_form`); research 88, "area-blend-cases4 slice 1 as built". Current pin (not re-read at 303f928276).

### `fin-top-round-refused-at-seam-section`

**A fin top's round of 0.93 on a tube whose seam lies in the fin's side is refused, though it has a closed form.** The part is #19476's tube of radius 10 with a fin 0.62 thick at y = -0.62 to 0, rooted by rounds of 1. Its fin top's edge against the tube is rounded. solidcore builds radii 0.5, 0.85 and 1, but refuses 0.93 (`TooLarge`, `RailLeavesFace`). Its own test says why: the rail leaves the fin's top at the section through the vertex where the tube's seam splits the edge, and solidcore's closed-rail check then reads the off-face run as wrapping past both ends. The seam is a choice of representation, not of shape. scx's tube has no seam edge there, so scx builds the round. Its volume meets the test's closed form (`fin_top_round_volume`, the ball's section integrated over the fin's top between the root rounds) to 1e-6 relative. A refusal by solidcore is not a bug where it does not claim the input. This one is listed because scx answers differently on purpose. Evidence: `crates/scx-difftest/tests/diff/t_blend_replay.rs` (`tangent_rollover.rs::a_fin_top_round_whose_seam_lies_in_the_fin_s_side_stays_refused_at_0_93`, judged against the closed form); pin `solidcore-ops/tests/tangent_rollover.rs`; row PF1054, closed as not needed. Current pin.

### `pin-extension-from-stored-extent`

**The feature executive refuses a round's removal when its extension distance (`set_base_ext_dist`) is 0 or 0.001, though the distance only sizes the surfaces it extends while it builds the patch.** The body is the 10 x 10 x 10 box with one edge rounded 8 (`box_with_large_fillet`), and its round is taken off. The distance is not a limit on the result: the pin builds the cube (1000) at 1e-9, 0.5, 10 and 1e6, and at the automatic distance (negative: twice the loop's box). At 0 it refuses the distance as not positive. At 0.001 it refuses `ExtensionWithinTolerance`, naming an identity radius of 0.00238, because the planes' stored extents end at the round's old edge. The truth at every distance is the cube, 1000. No production caller sets the distance. scx has no counterpart: its neighbours run on as far as the gap needs (`Feature::within` is a limit on the result, which the pin doesn't have). It builds 1000 for all of these. The slug's name is from a first reading, which took the distance for a reach from the stored extents (ruling 12-05, revised). Evidence: the pin's golden scripts `generated.json` `ext_dist_*`, replayed in `t_defeature_replay` (0 and 0.001 `match-truth`, the rest `match-pin`); research 88, "blend-misc10 port slice 2 as built". Current pin.

### `pin-every-face-empty-base`

**Taking every face of a body off returns an empty base in solidcore and a refusal in scx.** The pin's `FeatureExecutive` makes a feature of all of a body's faces (named, or reached from a seed across an empty loop), and returns Ok with base volume 0 and the whole body as the feature. scx refuses with `LocalRefusal::EveryFace`: no neighbour is left to close the gap. Ruled 12-05 (bm10 Q2). Evidence: the pin's golden scripts `all_faces_defillet`, `all_faces_filleted_box` and `empty_edges_defillet`, replayed in `t_defeature_replay` (`refused-on-purpose`). Current pin.

### `tangent-strip-removal-refused`

**Removing the 2 mm flat beside an r = 8 round on a 10 mm box is refused, though the round's cylinder runs on and closes the gap.** The body is `box_with_large_fillet`. Its top strip (pin face 1) is refused `TangentNeighbours` ("faces along the loop meet only tangentially"). Its side strip (pin face 3) is refused `NotEnclosed` (extended by 20). In both, the round's cylinder, centred 8 in from the two strips' planes, run on past the tangent line meets the far plane (x = 0, or z = 0) 9.746 from the axis line's foot. The healed body has volume 10 (20 + F(8) - F(-2)) = 860.9721731439804, with F(u) = (u sqrt(64 - u^2) + 64 asin(u / 8)) / 2. scx builds both at that volume (`t_defeature_replay`, `match-truth`). Evidence: research 88, "blend-misc10 port slice 1 as built". Current pin.

### `groove-own-patch-past-seam-refused`

**A groove about a drum's top rim taken off, its wall rim closed by its own patch (`FromOtherBrep`) and the top run on (`ExtendSurface`), is refused `NotEnclosed` once the tube's centre sits below the top, though the band round the tube meets the top's plane.** The body is a cylinder of radius 8 and height 10 less a torus of tube 2 about the axis, its centre circle at radius 8 and height zt. The band runs from the wall rim (radius 8, height zt - 2) outward round the tube and meets the top's plane z = 10 at radius 8 + sqrt(4 - (10 - zt)^2); the top grown out to that circle closes it. The pin (ba1011fe0d) builds zt = 10.5, 10.2 and 10 (2129.398982, 2162.7106008, 2185.288129534044, matching the closed form), and refuses zt = 9.8, 9.5 and 9 (`NotEnclosed`, extended by 24.04, 24.25 and 25.07): there the band passes the torus's outer equator, its `v` seam, before it meets the plane. Truth by Pappus: the drum plus the tube's section right of the wall and below the top, 640 pi + 2 pi (8 A - M), with c = 10 - zt, A = (c / 2) sqrt(4 - c^2) + 2 asin(c / 2) + pi and M = -((4c - c^3 / 3) + 16 / 3) / 2: 2207.8656582919616, 2241.1772770675343 and 2292.97637747797. scx builds all six at the closed form (`crates/scx-local/tests/defeature.rs`, `a_groove_s_wall_rim_closed_by_its_own_patch_meets_the_top_run_on`). The same holds on a cone frustum's wall (radius 9 at the foot to 7 at the top of 10, or 7 to 9, the tube's centre on the wall's line at zt = 9.5): the pin refuses `NotEnclosed` (extended by 20.65 and 27.85) and builds zt = 10; scx builds both at the closed form (`a_cone_groove_s_wall_rim_closed_by_its_own_patch_meets_the_top_run_on`). Evidence: research 88, "ledger-local-12 slice 2 as built" and "ledger-local-13 slice 1 as built". Current pin.

### `draft-out-floating-boss-touches`

**A cylinder's side drafted out under a floating boss leaves two pieces that touch over a face, which is no solid.** The part is a cylinder r 20 x 60 with its top edge rounded r 2, and a boss r 2.4 x 4.8 standing on the top's plane at rho 21 or 22.3. The boss already floats in the input: the round lies 0.09 under its foot at rho 18.6. Drafting the side out 3 degrees makes the top's radius 23.14, and the drafted top's flat runs to rho 21.04, under the boss's foot. solidcore returns the drafted cylinder and the boss as two pieces sharing that face (87822.857883312, 7 faces). The truth is one piece, with the boss fused onto the top (same volume). Leaning in, the flat ends at rho 14.96 and two separate pieces is the truth; both kernels build that. scx refuses the out case (`DraftRefusal::BreaksThrough`). Building the fused body is PF1254 (post-parity). Evidence: `crates/scx-offset/tests/draft_standing.rs` (`a_boss_over_the_side_itself_stays_while_the_side_drafts_in`); research 88, "offset-finish6 slice 2 as built"; row PF737. Current pin.

### `chamfer-corner-together-fill`

**A peg's front edge and concave arc chamfered in one call: solidcore fills the corner with one patch, scx chamfers the front edge first.** The rig case `fillets/report-peg-front-and-concave-chamfers-together-d2` chamfers by 2, in one call, a peg's convex front edge and the concave arc it turns over into. At pin 303f928276 solidcore fills the corner with a 3 x 2 Mixed patch: 9383.373306226, its own check clean (SolidCraft's rig measured 9383.4507; the pin's own test of the case asserts no volume). The same pin chamfering the two edges in turn gives 9374.142832688 front edge first and 9393.032555629 arc first. scx builds the front edge first and the arc on what it leaves: 9374.142833, the pin's own sequential answer and the closed form of that solid (the plane bevel and the cone bevel cut by the front bevel's plane, integrated apart from both kernels: 9374.14282). solidcore's patch keeps about 9.3 mm³ of the concave bevel above the front bevel's plane (the body less the front bevel and the uncut concave bevel is 9383.455). Chamfering "together" has no unique truth, so neither answer is wrong; scx's is one the pin itself gives. The rig line lands `built allowed PF1480` (`t_rig`'s `ALLOWED`). Evidence: `crates/scx-blend/tests/rails_cross.rs`, `the_peg_s_front_edge_and_concave_arc_in_one_chamfer_are_the_edges_chamfered_one_at_a_time`; research 88, "swap-misc5 slice 1 as built"; ruled 12-06 (PF1480). Seen at pin 303f928276.

### `check-passes-non-manifold-vertex`

**solidcore's full check passes a body whose faces round a vertex fall into two pieces; scx's names the vertex.** SolidCraft builds such parts on purpose: two blocks joined only at a corner point (`fillets/cov-chamfer-concave-edge-through-up-down-joined-squares`, body `b12`, vertex at (0, 0, 0); `shell/cov-shell-up-down-joined-squares-open-at-a-side-wall`, `b15`), and a hole whose rim touches the bottom face, so the material between them has no thickness at two points (`fillets/1390-chamfer-hole-rim-touching-bottom`, `b13`, vertices at (10, 0, 0) and (10, 20, 0)). A third kind (check2, PF1488 shell/offset): two pins overlapping by 2.5e-6, under the record's 3e-5 tolerance, so their rims meet in one vertex (`shell/24992-offset-face-past-two-pins-overlapping-by-a-hair`, `b17`, vertex at (1.5, 2.5e-6, -0.14); the offset's result keeps it). Truth, from the records alone: walking the corners of the faces at each of those vertices (each loop's use ending there and the next use) gives two separate cycles, three faces in each, so the boundary there is two cones meeting at a point, not one disc. solidcore: `check(All)` is valid (it has no vertex-manifold test). scx: `scx_check` at every scope lists `Finding::VertexNotManifold { pieces: 2 }`. The contract already allows such a vertex where contacts are allowed (PINCHED POLE ruling, 12-06). Neither answer is wrong about the solid; SolidCraft's feature check must not fail on this finding alone (PF1488 mapping). A fourth body: the touching sew (`sew_touching`) of a 10 x 6 x 2 plate whose triangular cut-out (0, 3) (2, 3.5) (2, 2.5) touches the outline's side x = 0 at its corner, so the plate touches itself along the line x = 0, y = 3 (four walls on one edge). solidcore builds it with each cap one loop through the corner twice, the line two edges sharing both end vertices, and its check passes it; scx's check finds VertexNotManifold { pieces: 2 } at (0, 3, 0) and (0, 3, 2). scx's sew (since PF1548) makes the line one radial edge of four fins with one vertex at each end, which scx's check admits under `Contacts::Radial` and the default contract refuses as a non-manifold edge, naming it; it no longer gives the pin's two edges (it refused `SewFault::Pinch` before, coordinator ruling 12-06 SEW: A SOLID THAT TOUCHES ITSELF ALONG A LINE; `scx-make tests/sew.rs` `a_cut_out_touching_the_outline_at_a_corner_closes_on_a_radial_edge`, volume 118). The same holds for a ring of blocks whose ends touch along a line (`a_contact_line_whose_ends_meet_other_walls_closes_on_a_radial_edge`, volume 20), where the pin splits the line's ends into two coincident vertices each. The Boolean union of two cubes touching only at a corner (0..10 cubed and 10..20 cubed, SolidCraft's `cubes_touching_along_an_edge_or_at_a_vertex_unite_into_two_solids`, PF3050) is the same: solidcore splits the corner into one vertex per cube (24 edges) and its check passes; scx keeps one shared vertex (04 D5/BO7), and its Full check lists exactly that `VertexNotManifold { pieces: 2 }` (`crates/scx-boolean/tests/sc_b8/history.rs` `cubes_touching_at_a_vertex_unite_into_two_solids`). The pin's two coincident vertices would fail scx's Full check another way (vertex clearance; shells touching where no record holds the contact). Evidence: research 88, "check1 slice 1 as built" (PF1499), "surfacing3 slice 1 as built" (KC-24) and "surfacing5 slice 1 as built" (PF1548). Current pin.

### `delete-reach-from-old-face`

**A neighbour given a reach when faces are deleted (`delete_faces_within`, the pin's extension distance): solidcore lets the neighbour's surface run on by the reach past its sides, scx asks that every point the face grows to lie within the reach of the face as it stood.** Two bodies show it. (1) A 40 x 20 x 10 block with a notch (14, 0) (30, 3) (26, 0) leaning past its far mouth, its two walls deleted, the top given a reach: the farthest point of the mouth line from the top's old edges, each over its own stretch, is where the distance to the long wall k (x - 14), with k = 3 / sqrt(265), equals the distance 26 - x to the far mouth's corner, 26 - (26 + 14k) / (1 + k) = 1.867. The short wall's line run on past (26, 0) passes nearer, 0.6 (26 - x) = 1.69. (2) A cylinder r 20 x 60 with its top rim rounded r 2, bitten by a hole r 2 at (17, 0), the round deleted: the hole cuts the old top back to r 18 at x0 = 609/34, so the new rim's point (20, 0) lies sqrt((20 - x0)^2 + 18^2 - x0^2) = 2.744 from the old top, where the round's rail circle run on through the bite gives 2.
- The truth for "grows at most d" is the distance from the face as it stood, the closed forms above (1.867 and 2.744).
- solidcore extends the neighbour's surface past its sides by the reach (`ext_surface_rebuild`), so what it takes as enough follows the surface and the edges' curves run on, not the old face. scx before PF1527 read the old edges unbounded, the same kind of measure: 1.69 for the notch (a reach of 1.77 was accepted while the top grows 1.867) and 2 for the bitten top. The pin itself was not probed on these two bodies.
- scx (row `PF1527`) measures each grown part against every edge of the face's old boundary over its own interval (`scx_local::delete::farthest`, `Curve::foot_within`): the notch refuses 1.77 naming 1.867 and builds at 1.9; the bitten top refuses 2.5 naming 2.744 and builds at 2.75 (`scx-local tests/delete.rs` `a_skewed_notch_s_cap_grows_as_far_as_its_bounded_edges_say`, `a_bitten_rim_round_s_faces_grow_within_their_reach`).

Evidence: the two closed forms; research 88, "defeature6 slice 3 as built"; ruled 12-06 (PF1527, option a). Current pin.
### `strip-refused-above-resolution`

**A blend that leaves a strip of the body over the resolution but within solidcore's sheet and body tolerances together is refused as `StripBelowResolution` in solidcore, and built in scx.** The body is the pin's bridged block (`issue_2404_build_near_size_bound.rs`): a 20 x 4 x 10 block less the slot `8 <= x <= 12, z <= 9`, its top front edge chamfered `s` just under the bound 5, which leaves a strip of the bridge's back `5 - s` high.
- The truth is the pin test's closed form of the chamfer (the plane `y + (10 - z) = s` over the 16 of full section and the 4 of bridge), one solid.
- The pin refuses `s = 5 - 7e-5`, `5 - 5e-5` and `5 - 3e-5` (its `a_chamfer_leaving_a_strip_below_resolution_is_refused_with_the_size_that_keeps_it`), and the round at 1.2e-4, 1e-4 and 7e-5 under its bound `5 + 2 sqrt 2`: its window is the sheet vertex's and body vertex's tolerances together (5e-5 for the chamfer).
- scx's resolution is 1e-5: those strips are 2.1e-5 to 7e-5 high, so scx builds each chamfer to the closed form within 1e-9 and each round as one solid that passes its check (`crates/scx-blend/tests/strip_below_resolution.rs`). Strips within the resolution (1e-5 under and less) are refused by both, by name, with the pin's fit.

Evidence: the pin's own tests at the current pin; research 88, "blend-port1 port slice 1 as built".
### `one-torus-cut-twice-kept-as-two-faces`

**Two sweep cuts whose walls are pieces of one torus, meeting along a line with no crease, leave two faces in solidcore and one in scx.** The body is the pin's `cusp_block` (#15049, #22569, solidcore-ops `tests/boolean.rs`): its cut 2 subtracts two curved triangles, each bounded by an arc of the circle of radius 30 about the origin in the plane y = 0, swept along the top arc (radius 86 about the x-parallel axis through (0, 0, -56)). The two arcs are pieces of one circle meeting at its top, the cusp (0, 0, 30), so the tools' walls are pieces of one torus (major radius 56, minor 30, that axis) meeting along its outer equator, where the block's top cylinder (radius 86 about the same axis) touches it and is cut away on both sides.
- The truth: the two pieces are one surface, so the line between them is no crease (the same normal from both sides at every point); either answer is a valid solid of the same volume.
- solidcore keeps the two pieces as two faces with an edge down the equator: 9 faces, 19 edges, 12 vertices after cut 2, and 8, 17, 11 after cut 3's two tools.
- scx's boolean leaves one face of the torus there: 8, 17, 11 after cut 2 and 7, 15, 10 after cut 3, in both orders, at the closed-form volume (cut 3 removes its tools' volumes to 1e-9 relative).

Evidence: the construction above; `crates/scx-rig/tests/ops.rs`, `a_cusp_blocks_second_cut_touches_its_back_arc_at_the_cusp` and `a_cusp_swept_onto_a_coaxial_cylinder_cuts_without_noise`; research 88, "cusp1 port slice 1 as built" (row `PF1621`). Current pin.

### `sub-resolution-wall-pinched-to-four-fins`

**A cut that leaves a wall thinner than the resolution between two voids along a line: solidcore closes the wall into an edge of four fins, so the body touches itself there; scx refuses it (`ThinnerThanResolution`).**

Since PF2786/PF2787 (Brett's sub-resolution ruling 12-10), where the pinch is a plane and a cylinder along it, or a plane and a sphere, and each tangent line ends on the rim of the plane's face, scx opens the wall instead: a mouth where the surfaces part by the zone, its area recorded (`Removed { how: Opened }`) and named in a `FeatureRemoved` warning. The result is a manifold solid. solidcore closes the same wall into four fins, or keeps a ball's touch on a face from inside as a point contact (the T12 recipe `seam-box-minus-sphere`: two shells where truth has one, the area `6 pi (4 r z - z^2)` larger at the zone `z`; `pin_defects::slice`). Tests: `crates/scx-boolean/tests/thin_at_the_zone.rs`, `crates/scx-make/tests/pinched_prism_truth.rs`, `crates/scx-prismatic/tests/contacts.rs`, `crates/scx-step/tests/write.rs`. Since PF2887 the same holds where a tangent line ends inside a face, at the quadric's end rim (a rod lying in a block, a cavity touching a block's side, a hole whose flat end touches a bore): the mouth closes on the rim, whose arc between its lines lies within the zone of the plane (tests: `thin_at_the_zone.rs`, `drum.rs`, `ops_cases.rs`, `src/tests/tangent.rs`). Where the touch is exact and opening would leave two solids that share nothing (a trough touching a block's bottom along its whole length, `pf48_49.rs`; a disc tangent to a block's back or a hole tangent to a plate's side from inside, `tp_kernel_contact.rs`, `sc_b9_bores.rs`, `sc_b12_pinch.rs`), the line is no wall: since PF3057 (ruling B, 12-12) scx builds the two solids at an edge of four fins, as solidcore does (no difference). A split by a touch within the resolution but not exact is still refused `ThinnerThanResolution` (ruling (c)). The inputs below whose pinch is of another kind are still refused or closed as described.

- Input: the pin's #24264 sweep (its `a_cut_whose_tool_corner_lies_on_a_rim_leaves_a_valid_body`). A cone wall, the profile (4, 0) (12, 8) (12, 9) (4, 1) turned a whole turn about z, less a 3 square prism standing on z, turned 45 degrees, with a corner at radius `4 + d` on the 45 degree ray, one side along the ray and the other square to it. For `d` = 1e-10, 1e-9, 1e-7, 3e-7 and 1e-6 the side square to the ray is tangent to the circle of radius `4 + d`, so it passes `d` outside the wall's bore (the cylinder r = 4).
- Truth: between the tool's corner and the bore the wall is `d` thick at the corner line and thickens away from it, so the exact body is one manifold solid of volume `128 pi - 9` to within the lens under the rim (under 1e-7). By construction.
- solidcore: builds each one with the volume `128 pi - 9` to 1.2e-13, and its check at Level 2 passes, but the body is not a closed manifold (`brep_is_closed_manifold` false, `brep_is_closed_touching_solids` true; 9 faces, 22 edges), the same body it builds for `d` = 0, where the corner lies on the bore. The wall is closed into an edge of four fins along the corner line. At `d` = 1e-3 it builds the manifold body (8 faces, 20 edges).
- scx: refuses each one `ThinnerThanResolution`, under the PF506 ruling (docs/04, 12-03): a wall thinner than the resolution pinched to a tangent edge between two voids is refused, not returned as a body touching itself where the exact one is a manifold wall. A finer resolution builds it. `d` = 0 and every corner inside the rim build `128 pi - 9`, as in solidcore. The same ruling covers brep-bench `tangent/bore-a-micron-from-the-wall`.

Evidence: a probe of the current pin on the input above (12-06); `crates/scx-make/tests/revolve_sheet_tp.rs`, `a_cut_whose_tool_corner_lies_on_a_cone_walls_rim_leaves_its_volume`; research 88, "boolean port slice 6 as built" and "boolean52 slice 1 as built". Seen at pin `303f928276`.
- Second input (PF2232, pin test `parallel_holes_a_hair_less_than_tangent_cut_as_touching`, the pin's #15429 drill case): a 20 x 20 x 10 plate cut twice by holes of radius 2.5. Two through holes along z whose axes are 5 + 1e-9 apart leave a wall 1e-9 thick between them along the line where they nearly touch; a drill along y (wall then a 118 degree point) whose axis is 2.5 + e above the plate's bottom face (e = 1e-9, 2.3e-9, 1e-8, 1e-7) leaves a wall e thick between its bore and the outside, cut after a first drill 5 - e from it (the bores overlapping) the same wall remains; at e = -1e-9 (the drill 1e-9 through the bottom face, 5 + 1e-9 from the first) the wall lies between the two bores instead. Truth: each body is one manifold solid of the closed-form volume (plate less the holes' volumes plus the lens they share), with a wall e thick at the line, by construction. solidcore: builds each as the body touching itself along that line (counts [8, 22, 14] for the holes, [12, 27, 16] for the drills, the same as for a wall of 0), as its test asserts. scx: refuses each one `ThinnerThanResolution` (12 calls of the captured test: pt-233acf00, 31242ea6, 44f247c1, 601b3b67, 7a1b27de, 82f01eb7, 95205ef0, 9ebf1bde, ade27c58, c1224742, d3bc42d0, de706a0f), under the same ruling; holes that overlap by e (no wall) build as in solidcore. Seen at pin `ba1011fe0d` (`booleans_pin_tests`).
- Third input (PF2682, SolidCraft's `a_round_hole_touching_a_walls_end_at_a_closed_corner_stays_a_hole_of_the_wall`): a radius 4 hole through a sheet wall, meant tangent to the wall's end, stops 3.0e-10 short of it in float. solidcore builds the body touching itself, and scx refuses it, as above. A hole on the end or past it by less than the zone builds the touching body in both. Evidence: `crates/scx-boolean/tests/thin_at_the_zone.rs`.
- Fourth input (PF2858): a 2.5 thick plate with a radius 1.5 pilot hole, less a counterbore ring (radius 3, 1 deep) whose bore, radius `1.5 + w`, leans `a` radians from `(w, 0, 1)` on the hole's axis. The plate keeps a crescent between the walls, `0.5 a + w` thick at most at the floor and `1.5 a + w` at the top. At `a` = 8e-6 (`w` = 0 and 2e-6) and 1.5e-5 (`w` = 0) the crescent is thinner than the resolution at the floor and past it at the top. Truth: one manifold solid that keeps the crescent (closed form: the level cuts' crescent areas over the height, 3 a for `w` = 0). solidcore: builds each, the crescent kept (2.400e-5, 3.942e-5, 4.500e-5), its check at Level 2 passing. scx: refuses each one `ThinnerThanResolution`: the floor's rim lies within the zone of the hole's wall all round, the crescent there a wall between the hole and the counterbore pinched to the rim; opening its thin part would cut off the part past the resolution (Brett's sub-resolution ruling (b), (c)). Past the resolution everywhere (`a` = 3e-5, or 1.5e-5 with `w` = a / 4) both build, at the same volume. Evidence: `crates/scx-boolean/tests/tilted_bore.rs`; a probe of the pin at `ba1011fe0d`.

### `wall-round-just-past-face-end-carried`

**A round on a wall's foot whose contact on the top falls less than about 0.09 mm past the top's sharp end: the pin carries the top on and cuts the round off at the end; scx rolls the ball on the end, as the pin itself does from about 0.09 mm on.**

- Input: SolidCraft's `walled_plate` (plate 30 x 10 x 20, a wall rising from (20, 10) at 90 or 120 degrees to the top), the inside edge rounded with `r = c tan(wedge / 2)`, so the contact on the top lies `c` from the edge and `e = c - 10` past the top's end at x 30. The pin's test `a_blend_in_a_wedge_up_to_square_runs_on_past_its_face` (and the 120 degree one) takes `c` 10.01, 10.02 and 12.
- Truth: a constant-radius round's ball touches both faces. With the top ending at x 30 the ball cannot touch the top past it, so it rolls on the end (30, 10): its circle is tangent to the wall and passes through the end. That body's section is the pin test's own `wall_round_on_the_tops_end`, at every `e > 0`. By construction.
- Pin: at `c` 10.01 and 10.02 SMLib refuses the plain round as too large: the ball on the end lies within its 0.5 degree angle tolerance of the top's normal. The application layer (`fillet_removing`, SolidCraft's carry-a-blend-past-a-flat-face policy, KC-13) then carries the top on and cuts the full tangent round at x 30, leaving a lip about `e² / 2r` (about 5e-6) high. Its section is short of the rolled one by about `e² / 2` (10 e² mm3 over the 20 mm wall: 1e-3 at 10.01, 0.1 at 10.1). At `c` 12 (`e` 2) the pin rolls the ball on the end, so its answer jumps at about `e` 0.09, where the ball leaves the tolerance.
- scx: rolls the ball on the end at every `e > 0` (90 degrees, `c` 10.01: 430.06151 added; 120 degrees: 323.15372), and matches the pin's `wall_round_on_the_tops_end` closed form to 1e-12 at `c` 12. The carry-on is SolidCraft policy and stays in SolidCraft (12-06 SWAP-ADAPTER ruling, PF1520); row `PF1798` closed by design (12-07).

Evidence: the pin test above and its two closed forms (current pin, `303f928276`, `crates/kernel/src/blend.rs`); scx runs on the same bodies, and both closed forms re-derived independently (12-07).

### `pin-round-refuses-past-trace-domain`

**A round wider than both its faces: solidcore builds it while the ball's contacts lie within its trace's grown domain and refuses it from there on, though the geometry does not change; scx builds every size.**

- Input: the bar 1 x 1 x 10 (`create_linear_sweep` of the unit square, 10 along z), one long edge, at (1, 1), rounded `r`. Both faces are 1 wide, so from `r` 1 on each contact lies off its face.
- Truth: the round's section is the square less what lies outside the ball's circle, centre `(1 - r, 1 - r)`, radius `r`, so the body is 10 times the area of the square inside that circle (the pin's own answer at `r` 1.5 and 1.9). Integrated in closed form along x: 5.4540604019, 3.5787480748, 3.1514674363 and 0.2889860953 at `r` 1.5, 1.9, 2 and 3.
- Pin (303f928276, probe): builds 5.454060401859 at 1.5 and 3.578748074771 at 1.9. From 2 on (2, 2.1, 2.2, 2.5, 3) it refuses `NoRoom(RailLeavesFace)` (`edge_refusals::untraced_round_leaves_its_face`), caused by `fillet_solver::p4` `NoTracePoints`. The trace runs only on the base surfaces' natural domains, grown by `surface_extension_factor` (0.5) times their size plus the fork's WR-609 reach (`setup_offset_extension`, `trace_reach::reaching_extension`). Once the contact `(1, 1 - r)` leaves that grown domain, no section is found. The cap, not the geometry, makes it refuse.
- scx: builds a valid solid at the closed form at every size (3.151467436277 at 2 and 0.288986095348 at 3). Row `PF1968` closed as scx-better (12-07).
- The same on a quarter washer (radii 9 to 10, a quarter turn, 1 thick), its outer top arc rounded `r`. The truth is the washer inside the ball's torus, by Pappus: 10.2317025728, 8.0104230780, 4.5865547223 and 0.4121825522 at `r` 1.2, 1.5, 2 and 3. The pin builds 10.231702572763442 and 8.01042307801801 at 1.2 and 1.5, and refuses at 2 and 3. scx builds all four at the truth (row `PF1967`).

Evidence: scx-blend tests/rails_off_faces.rs `a_round_wider_than_both_faces_is_the_bar_inside_its_ball_past_the_pins_trace_domain` and `a_quarter_washer_s_arc_rounded_wider_than_both_faces_keeps_it_inside_the_torus`; research 88, "ledger-blend-49 port slice 1 as built".

### `mitre-rails-cross-behind-refused`

**Two rounds of unequal radii, mitred where their edges meet at an obtuse corner, are refused when their rails cross behind the vertex along one of them, though the turn is valid.**

- Input: a block whose top T has a 135 degree corner. The vertex is (0, 0, 2). Its wall W is x = 0, its wall C runs from the vertex along (1, -1)/sqrt 2, and a face F cuts the corner below it (`end_face_mitre::obtuse_block`). The top's edge along y is rounded r, the edge along C is rounded q = 0.25, and the turn is mitred.
- Truth: on T, the first round's rail is the line x = r and the second's is (x + y)/sqrt 2 = q. They cross behind the vertex along the first rail when r > sqrt 2 q (0.354), and along the second when r < q / sqrt 2 (0.177). That crossing still lies on T, and the crease between the two rounds runs from it. Each round is a cylinder whose axis is the ball's centre line, at its radius from T and from its wall. At r = q the crease lies on the walls' bisector plane and the volume has a closed form (`taken_obtuse`).
- Pin: by its source, refuses r 0.1 and 0.5 with `EndFaceMitreRailsDoNotCrossAhead` (`fillet_geom::p2::crossings_ahead`). This is a check on where the second-order rails cross, not a limit of the geometry.
- scx: builds every r in 0.1, 0.25, 0.3, 0.33 and 0.5. Each result is a solid under the full check and the contract, and the volume taken grows with r. Each round is a cylinder of its radius with its axis on the ball's centre line, to 1e-9. Every edge lies on both its faces' surfaces at 17 points: to 1e-9, or for the marched crease within its recorded accuracy (largest miss 9.6e-8). At r = q = 0.25 and 0.5, the volume matches the closed form to 1e-9 of the body. Ruling 12-07: valid input never becomes a refusal, so the refusal is not ported.

Evidence: `crates/scx-blend/tests/end_face_mitre.rs` (`unequal_rounds_whose_rails_cross_behind_the_vertex_build_true`, `equal_rounds_at_an_obtuse_cut_corner_mitre_on_the_bisector`). The pin's refusal is read from the current pin source (`303f928276`), not run.

### `split-ruling-chamfer-one-cone-face`

**An equal chamfer on both pieces of a ruling split in two: solidcore keeps the split and leaves two cone faces; scx takes the split out first, as both do for a round, and leaves one.**

- Input: the profile (0, 0), (5, 0), (7.5, 5), (10, 10), (0, 10) revolved 0.4 about y, so the slanted side is one cone written as two faces split at (7.5, 5); both pieces of the ruling chamfered equally by 1, 1.5 and 2.
- Truth: the two cone faces are one surface and the two edges one line, so the chamfer is the chamfer of the unsplit ruling: the same body as the profile without (7.5, 5) chamfered on its one edge.
- Pin (303f928276, probe): builds all three with 8 faces, at 109.609847832632, 98.338571099303 and 79.664758226995, the one-ruling volumes; at 2 its own check fails. It takes splits out for rounds only.
- scx: takes the split out for equal chamfers too where the chain is collinear pieces on one plane face beside one cone surface, decided before the build (ruling 12-07); the chamfer then meets one cone face. Same volumes to 1e-9, full check Solid at all three. Before, 1.5 and 2 were refused (the cone wall's region takes one edge).

Evidence: `crates/scx-blend/tests/cone_wall.rs` (`chamfers_leaving_a_split_ruling_build_the_whole_ruling_s`); research 88, "ledger-blend-51 slice 2 as built". Current pin.

### `g2-turn-refused`

**Two curvature-continuous rounds turning at a sharp edge: solidcore refuses them, with the mitre asked or left to Auto; scx builds the mitre, G2 on every rail.**

- Input: the block `[-20, 20]^3` (or `[0, 40]^3`), its two top edges that meet at a corner rounded `r` 2 with the order-2 section at the equal-area fullness, the upright edge there left sharp.
- Truth: the mitre is the block less both rounds' regions, each cut on the plane bisecting the turn, so it removes `2 A (40 - s)` (`A` the section's area, `s` its centroid's distance from the wall, both read from one round alone); the rounds' rails are G2 to the faces by the section's construction.
- Pin (303f928276, probe): `Blend::Curvature` at 2 refuses `NotSolid` under `Turn::Mitre` and `Turn::Auto`, and `CornerRefused` with a setback of 3 or 5 asked at the corner. `Blend::Round` builds the mitre at the closed form, 67.905624994.
- scx: builds the mitre at the closed form under Mitre (row `PF1971`) and Auto (row `PF1969`, ruling 12-07), no fill, every rail proved G2. Before PF1969, Auto took the n-sided setback fill, which is tangent only (a curvature jump of 3.35/mm at a seam under a G2 ask); a setback asked at such a turn is refused, as the pin refuses it.

Evidence: `crates/scx-blend/tests/g2_turn_mitre.rs`; research 88, "ledger-blend-51 slice 3 as built".

### `u-rim-roll-on-across-a-seam`

**A constant round along the whole rim of a U slot in a block rounded all over, where the ball rolls on from the slot's inner corner rounds onto the block's rounds across their smooth seams: solidcore refuses it; scx builds it.**

- Input (SolidCraft, row `PF2010`): the block `[-50, 50] x [-50, 50] x [0, 20]`, every edge rounded 10 (so each side is a half cylinder and each corner a half ball); the slot `x > -40, |y| < 40` cut through it; the slot's two inner corners at `x = -40` rounded 22; then the rim loop (14 edges, one tangent chain at 0.5 degrees, picked at `(45, -40, 18.66)`) rounded 2.
- Truth: every edge of the part that is not smooth is on that loop and every face's curvature radius is at least 10 (convex) or 22 (concave), so the rounded part is the part's opening by a ball of radius 2. Its removed volume, by an independent column integral of that opening (the eroded part is the square grown by 8 less the slot grown by 2; Richardson from grid steps 0.02 and 0.01, error under 0.01): 587.958. The part's volume is closed form, `19360 + 25480 pi / 3` = 46042.5936045.
- Pin (303f928276, probe, the same part and chain): refuses, `BlendFailed` 1001 (fillet executive: "Fillet Corner Error: Unable to Compute Geometry"), as for Brett's design. With the slot 79.8 or 79 wide (the walls just inside the block's round seams, leaving a top strip 0.1 or 0.5 wide) it refuses the same way; scx refuses those too (`TooLarge` at the strip), a gap of both kernels.
- scx: builds a Solid (full check clean) taking off 587.9631, 0.005 from the truth (row `PF2010`: at each inner corner end the kept rail reaches its own smooth seam exactly at the join, and the last piece joins the straight wall's run there). Main refused it `RollOn`.

Evidence: scx-blend tests/u_rim_roll_on.rs `brett_s_u_rim_round_takes_off_the_rolling_ball_s_volume`; research 88, "ledger-blend-63 slice 2 as built". Current pin.

### `near-coincident-conics-meet-not-overlap`

**Two conics closer than the resolution give their crossings as meets in scx and one overlap in solidcore.** Two ellipses of semi-axes 20 and 12, the second moved `1e-11` or `1e-13` along its major axis or turned `1e-12` about its centre, cross exactly at the ends of the minor axis; two circles of radius 20 whose centres are `1e-11` apart cross on the line square to the centres' offset; two circles tangent to within `2e-11` touch at one point. solidcore's `curve::crossings` (tolerance `1e-6` and `1e-9`) gives each pair one crossing at parameter 0, reading the pair as the same curve within its tolerance. scx's `scx_planar::crossings` gives the meets that hold the closed-form crossing parameters (one simple meet at the minor vertex, one at 45 degrees, one meet of multiplicity 2 at the touch), in tens to a couple of hundred units (PF2411). The pairs do cross there, so scx keeps its meets (coordinator ruling, correct over pin). Evidence: scx-planar `near_conics::`. Current pin.

### `region-overlap-past-resolution-read-as-touch`

**A planar cut whose edge reaches 1.4 resolutions into a panel past its edge leaves a notch that deep in scx; solidcore reads the two edges as touching and leaves the panel whole.**

- Input: SolidCraft's `sheet.fold` trimming a panel (a trapezoid whose bottom edge runs along y = y0) with a relief cut (a rectangle 64 wide whose top edge is at y0 + 1.4e-7), Subtract, resolution 1e-7 (gist `repro-pf2615-fold-leaning`). scx's own form: scx-planar `fold_pieces::a_cut_a_little_over_the_resolution_into_a_panel_notches_it` (a 58-wide cut 1.5e-7 in).
- Truth: the cut's top edge lies 1.4e-7 inside the panel, more than the resolution, so the difference is the panel less a 64 by 1.4e-7 strip: its outline has the notch's three sides, and its area is the panel's less 64 x 1.4e-7 (closed form).
- solidcore: `planar_regions_boolean_with_history` (tolerance 1e-7) answers the panel unchanged, four sides, as if the two edges were one (how it reads them was not traced).
- scx: builds the notched panel (PF2719; before it, refused `Undecided`, the cut's sides inside the panel being only 1.4e-7 long). The notch is what the input holds at the resolution asked for; an answer without it would raise the tolerance. A caller whose edges carry more error than the resolution it passes gets the slivers that error makes.
- Seen: current pin (ba1011fe0d).

### `inside-round-fill-not-counted-breaks-through`

**An outer round over a thin wall, with the inside corner rounded in the same blend, is refused for breaking through where the inside round meets another round, ends on an oblique face or runs skew to it, though the inside round fills what the outer one opens.**

- Input: the pin's `blend_hollow.rs` #1668 box (104 x 64 x 42 hollowed 100 x 60 x 40 from below, 2 mm walls), the outer top edge (0, 32, 42) and the inside corner edge (0, 30, 40) rounded R7 together: (1) with the hollow's inside roof edge at x = 50 rounded R7 too, mitred (`an_inside_round_meeting_another_round_is_no_fill`); (2) with the hollow's +x end cut on x - 0.1 y = 46 (`an_inside_round_ending_on_an_oblique_face_is_no_fill`); (3) with the hollow turned 0.02 rad about z, the wall 1 to 3 (`an_inside_round_skew_to_the_outer_one_is_no_fill`).
- Truth: the outer round's arc (centre (25, 35) in (y, z)) runs over the hollow's corner, but the inside round's arc stays below it over the whole corner square for every wall from 1 to 3, so all the outer round would open lies in what the inside round adds, and the wall left is the crescent between the arcs, 2 thick where it meets the flat walls. Closed forms, `A = (1 - pi/4) 49`: (1) 39552 + 56 A - 343 (5/3 - pi/2) = 40107.983913061 (the two fills' union, less their common part in the corner cube); (2) 49152 - 5 A - 34.3 (5/6 - pi/4) = 49097.778373704 (the inside round runs to the oblique plane at each point of its section); (3) 39552 - 4 A = 39509.938040026, the pin's own closed form for the square hollow (`an_inside_round_holds_the_wall_an_outer_round_runs_over`).
- solidcore: refuses all three `TooLarge { BreaksThrough }`, naming the outer round's own fit 4 + 2 sqrt2 (or 5.0028 for the turned hollow): it counts the inside round as fill only where it ends alone and square on both sides and runs beside the outer round's band, as its tests assert.
- scx: builds all three, each within 1e-15 of its closed form (`crates/scx-difftest/tests/diff/t_fillets/oracles.rs`, `outer_and_inside_rounds_on_a_hollow_meet_their_closed_forms`; row PF1377, research 88 "blend-oracles-1 slice 1 as built").
- Seen: current pin (ba1011fe0d). A refusal by solidcore is not a bug where it does not claim the input; this one is listed because scx answers differently on purpose.

### `crossing-bands-refused-ridge-valid`

**Rounds or chamfers whose bands cross on a wall thinner than both are refused, though the blends meeting at a ridge are a valid body.**

- Input: the pin's `blend_crossing.rs`: (1) #871's part (a plate under a block between y = 12.744 and 22.693, a window y 14 to 19.2, z 7 to 14.1, along x from 9.5 to 23.5) rounded R1 along every edge of both end faces (`overlapping_rounds_are_refused_and_rounds_that_fit_close`); the wall between the block's side and the window is 1.256, under the two rounds' 2; (2) a disc r 14.5 less an equilateral triangle of side 21, its four top edges chamfered 0.8 (`chamfers_crossing_at_a_ring_corner_are_refused_and_apart_build`); the inner chamfers' mitred bands reach 13.724 from the axis at the triangle's corners, 0.024 past where the outer band starts.
- Truth: each blend as it is alone, the part two of them would take taken once, so they meet at a ridge (the rounds' arcs cross 0.072 into the part): (1) the part less, on each end face, `L (1 - pi/4)` along its two loops (L = 107.6, the pin's own form for the radii that fit) less the overlap counted twice, 3839.912804287; (2) the ring less the outer chamfer by Pappus and the three mitred inner ones, plus the overlap at each corner (9.3e-7 each), 18732.785533400. The overlaps are quadratures split at every kink.
- solidcore: refuses (1) `TooLarge { BandsOverlap }` and (2) `NoRoom`, as its tests assert.
- scx: builds both, within 1e-15 of the truth (`oracles.rs`, `rounds_both_sides_of_the_thin_wall_meet_at_the_ridge_s_volume`, `ring_chamfers_crossing_at_the_corners_meet_the_ridge_s_volume`), under the 12-06 ruling (kept boss in a band: a valid body at the solid's closed form is SCX-BETTER where the pin refuses).
- Seen: current pin (ba1011fe0d). A refusal by solidcore, listed because scx answers differently on purpose.
- Also (row PF3011): #18563's part (the block cut by the sphere, `crates/scx-blend/tests/bands_past_end.rs`) drilled r 0.1 at (29, 15.6), its `x = 30` top edge rounded 1 and the drill's top rim 0.05 in one ask. The round's rail `x = 29` runs through the drill past the edge's end and crosses the rim's rail. Truth: the two single rounds' intersection, 59819.533745902001 (the part and the round alone from the pin's #18563 closed form less the drill, the rim alone by Pappus, what both take off, 4.400877e-5, by quadrature). solidcore: `NoRoom` (probe at ba1011fe0d; it builds each alone at scx's volumes, 59819.534076637217 and 59826.190379379877). scx: builds it Full-clean in either order, 59819.533745902016 (`a_rim_whose_rail_crosses_a_rounds_rail_past_its_edges_end_is_crease_trimmed`). A rolling ball on the round's cylinder would take 4.103018e-4 off the round alone (59819.533666335), where the ridge takes 3.307e-4; the ridge is this entry's answer, as for the other inputs.

### `thread-end-beside-crease-faces-cross`

**A shaft cut by right- and left-hand thread grooves, its end plane a hair above the crease where the two hands' flanks cross: solidcore reads the end's section along the crease and builds a body whose faces cross; scx refuses it (`ThinnerThanResolution`).**

- Input: the M10 both-hands grooves of `crates/scx-make/tests/thread_both_hands.rs`. Each groove is the trapezoid from the root radius 4.1881 out to 5.075, with flanks at 30 degrees, screwed 9 turns from z = -1.5 at pitch 1.5, one hand about +z and the other about -z. The two are united, then subtracted from (or united with) a cylinder of radius 5 and height 9 whose foot is at z = 1.3e-6, 1.37e-6 or 1.4e-6 (SolidCraft's case, nudged).
- Truth: the two hands' flanks cross along a planar spiral in z = 0. The end plane at the foot crosses only one flank there, `foot / sin 30` from the crease (2.74e-6 at 1.37e-6), so the strip of flank between the crease and the end's section is thinner than the resolution (1e-5) at every point. The 12-10 sub-resolution ruling (a) calls such a region absent. The cut removes the closed form 165.382337859 (module docs of the test). By construction.
- solidcore (ba1011fe0d, probe, sweep tolerance 1.5e-4): builds every foot from 1.2e-6 to 1.5e-6 (subtract 76 faces, 541.4774; union 123 faces, 829.0621). It reads the end's section along the fitted crease. Its body cannot be saved (`Body::to_record`: an edge curve with no B-spline form has no exact record). So it was checked through scx's build with the same along reading (a probe). At 1.37e-6 and 1.4e-6 that body fails the Full check in both ops: two `FacesCross` of the end face and a flank, depth lower bounds 1.0002e-5 to 1.0111e-5 against an allowance of 1e-5.
- scx: refuses feet 1.3e-6, 1.37e-6 and 1.4e-6 `ThinnerThanResolution` in both ops (PF2954; Brett 12-11). Between PF2911 and PF2954 it built the strip at 1.37e-6 and 1.4e-6 (66 / 92 faces, the Full check undecided on it) and refused 1.3e-6 `BesideCut`. At 1.2e-6 it builds as solidcore does; at 1.5e-6 it refuses `NonManifold` (PF2929 owns building the band). Test: `crates/scx-make/tests/thread_both_hands.rs`, `both_hands_refuse_a_section_proved_off_the_crease_it_follows`.
- Evidence: research 88, "PF2895 as built", "PF2911 slice 2 as built" and "PF2954 as built".
- Seen: current pin.

### `seam-split-blend-face`

**A blend whose chain crosses a closed support's seam is split into two faces there, though its surface runs on smoothly across it.**

- Input: SolidCraft's `hell_with_a_chamfer` (Chamfer4), reduced in `crates/scx-blend/tests/hell_chamfer.rs`. A disc of radius 24.2 is joined to a bar by arcs of radius 21, and an elliptic hole is cut through along y; the hole's wall is one face whose seam lies at the ellipse's major-axis end (x = -3.2). The hole's `-y` rim is three edges: one on the arc's wall, and two on the disc's cylinder, split at the wall's seam vertex. The three are chamfered 5. Also `crates/scx-blend/tests/open_shaft_flat.rs`: a round or chamfer of a shaft's flat edge running on across the cylinder's seam vertex.
- Truth: a seam is where a closed surface's parameter wraps, not an edge of the shape: the wall is one smooth surface on both sides of it, and so is the cylinder. The two chamfer pieces on the cylinder have the same two supports and meet with the same section (the joined spine turns by 0 there), so together they are one smooth surface, and one face is the answer. The volume does not depend on the split. A blend that closes on itself still keeps a seam, so a closed ring keeps its split there; where the supports change (the arc's wall against the cylinder) the faces stay apart.
- solidcore: three faces. Its `split_fillet_geom` (`fillet_solver/p1.rs`) splits the fillet geometry wherever a rail crosses an edge of its support, a seam edge included, so the two pieces on the cylinder are two faces meeting at the seam (SolidCraft's edge 81; the pin's `#[F2:side:c1]#1` and `#2`). Volume 107842.48538220274. On `open_shaft_flat` it makes 6 faces, 11 edges and 7 vertices.
- scx: two faces, the pin's volume to 1e-9 (row PF2703, `geom/groups.rs` `paths`, `trace/joined_run.rs`): the members of a group join across a Join on a support's seam too, a NURBS support whose seam the joined run crosses is unrolled there (as for a single link, research 80 `BL45f`) and the run is then the pin's sampled one (`Owed::TraceAtSeam`), and a group that closes on itself is cut at its seam Joins. A procedural support (a revolved spindle's) has no unrolled copy to trace across, so there the pin's split stands (`slot_in_revolved_body.rs`). `open_shaft_flat` becomes 5 faces, 9 edges and 6 vertices at the pin's volumes; tracing on as one face costs more there (SD310).
- Evidence: `hell_chamfer.rs` `a_chamfer_round_a_rim_split_at_the_walls_seam_is_one_face_across_the_seam`; `open_shaft_flat.rs` (every build); research 88, "chamfer-beyond-pin slice 2 as built". Beyond the pin by the SolidCraft owner's ruling (12-10); SolidCraft's pin-encoding test becomes a Test change.
- Seen: current pin.

## Suspected

solidcore looks wrong here, but there is no independent truth yet, or the claim comes from reading code.

### `drafted-spline-wall-ruled-past-its-fold`

**A cubic drafted inward past its least radius of curvature gets a ruled wall to its trimmed top, not the drafted wall cut at its ridge.** The G1 L-step profile (lines from (-10,-8) to (5,-8), a cubic (5,-8), (7,-8), (5+30/sqrt 241, 8-8/sqrt 241), (5,8) tangent to both lines, then (5,8) to (-10,12) to (-10,-8)), drafted 0.05 rad inward over 12 under the tangent corner rule (PF2046, ledger-blend-70's probe). The cubic's least radius of curvature is 0.3826 at t = 0.006 (and 0.401 at its end): its drafted wall folds from height 0.3826 / tan 0.05 = 7.65.
- The truth: the section at height h is the region eroded by h tan 0.05; past 7.65 a swallowtail of the cubic's offset is cut off, and the wall is the drafted wall trimmed at the ridge where it meets itself (then the line's plane).
- The pin (303f928276): the tangent rule with a cubic takes the offset route: `create_trimmed_offsets` trims the swallowtail from the top offset only, and each profile curve is ruled to its trimmed top piece. Away from the trim that ruled surface is the drafted wall exactly (a draft wall is ruled along `n(t) tan a + z`); near the trim it runs to the cut top, so it is off the true wall below the top. Not measured; read from the code.
- scx: refuses `Folds` (the drafted wall's fold check), ruled 12-08 (coordinator); the true trimmed solid is PF2050 (tier L).

Evidence: research 88, "ledger-taper-1 slice 2 as built". Current pin, by reading.

### `oblique-g2-corner-weight`

**A curvature-continuous corner where the edges meet at different angles may be slightly off.** In `cov-fillet-g2-oblique-three-edge-corner#3` the edges meet at 105° and 93.8°. The shared weight (every edge given the first one's) was seen only in the recorder's `blend_setback_open` op, whose engine error the case file records. The `blend_ordered` path the difftest runs builds the exact sections, as scx does: since PF911 scx's three runs take off r²(cot(φ/2) − (π−φ)/2) for their own angles (to 5e-9), and its volume, 4731.954354, agrees with solidcore's to 5e-7. That the `blend_ordered` path is sound is inference from that agreement, not a truth of the corner patch, which is open (PF1011). Evidence: `fillets_count.txt`; research 88, "PF911 as built". Current pin.

### `tray-fillet-volume-low`

**A filleted tray may lose 1.4e-4 of its volume.** In `1008-fillet-tray-floor-and-three-of-four-corners#3` solidcore gives 145524.7077 and the case states 145545.2817, which scx meets. The stated value is only good to 2e-4. Needed: a closer truth. Evidence: the case's own file. Current pin.

### `rotating-sweep-silhouette`

**The outline of a body sweeping along a turning path may be wrong.** solidcore takes the silhouette along the path of the box's centre, which is not the direction other points move in. A cube turning about x has its true rim along y = 0 of its top face, which is not an edge. Needed: a run showing the wrong sweep. scx sweeps along translations only. Evidence: research 74 (swept solids), by reading. Earlier pin.

### `seam-angle-peak-missed`

**The largest angle across a seam may be too small.** solidcore looks at a fixed number of stations and a narrow peak can fall between them. Needed: an input where it does. Evidence: research 88, "PT67 seam bound". Earlier pin.

### `spline-foot-lost-on-stacked-runs`

**A closest point on a spline surface with stacked parallel runs may be lost.** One was, at u 0.8395. Needed: a run at the current pin. Evidence: `crates/scx-surface/tests/nurbs_feet.rs`. Earlier pin.

### `spline-fit-short-chord`

**A spline fitted to points very close together may get all its inner parameters at zero.** That happens if the whole chord is no longer than the parameter tolerance. Needed: a run showing the bad fit. Evidence: `crates/scx-nurbs/src/fit/error.rs`, by reading. Earlier pin.

### `extend-sliver-names-parameter`

**A Tangent or Curvature extension refused for a sliver span names a parameter where it should name a distance.** `surface/extend.rs` `Local::mirrored_by` refuses with `not_exact(Some(e - left + step))`, which is the extension parameter reached. The solve passes the error on unchanged, so `ExtendRefused::distance` holds a parameter, not the length across the side that a caller may ask for. Needed: a run where the sliver refusal is reached, for a surface whose parameter speed is not 1. scx's `ExtendCause::Sliver` names the parameter as a parameter. Evidence: research 88, "surface port slice 6 as built", by reading. Current pin.

### `tee-union-volume-high`

**The union of two crossing cylinders of radius 2 and 1.5 is 3.3e-5 too big in volume.** solidcore gives 308.956697417. The size is close to its own tolerances, so it may be a limit and not a fault. Evidence: `crates/scx-testkit/tests/ssi_truth.rs`; research 73. Earlier pin.

### `bands-meet-between-stations`

**The size named for rounds whose bands meet may be too large to build.** `bands_meet_at` (`fit_size.rs`) asks, at 32 stations of one round's edge, for the other round's ball through its foot, searching only up to the trial radius, and a station with no such ball reads clear. Where the bands meet only between stations, every station reads clear, the golden-section step that would find the meeting is never run, and the bisection settles above the true radius. Two hole rims of radius 3 whose axes are 9.5 apart, each rounded 2 on a block's top: the bands touch at 9.5 / 2 - 3 = 1.75 (closed form), and the same search ported to scx names 1.7730. scx reads, at each station, how far the other face lies beyond the other's ball of the trial radius (a value at every station, of the same sign as the pin's), and names the largest radius it found clear: 1.75 to 1e-12, which builds (`crates/scx-blend/tests/bands_cross.rs`, `rounds_whose_bands_meet_name_the_radius_where_they_touch`). Needed: a run of the pin on that body. Evidence: by reading, and research 88, "blend-exec port slice 2 as built". Current pin.

### `signed-pivot-mirror-pairs`

**The least angle to turn one curve about a pivot until it touches another may be taken at a pair that does not touch.** `FindCcNormalEnfo::evaluate_equations` (`curve/curve/p5.rs`) solves `SignedPivotMinimize` with two equations: the points equally far from the axis, and `r_f cos α_f − sign · r_g cos α_g = 0`, `α` each tangent's angle to its radius and `sign` chosen from the tangents' sides, so the second holds wherever `|cos α_f| = |cos α_g|`. Turning one curve onto the other keeps the angle between tangent and radius, so a touching pair (a stationary pair of the angle turned, on the pairs equally far from the axis) needs `α_f = α_g` modulo a half turn; the pin's equation also holds at mirrored angles, `α_f = −α_g`, where the curves cross when turned together. Two segments mirrored in `y = x` about a pivot at the origin (one from (1, 0) at 30° to its radius, the other from (0, 1) at −30°): the pin's equations hold all along the pairs equally far from the axis, where the angle turned, 90° − 2φ, is stationary nowhere (closed form). scx solves `σ_f κ_g − σ_g κ_f = 0` (`σ`, `κ` the sine and cosine parts of the tangent against the radius), which has no answer there (`crates/scx-curve/tests/pair_zeros_truth.rs`, `mirrored_tangents_are_not_turned_onto_each_other`). Needed: a run of the pin's `global_curve_solve` with `SignedPivotMinimize` on that pair, to see whether its minimum takes such a pair. Evidence: by reading, and research 88, "curve port slice 16 as built". Current pin.

### `signed-angle-candidates-only`

**The least bearing from one curve to another is taken over the tangencies and break ends only, so it is too large where the curves cross in view.** `solve_min_signed_angle` (`curve/curve/p9.rs`, `global_curve_solve` with `SignedAngleMinimize`) takes the least signed angle from a direction to the line from a point of one curve to a point of the other, seen along a view, over two kinds of candidate: the projected tangencies, and at each break of either curve the least directed angle to the other. Those are the stationary pairs and the edges of the pairs, so the least is among them only where the angle is smooth over all the pairs. Where the curves cross in view the line from one to the other near the crossing takes every direction, and where it passes `±π` the angle jumps; there the least is near `−π` and the pin gives a larger stationary value. Two segments crossing in view (the x axis from 0 to 4, and a segment over x = 1 from y = −1 to 1): past the crossing the line back to the other runs just under −x, so the least is within the tolerance of −π (closed form); scx finds it (`crates/scx-curve/tests/pair_least_truth.rs`, `a_crossing_in_view_turns_the_bearing_almost_half_round`), and the pin's candidates are only the break ends and the tangencies, none near −π. No caller passes `SignedAngleMinimize`. Needed: a run of the pin on that pair. Evidence: by reading, and research 88, "curve port slice 18 as built". Current pin.

### `corner-round-past-w-fails`

**The #15767 corner round fails (status 1001, "Corner Geometry Computation Failure") when its rail on the side ends between 1.5e-3 and 2e-2 past W.** This is the body of `tangent_rollover.rs` `arm_boss_foot_only`: the arm and the 20-tall boss, with the boss's foot rounded 5. The arm's inner corner is then rounded `r4 = 25 - sqrt 205 + d`, with the corpus's fixes, under `Contract::Proved` as in the pin's `a_corner_round_whose_rail_meets_the_top_next_to_w_builds_where_the_rounds_meet`.
- The pin builds at `d` = 1e-4, 3e-4 and 1e-3 (its test checks 1e-3), and again at 5e-2, 0.1 and its own 0.12.
- It fails at 1.5e-3, 2e-3, 3e-3, 1e-2 and 2e-2.
- The closed forms are smooth across that window (the rails on the planes, the volume the input's plus `5 r4^2 (1 - pi/4)`).
- scx builds every `d` from 1e-4 to 1e-2 to those closed forms (`crates/scx-blend/tests/arm_foot_corner.rs`, `a_corner_round_whose_rail_ends_just_past_w_builds`).

Evidence: a run of the pin on that body, research 88, "fillet-corner port slice 5 as built". Current pin.

### `round-refused-on-a-seam`

**A round of the #17224 loop (a sphere of radius 25 less a cylinder of radius 15 along y, its axis 10.1 above the centre) is refused at 6 and 8, naming about 3.72.** The pin refuses with `JoinRailMissesSideEdge`. The number it names is `(297.99 - y^2) / 80` at its largest, less the fit margin: the largest ball that touches the cylinder's seam. The pin treats the seam as a side edge the rails must cross, and past 3.72 they no longer cross it. The seam is not an edge of the solid. At 6 the ball's centres are the closed loop `y^2 = 22.01 - 20.2 z` on the sphere of radius 19 and the cylinder of radius 21, so the round exists. Its volume by Steiner's formula on the set of centres (the round is the body's opening) is 29812.24781. scx builds it at that volume within 1e-8 (`crates/scx-blend/tests/knife_tip_loop.rs`, `a_loop_through_two_knife_tips_rounds_past_the_cylinder_seam`). At 2 the pin builds, 36554.03, and so does scx. Evidence: the pin's #17224 replay, and research 88, "blend-pf slice 1 as built". Current pin.

### `fit-named-below-a-rollover`

**A round too wide for a strip that runs on into a rim names the strip's width as the largest size that builds, where larger rounds roll over onto the rim and build.** The pin's crease trim refuses a ball off its face across a tangent edge (`CreaseAcrossTangentEdge`) and names each blend's largest size with its rails on that face (`note_fit_on_face`), whatever a size past that bound does. A block 3 deep, its back top edge rounded 2 (a flat strip 1 wide running on into the rim), its front top edge rounded 2.4: the pin names a fit just under 1 (its own `tangent_rollover.rs` `a_convex_round_larger_than_the_round_beyond_is_not_rolled_over`), yet it builds 1.1, 1.3 and 1.4 on that block, each rolled inside the rim (its `CONVEX_ROLLOVERS`, closed-form volumes). scx names the strip's bound unless a round just past it rolls over onto the rim (if it does not, no size up to the ask's builds), and otherwise keeps the fold refusal with no size named (`crates/scx-blend/tests/tangent_rollover.rs`, `a_convex_round_larger_than_the_rim_beyond_is_refused_by_name`). Where the bound is the largest (a strip 2 wide before a rim of 1, and wr696's round 9 onto a round 3), both name it. Evidence: the pin's own tests, research 88, "fillet-corner p3 port slice 1 as built". Current pin.

### `overflowed-round-drops-an-asked-edge`

**A 10 x 10 x 3 block with its top-front edge and its front-left upright rounded at 3.5, 4 or 5 loses the upright's round.** Past 3 the top round runs off the front face across the floor, so it takes the whole front face. The pin then reports the upright as removed whole (`Blended::dropped`) and builds the top round alone: 273.770982, 266.084369 and 249.084178, exactly the block less the top round. Classifying points on its r4 body shows the top round's profile at every x. The corner keeps a sharp edge where the left face meets the top round. Below 3 the pin mitres the two rounds (289.607667 at 2, 278.875763 at 2.9), so its volume jumps at 3: the mitred round gives 277.48 there, the top round alone 280.69. The mitre runs on past 3. The two cylinders cross in the plane `x + z = 3`, which meets the floor inside the upright's section, so the upright's round is the wedge between the floor and the mitre. scx builds it at the volume that each round's depth, integrated on its side of the mitre, gives (269.975402, 261.772018, 243.881313; `crates/scx-blend/tests/short_edge_mitre.rs`). The same holds at a larger size (row `PF2689`): a 50 x 50 x 20 block with its bottom front edge and its front upright rounded in one ask, in either edge order. At R19 both mitre the two rounds, 45234.586250, valid and Full-clean. At R20 the pin fails with status 1001 ("Fillet Face Creation Error"); scx refused `CornerSolve` at the corner vertex too until row `PF2782` (the owner's pick-warnings ruling, 12-12: both picks honoured), and now builds the two single rounds' `A ∩ B`, 44758.111294 (the bottom round alone 45707.963268), Full-clean, continuous with R20 less and more 1e-9 and 1e-6; the 10 x 10 x 3 block at 3 likewise, 277.480084. The same refusal, at a 10 mm cube's top corner with one top edge rounded R10 (the face's width) and the other R5 (the pin's `Fillet Face Creation Error`), builds `A ∩ B` there, 763.434976 in either order. From R21 the bottom round takes the whole front face, and the pin drops the upright and builds the bottom round alone: 45268.426463, 44809.669625, 44333.589149, 43841.782852 and 43335.612915 at R21 to R25, the closed form `50000 - 50 (20 r - (F(r) - F(r - 20)))` with `F(u) = (u sqrt(r^2 - u^2) + r^2 asin(u / r)) / 2`. scx mitres the upright on, Full-clean, at 44263.330729, 43751.876941, 43225.339072, 42685.063598 and 42132.204137. Ruled 12-10: the mitre stays and `PF2689` is accepted as recorded. The pin drops an asked edge the same way when the overflowing round is asked on its own beside it, at another size (row `PF2798`, the owner's selection-intent ruling, docs/07 §12): a 20 mm cube with its x edge at the origin rounded R21 (wider than both its faces, so the pin's `overflow_first` builds it first and it takes the floor and the front face whole) and the y and z uprights at that corner asked R5 in the same call. The pin reports both uprights `dropped` (`[false, true, true]`, its `overflow_goes_first_on_a_cube_corner_matches_the_closed_form`) and builds the R21 alone, 6107.529370. scx carries each swallowed upright's round into the result as the intersection of the single rounds: 6053.122712 with both uprights, 6080.326041 with one, 7 and 6 faces, Full-clean, equal to a quadrature of the three regions (`crates/scx-blend/tests/consumed.rs`). With one upright the one-pass crease trim of the two rounds asked together gives the same 6080.326041. A round of the successor edge (where the R21 meets the left face) at R5 instead gives 5950.700789: it takes 156.83 from the R21's body where the two uprights' own rounds take 54.41, so it is not the carry. Since row `PF3045` (the owner's 12-12 ruling on a picked edge another round removes, its reading for review) the carry stands (each edge rounded alone, the results intersected), and a pick whose round then adds nothing (or only what is thinner than the resolution) is named by a `NotHonoured::TakenByRound` warning. On the 20 mm cube with R on a top edge and R2 beside it, R2 adds 0.442 mm3 at R25 (5350.571075, where the pin's drop gives 5351.013290) and nothing from R30.944. `BlendOptions::taken_whole` keeps the pin's drop (`TakenWhole::Drop`) for comparison (research 88, "PF3045 as built"). Evidence: a pin probe on the pin's `blend` (row `PF1151`) and research 88, "blend-pf slice 4 as built". Current pin.

### `low-corner-round-fails`

**The three edges at a top corner of a 10 x 10 x 3 block, rounded at 3.5, 4 or 5, fail with status 1001 ("Fillet Corner Error: Unable to Compute Geometry").** The same holds for 10 x 10 blocks 2, 3 and 4 wide at 10 tall once the radius passes the upright's length. The round exists by the convention the pin itself uses below that size. The corner sphere's centre is at `(r, r, 3 - r)`, below the floor, and the upright's round has no length left, so the body is the two top cylinders and the sphere patch between them, clipped at the floor. scx is no better here: it refuses with `TooLarge`, naming 2.99 (the upright's length less the fit margin), which is not a true limit. Both are row `PF1153` (post-parity). Evidence: a pin probe on the pin's `blend` and research 88, "blend-pf slice 4 as built". Current pin.

### `partial-roll-over-refused-between-built-sizes`

**A concave round that rolls over part of its length onto a rim round is refused at one size between sizes it builds, naming a fit of 0.0368.** The body is the L step (a wall at x = 0 over a strip y in [-5, 0], 10 long). It is cut by the half-space x < 2 + 0.2 z, so the strip's rim runs slanted from 2 to 4. The rim is rounded at 1, then the wall's foot is rounded at r. The pin builds r 1, 1.2, 1.8, 2 and 2.5, all valid. At r 1.5 it returns `TooLarge { RailLeavesFace }`, naming 0.0368. That cannot be the largest ball, since the pin builds the larger sizes around it. The round at 1.5 exists. Its volume by a separate integration is 1652.580390: the body in closed form plus, per z-slice, the area under the envelope of the rolling balls, whose centres are at x = r, y = r on the flat and at distance 1 + r from the rim's slanted axis past it. That integration matches the pin's built sizes to every printed digit (1.2, 1.8, 2, and 2.5->3.5 at 2). Evidence: pin probe (blend-pf2) and research 88, "blend-pf2 slice 3". scx builds r 1.5 at the truth since PF1157 (research 88, "area-blend-roll slice 1 as built"; tests/tangent_rollover.rs `a_round_past_a_slanted_strip_rolls_onto_the_rim_part_way`). An equal chamfer of 1.5 on the same foot (a chord section) is refused the same way, naming the same 0.0368, while the chamfer of 2 builds. scx builds the chamfer at 1.5 sound (research 88, "area-blend-roll4 slice 3"; `a_chamfer_past_a_slanted_strip_rolls_onto_the_rim_part_way`). Current pin.

### `slant-run-out-far-past-vertex-fails`

**A round whose rail ends on its side edge's line 16 mm past the vertex fails (status 1001, "Vertex Computation Failure").** The body is `run_out.rs`'s `slant`: a wall 200 x 20 x 8 with a bar under it whose end face meets the wall along the line from `(40 - 10 k, 0)` to `(40, 10)`; the edge the bar's top makes with the wall is rounded 2, with every upstream fix. The rail on the wall passes the vertex and ends on the end face's line run on, at `x = 40 + 2 k`.
- The pin builds k = -3.1 to 7 to the closed form `100 · 4 (1 - pi/4) + 8 k (5/6 - pi/4)` (88.525104157 at k = 7).
- It fails at k = 8.
- scx builds k = 7, 8 and 9 to that closed form with nothing owed (`crates/scx-blend/tests/run_out.rs`, `a_rail_s_end_past_its_side_edge_s_vertex_is_proved_as_far_as_it_was_traced`).

Evidence: a run of the pin on that body, research 88, "blend-corner-ends slice 17". Current pin.


### `cone-wall-round-curves-fail-check`

**A round along a ruling of a cone, wide enough for its rail to leave the cone over the far side edge, is built at the right volume but fails the pin's own check.** The body is the trapezoid (0, 0) (5, 0) (10, 10) (0, 10), turned TURN rad about y, with its ruling (5, 0, 0)-(10, 10, 0) between the cone and the start cap rounded r. The pin (its `blend`, every upstream fix) returns Ok for TURN 0.2 r 1.2, 1.5, 2; 0.3 r 1.5, 2; 0.4 r 1.8, 2, 2.5; 0.6 r 2, 3. Its `check(All)` finds four failures on each: B-spline curves with coincident inner control points (test 15) and a 2D curve with a near-cusp (test 13). The volumes match a separate integration within its 1e-4 resolution (0.2 r 1.5: 50.877664 against 50.87780; 0.4 r 2: 100.739469 against 100.74050). That integration is the body less the corner under the envelope of the balls whose centres run where the offset plane meets the offset cone, continued past both faces. Where the rail stays on the cone (0.2 r 1, 0.4 r 1.5), the pin's body is valid at the same truth. At 0.4 r 3 and 4, where the centres fold back on the edge itself, the pin collapses to 4 faces and fails the check too; scx refuses those `ConeWall` `Folds`. scx builds them by the stitched cone-wall region (`scx_blend::cone_wall`, row `PF1174`, ruling (a)), passing `scx_check` within 3e-9 of a smooth quadrature (research 88, "fillet corner p7 port slice 1"): 0.2 r 1.5, 0.4 r 1.8, and 0.1 r 1, where the pin refuses. 0.2 r 1.2 and 0.3 r 1.5 still refuse in the Boolean (`PF1217`), as do 0.2 r 2, 0.3 r 2, 0.4 r 2 and 0.6 r 2 (`PF1229`). 0.4 r 2.5 stays refused (`Folds`): its centres fold back within the end face's height, so slices there have no ball. Chamfers on the same ruling (row PF1290) do the same: the pin builds the equal chamfers 0.5 to 2 at TURN 0.2, 0.3, 0.4 and 0.6, and its check fails 0.2 d 0.5, 1.5 and 2, 0.3 d 1, 1.5 and 2, 0.4 d 0.5 and 2, and 0.6 d 1 and 2; at 0.4 d 2.5 and 3 it collapses to 4 or 5 faces and fails it too. scx builds the chamfers by the same cone-wall region, valid, within 1e-9 of the pin's volumes, and refuses 2.5 and 3 `ConeWall` `Folds` (`crates/scx-blend/tests/cone_wall.rs`, research 88 "blend-trim2 port slice 1"). Evidence: a pin probe on the pin's `blend` and research 88. Current pin.

- The same near-cusp where the rail stays on the cone (row PF2559): `cone_wall.rs`'s `arc_wedge` (the trapezoid (0, 0) (5, 0) (7.5, 5) turned 0.4 rad, its slanted side run on by a tangent arc of radius 3), the ruling alone rounded r 1.3. The pin (ba1011fe0d) builds 96.711670316587, and its `check(All)` fails once: a 2D B-spline curve, test 13, offset 1.126e-4 against 1.171e-4. At r 1.1 and 1.2 its bodies pass. scx builds all three at the pin's volumes within 1.4e-12 relative, clean under `Scope::Full` (`cone_wall::the_round_of_a_cone_wall_ruling_alone_ends_on_the_tangent_torus_at_the_pin_s_volume`; research 88, "blend-ribtrace-1 slice 1"). No independent truth of that volume yet.

### `meridian-crossing-turned-into-a-folded-surface`

**An edge turned about an axis whose meridian image crosses itself is swept into a surface that passes through itself.** The meridian image is the curve's (distance from the axis, height along it). Before revolving a curve, the pin's `RotationalSweepGeometry::edge_sweep_higher` only checks (`check_curve_sweep`) that the curve does not cross the axis inside its interval. If two points of the curve share a distance and a height, they sweep the same circle, so the swept face meets itself along that circle. If the image only turns back (its distance and height turning together), the face folds there. The pin builds `create_rot_srf`'s surface either way. scx turns such an edge only when its image is certified one-to-one and regular (`scx_make::sweep_selected`, `meridian::one_to_one`). Otherwise it refuses with `TurnedEdge`. Needed: a run of the pin on such an edge, with the result's self-intersection or validity check. Evidence: research 88, "brepmake5 port slice 1", by reading. Current pin.

### `leaning-two-end-face-round-invalid`

**A round that ends on two end faces, a plane and a cylinder, where neither holds the other's side edge, fails the pin's own check and takes off too little.** The body is `tests/curved_end_face.rs`'s leaning one: a low block whose front leans back from `y = -1` to `y = 0` over its height 4, against a tall part whose wall is a cylinder of radius `sqrt 18` (bulging out or in) with the plane `x = 10` in front of it. The front top edge is rounded 0.5, 1 and 2.
- The pin builds all six bodies, but `check(CheckLevel::All)` calls each invalid, and each takes off 3.2e-4 less than the truth (0.29697 against 0.29665 at `r = 0.5`, `c = 7`).
- The truth is the cut by both end faces: the round's sections, from `x = 0` to the plane in front of `y = 0` and to the cylinder behind, a closed inner integral and Simpson outside.
- The pin's `finish_nx1_end` picks one end face where neither holds the other side edge (`edge_leaves_in_face`, then `squarest_end_face`) and closes the round on it.
- scx cuts by both end faces and builds every body to the truth within 1e-10 of the body (`crates/scx-blend/tests/curved_end_face.rs`, `a_round_on_two_end_faces_neither_holding_the_other_side_edge_is_cut_by_both`).

Evidence: a run of the pin on that body, research 88, "fillet-corner port slice FC10-2 as built". Current pin.
### `open-end-off-its-cap-plane`

**At an open corner of a sheet whose free edges leave the section through the corner's end, the pin ends the blend on a curve interpolated in the blend surface's parameters, not on the plane the free edges lie in.** The body is `sheet_tube.rs`'s `slanted_tube`: the walls x = 0, y = 0, x = 80, y = -80 of a prism whose top `z = 10 + x / 8` and bottom were taken off; the corner edge x = y = 0 is blended at 2. The pin's `calc_fillet_end` joins the rails' ends by a UV conic or Hermite curve whose UV tangents are the free edges' tangents dropped into the surface's parameters. For the chamfer that is a circular arc on the flat bevel (the UV tangent lines meet at the middle), so the sheet's open boundary leaves its plane. The truth is the closed prism blended and then cut by its top, the free edges' plane: the round's end is that plane's cut of the quarter cylinder, the chamfer's a straight line.
- Round r 2: the sheet's area is `4800 - 40.25 + 10 pi + (pi - 2) / 4` = 4791.451325. The pin gives 4791.480456, 0.029 over.
- Chamfer 2: the truth is `4800 - 40.25 + 2 sqrt 2 * 10.125` = 4788.387806. The pin gives 4788.269974, 0.118 under (the arc's segment).
- scx ends the blend on that plane's cut (`geom` `EndAt::OpenCut`, `corner::open_cut`) at both truths to 1e-8, and the sheet checks clean (`an_open_corner_whose_free_edge_leaves_its_section_ends_on_their_plane`). Where the free edges lie on no one plane, scx refuses `OpenOffSection` and the pin builds its interpolated end.

Evidence: a run of the pin's `blend` on that sheet (every upstream fix) and research 88, "bc-ends3 slice 1 as built". Current pin.

### `corner-split-keeps-a-tangential-hit`

**At a curved corner split, the pin keeps the candidate nearest the old vertex even when it is a tangential hit, whose place along the curve is not held to the tolerance.** The pin's `triple_point` (in `curved_corner_split`, #24317) keeps the nearest of the points held on all three surfaces within the tolerance. Where one section meets a face tangentially, every point of a run about `1 / sin(2 deg)` (about 29) times the tolerance long is held on all three, so the nearest the old vertex is not the corner.
- Input: #21215's offset tube and flare, shelled 2 (`crates/scx-offset/tests/offset_tube_flare.rs`), the corner of faces 4, 5 and 15. Edge 16's section rises to face 15's plane (z = 98) tangent to it; edge 17's section crosses that plane square to it.
- Truth: edge 17's section meets the plane in closed form at the corner, held on all three faces to rounding. The tangential hit nearest the old vertex stood 3.2e-5 from it, past the tolerance.
- The pin's rule, ported as written, took the tangential hit. Not checked on a pin run: the pin solves its candidates from a fitted section of the two costliest surfaces, so its own candidate set at this corner may differ.
- scx passes over a hit it proves tangential (`replace::split` `touches`: certified `|c' . N| <= sin(MARGIN_ANGLE) |c'| |N|` over the hit's run) when a crossing is held too, and keeps the pin's nearest rule otherwise (`a_section_rising_to_a_plane_tangent_to_it_touches_and_one_crossing_it_does_not`).

Evidence: research 88, "ssi10 port slice 1 as built"; ruling 12-06 (ssi10 PF1170 c). Current pin.

### `hole-round-beside-sphere-or-cone-seam-invalid`

**A round of 0.5 on the top opening of a vertical hole through a ball, or on a hole crossing a cone pin, fails solidcore's own check or is refused where the surface's seam is turned near the opening.** The bodies are the pin's `blend_seam_band.rs` ones: a ball r 5 at the origin less a cylinder r 1 at x 2.5 (the round on the top opening), and a 40 x 40 x 10 plate with a cone pin (r 3 to r 2, 20 long, laid along -Y) and a vertical hole r 1 through both (the round on the opening on the cone).
- The truth is that the seam is the surface's parameterisation: turning it leaves the solid as it was, so every placement has one volume. The pin's own builds at 21 placements of 24 (15° steps) agree to 1e-15: 495.471766534630 for the ball, 16381.612896558467 for the cone.
- The pin, every upstream fix on (turns measured from the primitive's own placement): ball turned 15° builds 558.303619606426 and its check calls it invalid; turned 30° and 330° refused (status 1006). Cone pin turned 75° builds 16444.444749630260, invalid; 45° and 60° refused (status 1001, corner edge computation). Its tests `round_of_a_hole_through_a_{sphere,cone}_beside_its_seam_refuses_as_on_main` keep the refusals (#3459: the seam is turned on cylinders only).
- scx builds all 11 recorded placements (the pin test cases) valid at the invariant volume (`fillets_pin_tests_count.txt`). Until row `PF2138` (12-06) each of those bodies (and the cylinder placements of the same file) left the pin's seam whole through the round's rail, a face whose edges crossed (SolidCraft's Full check, `LoopsCross`); the seam is now cut across the rail as the pin's `seams_back` cuts it (scx-blend `tests/seam_band.rs`, `a_round_across_a_cone_s_seam_cuts_the_seam_across_its_rail`; the ball's meridian from ledger-local-9 slice 1, `the_pins_ball_rounds_beside_its_seam_check_clean_at_the_twins_volume`).

Evidence: a pin probe of both families over 24 seam placements, research 88, "parity-rec2 slice 1 as built". Current pin; pin `303f928276` still refuses the 11 recorded placements (its re-recorded `fillets_pin_tests_pin.txt`).

### `fin-top-round-refused-between-sizes-it-builds`

**A fin top's round on a tube is refused as too large at 0.93, naming 0.8577 as the largest radius that fits, though the same round builds at 0.9 and 0.95.** The body is the pin's #19505 one (`tests/tangent_rollover.rs`, `tube_with_fin(-0.62)`): a tube of radius 10 about z, its seam the ruling x = 10, y = 0, with a fin 6 long standing on it between the planes y = -0.62 and y = 0, 55 high, its roots rounded 1. The edge of the fin's top against the tube is rounded.
- The truth is the pin test's own closed form, `fin_top_round_volume`: the torus the ball sweeps about the tube's axis over the fin's top, cut flush with the fin's sides and the root rounds continued upward, by Simpson's rule (valid for radii up to 2). The input is 23751.739187507 in closed form (`7500 pi` plus 55 times the fin's section outside the tube and the two root spandrels), which the pin's volume meets to 1e-9.
- The pin (every SolidCraft fix on) builds 0.85, 0.8577, 0.86, 0.9, 0.95 and 1 valid, each adding the closed form to 1e-9 (0.245506095 at 0.9, 0.269442589 at 0.95). At 0.93 it refuses `TooLarge { size: 0.8577061806602242, why: RailLeavesFace }` at the root's foot on the side y = -0.62. Its test `a_fin_top_round_whose_seam_lies_in_the_fin_s_side_stays_refused_at_0_93` keeps that refusal.
- scx (with row `PF1451`) builds 0.93 to 23751.998953, the truth 23751.998953190 to its printed 1e-6, its contract clean, owing `ScxRetry` for the mitre at the seam's vertex (RD48) (`fillets_pin_tests_count.txt`, `pt-66197eecf85b9978#0`, its truth in `t_fillets.rs` `TRUTHS`).

Evidence: a pin probe of the round at seven radii (research 88, "blend-cases3 slice 1 as built"). Current pin.

### `step-trimmed-surface-senses-ignored`

**A face on a STEP `RECTANGULAR_TRIMMED_SURFACE` whose `usense` and `vsense` differ is read with its normal the wrong way round, and only the loop check turns it back.** The file is a 2 x 3 x 5 block written by scx with one face's plane wrapped in a `RECTANGULAR_TRIMMED_SURFACE` (bounds +-1000), the `ADVANCED_FACE`'s `same_sense` written against the trimmed surface.
- The truth is ISO 10303-42: a sense that is `.F.` runs that parameter against the basis's, so with one sense false the trimmed surface's normal `S_u x S_v` is the basis's reversed; the file as written is consistent and needs no repair.
- The pin (`topology::swept::map_surface_in` reads the basis and drops the senses) builds the block in all four sense pairs, but with (`.F.`, `.T.`) and (`.T.`, `.F.`) it reports `turned [0]` and "1 faces turned over: their loops disagree with their same_sense": a repair of a correct file, which rests on the loops deciding the side (a face whose loops do not bound a region, a band round a cylinder, has nothing to turn it back by).
- scx (row `PF1476`) turns the face's sense by the senses (`geom::untrimmed`) and reads all four with no face turned and the block's volume and area exact (`scx-step write::a_face_on_a_rectangular_trimmed_surface_is_built_on_its_basis`).

Evidence: a pin probe (`topology::read_solids`) of the four files (research 88, "swap-audit2 slice 3 as built"). Current pin.

### `round-offset-corner-tube-short`

**A solid shrunk by 2 with rounded joins comes out 3.47 mm3 short of material where a blind hole sits 1.5 from two sides at once.** The body is a 40 x 30 x 20 block less a blind hole r 5 from its top down to z = 10, its axis at (6.5, 6.5); the call is the pin's `offset_solid(body, -2, round)`, whose result is the cavity of a closed shell 2 thick.
- The truth is the erosion: the block moved in by 2 (sharp at its convex edges) less the hole dilated by the ball (r 7 down to its floor, a quarter torus to the disc at z = 8), cut by the side offsets x = 2 and y = 2. Each section is the disc less two segments plus their overlap, in closed form; the torus zone by tanh-sinh quadrature split at its kink. Shell (body less cavity) 9391.829824066466.
- The pin builds the shell 9388.361595217479 (cavity 13826.240241385). The same section with the hole one side away (axis at (6.5, 15), cut by x = 2 only) agrees with the closed form to 1e-15 (9565.499294768377), and the extended join at the corner too (9409.361567747135 against 9409.361567747137): only the rounded tube cut by both sides is short.
- scx (row `PF1524`) rounds every piece of the floor circle the extended join splits and builds 9391.829824066464 (`scx-offset shell_open_features::a_block_with_a_hole_in_its_corner_shells_closed_rounded_to_its_closed_form`).

Evidence: a pin probe of both placements, rounded and extended (research 88, "offset10 slice 1 as built"). Current pin.

### `sheet-arc-corner-sewn-over`

**SolidCraft's open sheet sweep through a corner next to an arc piece sews its runs over gaps that are not within any tolerance, and with the profile along the corner's axis it leaves the runs unsewn and the area 2.2 too large.** Input: `sweep_sheet` on the XY plane, the chain a line from (-1, 0) to (1, 0), the path a quarter arc of radius 5 about -x through (0, 5, 0) from the origin up to (0, 5, 5), then a corner onto a line.
- The truth: on a corner along +z (line to (0, 5, 15)) the chain lies along the corner's axis, so it lies in the mitre plane and the walls are the arc's (Pappus, 2 x 5 pi / 2) and the line's (2 x 10): 35.707963, one sheet of two faces sharing one edge. On a corner onto the skew direction (1, 0, 1) / sqrt 2, the arc's run reaches the mitre plane on the arc's walls and the line's run on its lead. A chain end 1 out from the joint meets the plane at (1, -0.674, -0.046) on the one side and (1, -0.707, 0) on the other, relative to the joint: 0.056 apart, by closed form.
- The application (each run swept with leads, cut with whole planes, sewn at ten times the record's tolerance) gives, on the +z corner, 3 faces and 11 edges, 10 of them free, area 37.909965. On the skew corner it gives 3 faces and 11 edges with 2 shared, area 35.718443: it sews edges 0.056 apart.
- scx (`scx_make::sweep_open`, KC-18 item 1, the 12-06 ruling) builds the +z corner as one sheet, area 35.707963 to 1e-9, its check clean (`scx-make sweep_open::corners_next_to_arcs_where_the_runs_meet`). Since PF1536 (kc-make4) it builds the skew corner too, never sewing over the gap: the gap between the two runs' cuts is filled with a face of the mitre plane copying both cuts' edges, as the solid sweep's union does (`sweep_open::corners_next_to_arcs_where_the_runs_part_are_filled`, areas to 1e-9 against the closed form).
- A closed chain leaves the gap open: the square [-1, 1]^2 on the XY plane up to (0, 0, 5), over to (0, 5, 5), then a quarter turn about -x through (0, 10, 5) on up. The truth (closed form, point by point of the chain) is 143.222601, the walls 143.018466 and the gap between the two runs' cuts of the bottom side 0.204135. The application gives 15 faces and 38 edges, 12 of them free (the two end squares' 8 and the gap's 4), area 143.018466: the walls with the gap left a hole. scx (kc-make5 slice 4, PF1536 remainder) builds one sheet with the gap a face, 8 free edges, area to 1e-9 (`scx-make sweep_open::a_closed_chain_at_a_corner_next_to_an_arc_is_filled`).
- An island it leaves unsewn: the arched chain (0, 0)-(0, 4) then a half circle over the top to (3, 4), in the frame tilted 0.1 facing back, up 5 then a corner onto a quarter turning back up (and its mirror). The line run's arc wall is cut by the mitre plane out to the path's start and back in. The truth (each wall's area integrated along the chain in closed form): the runs 105.2477803068, and a gap between the two runs' cuts. The application gives 5 faces and 16 edges, 13 of them free, area 105.247780361 (its mirror 105.247780372): the runs with the island loose and the gap left open. scx (kc-make9 slice 1) keeps the island, fills the gap with a face of the mitre plane closed across the rim by a straight edge (1.242699029), one sheet of 6 faces with 11 free edges (`scx-make sweep_open::a_tilted_chain_at_a_corner_next_to_an_arc_fills_the_gap_on_the_arc_side`).
- The same happens on a free-form path (`sweep_sheet_point_path_with`, a strip from (0, 0) to (0, 1) on the plane x = 0, along a cubic Bezier (0, 0, 0), (0, 0, 3), (2, 0, 6), (4, 0, 9) of length 9.989983, then a corner onto a polyline to (4, 5, 9)): the truth is 2 x (9.989983 + 5) = 29.979966, the profile lying in the corner's mitre plane; the application gives 3 faces and 11 edges, 10 of them free, area 32.181980. scx (`scx_paths::sweep_point_path_open`, kc-make5 slice 2) builds one sheet of 2 faces, area to 1e-5 against the closed form (`scx-paths path_sweep::a_chain_along_a_free_form_path_is_one_sheet`).

Evidence: a probe of the application's `sweep_sheet` on the current pin (research 88, "kc-make3 slice 1 as built"; the free-form case "kc-make5 slice 2 as built", the closed chain "kc-make5 slice 4 as built").

### `rim-round-on-foot-round-refused-on-recorded-body`

**The pin's #15767 case 2 rim round, which its own test builds, is refused as too large (naming 0.5244) when the pin is run on the recorded body.** The body is the pin's `arm_boss_and_foot_round(10)` (`solidcore-ops/tests/tangent_rollover.rs`): an arm whose corner is rounded 10, standing on a boss whose foot is rounded; the arm top's rim (on y = -65, on the corner round, on x = -36 to W and on from W) is rounded 1.4 and 2.
- The truth is the pin test's own: `a_rim_round_whose_rail_lies_wholly_on_the_foot_round_rolls_onto_it` builds (10, 1.4) and (10, 2) with and without the SolidCraft fixes, valid, and checks the rails on x = -36, on the foot round and on the corner round against their closed forms at 1e-4. On its own model the pin's blend takes off 19.212137218 (1.4) and 39.144705538 (2), from 31677.961351785.
- The pin run on the recorded body (the pin-test capture, `fillets_pin_tests_pin.txt`, re-recorded at the current pin) refuses both `too large: the largest Radius that fits is 0.5244042395995399`.
- scx (row `PF1495`) builds both on the recorded body, to 31658.749194 (1.4) and 31638.816636 (2): within 2.1e-5 and 1.0e-5 of the pin's own build (relative 6.6e-10, 3.2e-10), with the pin's 16 faces (`fillets_pin_tests_count.txt` `pt-5f9ad03b90549727#0`, `pt-5dd9286d12aa2c90#0`; `scx-blend arm_foot_corner`).

Evidence: the pin's volumes on its own model (research 88, "blend-cases8 port slice 1 as built") and its recorded answers. Current pin.

### `constant-round-second-radius-arc-patched`

**The pin's constant round with a second radius (the fork's per-edge second radii) on a circular section builds a distorted arc where the radii differ by under a tenth, and drops the sections where they differ by more.** The solver (`constant_radius_from_edgeuse`) offsets the two faces by `r0` and `r1` and takes the spine where the offsets meet, the feet as its drops: a sound station. The section is the caller's.
- The truth: the arc about the spine point through both feet exists only where the two feet are equally far from it (`r0 = r1`). Two offsets give a sound section only as a chord between the feet (the pin's Linear, exact; every pin test with a second radius is Linear) or as a conic tangent to both faces.
- The application (`fillet_standard_solver/p1.rs` 3420-3523): a circular section is the arc about the spine point of radius `|p1 - c|`; where the radii differ by more than a tenth the section is dropped (fewer sections, or `TooFewCrossSections`); under a tenth the arc's end points are moved onto the feet (`edit_end_point`), so the arc is neither tangent to the faces nor a conic. Its ball definition gives none for `r0 != r1` (`fillet_executive/p2.rs` 3420-3425) and its conic generator refuses a two-distance fillet (`fillet_solver/p1.rs` 351). No pin test covers it.
- scx (row `PF1289`, blend-port3 slice 2): `Chamfer::Offsets` holds the two offsets as the pin's station (`DefSize::Offsets`) and takes a chord only; a circle, a conic or a smooth section with two offsets is refused by name (`SizeError::OffsetsNeedChord`, `scx-blend chamfer_offsets::two_offsets_with_another_section_are_refused_by_name`).

Evidence: reading of the pin's solver and generator at the current pin (research 88, "blend-port3 port slice 2 as built"; the options in the PF1289 note).

### `chamfer-corner-type-ignored-at-skew`

**Where four or more chamfers meet at a vertex and their rails' crossings are skew, the pin builds its bilinear corner patch whatever corner type is asked, so a Mitre that was asked is ignored.** `classify_chamfer` (`blend_corner/chamfer.rs`, the four-or-more branch) calls `corner_patch` before it looks at the type asked. solidcore_ops always asks a type (the default is the Mitre, `solidcore-ops/src/blend.rs` 1422 `set_chamfer_corner`), so a SolidCraft Mitre gets the patch.
- The truth: a mitre is the corner the chamfers' own planes cut, each running on until it meets its neighbours along the mitre lines. At skew crossings that corner exists and is exact: planar faces only, with no new face. The bilinear patch is a different corner, one the caller did not ask for.
- The pin's test asserts it: `wr697_ball_corner.rs` `an_irregular_apex_of_four_chamfers_is_a_corner_patch` builds the patch (1251) for both `Facet` and `Mitre`.
- scx (row `PF1298`, blend-corner1 slice 1, ruled 12-06): builds the mitre asked (`corner::apex`, `chamfer_apex::unequal_chamfers_at_four_edges_mitre_where_the_facet_is_skew`). It builds the pin's patch where the Facet is asked, because no planar facet exists there (`corner::patch`, `scx-blend chamfer_patch`).

- The same at a crowded vertex (blend-corner1 slice 3, ruled 12-06). Take three of the four edges at the octahedron `|x| + |y| + |z| <= 10`'s top, chamfered by 1, with one sharp edge left. The pin fills the corner with a B-spline patch on the triangle of the two crossings and the point where both rails beside the sharp edge reach it. It gives 1323.742013947002 for both the Facet and the Mitre. The exact corners are:
  - the planar facet through those three points, 1323.686158497838;
  - the true mitre (the half-space polytope, its roof meeting on the vertex's axis), 1323.750308527749.

  The pin's fill lies between the two. scx builds the facet where the Facet is asked (`scx-blend pf1297_pin_built_corners::three_of_four_chamfers_at_an_octahedron_vertex_take_the_exact_facet`). Where the Mitre is asked it builds the true mitre (blend-corner2 slice 1, `three_of_four_chamfers_at_an_octahedron_vertex_mitre_exactly`), and the same with the chamfer to `+y` by 1.5 (the half-space polytope 1319.900382633761; the pin's fill 1319.915943264882, `three_of_four_unequal_chamfers_mitre_exactly`). With the chamfer to `-x` by 1.5 instead, the rails beside the sharp edge reach it apart and the pin refuses the Mitre; scx builds the half-space polytope, 1319.843249013374, the deeper chamfer crossing the sharp edge onto the far support (blend-corner2 slice 2, `three_of_four_chamfers_whose_rails_reach_the_sharp_edge_apart_mitre_exactly`). The pin is exact for one chamfer and for two of the four edges: its volumes match the half-space polytopes to 1e-12.

Evidence: reading of the pin's `classify_chamfer` and its own test, at the current pin (research 88, "blend-corner1 port slice 1 as built"; the crowded vertex: the pin's probe volumes and face kinds, slice 3).

### `roll-over-across-end-face-refused`

**A round whose roll-over crosses the end face is refused as too large, naming the radius at which it reaches its side edge, though the round exists.** The part is the pin's `narrowing_wall_between(a, b)`: a bar 32 long, its section 10 by 7 with the top outer corner rounded 3, cut below a plane rising from height a at one end face to b at the other. The edge between that plane and the outer wall is rounded r. Near the high end the round rolls onto the corner's arc, and the end face cuts it there. The pin refuses all six of its test's sizes (`TooLarge`, its own `tangent_rollover.rs` `a_round_whose_roll_over_crosses_the_end_face_stays_refused_naming_the_radius_reaching_its_side_edge`, SolidCraft #15767): (a, b, r) = (0, 3.8, 0.2), (0, 3, 1), (0, 3.95, 0.05), (1, 3.9, 0.1), (0, 2, 2), (2, 3.6, 0.4). The ball fits everywhere along the edge, and the end face only cuts the round, as an end face cuts any round. scx builds all six. Their removed volumes meet an independent integral of the rolling ball's envelope to 2.2e-11 (`crates/scx-difftest/tests/diff/t_fillets/rollover.rs`). A refusal by solidcore is not a bug where it does not claim the input. This one is listed because scx answers differently on purpose. Evidence: row PF1377, research 88, "blend-wrong2 port slice 2 as built". Current pin.

### `revolve-slid-across-its-seam-plane-not-one-foot`

**A solid of revolution slid square to its axis within the plane of its revolve seam is refused with `NotOneFoot { found: 0 }`, though the swept solid exists.** Input: brep-bench's bull-nose (the profile (0, -1.5) to (1.5, -1.5), a quarter arc of radius 0.5 about (1.5, -1.0) to (2.0, -1.0), up to (2.0, 5.0), across to the axis and down, drawn in the `xz` plane and revolved a whole turn about `z` with `solidcore_ops::sweep::revolve`, volume 81.044866), passed to `solidcore_ops::swept_volume` with `Motion::Slide` by (0, 20, 0).
- The truth: the tool is convex and the slide is square to its axis, so the swept solid is the tool's sections' offset bands, `V = 2 L A + V_tool` with `L = 20` and `A` the profile's area 12.946350, which is 598.898847.
- The pin: the same body slid by (20, 0, 0), (-20, 0, 0) or (20, 20, 0) builds 598.898847 (or the diagonal's own volume); by (0, 20, 0) or (0, -20, 0), along the revolve seam's plane, it refuses `NotOneFoot { found: 0 }`. Its `swept_volume_along` refuses the brep-bench case `swept/bull-nose-along-line-arc-line` the same way at its last piece.
- scx (row `PF1571`, ssi40 slice 1): builds every piece, and the case at its closed form (`scx-make` `sweep_general::a_bull_nose_along_a_line_an_arc_and_a_line_fills_its_offset_band`).

Evidence: a pin probe of `swept_volume` and `swept_volume_along` at the current pin (research 88, "PF1571 as built").

### `arc-near-whole-turn-refused`

**The pin's profile check refuses an arc whose sweep is short of a whole turn by more than the zone tolerance at its end but by less than 0.01 degrees, though the arc exists.** `arc_build` (`prism/profile.rs`) refuses it because SMLib's circle builder (`Ellipse::make_nurb`, `DEFAULT_ANGLE_TOL` 0.01 degrees) would close it into the whole circle. It also refuses sweeps at most `smallest_arc_sweep`'s floor of 1e-6 degrees whatever the radius (the same builder's `CONIC_ANGLE_TOL_DEG`).
- The truth: an arc of radius 1 short of a turn by 2e-5 rad has its ends 2e-5 apart, twice the zone; closed by its chord it bounds a region. Both limits are the builder's, not the geometry's.
- scx (row `PF1593`, values1 slice 3): `Segment::from_loose` makes an arc the whole circle only when its end lies within the zone of its start (`radius | |sweep| - TAU | <= zone`, the pin's own `largest_arc_sweep` rule), and builds it as an arc otherwise; a sweep whose ends lie within the zone is refused by `Region::new` (`Degenerate::Short`). `scx-planar loose_contract::arcs_build_and_refuse_by_their_sweep_as_the_pin_checks_them` holds the pin's arc table, these sweeps built on purpose.
- Also on purpose: the pin's check accepts a whole circle followed by a closing line shorter than the zone; scx refuses that loop (a segment shorter than the zone, beside a circle), and builds the circle alone.

Evidence: the pin's `arc_build` and its own sweep table (`solidcore-sweep` `prism/tests.rs`) at the current pin (research 88, "values1 port slice 3 as built").

### `arc-chord-sliver-accepted`

**The pin's profile check accepts a loop of an arc and its chord that is thinner than the zone tolerance along its whole length.** `check_regions` (`prism/profile.rs`) refuses an arc only by its radius and sweep (`smallest_arc_sweep`), and its touch test leaves out everything within the joints' reach; an arc of radius 1e8 and sweep 1.7e-8 rad (its sagitta 3.8e-9) or of radius 1 and sweep 5e-6 at the zone 1e-7 (sagitta 3e-12) is closed by its chord into a "region" of no width.
- The truth: every point of such a loop is within the zone of another part of it; at that tolerance it bounds nothing, and the solid built from it is a sheet of thickness under the zone.
- scx (row `PF1605`, values1 slice 5): `Region::new` and `Loop::new` refuse a closed loop of two lines or arcs on the same two joints whose middles lie within the resolution (`PlanarError::Touching`, the two segments): both segments are symmetric about the bisector of their chord, so the middles are where they are farthest apart. `scx-planar loose_contract::arcs_build_and_refuse_by_their_sweep_as_the_pin_checks_them`, `the_check_holds_the_resolution_it_is_given`, `a_lens_thinner_than_the_zone_is_refused` and `pin_ports::a_short_arc_against_the_resolution` hold it.
- Not covered yet: a sliver of three or more segments, or one made of conics or Beziers, still passes when it lies within the joints' reach (coord/test-gaps.md).

Evidence: the pin's sweep table and `the_profile_check_holds_the_building_kernels_zone_tolerance` (`solidcore-sweep` `prism/tests.rs`) at the current pin (research 88, "values1 port slice 5 as built").

### `wr300-cubic-degree-two`

**The pin's WR-300 replacement of a concave N x N corner's rail-rail side does not start at its vertex or pass through the rails' crossing.** `create_cubic_rail_rail_interpolant` (`fillet_geom/p1.rs`) builds a degree-2 B-spline from the five points `s`, `s + l1 t1`, `X`, `e + l2 t2`, `e` with knot multiplicities 4, 1, 4 at 0, 0.5, 1. `create_canonical` keeps the first `n + p + 2 = 8` knots, `0 0 0 0 .5 1 1 1`, so the first basis function is zero everywhere: the curve starts at `s + l1 t1`, not at the start vertex `s`, and at its knot it is the middle of `X` and `e + l2 t2`, not `X`. The arms `l t` use the uv curve's derivative as it comes, not a unit tangent, so their length scales with that curve's parametrisation. The pin's caller (`calc_rail_rail_interpolation_with_solvers`) lifts this curve and makes it the edge between the two corner vertices, so the edge misses one of its vertices.
- The truth: the edge has to reach both of its vertices. The function is named and documented as a cubic with a 0.3 bulge toward the rails' crossing. The cubic over the same five points and knots starts at `s`, ends at `e`, and is tangent to both rails there.
- scx (row `PF1288`, blend-rails1 slice 2, ruled 12-06): `mixed::concave_nxn::wr300_cubic` builds that cubic, with unit rail tangents. It is used where the pin's test (`test_rail_rail_interpolation_curve`) fires: the corner vertex lies on the convex side of the side. `scx-difftest t_blend_replay::a_concave_nxn_corner_with_a_large_k_takes_the_wr300_cubic_tangent_to_the_rails` holds it on `box_diff_cyl`'s body with its concave end arcs rounded 1.0 over the other edges' 0.1: the body is a solid with no findings, and each corner side reaches its vertices tangent to the rails.

Evidence: the pin's source at the current pin, read with `create_canonical`'s knot handling (`b_spline_curve/p1.rs`). No pin probe has been run (research 88, "blend-rails1 port slice 2 as built").

### `concave-nxn-chamfer-k-refuses`

**The pin refuses a concave N x N corner on a plane `T` whose opposite edge `K` is a chamfer.** (Narrowed 12-09, blend-rails-3: on a curved `T` the pin builds it, below.) For a `Linear` opposite edge, `calc_rail_rail_interpolation_with_solvers` (`fillet_geom/p2.rs`) makes the side on `T` the line between the two mates (`create_line_segment`). At an `NByNConcave` corner it then calls `test_rail_rail_interpolation_curve` (`fillet_corner/p1.rs`) on that line, which unitizes the curve's second derivative at the corner vertex's foot. A line has none, so the unitize refuses (`Vec3::unitize: zero-length vector`, surfacing as `corner_edges_not_computed` / `EdgeGeometryNotCalculated`), and the corner never builds. The `Linear` branch is dead at this corner.
- The truth: such a corner exists (a straight side on the plane `T`, the chamfer's cut, the rounds' sections) and could be filled; the refusal is a defect of the corner test, not of the shape.
- scx (row `PF1288`, blend-rails2 slice 1): refused the same corners by name, up front from the asks: `ConcaveNxNStep::ChamferK` (`concave_nxn_chamfer_k`, kind Unsupported). Row `PF2421` (blend-rails-9 slice 1, ruling 12-09) removed that refusal and its cause: the plane corner builds by the curved-`T` path below with no code of its own (the leaning step at 15 and 0 degrees and the notch, `K` chamfered 0.3 over 0.5 rounds: solids with no findings at `Scope::Full`, the fill G1 to every neighbour along each side; `scx-difftest t_blend_replay::a_concave_nxn_corner_with_a_chamfered_k_on_a_plane_t_builds_g1`). Beyond the pin: no pin volume to compare.

- On a curved `T` (not a plane, both ends `Mate`) the same branch makes the line in `T`'s own (u, v) between the mates, lifted onto `T`: a curve with curvature (on a cylinder a helix piece), so the corner test passes and the corner builds. Pin probe at ba1011fe0d (blend-rails-3), only the three edges at the corner blended, `A` and `B` rounded 0.5, `K` chamfered 0.3 (`curved_step`'s block, side radius 20): built, `check_brep` Level2 valid, 883.940473675201 (rounded `K` 0.3: 883.806105084618); with `A` 0.1, `B` 2, `K` 0.05: 880.759960046561; the sphere side of radius 20: 866.929949898401. The plane notch (`[-5, 5]^3` less `[0, 6]^3`) still refuses at `calc_corner_edge_geom`. scx refuses both up front (`ChamferK`); the curved-`T` build is a parity gap, row `PF2421`. With every edge rounded 0.5 but the seam (`curved_step` with `K` chamfered 0.3) the pin builds 878.373593549770 at side radius 20 and 852.830596508967 at 8.
- The pin's curved-`T` side is not tangent to the rails: `Linear` sets no derivatives, so the side leaves each mate across `A`'s or `B`'s rail. No surface is then G1 to both the round and `T` at the mate, so the pin's corner face has a crease there that WR-547 meets only at its stations. The probed side (radius 20) is a helix piece to about 6e-6: its angle is linear in `z` to 1e-6 relative. Ruled 12-09 (`PF2421`, option (b) as amended, on purpose): scx takes the tangent interpolant on `T`, `K`'s flat strip and a kinked corner fill G1 to each side along its whole length, kinked only at the two corners where `K`'s strip meets the rounds (the inputs' own kink), so its volumes differ from the pin's by the sliver between the two sides.
- scx (row `PF2421`, blend-rails-9 slice 1): built. The three edges only (`A`, `B` rounded 0.5, `K` chamfered 0.3), scx against the pin: cylinder side 20: 883.929490275120 / 883.940473675201 (-1.098e-2); 12: 872.918156724210 / 872.929400306229 (-1.124e-2); 8: 857.902026658385 / 857.912903963250 (-1.088e-2); sphere side 20: 866.918449325445 / 866.929949898401 (-1.150e-2); 12: 843.446941122462 / 843.459059512797 (-1.212e-2); 8: 809.274151835007 / 809.286117877571 (-1.197e-2). Each is a solid with no findings at `Scope::Full`; the fill is G1 to every neighbour along each side within 1.4e-11 rad. scx sits below because its side on `T` bulges toward the rails' crossing where the pin's runs straight across `T`'s parameters (the sliver between them is the gap). With every edge rounded 0.5 (`curved_step`, `K` chamfered 0.3) scx builds 878.421857662612 at 20 and 852.878966716999 at 8, +4.826e-2 and +4.837e-2 over the pin: the sum, to 1e-5, of this corner's gap and the far end of `K` (at `x = 0`, where `K` meets the two step edges, all three concave), +5.925e-2 at both radii (the pin's probe of `K` and those two edges only: 884.869157400370 and 858.829779521959; scx 884.928404913230 and 858.889027034819, 18 faces to the pin's 14). That corner is a different corner class and was not checked against truth (research 88, "blend-rails-9 port slice 1 as built"). `scx-difftest t_blend_replay::a_three_edge_concave_nxn_corner_with_a_chamfered_k_builds_g1` and `a_concave_nxn_corner_with_a_chamfered_k_on_a_curved_t_builds_g1` hold the volumes, findings and seam angles.

Evidence: pin probe (blend-rails2), `FilletSession::prepare_per_edge_constant_radius` with `Linear` on `K`: `box_diff_cyl`'s body with the groove's end arcs chamfered 0.05 to 1.5 over the other edges rounded 0.1, and an L-shaped step (`[-5, 5]^3` less `[0, 6]^3`) with its step edge chamfered 0.3 and 1.0 over 0.5 rounds: all refuse at `calc_corner_edge_geom`. The same bodies with `K` rounded build (953.650086638743 for the groove at 1.0; 868.590427536917 for the step at 0.3 over 0.5).

### `loft-circle-seam-twists`

**The pin's loft pairs a one-curve closed section by where its curve was begun, so a circle on a frame turned a quarter about the loft gives a twisted wall.** `create_skin_from_faces_traced` (`p3/construct.rs`) moves a section's start (`align_section_loop`) only where its plane turns from the one before or faces back; on parallel sections it keeps the caller's pairing "byte for byte". A section that is one closed curve (a circle) has no joint, so its start is only the circle's reference direction. The pin's `loft` with a square of half-width 20 holding a bore of radius 5, lofted straight up 20, the bottom circle on axis -z from +x and the top one on axis -z (or +z) from +y, gives 30952.802448803406 for the prism's 30429.2036732051: the bore is a ruled hyperboloid a quarter turn twisted. The same call with the top circle from +x gives 30429.203673205106.
- The truth: the two circles are the same bore's ends; a circle's start carries no pairing, and the straight bore is the solid asked for.
- scx (row `PF1705`, make-sc1 slice 1): `scx_make::loft` starts a section that is one curve at its knot nearest the section before on parallel sections too (sections with joints keep the caller's pairing, as the pin does); and the nearness is read at the same fraction of each curve's domain, as the pin's `align_section_loop` reads it (scx compared raw parameters, so a turned-round circle on its negated domain was also started a quarter turn off). `scx-make loft_capped::a_hole_on_an_opposite_frame_stays_straight` holds five frames of the top circle at the prism's volume.
- scx (row `PF1720`, make-sc1 slice 3): a full circle is begun again exactly at its point nearest the section before's start (not at a knot), so a reference turned by any angle gives the straight wall; `loft_capped::a_hole_on_a_frame_turned_any_way_stays_straight` holds five angles, both normals and both senses at the prism's volume. The pin keeps the twist.
- Not covered: other one-curve sections (an ellipse, a closed spline) still start at their nearest knot.

Evidence: pin probe (make-sc1) of solidcore-ops `loft` with `Curve::Arc` sections at the current pin (research 88, "make-sc1 slice 1 as built").

### `torus-seam-corner-trace-stops`

**The pin's intersection of a torus with its bitangent plane stops where the curve reaches the torus's corner of both seams.** `Surface::global_surface_intersect` of the torus `R 3, r 1` about z over its whole domain against the plane through the origin with normal `(0, -1/3, sqrt 8 / 3)` (a degree-1 NURBS net over `[-5, 5]^2` in its frame) answers with no error and one curve, 0.329 long, from `(3.98198, 0.30955, 0.10944)` to `(4, 0, 0)`, the torus's `u = 0, v = 0` corner.
- The truth: the plane cuts the torus in its two Villarceau circles, centred `(+-1, 0, 0)`, radius 3, in the plane, total length `12 pi`; both pass through `(4, 0, 0)` and `(-2, 0, 0)` and cross at `(0, +-8/3, +-sqrt 8 / 3)`.
- scx (row `PF1165`, ssi-pf2 slice 1): traces both circles through their crossing nodes, within `1e-6` of the circles at 65 points of each branch (`scx-ssi tangent::crossing_nodes_are_traced_through`, every form). Until then scx refused the same pair `Unresolved` at a node, its march stalled at the same corner.

Evidence: pin probe (ssi-pf2), `Torus::new` over `[0, 2 pi]^2` and `BSplineSurface::from_nurb` of the bilinear net, `global_surface_intersect` with both surfaces' edges used and `approx_tol3d(1e-6)` (research 88, "ssi-pf2 port slice 1 as built").

### `rational-edge-volume-status-1001`

**The pin reads a cube with one rational edge of strong weights and then cannot take its volume.** `solidcore_cadir::read_bodies` of cadmpeg's unit cube (10 mm) with edge 0, `(0,0,0)` to `(10,0,0)`, made a NURBS over `[0, 10]` reads one solid, not opened, but `Body::from_record` then `volume(1e-9)` answers `Status(1001)` for degree 1 weights `[1e12, 1]` and for degree 2 points `(0,0,0), (5,0,0), (10,0,0)` weights `[1, 1e10, 1]`. The same shapes read slowly where they build: degree 2 `[1e10, 1, 1]` 67 s, `[1e12, 1, 1]` 48 s, degree 3 `[1e12, 1, 1, 1]` 56 s.
- The truth: each edge is the straight segment between its ends (positive weights, collinear points), so the solid is the cube, volume 1000.
- scx: reads every one of these as the cube in 2-120 ms, volume exact (the degree-1 two-point edge as its line since PF1781); a curve whose weight zero lies within a double's step of its domain is refused early by `NurbsCurve::check_weight_zeros` (PF1803).

Evidence: pin probe (cadir-weight1, 303f928276), research 88 "cadir-weight1 port slice 1 as built".

### `absolute-weight-limit-refuses-harmless-curves`

**The pin refuses rational curves by absolute weight size, not by what the weights do to the curve.** The record validation (`solidcore-record` `brep.rs`: weighted coordinates at most `1e12`, weights at least `1e-12`) refuses, in the same probe, degree 2 weights `[1, 1e-13, 1]` (the edge then opens the region as a sheet of the other faces) though the curve is harmless (zeros of its weights at `1/2 +- i/2`), and every shape from weight `1e13` up, `[1e13, 1, 1]` among them, whose weight zeros are `3e-6` from the domain (in `u`). Scaling all weights by one factor gives the same curve and changes the pin's answer.
- The truth: the curve is the segment; the cube's volume is 1000.
- scx: builds them all, volume exact; it refuses only a curve whose weight function has a zero within a double's step of its domain (PF1803), which no enclosure can settle.

Evidence: as above.

### `f32-cap-epsilon-scales-with-size-not-place`

**The pin's mesh reconstruction reads a cap's plane within `size * 1e-7`, the bounding box's diagonal, which takes no account of how far from the origin an f32 mesh lies.** `feature-mesh-fit` `mesh_reconstruction::prism` (and `parts::recover`) set `epsilon = (size.max(1) * 1e-7).min(tolerance * 0.01).max(1e-9)`, and a cap triangle has all its corners within `epsilon` of the cap's height. Binary STL rounds each coordinate to f32, and that moves a vertex by half an f32 ulp of the coordinate, which depends on where the coordinate lies, not on the part's size. The crossed bored block (60 x 40 x 30, bores R 6 along X and Y) placed at `(125, -212.5, 60)` in a tilted frame has coordinates up to about 260. The rounding there is about 7.6e-6 per coordinate and up to 1.3e-5 along a tilted cap normal, so two vertices of one cap can differ by up to 2.6e-5, against the pin's epsilon of about 8e-6. The pin tests f32 only in the plain frame, where axis-aligned planes stay exact.
- The truth: the mesh is the crossed solid within the fit (0.05); unrounded, both kernels read it as the intersection of its extrusions.
- The pin: by reading, its caps miss on the tilted f32 mesh (no pin probe run). scx at main: the same miss (its cap test is at the resolution, 1e-5), so `Form::Faceted` with `NotCrossed::TooFewAxes` (scx-mesh tests/crossed.rs `tilted_crossing_bores_stay_crossed_through_f32`, ignored as PF1831).
- scx (PF1831, built on area-mesh-bores-2-2): `stl::read` returns the facets with their accuracy (binary: half an f32 ulp of the largest coordinate, here 7.6e-6), `Facets::weld` keeps it on the `TriMesh`, and recognition joins axis votes within the turn the rounding allows, takes each joined axis as its triangles' summed area vectors with a derived turn bound, and widens the cap, wall and cap-outline tests by `2 sqrt3 acc + diagonal * tan(turn)`. The tilted f32 block is `Form::Crossed` with 3 axes, volume within the f32 bound. The same facets welded as exact (accuracy 0) still give `TooFewAxes`, as before.

Evidence: scx-mesh tests/crossed.rs; research 88 "mesh-bores1 slice 1 as built" and the PF1831 slice.

### `iges-knot-reduce-averages-unsupported-lines`

**The pin's IGES knot correction moves a spline's joint by however far its unsupported control points lie.** `nurbs::iges::correct_dir` (`N_IgesCorrectCrvKnots`, `N_IgesCorrectSrfKnots`) reduces an interior knot of multiplicity `degree + 1 + k` to `degree` by replacing the `k + 2` control points (lines, for a surface) around it with their mean. The `k` middle ones have basis functions whose knots are all the one value: they have no support and never reach the spline. Averaging them in moves the joint by up to their distance from it, with no bound and no accuracy check.
- The truth: the spline as written is the one its supported points define; dropping the `k` points and `k` knot copies leaves it unchanged, with a break of `degree + 1` whose two sides are the written ones.
- The pin: by reading (no probe run), a linear curve with knots `[0, 0, 1, 1, 1, 2, 2]` and points `(0,0,0), (1,0,0), (5,1,0), (1,0,0), (1,1,0)` becomes knots `[0, 0, 1, 2, 2]` and points `(0,0,0), (7/3,1/3,0), (1,1,0)`: its joint moves to the mean of the three middle points, 1.37 from `(1, 0, 0)`, where the written curve turns.
- scx (ruled 12-07, ledger-nurbs-surface-1 slice 3): `scx_step::geom::breaks::join` drops the unsupported lines exactly, then joins the break by PF1637's rule (the mean of the two sides within the record accuracy, its bound reported; farther apart, the typed `Multiplicity` refusal).

Evidence: scx-step `geom::breaks::tests::lines_without_support_are_dropped_exactly`, `geom::tests::rows_without_support_are_dropped_and_the_break_joins_exactly`, `a_curve_line_without_support_is_dropped`; research 88 "ledger-nurbs-surface-1 port slice 3 as built".

### `surface-weight-range-refuses-reweighted-quadric`

**The pin refuses a rational surface by its weights' range, though a reweighting changes only its pace.** A STEP solid of three faces (two planes and a side written as the exact rational B-spline of the cylinder radius 5, height 10), the side's weights at `v = 0` scaled by `sqrt(R)` and at `v = 10` by `1 / sqrt(R)`: the pin (goldens `build_rust` on `solidcore_step_export::import`) builds it at `R = 1` and `1e2` (3 faces, stitched, one solid), and from `R = 1e4` (and at `1e6`, `1e10`, `1e15`) makes only the two planes, the side failing with status 1001 (`weights_are_valid`: a weight outside `[1e-3, 100]`), so no solid.
- The truth: a weight scale along a direction of one Bezier span is a Mobius reparametrisation; the side is the cylinder for every `R > 0`, the solid's volume `250 pi`.
- scx (row `PF1835`, step-reweight1 slice 1): builds the solid as the cylinder for every `R` from `1e2` to `1e17` (the file's number limit stops `1e20`), volume `250 pi`, recognition levelling the weights exactly (powers of two) first. `scx-step analytic::a_reweighted_cylinder_is_built_as_the_cylinder`.

Evidence: pin probe (step-reweight1, 303f928276), research 88 "step-reweight1 slice 1 as built".

### `fill-crown-spoke-kink`

**The pin's crowned general fill kinks across the spokes between its patches.** `geom` `fill_iso::crowned` moves each control point clear of the held rows along its own patch's normal at its Greville abscissae, a shared point once. Across a spoke (between a ring patch and its neighbour or the inner patch, or between two patches about a centre) the rows beside the shared one move along different normals by different bumps, so the patches no longer meet tangent there. The pin measures it again (`measure`) but checks only the points, so the kink is returned at any continuity asked, only reported in `PatchReport::normal_deviation_deg`.
- The truth: a G1 fill's patches meet tangent across their own joins (the uncrowned fill holds them within the angle tolerance, 0.05 degree).
- The pin (303f928276, probe on the 20 mm cylinder's end, its rim in the ring layout, no guides): G1 crown 0.25 reports 14.55 degrees, crown -0.25 60.78 degrees; G2 crown 0.25 24.08 degrees, -0.25 94.65 (129.59 at any station). The walls are held. The one-patch box top has no spokes and no kink (0.037 degree).
- scx (PF1848, sc-fix14 slice 1): the pin's crown as written, for parity; the spoke joins' proved angles (`Hole::inner`) are the pin's within a few hundredths of a radian (0.250, 1.056, 0.421, 2.474 rad), so the kink is reported, not hidden. A crown that moves the rows beside a spoke together (one normal per spoke) is post-parity work.

Evidence: scx-surfacing tests/fill.rs `a_cylinder_end_crowned_is_the_pins_ring_crowned`; research 88 "sc-fix14 port slice 1 as built".

### `torus-slide-refused-with-closed-form`

**The pin refuses two slides of a torus whose swept volumes have closed forms.** `swept_volume` (`slide_characteristic`) on a ring R 3, r 1 slid square to its axis fails with status 1001 after 60.2G instructions; the same ring beside a 2 mm block slid (0, 7, 0) is refused `NotOneFoot` after 18.9G.
- The truth: both swept volumes are unions of the ring's two end positions with the solids its characteristic curves sweep (meridian planes and the major-radius cylinder for the square slide), so the volumes have closed forms; the ring plus block gives 232.33741975.
- scx (ledger-sweep-2 slice 3): the square slide builds on the revolved route (`square_axis`), the ring plus block on the prism route with the pin's torus characteristics, at the closed form; a lean stays refused (`TorusSlide`) as in the pin.

Evidence: scx-make tests/sweep_revolved.rs `a_ring_beside_a_block_slid_square_to_its_axis_is_cut_on_its_meridians_and_rims`; research 88 "ledger-sweep-2 slice 3".

### `edge-roll-near-wall-normal-refused`

**The pin refuses a concave round that rolls onto a sharp edge when the ball lies within its angle tolerance of the wall's normal, though the ball touches the floor and the edge.** The pin's `carried_rolled` (#24374) asks the ball's direction from the edge it rolls on to lie inside the edge's fan by a margin: the kernel's angle tolerance (0.5 degrees) for a lone round, the 10 degree tangency tolerance for a ball on two edges. An L wall (a 2 thick wall 10 high on a 2 thick floor, 20 long) with its inside edge rounded at 8.0001: the ball's direction from the wall's top edge is 0.14 degrees off the wall's normal, so the pin refuses (`TooLarge`, `RailLeavesFace`, naming 7.98..8.0), and builds 8.1.
- The truth: a ball of radius `r > 8` resting on the floor and the top edge exists for every such `r`; its section adds `20 (r c - (c (r - 8) + r^2 asin(c / r)) / 2)`, `c = sqrt(r^2 - (r - 8)^2)` (the pin's own `edge_contact_section`): 274.69721805 at 8.0001.
- The pin: refuses 8.0001 by the margin, a tolerance cap rather than a geometric limit (pin test `concave_round_edge_contact_variants_and_l_wall_margin`).
- scx: builds both at the closed form; its fan test is strict (`on_edge::in_fan`, 1e-9 rad), as for a single ball on one edge only the side of the fan matters.

Evidence: scx-blend tests/edge_contact.rs `a_round_just_past_an_l_wall_rolls_on_its_top_edge`; research 88 "ledger-blend-5 port slice 1 as built".

### `boss-rim-edge-roll-refused`

**The pin refuses a concave round at a shallow boss's foot that is wider than the boss is high, though the ball can roll on the boss's sharp top rim.** A boss of radius 4 and height 0.3 on a plate, its foot edge rounded at 0.6: the pin refuses (`TooLarge`, `RailLeavesFace`, naming 0.28..0.3) because its rolls onto an edge are looked for only on a straight edge or a closed form that rolls no side, not on a curved edge's sections (pin test `concave_round_edge_contact_variants_and_l_wall_margin`, "Shallow circular boss").
- The truth: the ball of 0.6 resting on the plate and the rim touches both (its centre 0.6 above the plate, 0.6 from the rim at `rho = 4 + sqrt(0.27)`); the round is the torus it sweeps, adding the section `P F Q` less the ball's segment turned about the axis (Pappus): 1.17420... mm^3.
- The pin: refused.
- scx: builds the torus at the closed form (row PF1865). Before this slice, scx main built the round continued past the rim and trimmed at the boss's top (1.80927), a ledge under a ball that touches no wall: wrong, now gone.

Evidence: scx-blend tests/edge_contact.rs `a_round_past_a_shallow_boss_rolls_on_its_rim`; research 88 "ledger-blend-5 port slice 1 as built".

### `horn-torus-pole-checked-manifold`

**The pin's body check passes a horn torus, whose boundary is not a manifold at its pole.** A horn torus (minor radius equal to the major) touches its axis at one point. Near that point the solid is everything but two thin cusps along the axis, one above and one below. So its boundary is two sheets that meet only at the pole. The pin's #26883 (SolidCraft #20428) moved the pole onto the tube's seam so that its check stops reporting "Bad Internal Pole", and its test `a_horn_torus_passes_the_check_with_its_pole_on_the_seam` asserts no failures at Level0 and Level2 (read from the pin source, at 2, 1e5 and 1e-3).
- The truth: the boundary is not a 2-manifold at the pole (two sheets meet at one point), so the body is a solid with one non-manifold vertex. Its volume, `2 pi^2 R r^2`, is the same either way.
- scx (ledger-misc-1 slice 1): `scx_make::torus` builds the horn torus with its pole on the face's boundary (its two collapsed edges), as the pin now does. `scx_check` reports the one true finding, `VertexNotManifold` at the pole, at every scale, and nothing else. The ring torus is clean. The test asserts exactly that.

Evidence: scx-make `round::a_horn_torus_passes_the_check_with_its_pole_on_the_seam`; research 88 "misc port slice 1 as built".

### `draft-boss-over-side-unmerged`

**The pin's draft with a boss over the drafted side returns the body and the boss as two unmerged shells sharing a face.** The cylinder r 20 x 60, its top rim rounded 2, a boss r 2.4 x 4.8 standing on the top's plane at rho 21 (or 22.3), overhanging the side; the side drafted out 3 degrees about the floor. The pin takes the boss off (#25310), drafts, remakes the round and puts the boss back, and returns the two pieces touching over the band of the top they share (87822.857883312 at rho 21), which is no solid.
- The truth: the drafted top's flat runs to rho 21.04, so the boss's underside shares the band of the flat from its foot (rho 18.6, or 19.9) to 21.04 with it, and overhangs the remade round past it (a tangent cusp at the contact arc, a boundary edge). The body is the lean-out cylinder and the boss merged: one solid, its volume the two summed (87822.857883312 at rho 21).
- The pin: by the scx test's record of it (`draft_standing.rs`, row `PF737`), two pieces.
- scx (PF1841, ledger-offset-6 slice 1, ruled 12-07): builds the merged solid, Class::Solid, at the closed form; before PF1841 it refused `BreaksThrough`.

Evidence: scx-offset tests/draft_standing.rs `a_boss_over_the_side_itself_stays_while_the_side_drafts_in`; research 88 "ledger-offset-6 port slice 1 as built".

### `fill-pole-pick-order`

**The pin's crowned general fill of a three-sided hole changes with the order the edges are picked.** `kernel` `picked_loop` starts the loop at the last edge picked, and `geom` `fill_iso` collapses the side before the loop's first corner to a pole there. A crowned pole is not symmetric about the hole, so the same hole and the same settings give a different surface by the order of the picks.
- The truth: one hole and one set of settings give one surface; the order of the picks says only which edges.
- The pin (303f928276, probe on the triangular prism `(0, 0), (10, 0), (0, 10)` 2 mm tall, its top removed, G1 crown 0.25, no guides): the open edges picked in record order make 297.5676665111 mm^3 (the pole at `(10, 0)`); the same picks rotated by two make 279.3433288116 (the pole at `(0, 0)`).
- scx (PF1848, sc-fix14 slice 3): the pole is the loop's first corner, which comes from the body, not the picks; the surface is the pin's with its pole there, 279.3433288115, for every order.

Evidence: scx-surfacing tests/fill.rs `a_triangle_top_crowned_at_g1_is_the_pins_pole_crowned`; research 88 "sc-fix14 port slice 3 as built".

### `setback-corner-depends-on-edge-order`

**The pin's set-back corner of three unequal rounds changes with which edge carries which radius, where a mirror image says it cannot.** The block 10 x 10 x 10 (`make_box` at the origin), its three edges at the corner (10, 10, 10) rounded 1, 2 and 3, one radius each, `Corners::Filled`. Swapping two axes is a mirror image of the block, so every assignment of the three radii to the three edges gives the same solid.
- The truth: one volume for all six assignments.
- The pin (303f928276, probed): 15 faces, 36 edges and 23 vertices every time, but 970.199456566 to 970.199456570 mm^3 where the 3 is on the x edge, and 970.071347238 to 970.071347475 where it is on the y or z edge, 0.128 mm^3 less.
- scx: 970.1994566 to 970.1994569 for every assignment (the fills of the different orders are not one patch, 3.7e-7 apart), the pin's x-edge answer.

Evidence: scx-blend tests/corner.rs `three_unequal_rounds_at_a_corner_set_back_alike_in_any_order`; research 88 "ledger-blend-20 slice 1 as built".

### `fit-empty-ball-where-faces-meet-again`

**The pin's ball fit (`fit_size.rs` `ball_touching`) takes the empty ball at a boundary point where the edge's two faces meet again, and whether it does is left to rounding.** The fit sizes a blend by the balls touching one face at each point of its boundary and the other face's surface; a point lying on both surfaces is touched only by the ball of radius 0. The pin keeps such a point when `h(0) = (q - f) . n' > 0` exactly, so a rounding error of either sign decides it, and a kept point bounds the blend at about 0.
- The truth: on a cylinder of radius `R` sliced by a plane `d` from its axis (the axis on the body's side, `d < R`), a ball on the flat face at its far long edge has its centre at `|c|^2 = R^2 - 2 d rho + rho^2 > (R - rho)^2` for every `rho > 0`: no ball but the empty one touches both there, so that edge bounds no setback. A two-distance fillet `[1, 2]` on the near long edge has room; the faces are not straight in section, which is why it is refused.
- The pin (303f928276, probe by ledger-blend-16): the half cylinder (`d = 0`, radius 5) is refused `NoRoom(RailLeavesFace)` at `check_conic_room`; the cylinder of radius 10 sliced 5 off its axis passes the room check and is refused at its fillet surface. Same geometry, the answer chosen by the sign of a rounding error.
- scx (PF1922, ledger-blend-21 slice 2): `fit::ball_through` reads a point within the body's zone of the other surface as on it (no bound), so all four probe bodies (half cylinders radius 5 and 10, slices at 5 and -5) are refused `ConicNotStraight`; before, scx refused all of them `ConicNoRoom` with a fit of 1e-20 to 4e-15.

Evidence: scx-blend tests/two_distance_conic.rs `two_distance_fillet_refuses_faces_not_straight_in_section`; research 88 "ledger-blend-21 slice 2 as built".

### `spline-prism-top-rim-volume`

**The pin's round of a spline-walled prism's top rim takes off about half the volume it should.** The prism 10 high on the profile `(0, 0)`, `(20, 0)`, `(20, 10)`, a cubic over `(15, 16)` and `(5, 16)` to `(0, 10)`, back to `(0, 0)` (2630 mm^3, its spline wall a NURBS face); its four top-rim edges rounded 1 in one ask, `Corners::Filled`.
- The truth: the profile is convex and the vertical edges stay sharp, so the rounds mitre and the body's section at height `9 + h` is the profile eroded by `1 - sqrt(1 - h^2)`. Integrating the eroded area (Simpson along the cubic's parallel curve, Gauss-Legendre over the height) takes off 13.0991897529, so the body is 2616.9008102471 (converged to 1e-10). A first estimate by Steiner's polynomial gives 2616.90073: it leaves out the curvature terms at the line-cubic corners.
- The pin (303f928276, probe): 10 faces, 24 edges and 16 vertices, 2622.6633666444864. That takes off 7.34 of the 13.10.
- scx: 2616.9008102518, Class::Solid, 4.7e-9 from the truth.

Evidence: scx-blend tests/spline_prism_rim.rs `a_spline_prism_s_top_rim_round_takes_off_the_eroded_profile` (row PF1934).

### `screw-bored-block-volume`

**The pin's screw sweep of a block bored beside the axis is 3.4e-6 over the swept volume.** The block 4 <= x <= 6, -1 <= y <= 1, 0 <= z <= 1 with a bore of radius 0.5 about the upright line through (5, 0), screwed 60 degrees about z rising 1 (`swept_volume`, `Motion::Screw`).
- The truth: on each cylinder of radius `rho` about the axis the body is a set of angles times the height [0, 1], and its sweep is that set moved along the helix's slope, whose area is piecewise linear in the angle, so exact between its breaks. Integrated over `rho` by tanh-sinh quadrature (breaks at 4, 4.5, sqrt 17, 5.5, 6, sqrt 37): 19.0629638783374, stable to 3e-14 between levels. The same integration gives helical milling of a rod 13 pi to 2e-15.
- The pin (303f928276, probe): 19.062967289546, valid. Its rod (13 pi) is right to 1e-14, so the gap is the bore's walls (the pin reads its screw walls through BSpline nets).
- scx: 19.06296387833843, 1e-14 from the truth.

Evidence: scx-make tests/sweep_screw.rs `a_block_bored_beside_the_axis_screwed_has_its_swept_volume` (row PF1939).

### `sphere-quarter-union-inside-out`

**The pin's union of a ball's lower quarter with the same ball's upper half, quarter first, gives a body its own mass refuses.** The ball of radius 8 about (40, 8, 10) (`make_sphere` at the origin, not turned, then moved); its lower quarter is its intersection with the box 20 x 20 x 10 turned -45 degrees about z with its corner at (40, 8, 0) (the wedge between the half-planes at -45 and 45 degrees, z below 10); the upper half is the same ball turned by pi about z intersected with the box from (20, -12, 10) of size 40 x 40 x 10. The quarter's sphere face holds its seam.
- The truth: five quarters of a half ball, 2/3 pi 8^3 x 1.25 = 1340.41286553164 mm^3, one solid.
- The pin (303f928276, probe): the union quarter first answers a body (4 faces, 8 edges, 6 vertices) whose `mass_properties` refuses it ("nonpositive mass or volume"); the other order builds 1340.4128655316454. With the quarter cut from the turned ball (its seam off the quarter) both orders build the truth.
- scx: both orders build one solid of 4 faces and the truth's volume.

Evidence: scx-boolean tests/sphere_run_on.rs `a_quarter_holding_its_own_seam_joins_the_upper_half` (row PF1942).

### `pinched-profile-turned-loses-its-holes`

**The pin's revolve of a profile whose loops touch at a point builds a body that passes its check but leaves the holes out of the volume, and its translate sweep of one along an arc fills the hole.** The WR-591 plate (the 10 x 6 outline and the triangle `(0, 3), (2, 3.5), (2, 2.5)` touching it at `(0, 3)`) and a 10 x 6 plate with two triangles touching each other at `(5, 2)`, revolved a whole turn by `ops::sweep::revolve` (cap on) about a line 5 off the plate, and swept by `sweep_placed`.
- The truth (Pappus, the holes' areas and centroids in closed form): the plate about `x = -5` along y is `2 pi (600 - 19/3)` = 3730.1176773623 mm^3, about `y = -5` along x `2 pi 472` = 2965.6634649888; the two-triangle plate about `x = -5` is 3510.2061916110 and about `y = -5` 2827.4333882308. Along the arc of radius 20 through 0.5 rad (about y), translated, the plate is `59 * 20 sin 0.5` = 565.7221355530.
- The pin (303f928276, probe): every revolve passes `check(CheckLevel::All)`, but at 3769.9111843078 (`2 pi 600`, the outline alone), 3015.9289474462 (`2 pi 480`), 3744.7784430790 and 3028.4953180606; a part turn of the same profiles is refused status 1001; the translate sweep along the arc is 584.8991570971 (`61 * 20 sin 0.5`, the hole added). A plate with the triangle clear of the outline revolves right (3723.8344920551). Along a straight line both plates sweep right (`A l`).
- scx: a pinched region is refused by name, `PlanarError::Pinched` at the pinch, by revolve and by the plain sweep off a straight line; along one straight line the sweep is the extrusion, at `A l`; translated (or by any shape laws) along a smooth open path it is built on the procedural walls with its holes (PF1946), and translated round corners run by run (PF1961: along the L up 6 then on to `(3, 0, 12)` the two-triangle plate 672 = `56 12` as the pin's; the WR-591 plate 708 = `59 12`, the pin's 731.9999999999999): the plate along the arc 565.7221355530 to `1e-6`, the two-triangle plate 536.957.

Evidence: scx-make tests/profile_pinches.rs `a_revolve_refuses_a_pinched_region`, `a_pinched_profile_followed_round_a_corner_is_refused_at_the_pinch`, `a_pinched_profile_sweeps_along_a_straight_line_as_its_extrusion`, `a_pinched_profile_by_laws_along_a_smooth_path_keeps_its_holes`; scx-rig tests/ops.rs `a_pinched_profile_translated_along_an_arc_keeps_its_holes`; research 88 "ledger-surface-9 slice 1 as built" and "slice 2".

### `ball-trimmed-block-deep-inset-refused`

**The pin's solid offset of #25013's body refuses an inward offset from about 4 on, where the inset is a solid.** The 60 x 40 x 25 block `[-30, 30] x [-20, 20] x [0, 25]` intersected with the ball of radius 35.75 about `(0, 0, 12.5)`; every face moved in by `t` with the faces extended (`offset_solid(body, -t, false)`).
- The truth: the body is convex (every edge convex), so the points at least `t` inside it are the block moved in by `t` intersected with the ball of radius `35.75 - t`: `box_ball(30 - t, 20 - t, 12.5 - t, 35.75 - t)` by z-slices, a solid until `t = 12.5` (the slab's height `25 - 2t`), nothing past it.
- The pin (303f928276, probe): builds 3.0 (34882.124100135115, the closed form), 3.2 and 3.5; refuses 4, 4.5, 5, 5.5, 6, 9, 11, 12, 12.4 with status 1001, as it refuses 12.5 and on (empty).
- scx: `offset_faces` (all faces, `Join::Extend`) builds 4, 6 and 12 at the closed form, Class::Solid; past 12.5, `OffsetError::NoSolid`.

Evidence: scx-offset tests/shell_pin_cases.rs `a_block_rounded_by_a_ball_offsets_inward_to_nothing_past_its_inradius` (row PF1947).

### `pin-mitre-drops-a-round`

**The pin's mitred turn of two rounds at a convex corner whose walls are not mirror images can return one round and silently drop the other.** The cube `[-20, 20]^3` intersected with the same cube turned by `Ry(23.72°) Rx(25.13°)` about the origin (12 planes, 30 edges); every two edges meeting at a turn rounded together with `Turn::Mitre`, `r = 2` on both or `r = 2, 1.5`.
- The truth: the body less both rounds' regions. The two regions overlap at the corner only, so the removed volume lies strictly between the larger of the two rounds alone and their sum, and the body has 14 faces (12 planes, 2 cylinders).
- The pin (303f928276, probe): 18 of the 60 equal-radius pairs and 16 of the 2/1.5 pairs build a valid body of 13 faces whose removed volume is one edge's rounded alone to the digit: the second round is dropped with no error. For example the planes (0, 2) and (0, 6) edges: the pin removes 0.481272881, the (0, 6) edge alone; the (0, 2) edge alone removes 2.175780853.
- scx: 14 faces, both rounds, inside the bracket (2.636942484 for the example). The other 42 equal-radius pairs match the pin to 1e-6 mm^3.

Evidence: scx-blend tests/convex_turn_walls.rs (row PF1959, from PR #1 by `@AlexMitchellMus`).

### `torus-end-overflow-moved-edge-refused`

**The pin refuses a cliff overflow past a toroidal end face just past the cliff, and builds it a little further on.** The 10 x 20 x 30 box less the torus of radii 25 and 20 about the upright axis through (5, 56.23), centred at z = 15; its top edge x = 10, z = 30 rounded `r`. Past r = 10 the rail on the top runs off its far edge x = 0, and the round ends on the torus continued (#26204). The end face's edges with the sides x = 0 and x = 10 are spiric sections.
- The truth: the box less the torus's cut less the round's corner section, as the cone case of `cylinder_end_overflow` (the end `y = 56.23 - sqrt(R(z)^2 - (x - 5)^2)`, `R(z) = 25 + sqrt(400 - (z - 15)^2)`), by nested Simpson: 3891.25028045 at r 6, 3681.59389756 at r 9.9, 3534.07181356 at r 12.
- The pin (303f928276, probe): builds r 6, 9.9 and 12 at the truth (3534.0718134059 at r 12); refuses r 10.01, `CreaseTrimNotBuilt(MovedEdgeLeavesGeometry)` in `trim_at_creases`.
- scx: builds all four at the truth to 1e-10 relative, Class::Solid.

Evidence: scx-blend tests/cylinder_end_overflow.rs `an_overflow_past_a_toroidal_end_is_cut_by_the_torus_continued` (ledger-blend-50 slice 2).

### `plane-parameterisation-refused`

**The pin refuses a face moved onto a valid plane when the plane is parametrised other than the face's own.** Three local operations from the pin's own tests, each refused as not sound after `split_edges_at_step_corners_in` splits an edge at a gap end: a 20 cube's top moved to z = 80 on a plane over the unit square at 20 mm a unit (`a_far_top_on_a_unit_square_plane_is_refused_as_not_sound`, whose docs call it a defect of its own); a 60 x 40 x 20 block's top split at x = 30, the piece x < 30 raised 1 on a plane in another frame (`a_coplanar_neighbour_raised_off_its_twin_is_refused_as_not_sound`); a 10 cube's top moved onto the plane through (0, 0, 11) tilted 2 degrees about x, its frame a quarter turn from the face's (`a_quarter_turned_top_is_refused_typed_not_a_port_invariant`).
- The truth: each is a valid solid. 20 * 20 * 80 = 32000; 60 * 40 * 20 + 30 * 40 = 49200 (8 faces, a step); 10 * 10 * (11 + 5 tan 2 deg) = 1117.4603847.
- The pin (303f928276, instrumented probe by ledger-offset-29): refuses all three, `Unsound`.
- scx: builds each at the truth to 1e-9, Class::Solid, with no gap-end split. An scx plane is its frame only.

Evidence: scx-local tests/replace.rs `the_pins_step_corner_split_cases_build_at_their_closed_forms` (ledger-nurbs-1 slice 2).

### `equal-chamfer-distance-held-at-one-station`

**An equal chamfer of distance d holds d only at one station of an edge whose wedge varies, in solidcore and in scx alike (row PF1992, tier X).** Both make the chamfer the chord of one constant ball, whose offset is read at the middle of the edge's parameter interval (the pin's `prepare_sized_offsets`; scx's `chain::measure_chain`). The pin's own note says so: "with fixed offsets on a curved face, the sizes hold where the wedge was measured".
- The case: pt-3f7ae0dd18cfc3ea, an r 3 boss whose top is cut 30 degrees, with a slot at x 2..2.6, chamfered on its rim. The wedge runs from 60 to 120 degrees along the rim, so the setback runs from about 1.73 to 0.59 ball radii and equals d only at the middle.
- The truth: an equal chamfer keeps the setback d on both faces at every station, with a ball radius that varies along the edge.
- The pin: constant offsets read at its edge's middle (200.07 degrees round the rim).
- scx: the same definition, read at its exact ellipse's middle (200.905 degrees). For one ball the two kernels build the same chamfer: the volumes agree to 5e-11 (`scx-difftest t_chamfer_fits`). The distance each names for a fit differs only because the stations differ: 0.8266356 in scx, 0.8324581 in the pin.
- Accepted for parity (coordinator, 12-07). The keep-d chamfer is post-parity work, PF1992.

### `turned-top-over-tangent-boss-refused`

**The pin refuses to turn a block's top over a boss tangent inside the block's side, though the result is a valid solid.** A block `20 x 20 x 10` united with a boss r 5 at (15, 10), z 0..15, tangent inside the side x = 20 along x = 20, y = 10; the top replaced by the plane through (0, 0, 10) turned `t` about x (`scx_local::replace_faces`, the pin's `local_operation`).
- The truth: the block under the plane and the boss above it, `4000 + 4000 tan t + 25 pi (5 - 10 tan t)` while the plane stays under the boss top: 4673.9403 at 5 degrees, 4111.4579 at -5, 4448.8102 at 1. The vertex at the tangent line stays one vertex, where the turned top meets both walls.
- The pin (303f928276, probe): refuses all three, `SplitAtEdgeEnd` at plus and minus 5 degrees and `EdgeVanishes` at 1. Its `split_moved_face_pinches` keeps the touch but the walls through it are tangent (the same outward normal), so their offsets never part.
- scx: builds all three at the truth to 1e-9 (PF1978). Main refused 5 (`LoopsUnchecked`) and gave a defect at 1. At 20 degrees the plane passes over the boss top: `turned-top-past-boss-top-refused`.

Evidence: scx-offset tests/pin_move_pm1_8c.rs `a_top_turned_over_a_boss_tangent_inside_its_side_keeps_their_vertex` (ledger-brep-3 slice 1, landed by ledger-local-1).

### `turned-top-past-boss-top-refused`

**The pin refuses to turn a block's top past the top of a boss standing on it, though the result is a valid solid.** A block `20 x 20 x 10` united with a boss r 5, z 0..15, at (15, 10) (tangent inside the side x = 20) or at (14, 10); the top replaced by the plane through (0, 0, 10) turned 20 degrees about x (`scx_local::replace_faces`, the pin's `local_operation`). The plane rises past the boss top for y > 5 / tan t = 13.74, so the boss wall's foot crosses its top rim twice.
- The truth: the block under the plane and the boss above it up to where the plane meets its top. With `s = y - 10` and `s0 = 5 / tan t - 10`, the volume is `4000 + 4000 tan t + (5 - 10 tan t) (s0 sqrt(25 - s0^2) + 25 asin(s0 / 5) + 25 pi / 2) + (2/3) tan t (25 - s0^2)^(3/2)` = 5563.788, the same for both boss positions (the boss stays inside the block's footprint). Simpson across the disk agrees to 1e-4. The wall is cut between the two crossings, where the turned top and the boss top meet along a chord.
- The pin (303f928276): refuses it, `LoopsCross` from `resolve_crossing_loops_of_face` (its local operation does not cut a curved face's loop that crosses itself).
- scx: builds a Solid with 8 faces and 12 vertices at the truth to 1e-9 (PF1998, `scx_local::crossing::itself`). Main once built a Solid of 5562.718 (wrong), then refused it `LoopCrossesItself` (PF1981).

Evidence: scx-offset tests/pin_move_pm1_8c.rs `a_top_turned_past_a_tangent_boss_top_cuts_the_wall_where_its_loop_crosses`; scx-local tests/replace.rs `a_top_tilted_past_a_boss_top_cuts_the_wall_where_its_loop_crosses` (ledger-local-2 slice 1).

### `oblique-four-edge-round-refused`

**The pin refuses four rounds on a box cut by an oblique box from r 1.5, though they roll clear of each other (row PF1985, NodeCraft, PR #1 d576c6e8c).** The body is a box `[-20, 20]^3` intersected with the same box turned `Rz(-40.889684781257) Ry(49.3461521149458)` degrees. Its edges on planes (3, 10), (4, 9), (1, 7) and (4, 7) are rounded together with radius r.
- The truth: each round is the ball rolled between its edge's two planes. At every mesh point off the twelve planes, the point lies within 1e-6 of a round's cylinder (r from the line of the two planes shifted in by r, on the edge's side). Along every edge, 2 r clear of its ends, no point lies in another round's removed region. This holds at r 1, 1.4, 1.5, 1.81, 1.82 and 2. The result is a sound solid under the full check. At r 1 and 1.4, where the pin builds, the volume matches the pin's to 1e-8 (7.588674233 and 14.952887500 removed).
- The pin (303f928276, probe): refuses r 1.5 to 1.81 with `BlendFailed` 1001 ("a blend past its faces does not sew into the body along its creases and rails"), r 1.82 with `NoRoom`, and r 2 with `TooLarge { 1.8153684597, BandsOverlap }`.
- scx: builds every size, 16 faces (17.186465504 removed at 1.5, 25.110691532 at 1.81, 30.715117334 at 2). It refused from r 1.5 (`Unrolled { Cap }`) until PF1966's oblique tee (LB51-1).
- Under Suspected: the truth is a pointwise check of the built surface, not a closed form of the volume.

Evidence: scx-blend tests/convex_turn_walls.rs `the_oblique_four_edge_round_builds_past_the_pins_sizes` (ledger-blend-55 slice 3).

### `slanted-rim-notch-shell-refused`

**The pin refuses to shell a cylinder whose rim is notched at a slant, or whose tilted top is notched by a ball, once the offset passes (or nears) the point where the notch's lens goes.** Two families (rows PF2001 and ledger-offset-37 slice 1):
- The cylinder of radius 10 and height 20 less the cylinder of radius 4 whose axis runs through `(-12, 0, 22)` along `(0, -sin a, cos a)`, shelled closed by `d`. The pin (303f928276, probe) builds to `d = 3.5` and refuses from 4: at `a = 60°` `EdgeVanishes` at 4 and 5, `LoopGapUncertified` at 6; at `a = 70°` `LoopGapUncertified` at 4, 5 and 6. (At 80° it builds every depth.)
- The cylinder of radius 10 about `z` from `z = 0`, cut by the plane through `(0, 0, 20)` tilted 20° about `y`, less the ball of radius 4 about `(-13, 0, 24)`, shelled closed. The pin builds 1 and 2 and refuses 2.5, 3, 3.5, 4 and 5, `LoopGapUncertified`; with a cylinder or a cone notch in the same place it builds every depth.
- The frustum of radius `10 - z/20` from `z = 0`, cut by the same tilted plane, less the ball of radius 4 about `(-12, 0, 23)` (ledger-offset-37 slice 3), shelled closed. The pin builds 1, 2 and 2.5 and refuses 3, 3.5, 4 and 5 (`LoopGapUncertified`, face 1), past the event between 2.5 and 3; it builds the cylinder and cone notches there at every depth.
- The truth: shelling closed by `d` takes away the body's inward offset, which is the moved (eroded) cylinder less the notch grown by `d` (the points at least `d` from the notch); built independently with the booleans at every depth, and past the event, where the grown notch misses the moved body, the moved body alone in closed form (`pi (10 - d)^2 (20 - 2d)` for the first family). The lens goes at `d ≈ 5.0869` (60°) and `d ≈ 3.9105` (70°), and between 2 and 2.5 for the ball.
- scx: builds every refused depth to the truth to 1e-9, Class::Solid (60°: 4, 4.5, 4.9, 5 to 5.086 just short of the event, 5.5, 6; 70°: 3.85, 3.9, 4, 5, 6; ball: 2.5 to 5). Just short of the 60° event scx refused typed (`TopologyChanges`) until PF2011 (ledger-offset-37 slice 2).

Evidence: scx-offset tests/offset_topology.rs `a_rim_notched_at_60_and_70_degrees_shelled_past_its_offset_goes`, `a_rim_meeting_its_top_in_an_ellipse_notched_shelled_past_its_offset_goes`, `a_frustum_meeting_its_top_in_an_ellipse_notched_shelled_past_its_offset_goes` (the frustum's ball: scx builds 3, 3.5 and 5 to the truth, Solid).

### `turned-top-offset-past-boss-top-refused`

**The pin refuses to offset a turned top past the top of a boss standing on it, though the result is a valid solid.** The block and boss at (14, 10) of `turned-top-past-boss-top-refused`, the top first turned 10 degrees (both kernels build that), then offset `d` along its normal (`scx_offset::offset_faces`, `Join::Extend`; the pin's `local_operation` with the offset plane). At `d = 3` the plane `z = c + y tan 10 deg`, `c = 10 + 3 / cos 10 deg`, rises past the boss top for y > 11.07, so the boss wall's loop crosses itself.
- The truth: the block under the plane and the boss above it. With `t = tan 10 deg`, `A = 15 - c - 10 t`, `s0 = A / t`, `r0 = sqrt(25 - s0^2)`: `400 c + 4000 t + A (s0 r0 + 25 asin(s0 / 5) + 25 pi / 2) + (2/3) t r0^3` = 5947.0172466.
- The pin (303f928276, probe by ledger-local-3): refuses it, `LoopsCross { SharesEdge }`. At `d = 1`, where the plane stays under the boss top, both build 5285.9393429.
- scx: builds a Solid with 8 faces and 12 vertices at the truth to 1e-9 (PF1998's cut on the offset's route, ledger-local-3 slice 1). Main refused it `TopologyChanges`.

Evidence: scx-offset tests/pin_move_pm1_8c.rs `a_turned_top_offset_past_a_boss_top_cuts_the_wall_where_its_loop_crosses`.

### `side-drafted-past-boss-end-refused`

**The pin refuses to draft a side past the end of a boss standing on it, though the result is a valid solid.** A block `20 x 20 x 10` united with a boss r 4 along +x on its side x = 20 (centre (20, 10, 5), out to x = 23); the side drafted about the floor (pull +z) to lean out `a` degrees, onto the plane `x = 20 + z tan a` (`scx_local::draft_faces`; the pin's draft, its local operation with the drafted plane). At 20 and 30 degrees the plane passes the boss's end for z > 8.24 and z > 5.20, so the boss wall's loop crosses itself.
- The truth: the leant block and the boss past the plane. With `t = tan a`, `A = 3 - 5 t`, `s0 = A / t`, `r0 = sqrt(16 - s0^2)`: `4000 + 1000 t + A (s0 r0 + 16 asin(s0 / 4) + 8 pi) + (2/3) t r0^3` = 4423.5596042 at 20 degrees, 4604.9189680 at 30. At 10 degrees, where the plane stays inside the boss's end, both kernels build 4282.8076243.
- The pin (303f928276, probe by ledger-local-3): refuses 20 and 30, `LoopsCross { SharesEdge }`, wherever the boss cylinder's seam lies.
- scx: builds both as Solids with 8 faces and 12 vertices at the truth to 1e-9, through the draft and through `replace_faces` with the same plane (ledger-local-3 slice 1). Main refused the draft `LoopCrossesItself`. With the boss's seam inside the region past the end, scx builds the same (the seam turned clear of it first, PF2012, ledger-local-3 slice 2); before, it refused `GapDoesNotClose`.

Evidence: scx-offset tests/pin_move_pm1_8c.rs `a_side_drafted_past_a_boss_end_cuts_the_wall_where_its_loop_crosses`, `a_side_leant_past_a_boss_end_over_its_seam_builds_as_with_the_seam_below`.

### `g2-block-shell-inside-its-curvature-refused`

**A convex block rounded G2 and r1 along its top, shelled inward by 1.5, is refused `Collapses`, though no face's least radius of curvature is under 1.5.** The block `30 x 20 x 10`, its front top edge rounded G2 (the pin's `Blend::Curvature`, size 4), then its other top edges r1, shelled closed inward by `t` (rows PF2002, ledger-offset-39 slice 2).
- The truth: the body is convex, so shelling it by `t` takes away its inner parallel body, the points at least `t` inside, which is a solid wherever `t` is under every face's least radius of curvature; here the G2 face's, about 2.41, is the least, and the r1 rounds collapse to edges. No closed form or independent volume yet: scx's cavity at 1.5 less its cavity at 2 lies between the inner block's areas swept over 0.5 without and with the rounds (600 to 767 mm^3), which is all that is checked.
- The pin (303f928276, probe by ledger-offset-36): t 2 builds (cavity 2473.3334963843072); t 1.5 refuses `Collapses`; t 3 refuses `WallFolds` (past 2.41, as scx).
- scx: builds t 1.5 as a Solid within that bound, and t 2 at the pin's cavity to 1.4e-9.

Evidence: scx-offset tests/offset_drop.rs `a_g2_front_block_shells_inward_on_the_g2_round_s_net`.

### `valley-top-over-boss-refused`

**The pin refuses to replace a block's top by a valley cylinder under the top of a boss standing on it, though the result is a valid solid.** The block `20 x 20 x 10` with the boss r 5 at (14, 10) from z 0 to 15 of `turned-top-past-boss-top-refused`, its top (z = 10) replaced by the cylinder of radius 12 along x through (., 10, 25.5) (`scx_local::replace_faces`; the pin's `local_operation` with the cylinder). The valley's lower half `z = 25.5 - sqrt(144 - (y - 10)^2)` runs from 13.5 under the boss to 18.87 at the block's sides, and stays under the boss top across the boss, so the boss wall keeps one foot curve and nothing crosses.
- The truth: the block under the valley and the boss over it. With `s = y - 10`: `20 (20 * 25.5 - int_-10^10 sqrt(144 - s^2) ds) + int_-5^5 2 sqrt(25 - s^2) (sqrt(144 - s^2) - 10.5) ds` = 6133.1177 (the first in closed form, the second by Simpson in `s = 5 sin a`).
- The pin (303f928276, probe by ledger-local-4): refuses it, `SplitAtEdgeEnd` (offset step_gaps, at (15, 10, 10)), with the cylinder either way round. Raised to axis height 26.2 it refuses the same; at 27, where the valley passes the boss top, `LoopsCross { Unmerged }`. With the axis along y, or the boss seam turned 30 or 45 degrees, it refuses `LoopGapUncertified` or `Unsound`.
- scx: builds a Solid with 8 faces at the truth to 1e-9, with the cylinder either way round.

Evidence: scx-local tests/replace.rs `a_valley_top_over_a_boss_builds_to_its_closed_form`.

### `cone-pieces-offset-refused`

**The pin refuses to move a piece of a cone split along its rulings or by an arc about its axis, though the result is a valid solid.** A cone r5 -> r2 over height 10 (`make_cone`) imprinted with the block `x > 0` (its side split into a half and two quarters along rulings, its disks into halves), or with the block `x > 0, z > 5` (a notch cut off its side: two quarters and the rest, the top in halves); each face moved by +-1 (the pin's `offset_faces`; `scx_offset` move of one face).
- The truth: each piece's moved cone meets the step walls between it and the pieces that stay, the plane strips through the axis at the rulings and the cone of normal lines at the arc, exact. By Pappus over the meridian polygon (the side's line carried along the unit normal `(1, 0.3) / sqrt(1.09)`): split along rulings, side quarter 474.366467850 / 359.569302046, half 540.325890732 / 310.731559125, bottom halves 450.080271517 / 371.446207397, top halves 413.794876368 / 401.134257974; notched, the rest 620.548797047 / 250.929005059, quarters 434.255014692 / 389.470579079, bottom 491.753498066 / 334.485369828.
- The pin (303f928276, probe by ledger-offset-41): builds only the bottom halves moved out (450.080271517) and the notched cone's bottom (as the truth); refuses the other 22 `Unsound { NotManifoldSolid }`. It builds the same splits of a cylinder.
- scx: builds all 26 as Solids at the truth to 1e-9 (ledger-offset-41 slice 4); before that slice it refused the cone-piece moves.

Evidence: scx-offset tests/offset_step_walls.rs `steps_between_pieces_of_a_cone_split_along_rulings_are_built`, `steps_of_a_notched_cone_are_built`.

### `feature-body-skipped-after-base-extension`

**When a feature's base and its own body are both rebuilt by `ExtendSurface`, the pin never builds the feature's own body: it is left open, with no volume.** The feature executive (`blend/feature_executive.rs`) keeps one `tried_ext_surf` flag per loop. The base's extended-surface build sets it, and `build_patch` then skips the feature side's extended build as "known to fail", though that build runs on the other B-rep with other faces. The input: a disc of radius 4 or 6 from z -5 to 0, with a dome (the ball of radius sqrt 10 about (0, 0, -1), joined) or a dimple (the same ball about (0, 0, 1), subtracted) as its feature, rebuilt (ExtendSurface, ExtendSurface).
- The truth: the feature's own sphere face, run on past its rim, closes the whole ball, 4/3 pi 10^1.5 = 132.4611769. The pin gives exactly that when the base is capped instead (PlanarCap, ExtendSurface).
- The pin (303f928276, probe by ledger-local-5): the feature B-rep is the one face, volume 0, for both the dome and the dimple. With the base FromOtherBrep it is the same, though that base is built from the feature's own extended patch.
- scx: `FeatureBody::Extended` builds the ball whatever the base's rebuild (`scx_local::separate`): the dome's as material it stood out with, the dimple's as the hollow it was cut from.

Evidence: scx-local tests/defeature.rs `a_dome_s_own_body_is_the_ball_its_sphere_closes`, `a_dimple_s_own_patch_closes_the_ball_it_was_cut_from`.

### `concave-nxn-curved-fill-lopsided`

**On a curved face the pin fills two of four mirror-image concave N x N corners differently, and the difference does not vanish as the face flattens.** `box_diff_cyl` (the 10 mm cube about the origin less the 2.5 mm half-pipe along `x` in its `+y` side, `x` from -2.5 to 2.5) with that side the cylinder about `z` of radius `RR` through `y = 5` at `x = 0`, every edge rounded 1.0. Each of the pocket's four corners on the cylinder is a concave N x N corner whose rails leave past the vertex, filled by `corner_blend_4` with its side on the face from `calc_rail_rail_interpolation_with_solvers` (built in the face's `(u, v)` and lifted by a fit).
- The truth: the input is symmetric in the planes `x = 0` and `z = 0`, so the rounded body is too, and its four quarters (the body cut by those planes) have one volume. As `RR` grows the body tends to the plane-sided one.
- The pin (303f928276, probe by ledger-blend-75, with and without the SolidCraft fixes): the quarters at `x z > 0` are larger than those at `x z < 0`, by 0.1765 mm^3 each at `RR` 20 (226.856790 and 226.680256), 0.1286 at 40, 0.1028 at 200, 0.1023 at 1000; the corner faces' areas differ the same way (4.81 and 5.30 at `RR` 20, 3.84 and 4.25 at 1000). On the plane all four quarters agree (231.487288 without the fixes). The whole volumes are 907.074064158101 at `RR` 20 and 925.501623525530 at 1000 (925.386776230556 without the fixes), so as the face flattens the pin's body stays about 0.2 mm^3 (two quarters at 0.10) short of the body its larger quarters make, and jumps to the plane's at the plane. With the fixes the plane body is lopsided too (corner faces 3.33 and 3.83).
- scx (row `PF2059`, ledger-blend-75 slice 1): builds every case with four equal quarters (to 12 digits at `RR` 20 and on the plane; 6e-6 relative at 1000) that tend to the plane's as `RR` grows. Against four times the pin's larger quarter it is 1.43e-4 over at `RR` 20, shrinking to the plane's 2.2e-5 (fill interiors differ: scx builds the side in a chart of the face, the pin lifts a curve fitted in the face's parameters).

Evidence: pin probe (the body cut into quarters by booleans with boxes) and `scx-difftest t_blend_replay::a_concave_nxn_corner_with_a_rail_leaving_past_it_on_a_cylinder_takes_the_pins_fill` (research 88, "ledger-blend-75 slice 1 as built").

### `concave-nxn-fitted-t-fill-seam`

**On a twisted sweep the pin's concave N x N fill meets its neighbours with a seam of up to 0.34 degrees, where an exact G1 fill exists.** The block `[-5, 15] x [-5, 5]^2` cut by the square `x` in `[-10, 5]`, `y` in `[-8, 8]` swept up `z` by 12 with twist 0.1, less the L-step; `K` rounded 0.3 or 1.0, the rest 0.5 (row PF2526).
- The truth: the three rounds and `T` are smooth, and a corner face G1 to all four sides exists. scx's exact fill on `T`'s quintic window image (row PF2526) meets every side within 5.9e-13 rad (`K` 0.3) and 2.2e-13 rad (`K` 1.0).
- The pin's fill (`corner_blend_4` with mean twists, then WR-547's tangency at stations), as scx ports it (`pin_fill`, `tangent_to_sides`) on the same sides: the largest normal angle along the sides is 5.9e-3 rad (0.34 degrees) at `K` 0.3 and 2.2e-4 rad at `K` 1.0. The pin's own body was not measured face by face. It builds `K` 0.3 at 898.330385663955 (valid by its check), and its `K` 1.0 body (899.349563507793) fails its own check.
- scx: the exact fill, not the pin's: 898.332144504794 at `K` 0.3 (2.0e-6 relative over the pin's) and 899.330444761876 at `K` 1.0, both clean.

- `PT67h` on the same block, every edge rounded 1.0 or 1.5 (row PF2527, measured on the pin's own bodies, probe at ba1011fe0d): the pin builds 880.391891145404 and 851.851713991602 (valid by its check). Its corner face at `K` x `T` meets a neighbour at up to 4.4e-4 rad (1.0) and 2.7e-4 rad (1.5), read along the face's boundary. scx's fill there is G1 within 3.4e-11 and 9.0e-11 rad and builds 880.408893623753 and 851.633091183988. Each body was split, by its own kernel's boolean, into six boxes of side 4 about `T`'s corners plus the rest. The two bodies agree within 7e-11 in every box (the rest within 4e-10) except the `K` x `T` corner box, which holds the whole gap (r 1.0: 23.323611 against 23.306609; r 1.5: 22.753727 against 22.972350). Every round on `T` passes a rolling-ball check (its centre `r` from the true twisted wall and from the plane) within 2.2e-11 (scx) and 2.4e-11 (pin). The unblended body is 904.7703198889028 in closed form: scx 904.770319888902, the pin 904.770319887825 (its B-spline `T`). The corner's side on `T` is the rail-rail interpolant in `T`'s own parameters, and the kernels parametrise `T` differently, so the fills cover different parts of `T` (face area 7.76 in scx against 7.39 in the pin at 1.5). A corner fill has no unique truth, so the volume gap is not a pin error. The kink is.

Evidence: `scx-difftest t_blend_replay::pf2526_a_concave_nxn_corner_on_a_twisted_sweep_face_at_k_0_3_builds`, `pf2527_the_pt67h_fill_on_a_twisted_sweep_face_builds` and `corner_seam_angle` (research 88, "blend-twist-corner-1 slice 1 as built" and "blend-twist-corner-2 slice 1 as built").

### `mx-compose-unsorted-cuts`

**The pin's `sm_MxCompose` hands `refine` the parameters where a curve crosses the surface's patch breaks unsorted, so a curve crossing more than one break keeps only some of its cuts, and a piece is read in one patch past that patch's edge.** `compose` collects the crossings level by level (each `u` break in turn, then each `v` break). `refine` walks its breaks in order and skips any break at or before the last one it cut. A curve running down `u`, or crossing both a `u` and a `v` break, loses every cut that comes after a larger one.
- The truth: `S(pc(t))` is exact on every piece only when each piece lies in one patch.
- Found on the twisted-sweep L-step with `PT67h` at 1.5 (row PF2527). The corner's side on `T` runs down `u` across three knots of `T`'s window image. One cut was kept, and the side ended 7.7e-5 off its mate, so the corner refused (`SideLeavesTangentPlane`). The pin's own sides on a B-spline `T` go through the same routine, so it can reach it too. No pin case is known to.
- scx sorts the cuts before `refine` (`scx_blend::mixed::algebra::compose`). Its unit test is `compose_cuts_a_side_at_every_break_it_crosses`.

### `kraw-nan-row-dropped`

**The pin's Krawczyk contraction drops a row of `C` with a NaN end, so its norm `q` can read below 1 and a box be proved that nothing bounds.** `contraction` (the fork's `sm_GnEncloseOver` order) takes `q = max_i sum_j |C_ij|` with `cmax`, which like `std::max` keeps a NaN only on its left: a NaN row met after a finite one, or an entry whose high end only is NaN (through `Ivl::mag`), is lost. A latent proof hole: no geometry case is known to reach it (over `Ivl` a NaN Jacobian entry widens its entry of `C` to the whole line), but the pin's recorded difftest inputs do, 320 of `kz_operator`'s and `kz_taylor`'s (a caller-built `C`, a Taylor model's range).
- The truth: a row with a NaN end has no bound, so `q` is unknown and the contraction proves nothing.
- The pin: `q` is the largest finite row; the NaN row is dropped.
- scx: `q` is NaN once any row is (`mag_or_nan`, `worst`), and a NaN `q` fails every `q < 1` test (PF2066, research 88, "ledger-ssi-20 slice 2 as built").

Evidence: `scx_algo::krawczyk::tests::an_unbounded_entry_proves_no_contraction`; scx-difftest t_kraw `operator_better` and `taylor_better` label each recorded input where scx's norm is the NaN and the rest is the pin's to the bit.

## Fixed in solidcore

Found by us or held by our tests, and fixed at or before the current pin. Kept so that nobody files them again.

| What went wrong | Fixed by | Evidence |
|---|---|---|
| The validity check and the inner-shell test of one body gave different answers on repeated calls | #20942 | [a1-random-draws](research/issues-as-filed/a1-random-draws.md) |
| Cached edge and vertex gaps were stale after a scale or a change of interval | #20945 | [a2-gap-memos](research/issues-as-filed/a2-gap-memos-v2.md) |
| Scaling one body changed another's size estimate | #20944 | [a3-model-size](research/issues-as-filed/a3-model-size.md) |
| A validity check changed the body it checked | #21494 | [c3-check-writes](research/issues-as-filed/c3-check-writes-v2.md) |
| A cylinder sunk 1e-6 into a box's face made an invalid union | #21193 | [d-near-tangent-union](research/issues-as-filed/d-near-tangent-union.md) |
| The tight box of a body with offset faces was 10 to 13 mm too tall | #22076 | [h-tight-box-offset-face](research/issues-as-filed/h-tight-box-offset-face.md) |
| A spline exported for an offset face was up to 21 times its tolerance away | #22180 | [i-offset-export](research/issues-as-filed/i-offset-export-out-of-tolerance.md) |
| A vertex on a tangent-field edge got a tolerance of twice its distance from the origin | #22387 | [l-tangent-field-gap](research/issues-as-filed/l-tangent-field-gap.md) |
| A cubic with a discriminant near zero lost crossings | #22595 | research 71 |
| A capsule opened at its dome, when the dome is one face, shelled wrong | #25032 | research 74 §90 |

The fixes were checked only as being in the pin's history. Our own reproductions of the `issues-as-filed` ones have not been run again.

## Looked at and not bugs

- `crossing-rounds-mitred`: solidcore mitres two neighbouring rounds whose rails cross past their edges' free ends (#23105, SolidCraft #22798: 59677.6979 on all four top edges of the sphere-trimmed block at radius 2), and that is right: it is the block less both rounds' removal regions, the closed form. scx refused them until PF1597; it now builds them in turns as solidcore does, at the closed form (`crates/scx-blend/tests/pin_move_pm1_3cbd.rs`; research 88, "blend-split-d port slice 1 as built").
- `12342-round-wall-and-ledge-edges-r5-refused`: solidcore's 9242.426134804868 is right. The case's closed form and a separate integration both agree. scx builds it since PF899b, at the same volume (research 88, "PF899b as built").
- `3850-hole-through-wall-after-cross-cut`: solidcore's 32502.304465986 is right. The truth recorded with the case, 32502.3067, was 2.2e-3 too high.
- `cone-side-broken-by-a-hole-shell-in-2-open-bottom`: the replay's truth was wrong and has been corrected (research 75).
- `23831-chamfer-chain-folds-onto-a-step-over-a-cove`: solidcore's 33218.773340 is right by its stated definition, offsets held along the edge, which gives 33218.7733397 by a separate integration. The figure recorded with the case, 33218.622695, uses another definition (research 88, "The 23831 chamfer over the cove").
- `21687-insert-intersect-chamfered-block-corner`: solidcore meets the closed form.
- `concave-nxn-ring-corner-below-torus`: the pin's plane-`T` concave N x N corners where a ball rolls round an upright round's cylinder are the exact ring torus, as scx's are since row PF2253. A face-level probe at pin ba1011fe0d (row PF2308) built the four concave N x N bodies of `t_blend_replay` (`a_concave_nxn_corner_{on_a_curved_face,on_a_sphere,on_a_nurbs_face}_takes_the_pins_route`, `K` 0.3 and 1.0, the recorded volumes to 1e-12). Each has two such corners, on the faces `y = 5` and `z = 5` (not four). Each corner face is a rational spline whose points on a 41 x 41 grid of its domain lie within 2.1e-15 of the torus (major 1, minor 0.5, about the upright's axis). scx's corners are the same two tori. So the 8.9e-3 to 1.3e-2 by which the pin's bodies sit under scx's at `K` 1.0 (the `Own` rows) comes from the curved-`T` corner (row PF1712), not from these corners (research 88, "repin-group-9 slice 1 as built").
- `pin-fixture-operands-fail-full`: some operands the pin's own tests start from fail scx's Full check as given, so a result carries the fault where the operation never touched it. This is a fixture issue, not a fault of the operation. The `fillets_pin_tests` input of `pt-a0537c98ef42b37e` records every edge at accuracy 0.01, the ratio limit (`WideEdge`). The converted `fillet1019` part has a stored `Radius` curve fault on edges 4 and 5 and a `Sharp` trim on edge 4 (faces 1 and 8). The difftest suites read such a result less what it inherits from the operand (`scx_rig::check::inherited`, PF2140, PF2144, ruled 12-06; research 88, "check-fails-1 slice 3 as built").

### `edge-roll-curved-end-refused`

**The pin refuses a concave round that rolls on a sharp top edge when its strip ends on a cone or a sphere, though it builds the same round ending on cylinders.** A ring `13 <= rho <= 14` with drafted walls (cones `rho = 14 - z/5`, `rho = 13 + z/5`) and a radial tab 1 high on its top, the tab's foot edge rounded 1.02, 1.25 or 2; and a rib 2 wide, 1 high on a plate, both cut to the ball of radius 10, its foot edge rounded 1.25 or 2. The pin refuses all five (`TooLarge`, `RailLeavesFace`, naming 0.99; probe at 303f928276).
- The truth: the ball rolls from the floor onto the tab's or rib's top edge, as with cylinder ends. The round adds the section `P F Q` less the ball's segment, and each line along the edge crosses the body between the end surfaces: drafted ring 0.2028187763, 0.2765622427, 0.4475091301; ball 6.1037269359, 9.9610568802 (quadrature over the arc, closed form along the edge).
- The pin: refused.
- scx: builds each round at the truth to 1e-9 (edge_contact tests, ledger-blend-34 slice 1). Main refused them too (`Unrolled`, `Concave`).

### `torus-rim-notch-shell-refused`

**The pin refuses to shell a torus cut flat and notched on its sharp rim once the offset nears the notch's event, though the shell is a valid solid.** The torus of major radius 20 and minor radius 5 about `z`, less the half-space above `z = 3`, notched on the rim by the ball of radius 2 about `(24, 0, 3)` (ledger-offset-42 slice 1), shelled closed by `d`. The pin (303f928276, probe) builds 0.25 to 0.9 and refuses from 1 (`EdgeVanishes` at 1, `LoopGapUncertified` from 1.5); the same rim notched by the cylinder of radius 2 along `y` refuses from 1 too (`EdgeVanishes`, then `NotManifoldSolid`).
- The truth: the shell takes away the body's inward offset, the torus of minor radius `5 - d` below `z = 3 - d` less the ball of radius `2 + d`; at `d = 1` its volume left is 3384.2519 (Gauss-Legendre over the torus's section, the ball's angular share in closed form; 80 and 320 panels agree to 4e-4).
- scx: builds the ball's `d = 1` at 3384.25186, Class::Solid (as main did); refuses 1.25 on (`EndsPassed`) and the cylinder's from 1 (`TopologyChanges`, then `SeamPassed`), where the pin refuses too.

Evidence: scx-difftest t_offset_inputs `lenses_on_a_torus_rim_shell_as_the_pin`.

### `box-edge-ball-notch-shell-refused`

**The pin refuses to shell a cube whose edge is notched by a ball, at small offsets and again past the notch's event, though each shell is a valid solid.** The 20 mm cube from the origin less the ball of radius 2 about `(21, 10, 21)` (ledger-offset-48), shelled closed by `d`. The pin (303f928276, probe) refuses `d = 0.5` (`VoidsTouch` at (21, 10, 19.5)), builds 1 and 1.4, and refuses 1.5 to 3 (`LoopGapUncertified`).
- The truth: the body less the cube `[d, 20 - d]³` less the ball of radius `2 + d`. The ball stays clear of that cube once `√2 (1 + d) >= 2 + d` (`d >= √2`), and then the cavity is `(20 - 2d)³`. At 0.5 the ball cuts 0.198676626 from the cube (quadrature of the ball past the two planes).
- scx: builds every `d` to the truth (1e-12 past the event, 1e-9 at 0.5), Class::Solid under the Full check, and matches the pin at 1 and 1.4.

Evidence: scx-difftest t_offset_inputs `a_box_edge_notched_by_a_ball_shells_to_the_truth`.

### `spline-rim-lens-shell-refused`

**The pin refuses to shell a body past a lens's event where the lens's neighbours are a plane and a spline.** A degree-2 loft of three off-centre circles, with its top rim notched by a cylinder of radius 4 along `y` or cut by the plane `z - x = 29` (ledger-offset-48), shelled closed by `d`. The pin (303f928276, probe) builds up to the event (2.8 and 1.7) and refuses from 2.9 and 1.8 (`EdgeVanishes`); its empty-lens route never runs.
- The truth: past the event the lens's offset is empty, and the shell is the body less the moved neighbours' solid without the lens, a valid solid.
- scx: matches the pin to 6e-8 short of the event and refuses past it (`TopologyChanges`: `scx_offset::lens` has no bound for a plane x spline-offset meet). PF2128 (tier L).

Evidence: scx-difftest t_offset_inputs `lenses_off_a_loft_rim_shell_as_the_pin`.

### `split-spline-face-offset-refused`

**The pin refuses to offset one piece of a spline face, or of a torus split off its crest, though the stepped result is a valid solid.** A NURBS blob extruded 10 and imprinted at `z = 5`, or the torus (20, 5) imprinted at `z = 2` (ledger-offset-48). The pin (303f928276, probe) refuses every side piece moved by ±1 (`ReachUncertified`). The unsplit blob side builds, and so do the blob's caps.
- The truth: the moved piece's offset, a step wall between the two offset rails, and the other piece unchanged.
- scx: refuses `TopologyChanges` (scx_local's step builds walls only on planes, cylinders, cones, spheres and a torus's crest circle). PF2129 (tier L).

Evidence: scx-difftest t_offset_inputs `steps_between_spline_or_torus_pieces_refuse_as_the_pin`.

### `rim-round-smooth-end-refused`

**The pin refuses a round that ends at a smooth vertex where its own end rule defines the body.** A disc of radius 10 cut by a chord, its arc `360 - gap` degrees, extruded 10, with only the arc's top edge rounded at 0.5 (PF2344). At the chord's ends the arc runs into the chord's top edge turning by `gap / 2`, within the pin's fillet tangency (10 degrees), so the pin chooses its smooth end (`end_at_smooth_vertex`: cut square to the edge and capped). The pin (ba1011fe0d, all its fixes, probe) refuses at gap 10 (`CalcFilletIntSideFace` failing) and 20 (`CornerEdgesNotComputed`).
- The truth: the part less the round over the arc's angles, `(2 pi - gap)` times the first moment of the corner's section about the axis, `a (2 R a - a^2) / 2 - (R - a) pi a^2 / 4 - a^3 / 3`: 3137.909562183944 at 10, 3134.921674346157 at 20.
- scx: builds both to the closed form to the last digit, Class::Solid under the Full check. Past the tangency (gap 30) both refuse.

Evidence: scx-blend tests/crown_rim_turn.rs `a_rim_round_alone_ends_square_where_the_chord_runs_on_nearly_tangent`.

### `tg89-sliver-at-far-vertex`

**The pin's chamfer of two edges whose Ends lie at the two vertices of one edge not asked keeps a sliver of the part round the far vertex.** scx-blend tests/stepped_chamfers.rs's part (#23831 stand-in): the cove's edge ends at the step, the edge above the slope at the slope edge's far vertex, both chamfered 1 (TG89, PF2326). The cove's chamfer, cut by the faces round its end, crosses the slope edge past that far vertex. The pin (ba1011fe0d, probe) builds 21 faces, 50 edges, 31 vertices, volume 33228.371327797: the far vertex stays, with three faces of about 0.04 mm (pieces of the slope, the upper block's front and the cove's upper face) round it that the cove's chamfer alone takes.
- The truth: the meet (Boolean intersection) of the two chamfers built alone, each the pin's: neither chamfer lies on a face the other changes. The pin's own Boolean of its two alone gives 18 faces, 44 edges, 28 vertices, 33228.371344786 (the pin's blend is 1.7e-5 mm3 under it).
- scx: builds the up edge's chamfer first, then the cove's on what it left (`scx_blend::past_ends`): 18/44/28, the meet's volume within 1e-7 (scx's Boolean) and the pin's Boolean meet within 1e-7. The round of 1 the pin refuses (`Status(1001)`); scx builds it the same way, to the meet of the two alone.

Evidence: scx-blend tests/stepped_chamfers.rs `the_up_and_cove_edges_by_one_are_the_meet_of_the_two_alone`.

### `shell-hole-base-on-inset-wall-refused`

**The pin refuses a shell whose grown hole lies on the inset outer wall, though the result is a valid solid with two cavities.** A block 30 x 20 x 10 with a through hole on the triangle (10, 6), (20, 6), (15, 14), its top rim rounded 1, shelled closed by 3 (offset-drop-6). The grown hole's base falls on the inset block's bottom wall (y = 3) and its apex passes the top wall (y = 17). The pin (ba1011fe0d, probe) refuses `WallsTouch`; at 1.5 and 2 it builds, to the same cavities as scx.
- The truth: the cavity is the inset block less the grown triangle, two pieces, `((24 x 14) - (the triangle scaled about its incentre by (r + 3) / r, less its tip above y = 17)) x 4` = 667.7727924536.
- scx: builds it to the closed form to 1e-12, Class::Solid. With the hole's corners rounded too (the grown corners tangent to that wall) both refuse `WallsTouch`.

Evidence: scx-offset tests/offset_drop.rs `a_triangle_hole_grown_onto_the_inset_wall_splits_the_cavity`.

### `chamfer-middle-by-parameterisation`

**A chamfer on a curved open edge takes its offsets from the wedge at the middle of the edge's parameter interval, and the kernels parameterise the edge differently, so their chamfers differ (on purpose, ruled 12-09 (a)).** The sloped boss of the pin's `blend.rs` `open_sloped_boss_end_refusals_name_the_interior_peak_that_fits` (cylinder R 3, top on `z = 8 + y/sqrt3`, slot x in [s0, s1]): the rim edge from the top's high point (90 degrees round the axis) to the slot wall, chamfered 1 (s0 1.5) and 0.832458 (s0 2). Both kernels turn the distances into fixed offsets `r = d tan(a/2)` at that middle's wedge `a`, and build the chord between the feet of the point `r` off both faces, ended square at the vertex and cut by the wall. scx's edge is an exact ellipse by angle, so its middle is at 195.000 degrees (200.905). The pin's rational spline puts its middle at 194.468 (200.073). The offsets are 1.138987 against 1.133799, and the volume taken off is 0.86% apart: scx 7.277431082911 / 5.828722738987, the pin 7.215678070072 / 5.751469937374.
- The truth: no geometric one (the definition depends on the parameterisation in both kernels; an arc-length middle would give 7.070773). An oracle of the definition (divergence theorem, error bound under 1e-12) meets each kernel at its own middle: the pin to 3e-13, scx to 1.6e-10 (scx's chamfer is a fitted net). Reading the wedge at a parameterisation-free point in scx is refused (ruling 12-09).
- scx: as above, held to the oracle at its middle.

Evidence: scx-difftest t_fillets/oracles.rs `sloped_boss_chamfer_takes_off_its_fixed_offsets_volume`; row PF1377, research 88 "blend-oracles-3 slice 1 as built".

### `loft-comb-to-circle-crosses-itself`

**A ruled loft from a comb outline to a circle is built, and passes the check, though its walls pass through each other.**

- Input: the rig's `sweeps/2570-loft-circle-to-a-non-star-shaped-comb`: a 20-edge comb at z = 0 (teeth 4 wide, slots from y 6 to 16) to a circle of radius 10 about (0, 8) at z = 40 in 20 arcs, edge i with arc i, degree 1, capped.
- Truth: the walls cross. The ruling through the comb's corner (14, 6) starts inside the right-hand wall (x = 18) and at 0.6 of the way up lies right of every point of that wall's section (x 11.16 against at most 11.09), its height between the wall's ends all the way: it passes through that wall, whichever way the wall pairs the points of its edge and arc. The sections are self-crossing from about 0.58 to 0.70 of the way up.
- solidcore: builds it (13440.951857702818 mm3, 22 faces) and SolidCraft's check on it passes.
- scx: builds the same solid (the rig's volume to 1e-6); the Full check finds `FacesCross` (and `RadialOrder`), so SolidCraft would refuse the feature. As with crossing circle lofts (`loft-crosses-its-own-end`), the op builds what was asked and the caller's check judges it.
- Evidence: scx-rig tests/ops.rs `a_ruled_loft_from_a_comb_to_a_circle_crosses_itself`; research 88, "check-loft-1 slice 1". Current pin.

### `setback-least-on-traced-rounds`

**The least setback the pin names at a planar G1 setback corner is read off its traced rounds, and can sit a thousandth above the one whose fill certifies on exact rounds (differs on purpose).** The 60 x 40 x 20 box, r5 rounds on the three edges at (60, 40, 20), one setback asked there of 5.000005 (just past where the rails cross, 5 along each edge). The pin (ba1011fe0d, #28330, probe) grows it on its model rounds to 5.935005935 (1.187 times), finds its fill on the real (traced) rounds not certified there, grows on those to the next thousandth and refuses naming 5.940941; asked 5.935005935 it refuses the same way.
- The truth: at 5.935005935 the graph fill on the exact circular rounds is certified to bend one way (scx's certificate), and the body passes the check as a solid with its contract. Wherever both kernels build (5.9345, 5.940941, 8) their volumes agree to 1e-9 (47374.286104309, 47372.610212906, 47369.844384060), so the fills are the same; only the pin's certificate on its traced rounds is stricter at the edge of the grid.
- scx: refuses 5.000005 naming 1.187 times it (5.935005935) and builds that setback. 5.5 names 5.9345 in both kernels.

Evidence: scx-blend tests/setback_insert.rs `a_setback_just_past_the_rails_crossing_names_one_its_real_fill_builds`; research 88, "repin-setback-1 slice 1 as built".

### `curved-least-arc-foot-missed`

**At an acute corner beside a cylinder, the pin's least setback (`fillet_least_setback`, solidcore's `RailsCross` refusal from `curved_least`) misses how far the corner ball's foot lies along the top arc once that foot nears the arc's middle.**
- Input: the disc of radius 10 about the origin less `x > -4`, 10 high; its corner (-4, sqrt 84, 10), where the top, the flat and the convex cylinder meet; rounds of r on all three edges.
- Truth: the ball touching the three faces has its centre at (-4 - r, y, 10 - r) with y^2 + (4 + r)^2 = (10 - r)^2. The plane square to the top arc through it lies 10 (atan2(y, -4 - r) - atan2(sqrt 84, -4)) along the arc; the other rounds' runs are sqrt 84 - y (the chord) and r (the upright), and the least is the largest: the arc's, 9.213624 at r = 2.9, 10.837226 at 2.99, and 11.592795 at 3 (y = 0, the arc's middle).
- solidcore (ba1011fe0d): 23.185590 at r = 2.9 (the whole arc: its Newton along the arc ran to the far end), and the chord's run at 2.99 and 3 (8.636001, and 9.165148, sqrt 84 less the y of about 3e-6 its Newton leaves at the double root): its foot along the arc came out shorter. At r = 0.5, 1, 2 and 2.5 it gives the closed form to 1e-11.
- scx: the closed form at every r to 1e-9; at r = 3, 11.592789, where the y left at the double root puts the foot 6e-6 short of the middle.
- Evidence: scx-blend tests/curved_setback.rs `least_setback_at_an_acute_cylinder_corner_reaches_along_the_arc`; research 88, "repin-setback-2 slice 1". Row PF2488. Current pin.

### `straight-corners-keep-rounded-runs`

**Mesh reconstruction keeps every corner of a straight profile run whose points are rounded off the line, so a meshed cone saved as STL revolves into hundreds of thin cones.**
- Input: a cone of radius 10 to 5 and height 12, meshed at chord 0.00614 with a 25° smallest angle, rounded to `f32` as an STL holds it, reconstructed at fit 0.01 (SolidCraft's `reconstruct_rebuilds_a_meshed_cone_on_a_cone`).
- Truth: the profile's slant side is one straight line; every ring lies within about 1e-7 of it, far inside the fit.
- solidcore: `straight_corners` drops a point only within `epsilon / n` of its neighbours' line (about 1e-8 here), so all of the thousand rings stay corners and the profile revolves into one cone face per band. The pin refuses the case.
- scx: a point goes when it and every point dropped beside it lie within `eps` of the chord left, `fit_loop`'s own contract; one cone, proven, in about 2 s.

Evidence: scx-mesh extrusion.rs `a_rounded_side_is_one_side_and_a_bow_is_not`; row PF2449, research 88 "mesh-cone-perf-1 slice 2 as built". Current pin.

### `step-shell-in-pieces-built`

**The pin's STEP read builds a closed shell written in two pieces that touch nowhere, as one shell its own check fails.**
- Input: one `MANIFOLD_SOLID_BREP` whose `CLOSED_SHELL` holds two boxes 2 mm apart ([0, 1] x [0, 10] x [0, 10] and [3, 13] x [0, 10] x [-1, 0]), each with its own vertices and edges.
- Truth: a closed shell is a connected face set (ISO 10303-42 `connected_face_set`); faces in two pieces that share no vertex are no one shell, and the body has no reading as written.
- solidcore (ba1011fe0d, probe): `read_solids` gives one record (16 vertices, 24 edges, 12 faces, one shell), `Body::from_record` builds it, trusted or not (volume 200), and its check fails `SmShell` tests #22 and #23 twice (the shell's face uses and vertices).
- scx: refused at assembly, `ShellNotConnected`. Where the two pieces touch along a line with a copy of it each (split ends), scx builds the lumps and joins the copies (one edge of four fins, check clean, volume 200), the pin's healed read makes the vertices one; see row PF2514.

Evidence: scx-step tests/analytic.rs `a_shell_in_pieces_not_touching_along_a_line_is_refused_as_not_connected`; research 88, "PF2514 as built". Current pin.

### `lobe-profile-extruded-inside-out`

**The pin's extrusion of a square drawn as one loop with a disc touching its corner from outside builds a body that passes its own check, with the disc's volume subtracted and the sign turned.**
- Input: the square (0, 0) to (10, 10) counter-clockwise, the loop running up its right side to (10, 10), round the whole circle of radius `sqrt 18` about (13, 13) counter-clockwise from there, and on along the top (an outward lobe, the loop passing the corner twice); `ops::sweep::extrude` 7 along z, cap on, no draft. The circle drawn clockwise gives the same.
- Truth: the square prism and the disc's cylinder touch along one line, so the volume is `7 (100 + 18 pi)` = 1095.8406743523 mm^3 in closed form.
- solidcore (ba1011fe0d, probe): 9 faces, 15 edges, 8 vertices, `check(CheckLevel::All)` clean, volume -304.1593256477 (`-7 (100 - 18 pi)`): the disc's cylinder faces into the solid.
- scx: `Region::drawn` takes the disc as a lobe joined at its seam, and `scx_make::extrude_drawn` builds the square prism and the cylinder as one solid sharing the upright at the corner (9 faces: four caps), full check one solid, volume 1095.8406743523 within 1e-9.

Evidence: scx-make tests/drawn_profiles.rs `an_outward_lobe_extrudes_to_a_cylinder_touching_the_prism_along_one_line`; research 88, "region-loops slice 2 as built". Current pin.

### `seam-placed-run-out-refused`

**The pin refuses a round that runs out past both ends of an arc most of the way round its circle when the arc is one edge, and builds it when a seam splits the arc.**
- Input: SolidCraft's oracle 63 hinge, a leaf 40 x 30 x 3 joined with a knuckle (cylinder r 4 along x about (y, z) = (33, 4), x 0 to 40), drilled through r 2 and cut away for x 12 to 28. A round (or chamfer) of 0.728 is put on the knuckle's cap circle at x = 40, which is open 26.9° where the leaf joins it.
- Truth: the round's geometry does not depend on where the knuckle's seam lies. The pin itself takes 2.5641312239 (round) and 5.8836770624 (chamfer) where the seam splits the circle at its top or its bottom, measured at 1e-10. The runs past the two ends (17.9° and 3.3°) fit inside the open turn together.
- solidcore (ba1011fe0d, probe): with the seam inside the leaf, so that the circle is one edge and the cylinder one face, it refuses "SmFilletEdge::CalcFilletIntSideFace(): failure to calculate intersection of fillet surface with side face". That fits its closing extension (`trace_reach.rs`), which ends the one cylinder face's continuation where its tangent lines meet, 13.4° past each end. This is read from the code, not traced.
- scx: builds both on the one-edge body (scx's own), with the pin's split-seam volumes to 1e-12. The two ends share the open turn (`runout::share_turn`).

Evidence: scx-blend tests/knuckle_cap.rs `a_round_or_chamfer_on_a_knuckle_cap_circle_runs_out_on_the_leaf`; research 88, "PF2593 as built". Current pin.

### `corner-takes-upright-internal-failure`

**The pin fails inside its build, with no fit named, when the ball of a three-round corner beside a curved face takes the whole of a straight edge.**
- Input: the #851 knife-edge plate (the pin's `issue_2403_chain_over_end_curve` part: a plate 10 high whose corner is hollowed by a cylinder of radius 21 about (62 1/6, -21)). The front top edge, the arc's top edge and the upright where the arc meets the front are rounded together at r 10.
- Truth: the corner's ball touches the top plane, which is square to the upright, so its centre lies r below the top. At r 10 the corner takes the upright's whole length, 10, and the round cannot build. This is the case the pin's own `corner_takes_per_radius` refuses as too large between three planes. The answer due is a typed too-large refusal that names the upright's length less the fit margin.
- solidcore (ba1011fe0d, probe): code 4, "Unable to map new Fillet Edge back to Edge in Target Brep". It builds r 9.999 (volume 8141.966455196316, check clean) and refuses r 12 with code 3.
- scx: refused before the build as `TooLarge`, naming 9.99 (`taken_whole::square_across`), at r 10, 10.001 and 12.

Evidence: scx-blend tests/quadric_ball.rs `the_knife_edge_plate_s_corner_is_a_ball_past_the_back_edge`; research 88, "bl16-overflow-2 port slice 1 as built". Current pin.


### `law-corner-at-seam-zone-lost`

**A rolling-ball law round whose law corner falls on a closed edge's seam loses the corner ball's zone there.**

- Input: the cone r 3 to r 0.5, 30 high (`solid.cone`), its top rim rounded by a rolling-ball law 0.07 at the rim's vertex, 0.14 halfway round and 0.07 back at the vertex (degree 1, knots 0, 0, 0.5, 1, 1; SolidCraft's `a_variable_round_peaking_halfway_round_a_cone_rim_builds_at_every_height`).
- Truth: the round is the boundary of the union of its balls. At a law minimum, on the part of the corner ball facing the edge (between its contacts with the two faces), each side's characteristic circle leans towards its own larger balls, so the circles part. The reason is that a rolling ball's centre moves with its radius: `c = e + r b`, with `b` the offset along the bisector and `|b| = 1/sin(half angle) > 1`, so `c' = e' + r' b` jumps with `r'` at the corner. With `x = (p - c).e'` and `y = (p - c).b`, a point of the corner ball is outside the balls on both sides at a minimum of slopes `±a` iff `x + a y <= -r a` and `x - a y >= r a`, which can hold only where `y <= -r`: that is the edge-facing part, and only because `|b| > 1`. At a maximum the same conditions cannot both hold there, so the two sides cross in a crease. Balls on a fixed spine (`b = 0`) do the reverse, buried at a minimum and showing at a maximum. That spine family is the basis of the argument for 5 faces (row PF2670), and a rolling ball is not one (`scx_testkit::ball_sweep` tests `a_rolling_ball_s_corner_zone_shows_at_a_law_minimum_only` and `balls_on_a_fixed_spine_show_the_corner_ball_at_a_law_maximum_only`). The zone of the corner ball's sphere between them is inside no other ball, so it bounds the union. That is checked by dense sampling with `scx_testkit::ball_sweep`, together with the two sides' circle planes in closed form. The zone is far wider than the resolution, so the round as two faces meeting on one curve leaves a gap. Expected: 6 faces (the cone's 3, the round's 2 pieces, the corner sphere). The same law turned half a turn puts its minimum at an interior corner, where both solidcore and scx build the zone.
- solidcore: 5 faces. Its law corners are found only at interior knots of the skin (`law_corners.rs`, `find_law_corner_pieces`: `.filter(|&(i, (_, &m))| i > 0 && i < last && m >= degree)`), so a corner at the closed skin's start and end is never one, and the round is closed across it without the zone.
- scx: 6 faces, the zone as the corner ball's sphere between the two circles (`law_corner`, `Dip`). Test: `crates/scx-blend/tests/law_peak_on_cone_rim.rs`, `a_law_minimum_on_a_rim_s_seam_keeps_the_corner_ball_s_zone` (both laws).
- Evidence: SolidCraft's test asserts 5 (it passes on solidcore); research 88, "wrong-answers-1 slice 2 as built".
- Seen: current pin.

### `foot-round-over-drilled-strip-refused`

**A concave round that rolls over a strip drilled through, onto the next round, is refused although the part has one correct answer.**

- Input: the L step along z (0..10): the strip `y = 0`, `0 <= x <= 3`, below the wall `x = 0`, its rim at `(3, 0)` rounded 2, drilled r 0.2 along y through the strip at `(0.5, *, 3)`. The wall's foot is rounded 1.5 (or 1.1) alone.
- Truth: the ball touches the wall and the rim round's circle (centre `(1, -2)`, radius 2). The round adds its section times 10 (the area under the ball's arc over the strip and over the rim's circle, up to the contact) less the fill over the hole's disc, with the hole run on through the fill. Fill height over the floor is `cy - sqrt(r^2 - (x - r)^2)`, and the disc is integrated in its angle. That gives 1645.118607226806489 for r 1.5 and 1643.344112223816637 for r 1.1, from a part of 1640.787608005179891.
- solidcore: refuses (`TrimLeaks`: the faces the rails enclose reach past them). The refusal comes from its trim, not from the part.
- scx: builds 1645.118607226806716 (r 1.5) and 1643.344112223816637 (r 1.1), keeping the hole as a cut through the body in a concave round's band (PF2614 case 2). Test: `crates/scx-blend/tests/bands_rolled_off.rs`, `a_round_rolling_off_a_drilled_strip_runs_the_hole_through_its_fill_and_is_refused_with_the_hole_s_round`. With the hole's rim rounded 0.05 too, both refuse.
- Evidence: research 88, "wrong-answers-1 slice 1 as built".
- Seen: current pin.

### `railed-loft-station-faced-by-residue`

**solidcore's own railed loft faces a section's normal by the sign of a rounding residue where two sections' planes are square, and refuses the loft when the residue turns the middle station the long way.**

- Input: SolidCraft's railed-loft shells (`shell_of_a_railed_loft_open_at_its_far_end`): a circle of radius 25 on the level plane at the origin, and one on the plane through (75, 0, 75) whose normal is (1, 0, -6.1e-17) (a quarter turn, rounded), held to two rails bending a quarter turn between them in the plane `y = 0`.
- Truth: the planes are square, so turning from one normal to the next has no short way; the loft runs from the first section towards the second, so the second's normal faces +x and the middle station's plane is square to (1, 0, 1) / sqrt 2. Each rail crosses that plane once, and the loft builds.
- solidcore (ba1011fe0d, read from the code, not run): `solidcore-sweep` `sweep/loft_rails.rs`, `Loft::new`, turns each normal to the side of the one before (`nn.dot(prev) < 0.0`), so the residue's sign flips the second normal to -x and the middle station's plane to (-1, 0, 1) / sqrt 2. The outer rail crosses that plane twice, and `rail_crossing` refuses it. The pin's SolidCraft adapter (`kernel-solidcore` `loft_rails.rs`, `section_normals`, #12031) faces normals along the loft past 60 degrees and builds it; the core was not changed.
- scx: faces the normals by the adapter's rule (`scx_make::loft::rails::section_normals`), and refuses (`Turning`) only a plane along the loft and square to its neighbour, where the adapter turns it by the residue's sign. Builds, certified, with the same body for every facing of the far section. Test: `crates/scx-make/tests/loft_rails.rs`, `a_quarter_bend_on_rails_builds_whichever_way_its_far_section_faces`.
- Evidence: research 88, "rail-twice-1 slice 1 as built" (PF2724).
- Seen: current pin.

### `face-section-at-pole-refused`

**A face section through a sphere's pole is refused as a direction along the face's normal.**

- Input: the sphere r 20 about the origin (`solid.sphere`), `face_section_along` on its face at the pole `(0, 0, 20)` along `+Y`.
- Truth: the sphere's normal at the pole is `+Z`, which `+Y` is square to. The plane through the pole holding `+Z` and `+Y` is `x = 0`, and it cuts the face along the great circle of radius 20, length `2 pi 20`.
- solidcore: refuses, "face section: the direction runs along the face's normal". It takes the normal as `du x dv` of the surface's parameterisation (`point_path::face_section_along`), and `du` is zero at the pole.
- scx: builds the great circle (`surface.normal` takes the pole's normal from the sphere's form). Test: `crates/scx-paths/tests/helix.rs`, `a_face_is_cut_through_a_point_on_its_boundary`.
- Evidence: a pin probe on the current pin; research 88, "PF2723 slice 1 as built".
- Seen: current pin.

### `screw-crevice-union-refused-or-invalid`

**The union of a plate and a screw seated a little more than the zone off its hole fills a crevice wider than the resolution, or fails solidcore's own check.**

- Input: the plate `[-10, 10] x [-10, 10] x [-3, 0]` less a hole of radius 1.5 about the z axis, and the screw (a head of radius 2.75 from z = 0 to 2 on a shank of radius 1.5 from z = -5 to 1) with its shank moved `d` along -y, `d` from 1.1e-5 to 1.9e-5; their union, either order.
- Truth: the hole's wall stands up to `d` off the shank's on +y, a crevice the plate deep, closed under the head. Between its ends, where the walls stand the resolution (1e-5) apart, the crevice is at or above the resolution, so it is a part of the result and nothing of it is removed (the 12-10 sub-resolution ruling, clause (e)): the union is the plate and the screw less the crescent of the shank in the plate, 12 faces, within the bands' bound of `1200 - 3 (pi 1.5^2 - lens(d)) + V(screw)`.
- solidcore (ba1011fe0d, probe): at 1.1e-5 fills the crevice (11 faces, level-2 valid, 1261.6537558267), a feature above the resolution removed; from 1.2e-5 to 1.9e-5 builds 12 faces (1261.6536478267 at 1.2e-5), which at 1.5e-5 and 1.9e-5 fail its level-2 check ("Face Near missing Seam", "UVEdge/UVEdge Gap").
- scx: keeps the crevice at every `d` from 1.1e-5 to 1.9e-5, in both orders, 12 faces, nothing collapsed, the volume within the bands' and the crevice's bounds of the closed form, clean under its contract and the full check (PF2788; at 1.9e-5 the full check leaves the walls at the crevice's ends undecided, PF2921). Before PF2788 it filled the crevice at every `d` (10 faces, PF2672). Test: `crates/scx-boolean/tests/interference.rs`, `a_screw_off_its_hole_within_its_bands_keeps_its_crevice_above_the_resolution`.
- Evidence: research 88, "lens-screw-1 slice 1 as built" and "coinc-max-2 as built".
- Seen: current pin.

### `boss-over-edge-sliver-dropped`

**A boss overhanging a block's edge by more than the resolution loses the sliver of its underside past the edge.**

- Input: a 60 x 40 x 25 block and a boss r 2.4, 4.8 high, standing on its top with its axis at x = 27.6 + `over`, so its foot circle passes the +X side's plane by `over`; their union, `over` from 1.001e-5 to 1.9e-5 (the pin's #22787).
- Truth: the boss's underside past the side is a sliver up to `over` wide, at or above the resolution (1e-5), so a face of the result (the 12-10 sub-resolution ruling, clause (e)): 9 faces.
- solidcore (ba1011fe0d, probe): drops the sliver as a lens within its edges' tolerances summed, 8 faces and 18 edges, the side's edge tolerance raised to 2.002e-5 at 1.001e-5. From 5e-5 up it keeps it (9 faces).
- scx: keeps the sliver at every `over` from 1.001e-5 up, 9 faces, clean under the full check (PF2788; before, it dropped it as the pin does, at the edges' reaches summed). Test: `crates/scx-boolean/tests/boss_over_edge.rs`, `a_boss_over_the_edge_at_or_past_the_resolution_keeps_its_sliver`.
- Evidence: research 88, "coinc-max-2 as built".
- Seen: current pin.

### `pin-coincident-no-drop-drops-touches`

**A curve the coincidence check reads as lying on a NURBS face, but which lies on it nowhere, is answered as meeting it nowhere, though it touches it.**

- Input: a fusion seam's cap along a half circle of radius 1.55 (the dome 3 wide and 0.24 high: a whole turn about each end's normal, a half turn about the path's centre), the spots and the half turn joined by union. Each spot's rim circle (radius 1.5 at z = -1) is tangent to the half turn's spindle wall at the two corners of its extent on that side (x = -0.05 and -3.05) and starts at one of them.
- Truth: the rim meets the wall at those two tangent points. The union is the half turn (by Pappus) plus one cap, 3.2047369896764115.
- solidcore (ba1011fe0d, probe): `Surface::global_curve_intersect_from` runs `simple_coincidence_checker_from` (mid and ends, all on the wall) and answers by `coincident_drop`'s ranges, none: no meeting, the two touches lost. Its union still builds the right volume here, 3.2047369896764115.
- scx: with no stretch on the surface the curve is searched as any other, and the certified search finds both touches; the union builds Full-clean at the closed form. Test: `crates/scx-make/tests/fusion_arc.rs`, `a_spots_rim_touches_the_half_turns_wall_at_two_corners`.
- Evidence: research 88, "PF2675 as built".
- Seen: current pin.

### `sub-resolution-lump-refused-where-the-pin-empties`

**An intersection whose exact answer is a lump thinner than the resolution everywhere is answered empty by solidcore; scx refuses it (a behaviour difference on purpose).**

- Input: the strip cubes of the pin's WR-614 tests (`coincident_strip`): a 4 mm cube A (or 12 wide), and a 4 mm cube B turned atan(0.1) about z whose face crosses A's face y = 20 and stays within `d` of it across a strip, `d` from 1.2e-6 to 1e-5; also the imported-accuracy variant (edges 1e-5, vertices 1.5e-5), and A less a pocket beside the crossing. Their intersection.
- Truth: the wedge the two cubes share, `0.5 (d / 0.1 + 0.1 d) d h` (h the overlap height, 4 for the plain cubes), a solid thinner than `d` at every point.
- solidcore (pin tests `wr_614_strip_union_is_one_solid_and_intersection_empty_across_offsets`, `wr_614_wider_box_union_is_one_solid_and_intersection_empty_across_offsets`, `wr_614_wider_box_with_a_hole_or_notch_keeps_exit_crossing`, `wr_614_imported_tolerances_union_and_intersection_at_5e6`): empty.
- scx: refused `ThinnerThanResolution`. Brett's sub-resolution ruling (12-10, clause (c)): no whole lump is removed; a result that would drop one stays refused by name (coordinator 12-10). The strip the build drops is held to the result's connectivity, and an empty result with a wall dropped is a lump removed whole (PF2748). Tests: `crates/scx-boolean/tests/strip_cubes.rs`, `a_strip_union_is_one_solid_and_its_intersection_refused_across_offsets`, `a_wider_box_union_keeps_the_exit_crossing_across_offsets`, `a_wider_box_with_a_hole_or_notch_keeps_the_exit_crossing`, `imported_accuracies_union_to_one_solid_and_refuse_the_intersection`. The unions and differences are unchanged.
- Also refused (PF2867): the same cubes with every edge a straight degree-1 NURBS curve (`strip_cubes_with_nurbs_straight_edges_union_to_one_solid_and_refuse_the_intersection`, d 2e-6 to 9.99e-6), whose wedge's pieces are read as lone pieces lying on the other cube's faces: a lone piece's film is held against a lump or shell removed whole (not against a split, which would refuse the pin's grooved-target wedge cuts); and below the collapse offsets (`below_the_collapse_offsets_the_union_is_two_touching_solids_and_the_intersection_refused`, d 1e-7 to 5e-7), where B's corner edge is read as lying on A's face y = 20 and dipping `d` through it with both its faces rising to it: the wedge is a lump of both cubes no thicker than `d`, which an intersection drops whole.
- Evidence: research 88, "PF2748 as built", "PF2867 as built".
- Seen: current pin.

### `slanted-rods-hair-overlap-sm-err`

**Two rods crossing at a slant, a hair into each other, fail with `SM_ERR` in solidcore instead of answering.**

- Input: a rod of radius 3 along x and a rod of radius 2 at an angle to it, its axis 3 + 2 - `h` off the first's, `h` 1e-6 or 5e-6; their intersection.
- Truth: a lens a hair thick, `h` deep at most, thinner than the resolution everywhere: refused `ThinnerThanResolution` (ruling (c), PF2748), or recorded when a second lump keeps the solid.
- solidcore (ba1011fe0d, probe): at 30 degrees, `Status(1001)` (`SM_ERR`) at 1e-6 and 5e-6; at 60 and 90 degrees, `SM_ERR` at 5e-6. At 0 and 90 degrees with 1e-6 it answers empty.
- scx: refuses `ThinnerThanResolution` at 10, 30, 45, 60 and 90 degrees, both depths; with a second lump the lens is recorded. Tests: `crates/scx-boolean/tests/touch_lenses.rs`, `a_lens_alone_is_refused_at_any_crossing_or_from_the_hole`, `a_lens_left_out_between_cylinders_crossed_at_a_slant_is_recorded`.
- Evidence: research 88, "PF2874, PF2875 as built".
- Seen: current pin.

### `torus-outer-equator-lens-answered-empty`

**A ball dipping past the resolution into a torus's outer equator is answered as meeting it nowhere by solidcore.**

- Input: the torus (10, 3) about z and a ball of radius 2 centred on the x axis outside it, dipping `h` = 2e-5 into the outer equator; their intersection.
- Truth: a lens 2e-5 deep, past the resolution: a body, not empty. (At the inner equator, from the hole, the pin builds the 2e-5 lens.)
- solidcore (ba1011fe0d, probe): empty (None).
- scx: at 1e-6 both equators refuse `ThinnerThanResolution`; the inner and outer lenses are recorded with a second lump. Tests: `crates/scx-boolean/tests/touch_lenses.rs`.
- Evidence: research 88, "PF2874, PF2875 as built".
- Seen: current pin.

### `conic-length-bracket-misses-short-arcs`

**solidcore's certified length bracket of an ellipse, a parabola or a hyperbola is its B-spline twin's, and misses the conic's exact length on short arcs.**

- Input: `Curve::length_bound` (scx `Curve::length_bracket`, `length_at_most`) of the ellipse 10 by 0.01 over `[0.3, 0.3000001]`, the hyperbola 3 by 2 over `[0.5, 0.5000001]`, the parabola of focal distance 2.5 over `[1.2, 1.2000001]`; a NURBS curve over part of its domain.
- Truth: 2.955217986039073456e-7, 2.744089080597234396e-7, 7.810249872522124962e-7 (50-digit mpmath quadrature of each curve's speed, `crates/scx-curve/tests/data/conic_lengths.py`).
- solidcore (ba1011fe0d): `spline_bound` on the twin, which is certified for the twin's rounded control points and weights and its mapped parameter range, not for the conic; the two differ by about `eps` times the conic's size. scx main ported it: [2.9552179675312605e-7, 2.9552179675313605e-7], [2.7440891083828675e-7, 2.7440891083829654e-7], [7.810249890515561e-7, 7.81024989051583e-7], none holding the truth; a tiny ellipse's arc (0.001 by 0.002 over `[5, 5 + 1e-10]`) was off by 0.5%. A NURBS curve's restriction rounds its points the same way. On a long arc the pin's bracket equals scx main's to 1 ulp (hyperbola 1 by 5 over `[-2, 3]`); the short arcs were not probed on the pin (its ellipse bracket takes the twin's parameter, and the short hyperbola has no twin: `NoNurbsForm`).
- scx: the conics' own chord and cone pieces (`scx_curve::conic_length`), a NURBS curve's own pieces over the range; every case holds its truth. Tests: `crates/scx-curve/tests/conic_length.rs`.
- Evidence: research 88, "PF2982 as built".
- Seen: current pin.

### `parameter-at-length-on-the-twin`

**solidcore's parameter at an arc length bisects the brackets of `conic-length-bracket-misses-short-arcs`, so its bound is the B-spline twin's, not the curve's.**

- Input: `Curve::find_parameter_at_arc_length_within` (scx `Curve::parameter_at_length`) on an ellipse, a parabola, a hyperbola or a NURBS curve over part of its domain; the cases in `crates/scx-curve/tests/data/conic_params.txt`.
- Truth: the exact parameter at each length, 50-digit mpmath (Newton on the quadrature of the curve's speed, `conic_lengths.py params`).
- solidcore (ba1011fe0d): `enclose_parameter_at_length` on `length_bound`'s brackets, the twin's for a conic. scx main ported it on the NURBS form and mapped the parameter back: the parabola 2.5 over `[1.2, 1.2000001]` landed 8.2e-9 along the curve from the exact parameter and the hyperbola 3 by 2 over `[0.5, 0.5000001]` 2.0e-8, each against a bound of 2.9e-13; the ellipse 15 by 8 over `[-1.3, 2.9]` and the hyperbola 1 by 5 over `[-2, 3]` were refused at 1e-9 (`BelowFloor`, the twin's pieces ran out). On the pin's own probes (the ellipse 15 by 8 at 1e-8 and 1e-12, the cubic at 1e-8) the answer was within its bound: the route is flawed by construction, a miss on the pin is not shown (it reads no parabola or hyperbola record).
- scx: every kind but the line and the circle bisects its own `Curve::length_bracket` in its own parameter (`scx_nurbs::arc_length::parameter_by_brackets`); every case lands within its bound less the point's rounding. Tests: `crates/scx-curve/tests/conic_length.rs` `the_parameter_at_a_length_holds_the_exact_parameter`.
- Evidence: research 88, "PF2985 as built".
- Seen: current pin.

### `length-at-most-unread-at-its-floor`

**solidcore's proof that a length is at most a limit gives up at its floor or its piece cap without reading the bracket it holds there.**

- Input: `Curve::proved_length_at_most` (scx `Curve::length_at_most`) where the halving reaches its floor or cap between the sums it takes every 64 halvings; the hyperbola 3 by 2 over `[-2, 400]` in `crates/scx-curve/tests/data/conic_lengths.txt`, limits a millionth either side of its length.
- Truth: the length, 50-digit mpmath quadrature (`conic_lengths.py`), `9.413138349862835e173`.
- solidcore (ba1011fe0d): `spline_at_most` sums at halving 0, halves, and returns `None` at the floor; its pieces then held `[9.4131383498628e173, 9.4131383498629e173]`, which settles both limits. scx before PF2991 the same (`at_most_by_halving`).
- scx: at the floor and at the cap the bracket is summed once more and read (`Some(true)` / `Some(false)` where it settles the limit). Tests: `crates/scx-curve/tests/conic_length.rs` `every_curve_s_length_is_proved_either_side_of_its_exact_length`.
- Evidence: research 88, "PF2991 as built".
- Seen: current pin.

### `pin-moved-rod-wrong-body`

**A rod moved 1e-6 to 1e-5 off a round thread's start rim gets a wrong body from solidcore with no error: the union drops the thread, or a 3.3e-2 piece; the rod less the thread comes out empty.**

- Input: PF1685's rod into a round thread's first part (`crates/scx-make/tests/rod_into_thread.rs`: thread circle 0.4 about (5.5, 0.5) swept half a turn about y at pitch 2, the rod's end circle on the thread's start rim), the rod moved `d` along one axis (across the rim's touch, or along the screw axis), `|d|` in 1e-6, 3e-6, 1e-5, both signs, the thread's seam at each of the test's `SEAMS`; union, rod less thread, thread less rod.
- Truth: the moved rod's volumes by the test's own Gauss-Kronrod quadrature (`overlap_at(d)`, the rod's centre moved; `overlap()` at d = 0 checked to 5.6e-17). Each answer is within the rod's move of the unmoved one (a few 1e-5 at most).
- solidcore (ba1011fe0d, probe through solidcore_ops, one run per case): several cases build a body far off the truth, check(All) passing it or flagging only a few failures: the union 8.2 under it, the thread left out (x -1e-6 and +-1e-5 at the first two seams, x -3e-6 and +1e-5 at the third, x -3e-6 at the fourth); the union 3.3e-2 under it (y +1e-5 at the third seam, x -1e-6 and +1e-5 at the fourth); rod less thread `empty` (x +-3e-6 and y +3e-6, +1e-5 at the first two seams; y +1e-5 at the third; x -1e-6 at the fourth). (The probe seams the rod on its own frame, so the first two seams are one pin case.) Elsewhere in the band Status(1001) refusals and `EmptyRefuted`. Below 1e-6 every pin body is within its known 9.0e-7 overlap shortfall.
- scx: no built body off the truth (every built volume within 1e-8 of the moved quadrature); the band is refused by name, or built with uv gaps and full-check findings, as recorded on PF3002 (rule 2 is the fix being designed). Tests: `crates/scx-make/tests/rod_into_thread.rs` (unmoved and 1e-14 moves).
- Evidence: research 88, "PF3002 rule 1 as built"; the sweep tables in the coordinator's PF3002 notes (rod-nudge-2).
- Seen: current pin.

### `setback-off-its-edge-refused`

**Differs on purpose (the owner's 12-12 pick-warnings ruling), not a pin bug: a setback naming a vertex its edge does not end at refuses the whole blend in the pin; scx builds the rest and names the setback.**

- Input: the 60 x 40 x 20 block's three edges at (60, 40, 20) rounded 5, each with a setback of 8 at the vertex (0, 0, 0), an end of none of them (SolidCraft's `fillet_setback_tests.rs::a_setback_off_the_rounded_corner_is_refused`; row `PF3034`).
- Truth: no corner of those edges is at (0, 0, 0), so no geometry honours the setbacks; the rounds alone are the blend asked less the setbacks.
- solidcore (ba1011fe0d, through SolidCraft's test): refused.
- scx: the rounds built as without the setbacks (same volume, Full clean), each setback named by `WarningKind::PickNotHonoured { why: NotHonoured::SetbackOffItsEdge }` on its edge (07 §12 rule 4); before row `PF3114` scx built the same body and said nothing. Tests: `crates/scx-blend/tests/sc/b5/setback.rs`.
- Evidence: research 88, "PF3114 pick warnings slice 1 as built".
- Seen: current pin.

### `step-operator-axis1-without-axis2`

**A pin-parity convention, not a pin bug: a `CARTESIAN_TRANSFORMATION_OPERATOR_3D` with `axis1` along +Y and no `axis2` has no Y in ISO 10303-42 (`second_proj_axis` takes +Y made orthogonal to `axis3` and `axis1`, which vanishes); both readers take `axis3` x `axis1`.**

- Input: a mapped item placed by `('','',#axis1,$,#origin,1.,#axis3)` with `axis1` = +Y and `axis3` = +Z (SolidCraft-derived `sc_b18_step.rs`, `a_mapped_item_placed_by_an_operator_without_axis2_with_axis1_along_y`).
- Truth: the standard derives no Y here, so any right-angled completion is a choice; `axis3` x `axis1` is the one that keeps the frame right-handed (a quarter turn about Z, as `axis1` = +Y with `axis2` = -X gives).
- solidcore (ba1011fe0d, `solidcore-step` `read.rs::operator_axes`): `Y` = `Z` x `X` where nothing is left of `axis2` (or of +Y).
- scx: the same fallback in `scx-step` `products.rs::operator` (row PF3206; before it, the item was left unplaced). Test: `sc_b18_step.rs` `a_mapped_item_placed_by_an_operator_without_axis2_with_axis1_along_y`.

### `setback-at-round-end-refused`

**Differs on purpose (the owner's 12-12 pick-warnings ruling), not a pin bug: a setback asked at a vertex where its round only ends refuses the whole blend in the pin; scx builds the blend and names the setback.**

- Input: one edge of a block rounded (or chamfered) alone, with a setback asked along it at one of its ends, where no other blended edge meets it (the pin's `arguments_are_checked_before_the_kernel` calls `pt-893970ef12d60e5d` and `pt-c3b777803ff423a7`; scx's `setback_insert::a_setback_where_its_round_only_ends_is_named_and_the_round_built` and `sc::b5::setback::a_setback_where_its_round_only_ends_builds_the_round_and_names_it`; rows `PF1372`, `PF3126`).
- Truth: a setback sets back a corner where blended edges meet; where the round only ends there is no corner, so no geometry honours it, and the blend without it is the request less that setback.
- solidcore (ba1011fe0d): refused (`CornerRefused` for a round, "a chamfer's corners are bevelled: they take no setback" for a chamfer).
- scx: from `PF1372` to `PF3126` refused as the pin (`SetbackWhy::AtEnd`); now the blend built as without the setback (same volume, Full clean), the setback named by `WarningKind::PickNotHonoured { why: NotHonoured::SetbackAtRoundEnd }` on its edge (07 §12 rule 4).
- A setback naming no vertex (scx's `SetBack { vertex: None }`, both ends of its edge; the pin's setback always names a vertex) is named at each end where its round only ends, and left out only where the round only ends at both; before pick-warn-4 it was built as the plain round and not named (`sc::b5::setback::a_setback_naming_no_vertex_is_named_at_each_end_its_round_only_ends`).
- Evidence: research 88, "PF3126 PF3127 PF3132 pick warnings slice 2 as built" and "slice 4 as built".
- Seen: current pin.

### `edge-picked-twice-refused`

**Differs on purpose (07 §12 rule 5, row `PF3132`), not a pin bug: an edge picked twice in one blend refuses it in the pin; scx reads it as one pick.**

- Input: a blend whose edges name one edge twice, in one ask or in two asks of the same size and section (the pin's `a_threaded_rims_edge_picked_twice_is_refused`, scx's `threaded_rim::a_threaded_rims_edge_picked_twice_is_one_pick` and `sc::b5::setback::an_edge_picked_twice_is_one_pick`).
- Truth: the same entity picked twice is one request; the blend of the edge picked once is that request.
- solidcore (ba1011fe0d): refused (`Error::Argument`).
- scx: built as picked once, no warning (nothing is left unhonoured). An edge asked at two different sizes or sections is two requests for one edge and stays refused (`PlanError::Twice`), as in the pin. Two equal radius laws over different edge sets are two requests too (a law is read along its own ask's chain), so an edge they share stays refused. An ask left out whole as a repeat keeps the caller's indices on the made faces and refusals. `replace_faces` reads a face asked twice with one surface as one pick and refuses it with two (`ReplaceRefusal::Repeated`).
- Evidence: research 88, "PF3126 PF3127 PF3132 pick warnings slice 2 as built".
- Seen: current pin.

### `cross-shell-crossing-unchecked`

**A pin bug: the pin builds a blend face that crosses another shell of the same body, and its full check calls the result valid.**

- Input: SolidCraft's `square_and_circular_tubes` (an open 80 mm square tube and a separate circular tube of radius 15 about (35, 35), both 10 high, one sheet body), the square tube's corner edge at (0, 0, 5) chamfered equally (scx's `sc_sides::a_corner_chamfer_beside_a_separate_circular_tube_names_no_size_that_breaks_through`, row `PF3038`).
- Truth: the chamfer's plane `x + y = d` meets the circular tube once `d > 70 - 15√2` (48.79, the distance from (35, 35) to the plane less 15). Past that, the chamfer face crosses the tube's faces away from any edge they share, so the body crosses itself. No such body is valid.
- solidcore (ba1011fe0d, probe of `solidcore_ops::blend`): at 85 it refuses `TooLarge { size: 79.99, why: RailLeavesFace, builds: true }`. It builds 79.99, 60 and 50, and `CheckLevel::All` calls each one valid.
- scx: 79.99 is refused as `BreaksThrough` (the room check, row `BL40`), and 48 builds. At 85 scx builds the fit 79.99 once, as the pin does (#27797). That build is refused, so the refusal names no size (`fits` 0).
- Evidence: research 88, "PF3038 fit named only where it builds as built".
- Seen: current pin.

### `check-planar-zero-speed-end`

**A pin bug, fixed in solidcore after the pin: the pin's body check fails a cap whose outline has a collapsed handle (a zero-speed end) at a vertex of an edge that bounds the cap's plane.**

- Input: a loop of cubics with a handle collapsed on its end point (a font glyph's bowl, at a corner and smoothly; a cubic collapsed at its end, its start, both), extruded straight by 3 (SolidCraft's `a_glyph_whose_cubics_have_collapsed_handles_extrudes`; scx's `sc_b28_tess.rs` `the_collapsed_handle_bodies_check_clean`, row `PF3223`).
- Truth: the outline is a planar region bounded by smooth arcs; the zero-speed end has a limit tangent (the next control leg), so the cap is no kink and the solid is valid, of volume 3 x the loop's Green area.
- solidcore (ba1011fe0d): its full check fails tests 3, 13 and 14 on four of the five bodies (the straight cubic with both handles collapsed passes). Fixed later in solidcore (tangency-labs/solidcraft#26442): a zero-speed end at a vertex of an edge that bounds a plane is accepted whatever the faces' angle.
- scx: follows the later fix exactly (no threshold: the end leg zero and the next not, `scx_curve::EndSupport::BoundsPlane`), and reads the walls' stalled side by its exact limit normal (`scx_surface::Stall`) and the zero-speed edges at the tip vertex by their second derivative (`Curve::stops_at`): all five bodies check clean.
- Evidence: research 88, "PF3223 (glyph-handle-2) as built" and "PF3223 (glyph-handle-3) as built".
- Seen: pin ba1011fe0d.

### `solidcore-ratio-drops-proven-stretch`

**Differs on purpose (row `PF3006`, coordinator ruling 12-12), not a pin bug in its own reading: the pin drops a side range that lies within the coincidence of the other patch when its two ends' distances differ by more than 100x; scx keeps a range the search proves within the coincidence over its whole length.**

- Input: the rod run into a thread's first part, the rod moved by `|d|` = 1e-7..3e-6 along y (scx's `rod_into_thread` band). The rod's end rim and the thread's start rim lie within `|d|` of each other over their whole length, touching at one point (distance 1.2e-12) and `|d|` apart at the far end.
- Truth: the whole rim lies within the coincidence (1e-5) of the other wall, both ends included: it is one place, and the section of the walls there is the rim (Brett 12-10 (a): within the coincidence is the same place).
- solidcore (ba1011fe0d): `find_boundary_start_points_under` (`p3.rs`) skips the range, `size_ratio > 100 || < 0.01`: the distances are read at its wider approximation tolerance, where a range of uneven ends may run off the patch.
- scx: where `intersect_curve_ranged` proves the range (not from stations), the ratio is not read and the range is a stretch (`scx_ssi` `rims::Work::one_stretch`); a range answered from stations keeps the pin's rule.
- Evidence: research 88, "PF3006 (wedge-open-3) as built".
- Seen: current pin.
