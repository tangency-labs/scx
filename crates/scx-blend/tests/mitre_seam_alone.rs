// Written for solidcorex. Apache-2.0.
//! The seam where two rounds of a pocket's floor meet, rounded alone (row `PF11307`). It runs from
//! the floor up to where both rounds end on the walls, and there it goes on smoothly into the
//! pocket's upright corner, which is not asked. No face lies across that end: the walls continue the
//! two rounds. So the blend stops square to the seam there, on a flat of its own, as it does where an
//! edge runs on along a face of both. The same on a block's top, where the blend takes stock off.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EndStyle, EndsNow, InsertError, PlanError, Size, TraceError,
    blend, blend_ends, blend_with,
};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::blend::Section;

use crate::sc::{
    arc, block, common, cut, edges_at, extrude_in, extrude_xy, frame, line, mm, polygon, sound,
    vol, with_cx,
};

/// The side of the pocket or block, and its height.
const LONG: f64 = 20.0;
const HIGH: f64 = 10.0;

/// A corner of `turn` degrees between two upright walls at the origin, over the level 0.
#[derive(Debug, Clone, Copy)]
struct Corner {
    turn: f64,
    /// A pocket standing on the level, or a block hanging from it.
    pocket: bool,
}

impl Corner {
    fn along(self) -> [f64; 2] {
        let (sin, cos) = fmath::sin_cos(self.turn.to_radians());
        [cos, sin]
    }

    fn body(self) -> Brep {
        let [c, s] = self.along();
        let outline = polygon(&[
            [0.0, 0.0],
            [LONG, 0.0],
            [LONG + LONG * c, LONG * s],
            [LONG * c, LONG * s],
        ]);
        if self.pocket {
            let stock = block([-25.0, -15.0, -10.0], [70.0, 50.0, 10.0 + HIGH]);
            cut(&stock, &extrude_xy(outline, vec![], 0.0, HIGH + 1.0))
        } else {
            extrude_xy(outline, vec![], -HIGH, 0.0)
        }
    }

    /// Both edges of the corner on the level, in either order.
    fn feet(self, second_first: bool) -> Vec<[f64; 3]> {
        let [c, s] = self.along();
        let mut on = vec![
            [0.5 * LONG, 0.0, 0.0],
            [0.5 * LONG * c, 0.5 * LONG * s, 0.0],
        ];
        if second_first {
            on.reverse();
        }
        on
    }

    /// The point of the seam of two blends that are `off` the walls `up` from the level.
    fn seam(self, off: f64, up: f64) -> [f64; 3] {
        let [c, s] = self.along();
        [(off + off * c) / s, off, if self.pocket { up } else { -up }]
    }

    /// The point on the seam of two rounds of radius `r`.
    fn on_rounds(self, r: f64) -> [f64; 3] {
        let up = 0.3 * r;
        self.seam(r - (r * r - (r - up) * (r - up)).sqrt(), up)
    }

    /// What a ball of radius `s` fills of the seam of two rounds of radius `r`, up to the plane
    /// where they end on the walls: over the sections square to the way its centre goes, an arc
    /// of an ellipse in the plane halfway between the walls, the room between the ball and the
    /// rounds. By the midpoint rule.
    fn filled(self, r: f64, s: f64) -> f64 {
        let (half_sin, half_cos) = fmath::sin_cos(0.5 * self.turn.to_radians());
        let n = 800;
        let far = r - s;
        let mut sum = 0.0;
        for i in 0..n {
            let step = FRAC_PI_2 / f64::from(n);
            let (st, ct) = fmath::sin_cos((f64::from(i) + 0.5) * step);
            // the centre's way in the plane halfway (out from the corner, up), and how it bends
            let [dx, dz] = [far * st / half_sin, -far * ct];
            let speed = fmath::hypot(dx, dz);
            let bend = (dx * far * st - dz * far * ct / half_sin) / (speed * speed * speed);
            let square = [-dz / speed, dx / speed];
            // where the ball touches a round, as an angle in the section
            let touch = fmath::atan2(ct * half_cos, -ct * half_sin * square[0] - st * square[1]);
            for j in 0..n {
                let sweep = (PI - touch) / f64::from(n);
                let (sa, ca) = fmath::sin_cos(touch + (f64::from(j) + 0.5) * sweep);
                // along that ray from the centre to the round, about the round's axis
                let [a, b] = [ca * square[0] * half_sin - sa * half_cos, ca * square[1]];
                let toward = far * (ct * a + st * b);
                let len = a * a + b * b;
                let out = (toward + (toward * toward + len * (r * r - far * far)).sqrt()) / len;
                let room = |x: f64| 0.5 * x * x - bend * ca * x * x * x / 3.0;
                sum += 2.0 * (room(out) - room(s)) * sweep * speed * step;
            }
        }
        sum
    }
}

/// `edges` of `b` at `on` blended in one call.
fn blended(
    b: &Brep,
    on: &[[f64; 3]],
    (size, round): (f64, bool),
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let (size, section) = if round {
        (Size::Radius(mm(size)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(size))), Section::Chord)
    };
    let ask = BlendAsk {
        edges: edges_at(b, on),
        size,
        section,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

/// The seam of two rounds of 3 rounded alone, from a tenth of them to just under: what it fills in a
/// pocket and takes off a block, in corners of 60 to 120 degrees, whichever foot is picked first and
/// by either kind of proof.
#[test]
fn the_seam_of_two_rounds_is_rounded_alone() {
    let r = 3.0;
    for (turn, s) in [
        (90.0, 0.3),
        (90.0, 1.0),
        (90.0, 2.0),
        (90.0, 2.9),
        (60.0, 1.0),
        (75.0, 1.0),
        (120.0, 1.0),
    ] {
        for pocket in [true, false] {
            let corner = Corner { turn, pocket };
            let truth = corner.filled(r, s) * if pocket { 1.0 } else { -1.0 };
            for (proofs, second_first) in [(Proofs::Prove, false), (Proofs::Sample, true)] {
                let case = format!("{corner:?}, {s} in {r}, {proofs:?}");
                let first = blended(
                    &corner.body(),
                    &corner.feet(second_first),
                    (r, true),
                    proofs,
                )
                .unwrap_or_else(|e| panic!("{case}, the feet: {e:?}"));
                let out = blended(&first, &[corner.on_rounds(r)], (s, true), proofs)
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &out);
                let took = vol(&out) - vol(&first);
                assert!((took - truth).abs() < 1e-5, "{case}: {took}, not {truth}");
                // the blend's own face and the flat it stops on
                assert_eq!(out.faces().count(), first.faces().count() + 2, "{case}");
            }
        }
    }
}

/// A pocket of square corner whose walls lean by `lean` degrees off the upright, its mouth wider for
/// more than 0.
fn leaning(lean: f64) -> Brep {
    let out = fmath::tan(lean.to_radians()) * (HIGH + 1.0);
    let side = polygon(&[
        [0.0, 0.0],
        [LONG, 0.0],
        [LONG + out, HIGH + 1.0],
        [-out, HIGH + 1.0],
    ]);
    let along = |z: [f64; 3], x: [f64; 3], from: [f64; 3]| {
        extrude_in(&frame(from, z, x), side.clone(), vec![], 0.0, 60.0)
    };
    let tool = common(
        &along([0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 40.0, 0.0]),
        &along([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-20.0, 0.0, 0.0]),
    );
    cut(
        &block([-10.0, -10.0, -10.0], [40.0, 40.0, 10.0 + HIGH]),
        &tool,
    )
}

/// The point on the seam of two rounds of radius `r` at the foot of [`leaning`]'s walls.
fn on_leaning(r: f64, lean: f64) -> [f64; 3] {
    let (sin, cos) = fmath::sin_cos(lean.to_radians());
    let up = 0.3 * r;
    let off = r / cos - r * sin / cos - (r * r - (r - up) * (r - up)).sqrt();
    [off, off, up]
}

const SQUARE: Corner = Corner {
    turn: 90.0,
    pocket: true,
};

/// A ball as wide as the rounds stands still in their corner: the room is that of two crossing
/// quarter cylinders less an eighth of the ball, r^3 (2/3 - pi/6). A wider one is refused, and the
/// widest that fits is named.
#[test]
fn a_ball_as_wide_as_the_rounds_is_the_widest() {
    let r = 3.0;
    for pocket in [true, false] {
        let corner = Corner { turn: 90.0, pocket };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{corner:?}, {proofs:?}");
            let first = blended(&corner.body(), &corner.feet(false), (r, true), proofs).unwrap();
            let out = blended(&first, &[corner.on_rounds(r)], (r, true), proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &out);
            let truth = r * r * r * (2.0 / 3.0 - PI / 6.0);
            let took = (vol(&out) - vol(&first)).abs();
            assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
            for wide in [3.5, 6.0] {
                let got = blended(&first, &[corner.on_rounds(r)], (wide, true), proofs);
                assert!(
                    matches!(
                        got,
                        Err(InsertError::Plan(PlanError::Trace {
                            cause: TraceError::TooTight { fits, .. },
                            ..
                        })) if (fits - r).abs() < 1e-9
                    ),
                    "{case}, {wide}: {got:?}"
                );
            }
        }
    }
}

/// A chamfer of the seam runs from its foot to the same flat: 1 along each round, measured in the
/// section square to the seam. The volume is a quadrature of those sections, written apart.
#[test]
fn the_seam_of_two_rounds_is_chamfered_alone() {
    let r = 3.0;
    for pocket in [true, false] {
        let corner = Corner { turn: 90.0, pocket };
        let first = blended(
            &corner.body(),
            &corner.feet(false),
            (r, true),
            Proofs::Prove,
        )
        .unwrap();
        let out = blended(&first, &[corner.on_rounds(r)], (1.0, false), Proofs::Prove).unwrap();
        sound(&format!("{corner:?}"), &out);
        let took = (vol(&out) - vol(&first)).abs();
        assert!((took - 2.045_189).abs() < 1e-5, "{corner:?}: {took}");
    }
}

/// Walls that lean in over the pocket: the flat stands square to the seam where the rounds end, so it
/// cuts the blend a little before the ball reaches the walls. The volume is a quadrature of the
/// sections, cut by that plane, written apart. Walls that lean out leave a stretch of the walls
/// themselves for the ball to roll on before the flat, over both at once, which is not built: refused
/// by name, at every size.
#[test]
fn a_seam_between_leaning_walls() {
    let r = 3.0;
    let start = |lean: f64| {
        let feet = [[0.5 * LONG, 0.0, 0.0], [0.0, 0.5 * LONG, 0.0]];
        blended(&leaning(lean), &feet, (r, true), Proofs::Prove).unwrap()
    };
    let first = start(-5.0);
    let out = blended(&first, &[on_leaning(r, -5.0)], (1.0, true), Proofs::Prove).unwrap();
    sound("leaning in", &out);
    let took = vol(&out) - vol(&first);
    assert!((took - 0.461_234).abs() < 1e-5, "{took}");
    let first = start(5.0);
    for s in [0.3, 1.0, 2.0] {
        let got = blended(&first, &[on_leaning(r, 5.0)], (s, true), Proofs::Prove);
        assert!(
            matches!(
                got,
                Err(InsertError::Plan(PlanError::Trace {
                    cause: TraceError::RollOn { .. },
                    ..
                }))
            ),
            "{s}: {got:?}"
        );
    }
}

/// A pocket as deep as the rounds of its floor and of its rim together: the seam comes right up to
/// the rim's rounds, whose corner closes to a point there. It is filled as under an upright corner.
#[test]
fn a_seam_that_ends_on_the_rounds_of_the_rim() {
    let (r, rim, s) = (3.0, 2.0, 1.0);
    let deep = r + rim;
    let stock = block([-10.0, -10.0, -10.0], [40.0, 40.0, 10.0 + deep]);
    let body = cut(&stock, &block([0.0; 3], [LONG, LONG, HIGH]));
    let around = |z: f64| [[0.5 * LONG, 0.0, z], [0.0, 0.5 * LONG, z]];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let rimmed = blended(&body, &around(deep), (rim, true), proofs).unwrap();
        let first = blended(&rimmed, &around(0.0), (r, true), proofs).unwrap();
        let out = blended(&first, &[SQUARE.on_rounds(r)], (s, true), proofs)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        sound(&format!("{proofs:?}"), &out);
        let took = vol(&out) - vol(&first);
        let truth = SQUARE.filled(r, s);
        assert!(
            (took - truth).abs() < 1e-5,
            "{proofs:?}: {took}, not {truth}"
        );
    }
}

/// `b` with each of its edges that ends at `at` on a face that closes to a point there, but no line,
/// written as a rational quarter turn that runs `speed` times as fast at its start as evenly.
fn at_another_speed(b: &Brep, at: Point3, speed: f64) -> (Brep, usize) {
    let doc = Document::default();
    let v = b
        .vertices()
        .find(|v| (v.point() - at).length() < 1e-9)
        .unwrap();
    let closed: Vec<_> = v
        .edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .collect();
    let mut draft = b.edit();
    let (mut faces, mut n) = (Vec::new(), 0);
    for e in v.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if !e.fins().any(|f| closed.contains(&f.face)) {
            continue;
        }
        let ends = [e.start().point(), e.end().point()];
        let [a, z] = [interval.min(), interval.max()].map(|t| curve.jet::<1>(t, Approach::Above));
        // the corner of the quarter turn: along the start's tangent, level with the end
        let way = a.d[0] / a.d[0].length();
        let corner = ends[0] + way * (ends[1] - ends[0]).dot(way);
        assert!((corner - ends[1]).cross(z.d[0]).length() < 1e-9 * z.d[0].length());
        let weights = vec![1.0, speed * std::f64::consts::FRAC_1_SQRT_2, speed * speed];
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let poles = [ends[0], corner, ends[1]].map(|p| [p.x, p.y, p.z]);
        let arc = NurbsCurve::new(knots, poles.to_vec(), Some(weights)).unwrap();
        draft.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
            interval: arc.domain(),
            curve: Curve::Nurbs(Arc::new(arc)),
        };
        faces.extend(e.fins().map(|f| f.face));
        n += 1;
    }
    faces.sort_unstable();
    faces.dedup();
    for f in faces {
        draft
            .write_pcurves_fitting(
                f,
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    (draft.finish(&doc).unwrap().0, n)
}

/// What the full check leaves undecided of `b`, which it finds to be a solid without a fault.
fn left_open(b: &Brep) -> Vec<String> {
    let found = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert_eq!(found.class, scx_check::Class::Solid, "{found:?}");
    assert!(found.list.is_empty(), "{found:?}");
    found.undecided.iter().map(|u| format!("{u:?}")).collect()
}

/// The rim's corner closes to a point where the seam ends, and its two edges come in there as smooth
/// ones however fast they run, and also where every face is a spline surface.
#[test]
fn the_point_the_rim_closes_to_is_read_where_its_edges_come_in() {
    let (r, rim, s) = (3.0, 2.0, 1.0);
    let deep = r + rim;
    let stock = block([-10.0, -10.0, -10.0], [40.0, 40.0, 10.0 + deep]);
    let body = cut(&stock, &block([0.0; 3], [LONG, LONG, HIGH]));
    let around = |z: f64| [[0.5 * LONG, 0.0, z], [0.0, 0.5 * LONG, z]];
    let rimmed = blended(&body, &around(deep), (rim, true), Proofs::Prove).unwrap();
    let first = blended(&rimmed, &around(0.0), (r, true), Proofs::Prove).unwrap();
    let at = Point3::new(0.0, 0.0, r);
    let mut bodies = vec![(
        "splines".to_string(),
        scx_bodyq::nurbs_twin(&first, &[]).unwrap().body,
    )];
    for speed in [0.125, 2.0] {
        let (body, n) = at_another_speed(&first, at, speed);
        assert_eq!(n, 2);
        bodies.push((format!("speed {speed}"), body));
    }
    let truth = SQUARE.filled(r, s);
    for (what, body) in bodies {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{what}, {proofs:?}");
            let out = blended(&body, &[SQUARE.on_rounds(r)], (s, true), proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            // where an edge slows down toward the point, the full check can't order its two faces there:
            // so in the body as it came, and in the blended one no more
            let (before, after) = (left_open(&body), left_open(&out));
            assert_eq!(after, before, "{case}");
            assert!(what.starts_with("speed") || after.is_empty(), "{case}");
            let took = vol(&out) - vol(&body);
            assert!((took - truth).abs() < 1e-5, "{case}: {took}, not {truth}");
        }
    }
}

/// The end is told as a square one before anything is built, and asked for square it is the same.
#[test]
fn the_end_at_the_upright_corner_is_told_as_square() {
    let r = 3.0;
    let first = blended(
        &SQUARE.body(),
        &SQUARE.feet(false),
        (r, true),
        Proofs::Prove,
    )
    .unwrap();
    let ask = BlendAsk {
        edges: edges_at(&first, &[SQUARE.on_rounds(r)]),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        ends: EndStyle::Square,
        ..BlendOptions::default()
    };
    let ends = with_cx(|cx| blend_ends(&first, core::slice::from_ref(&ask), &opts, cx)).unwrap();
    let top = ends.iter().find(|e| e.point.z > 2.0).unwrap();
    assert_eq!(top.default, EndsNow::Square, "{top:?}");
    let out = with_cx(|cx| blend_with(&first, &[ask], &opts, cx).map(|d| d.done.body)).unwrap();
    let took = vol(&out) - vol(&first);
    let truth = SQUARE.filled(r, 1.0);
    assert!((took - truth).abs() < 1e-5, "{took}, not {truth}");
}

/// Every face written as a spline surface: the same end, the same answer.
#[test]
fn the_seam_between_spline_copies_of_the_faces() {
    let r = 3.0;
    for (turn, pocket, s) in [(90.0, true, 1.0), (90.0, false, 2.9), (60.0, true, 1.0)] {
        let corner = Corner { turn, pocket };
        let first = blended(
            &corner.body(),
            &corner.feet(false),
            (r, true),
            Proofs::Prove,
        )
        .unwrap();
        let net = scx_bodyq::nurbs_twin(&first, &[]).unwrap().body;
        let truth = corner.filled(r, s) * if pocket { 1.0 } else { -1.0 };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{corner:?}, {s}, {proofs:?}");
            let out = blended(&net, &[corner.on_rounds(r)], (s, true), proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &out);
            let took = vol(&out) - vol(&net);
            assert!((took - truth).abs() < 1e-5, "{case}: {took}, not {truth}");
        }
    }
}

/// A bent edge that runs on straight between two faces that both turn smoothly from its own: the top
/// turns up along an arc past `x = 0`, the side goes from an arc of radius 20 to a flat. The ball run
/// on past there stays inside, so the blend stops square at `x = 0`. By hand: at each depth under the
/// side the stretch taken off is an arc of radius 20 less that depth, out to the end plane.
#[test]
fn a_bent_edge_stops_square_between_two_faces_that_turn_on() {
    const BEND: f64 = 20.0;
    let up = fmath::asin(0.3);
    let far = BEND * fmath::sin(0.4);
    let foot = BEND * (fmath::cos(0.4) - 1.0);
    for k in [10.0, 30.0] {
        let end = [-k * 0.3, k - k * fmath::cos(up)];
        let top = vec![
            line([12.0, 0.0], [0.0, 0.0]),
            arc([0.0, k], k, -FRAC_PI_2, -up),
            line(end, [end[0], -20.0]),
            line([end[0], -20.0], [12.0, -20.0]),
            line([12.0, -20.0], [12.0, 0.0]),
        ];
        let side = vec![
            arc([0.0, -BEND], BEND, FRAC_PI_2 - 0.4, 0.4),
            line([0.0, 0.0], [end[0], 0.0]),
            line([end[0], 0.0], [end[0], -20.0]),
            line([end[0], -20.0], [far, -20.0]),
            line([far, -20.0], [far, foot]),
        ];
        let x = [1.0, 0.0, 0.0];
        let part = common(
            &extrude_in(
                &frame([0.0, 30.0, 0.0], [0.0, -1.0, 0.0], x),
                top,
                vec![],
                0.0,
                60.0,
            ),
            &extrude_in(
                &frame([0.0, 0.0, -20.0], [0.0, 0.0, 1.0], x),
                side,
                vec![],
                0.0,
                50.0,
            ),
        );
        let on = [BEND * fmath::sin(0.2), BEND * (fmath::cos(0.2) - 1.0), 0.0];
        for (s, round) in [(0.5, true), (0.5, false), (3.0, true), (3.0, false)] {
            let n = 100_000;
            let truth: f64 = (0..n)
                .map(|i| {
                    // finer toward the side, where the round's depth changes fastest
                    let w = (f64::from(i) + 0.5) / f64::from(n);
                    let u = s * w * w;
                    let depth = if round {
                        s - (s * s - (s - u) * (s - u)).sqrt()
                    } else {
                        s - u
                    };
                    depth * (BEND - u) * fmath::asin(far / (BEND - u)) * 2.0 * s * w / f64::from(n)
                })
                .sum();
            let case = format!("{k}, {s}, round {round}");
            let out = blended(&part, &[on], (s, round), Proofs::Prove)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &out);
            let took = vol(&part) - vol(&out);
            assert!((took - truth).abs() < 2e-6, "{case}: {took}, not {truth}");
        }
    }
}

/// The work of reading the end is on the operation's budget: what it used is enough, anything under
/// the least grant that builds is a spent budget and never another refusal, and a caller's stop comes out as a stop.
#[test]
fn a_short_budget_or_a_stop_at_the_end_is_said_as_such() {
    let r = 3.0;
    let first = blended(
        &SQUARE.body(),
        &SQUARE.feet(false),
        (r, true),
        Proofs::Prove,
    )
    .unwrap();
    let ask = [BlendAsk {
        edges: edges_at(&first, &[SQUARE.on_rounds(r)]),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let at = |limit: u64| {
        let mut own = PlainCx::with_budget(limit);
        let got = blend(&first, &ask, &mut own.cx(&doc)).map(|_| ());
        (got, own.charged())
    };
    let (got, used) = at(u64::MAX);
    got.unwrap();
    at(used).0.unwrap();
    // the least grant that builds: work a last step has already done when it reports it is not refused
    let (mut short, mut least) = (0, used);
    while least - short > 1 {
        let mid = short.midpoint(least);
        if at(mid).0.is_ok() {
            least = mid;
        } else {
            short = mid;
        }
    }
    let steps = (0..60).map(|i| least * i / 60);
    for limit in (0..200).chain(steps).chain([least - 1]) {
        let got = at(limit).0;
        assert!(
            matches!(
                &got,
                Err(InsertError::Exhausted(x) | InsertError::Plan(PlanError::Exhausted(x)))
                    if x.limit == limit
            ),
            "{limit} of {used}: {got:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let mut own = PlainCx::new();
    let got = blend(&first, &ask, &mut own.cx_stopping(&doc, &stop)).map(|_| ());
    assert!(
        matches!(
            &got,
            Err(InsertError::Stopped | InsertError::Plan(PlanError::Stopped))
        ),
        "{got:?}"
    );
}
