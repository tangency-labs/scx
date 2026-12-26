// Written for solidcorex. Apache-2.0.
//! A round run over an earlier round's end curve, where that round has the ball's radius (row
//! `PF896`, the fillets corpus's `851-fillet-top-front-then-upright` and
//! `851-fillet-arc-then-top-front`): the ball stands still along the end curve, about the one
//! point where the earlier round's spine crosses the other face's offset, and its round is the
//! corner's ball between the three rounds. The three edges of a corner rounded in any order,
//! one first and then the other two with its end curve, end on one solid.
//!
//! The part is a prism `0 <= z <= H` about the wall's axis, the z axis: the front is `y = 0`,
//! square to the wall `rho = R`, which runs to the half-plane `y = x`. The material is outside
//! the wall ([`Wall::Hollow`]) or inside it ([`Wall::Crown`]).
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI};

use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, InsertError, PlanError, Size, TraceError, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume, volume_sign};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{Net, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{self as rel, Map};

const R: f64 = 10.0;
const H: f64 = 10.0;
/// The length of a planar wall and of its front, each square to its end face.
const L: f64 = 10.0;

#[derive(Debug, Clone, Copy, PartialEq)]
enum Wall {
    Hollow,
    Crown,
    /// A plane, at this angle in the material to the front (`y = 0` from `(R, 0)` on): the
    /// section of a round along the front by it is an ellipse.
    Slant(f64),
}

/// Which of the corner's three edges is rounded first, alone.
#[derive(Debug, Clone, Copy, PartialEq)]
enum First {
    Front,
    Arc,
    Upright,
}

impl Wall {
    const fn s(self) -> f64 {
        match self {
            Wall::Hollow => 1.0,
            Wall::Crown | Wall::Slant(_) => -1.0,
        }
    }

    /// The front edge's far end.
    const fn far(self) -> f64 {
        match self {
            Wall::Hollow => 20.0,
            Wall::Crown => 3.0,
            Wall::Slant(_) => R + L,
        }
    }

    fn part(self) -> Brep {
        let doc = Document::default();
        let p = Point2::new;
        let (start, o) = (p(R, 0.0), p(0.0, 0.0));
        let end = p(R * FRAC_1_SQRT_2, R * FRAC_1_SQRT_2);
        let segs = match self {
            Wall::Hollow => vec![
                Segment::line(start, p(20.0, 0.0)),
                Segment::line(p(20.0, 0.0), p(20.0, 20.0)),
                Segment::line(p(20.0, 20.0), end),
                Segment::arc(o, end, start, Sense::Reversed),
            ],
            Wall::Crown => vec![
                Segment::line(p(3.0, 0.0), start),
                Segment::arc(o, start, end, Sense::Forward),
                Segment::line(end, p(3.0, 3.0)),
                Segment::line(p(3.0, 3.0), p(3.0, 0.0)),
            ],
            Wall::Slant(a) => {
                let wall = p(R + L * fmath::cos(a), L * fmath::sin(a));
                let apex = p(R + L, L * fmath::tan(0.5 * a));
                vec![
                    Segment::line(p(R, 0.0), p(R + L, 0.0)),
                    Segment::line(p(R + L, 0.0), apex),
                    Segment::line(apex, wall),
                    Segment::line(wall, p(R, 0.0)),
                ]
            }
        };
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(H));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// The ball's centre: `r` from the front, the wall and the top.
    fn centre(self, r: f64) -> Point3 {
        if let Wall::Slant(a) = self {
            return Point3::new(R + r / fmath::tan(0.5 * a), r, H - r);
        }
        let rho = R + self.s() * r;
        Point3::new((rho * rho - r * r).sqrt(), r, H - r)
    }

    /// The volume with the three edges rounded at `r`: the part less, per unit of plan, the
    /// depth `r - sqrt(r^2 - d^2)` at the distance `d` from the region the rounds leave flat,
    /// over the front's strip, the wall's and the ball's sector, and less the whole height
    /// beyond the sector.
    fn rounded(self, r: f64) -> f64 {
        let (s, c) = (self.s(), self.centre(r));
        if let Wall::Slant(a) = self {
            let (t, turn) = (r / fmath::tan(0.5 * a), PI - a);
            let plan = L * L * fmath::tan(0.5 * a) - (t * r - 0.5 * turn * r * r);
            let strips = 2.0 * (L - t) * r * r * (1.0 - FRAC_PI_4);
            return plan * H - strips - turn * r * r * r / 6.0;
        }
        let sector = R * R * FRAC_PI_4 / 2.0;
        let area = match self {
            Wall::Hollow => 200.0 - sector,
            Wall::Crown | Wall::Slant(_) => sector - 4.5,
        };
        let rho = R + s * r;
        let a0 = fmath::asin(r / rho);
        let strip = r * r * (1.0 - FRAC_PI_4);
        let front = (self.far() - c.x).abs() * strip;
        let wall = (FRAC_PI_4 - a0) * (rho * strip - s * r * r * r / 6.0);
        let turn = FRAC_PI_2 - s * a0;
        let ball = turn * r * r * r / 6.0;
        let beyond = s * (0.5 * c.x * r - 0.5 * R * R * a0) - 0.5 * turn * r * r;
        area * H - front - wall - ball - beyond * H
    }

    /// A point in the middle of each of the corner's edges.
    fn edge(self, e: First) -> Point3 {
        let a = 0.6 * FRAC_PI_4;
        if let (Wall::Slant(a), First::Arc) = (self, e) {
            return Point3::new(R + 0.5 * L * fmath::cos(a), 0.5 * L * fmath::sin(a), H);
        }
        match e {
            First::Front => Point3::new(0.5 * (R + self.far()), 0.0, H),
            First::Arc => Point3::new(R * fmath::cos(a), R * fmath::sin(a), H),
            First::Upright => Point3::new(R, 0.0, 0.5 * H),
        }
    }

    /// The middle of the end curve the first round of radius `r` leaves on the third face.
    fn end_curve(self, first: First, r: f64) -> Point3 {
        let (s, q) = (self.s(), r * (1.0 - FRAC_1_SQRT_2));
        if let Wall::Slant(a) = self {
            let x = match first {
                First::Front => q / fmath::tan(a),
                First::Arc => q / fmath::sin(a),
                First::Upright => {
                    let c = self.centre(r);
                    let k = r / fmath::hypot(c.x - R, c.y);
                    return Point3::new(c.x - k * (c.x - R), c.y - k * c.y, H);
                }
            };
            let y = if first == First::Front { q } else { 0.0 };
            return Point3::new(R + x, y, H - q);
        }
        match first {
            First::Front => Point3::new((R * R - q * q).sqrt(), q, H - q),
            First::Arc => Point3::new(R + s * q, 0.0, H - q),
            First::Upright => {
                // between the front's contact and the wall's
                let c = self.centre(r);
                let w = Point3::new(-s * c.x, -s * c.y, 0.0);
                let rho = R + s * r;
                let (x, y) = (w.x / rho, w.y / rho - 1.0);
                let n = fmath::hypot(x, y);
                Point3::new(c.x + r * x / n, c.y + r * y / n, H)
            }
        }
    }
}

/// The edge through `p`: the nearest, within 1e-4 (a fitted end curve stands off its true
/// middle by up to some 1e-6 times the part's scale; no other edge comes near).
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    body.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => curve
                .invert_within(p, Some(interval), &mut Budget::unlimited(), &Stop::new())
                .ok()
                .map(|i| (i.foot().distance, e.id())),
            EdgeShape::Collapsed => None,
        })
        .filter(|(d, _)| *d < 1e-4)
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// One call rounding the edges through `at` at `r`.
fn round(body: &Brep, at: &[Point3], r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: at.iter().map(|p| edge_at(body, *p)).collect(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    // the input keeps the contract, a crowned wall's NURBS round too (its image over a box a
    // rounding past the quarter has a span 3e-14 wide, row PF1020)
    scx_check::contract(body, &mut cx, Contacts::Refused).unwrap();
    let body = blend_with(body, &[ask], &BlendOptions::default(), &mut cx)?
        .done
        .body;
    let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&body, &mut cx, Contacts::Refused).unwrap();
    Ok(body)
}

/// The corner's two other edges, with the end curve of `first` between them.
fn chain(wall: Wall, first: First, r: f64) -> [Point3; 3] {
    let [a, b] = match first {
        First::Front => [First::Arc, First::Upright],
        First::Arc => [First::Front, First::Upright],
        First::Upright => [First::Front, First::Arc],
    };
    [wall.edge(a), wall.end_curve(first, r), wall.edge(b)]
}

/// The corner rounded at `r`: `first` alone, then the rest at `then`, on the part moved by
/// `map`.
fn corner(
    wall: Wall,
    first: First,
    [r, then]: [f64; 2],
    map: Option<&Map>,
) -> Result<Brep, InsertError> {
    let put = |p: Point3| map.map_or(p, |m| m.point(p));
    let part = wall.part();
    let part = map.map_or_else(|| part.clone(), |m| rel::moved(&part, m).unwrap());
    let k = map.map_or(1.0, |m| m.scale);
    let one = round(&part, &[put(wall.edge(first))], k * r).unwrap();
    round(&one, &chain(wall, first, r).map(put), k * then)
}

fn mass(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `body` is the corner's one solid: ten faces (the part's six and four), one edge the ball's
/// pole, its ball about the true centre, no sampled
/// edge and the closed form's volume.
fn judge(what: &str, body: &Brep, wall: Wall, r: f64, map: Option<&Map>) {
    let k = map.map_or(1.0, |m| m.scale);
    assert_eq!(body.faces().count(), 10, "{what}");
    assert_eq!(body.vertices().count(), 13, "{what}");
    let pole = body
        .edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .count();
    assert_eq!((body.edges().count(), pole), (22, 1), "{what}");
    let c = wall.centre(r);
    let c = map.map_or(c, |m| m.point(c));
    let balls: Vec<f64> = body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Sphere(s) => {
                Some((s.frame().origin() - c).length() + (s.radius().mm() - k * r).abs())
            }
            _ => None,
        })
        .collect();
    assert!(
        matches!(balls[..], [d] if d < 1e-8 * k),
        "{what}: {balls:?}"
    );
    let sampled = body
        .edges()
        .filter(|e| {
            e.accuracy()
                .is_some_and(|a| matches!(a.basis, Basis::Sampled { .. }))
        })
        .count();
    assert_eq!(sampled, 0, "{what}");
    let (v, want) = (mass(body), wall.rounded(r) * k * k * k);
    assert!((v - want).abs() < 1e-9 * want, "{what}: {v} {want}");
}

/// Every wall with each edge first. A round along the front ends on a curved wall in a fitted
/// curve whose end tangents stand up to 7.6e-4 rad off the next edges' (row PF979): the chain
/// runs on through them by the pin's tangency tolerance, as through any joint under 10 degrees.
fn corners() -> impl Iterator<Item = (Wall, First)> {
    [
        Wall::Hollow,
        Wall::Crown,
        Wall::Slant(1.2),
        Wall::Slant(2.2),
    ]
    .into_iter()
    .flat_map(|w| [First::Front, First::Arc, First::Upright].map(|f| (w, f)))
}

/// The face of the first round, as wide as the ball of radius `r`.
fn first_round(body: &Brep, r: f64) -> FaceId {
    body.faces()
        .find(|f| match f.surface() {
            Surface::Cylinder(c) => (c.radius().mm() - r).abs() < 1e-9,
            Surface::Torus(c) => (c.minor().mm() - r).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id()
}

/// The body with its first round (of radius `r`) a NURBS surface, the middle control points
/// `lift` further from the first.
fn as_nurbs(body: &Brep, r: f64, lift: f64) -> Brep {
    let f = first_round(body, r);
    let face = body.face(f).unwrap();
    let image = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
    let net = image.points();
    let (rows, cols) = (net.rows().len(), net.rows().next().unwrap().len());
    let mut points = net.points().to_vec();
    if lift != 0.0 {
        let at = (rows / 2) * cols + cols / 2;
        let [a, b] = [points[0], points[at]].map(|p| Point3::new(p[0], p[1], p[2]));
        let moved = b + *(b - a).normalized().unwrap() * lift;
        points[at] = [moved.x, moved.y, moved.z];
    }
    let image = image
        .with_points(Net::new(rows, cols, points).unwrap())
        .unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Each edge first, at two radii.
#[test]
fn three_edges_rounded_in_any_order_are_one_solid() {
    for (wall, first) in corners() {
        for r in [1.0, 2.0] {
            let what = format!("{wall:?} {first:?} r {r}");
            match corner(wall, first, [r, r], None) {
                Ok(b) => judge(&what, &b, wall, r, None),
                Err(e) => panic!("{what}: {e:?}"),
            }
        }
    }
}

/// The same turned, mirrored and scaled.
#[test]
fn the_still_ball_moves_with_its_part() {
    for map in rel::maps() {
        for (wall, first) in [
            (Wall::Hollow, First::Arc),
            (Wall::Hollow, First::Front),
            (Wall::Crown, First::Front),
            (Wall::Slant(1.2), First::Front),
            (Wall::Slant(2.2), First::Arc),
        ] {
            let what = format!("{} {wall:?} {first:?}", map.name);
            match corner(wall, first, [2.0, 2.0], Some(&map)) {
                Ok(b) => judge(&what, &b, wall, 2.0, Some(&map)),
                Err(e) => panic!("{what}: {e:?}"),
            }
        }
    }
}

/// A ball as wide as a face (to the trace's tolerance) that the closed form does not build:
/// refused before the march as standing still (row `PF3263`), not left to a station of the
/// march that it cannot decide.
fn stands_still(what: &str, got: &Result<Brep, InsertError>) {
    assert!(
        matches!(
            got,
            Err(InsertError::Plan(PlanError::Trace {
                cause: TraceError::StandsStill { .. },
                ..
            }))
        ),
        "{what}: {got:?}"
    );
}

/// The refusal is of the march that ran before the still ball was read: a station on the end
/// curve it can't decide.
fn marched(what: &str, got: &Result<Brep, InsertError>) {
    assert!(
        matches!(
            got,
            Err(InsertError::Plan(PlanError::Trace {
                cause: TraceError::Station { .. },
                ..
            }))
        ),
        "{what}: {got:?}"
    );
}

/// The second radius at the first one's and off it: as wide as the ball to rounding or not at
/// all. Within the trace's tolerance of it (1e-10, 1e-7) the ball stands still to that
/// tolerance, and the closed form, which reads it to rounding, does not build it: refused
/// before the march (row `PF3263`). Further off the ball moves, and the march is left to it: it
/// builds the hollow wall's corner with its front rounded first, 1e-3 under.
#[test]
fn a_second_radius_off_the_first_is_no_still_ball() {
    for (wall, first) in corners().filter(|(_, f)| *f != First::Upright) {
        for d in [1e-12, -1e-12] {
            let what = format!("{wall:?} {first:?} {d:e}");
            judge(
                &what,
                &corner(wall, first, [2.0, 2.0 + d], None).unwrap(),
                wall,
                2.0,
                None,
            );
        }
        for d in [1e-10, -1e-10, 1e-7, -1e-7, 1e-3, -1e-3] {
            let what = format!("{wall:?} {first:?} {d:e}");
            let got = corner(wall, first, [2.0, 2.0 + d], None);
            // wider than the first round's tube by more than the tolerance: the ball does not
            // fit it, and the round's radius is named (the pin's
            // `ball_wider_than_a_face_along_the_edge`)
            if let Err(InsertError::Plan(PlanError::Trace {
                cause: TraceError::TooTight { offset, fits, .. },
                ..
            })) = &got
            {
                assert!(d > 1e-5, "{what}: {got:?}");
                assert_eq!((*offset, *fits), (2.0 + d, 2.0), "{what}");
                continue;
            }
            if d.abs() <= 1e-7 {
                stands_still(&what, &got);
            } else if (wall, first, d) == (Wall::Hollow, First::Front, -1e-3) {
                // the end curve's march starts where its ball is on both faces and ends where its
                // planes turn tangent to the centres' path, past its rail's exit (row PF7913):
                // the pin's removed volume, as in
                // `a_chain_just_inside_the_first_round_takes_the_seam_ball_as_its_join_when_sampled`
                let b = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                crate::sc::b3::full_clean(&b, &what);
                let one = round(&wall.part(), &[wall.edge(first)], 2.0).unwrap();
                let removed = mass(&one) - mass(&b);
                assert!(
                    (removed - 12.344_255_482).abs() < 1e-5,
                    "{what}: removed {removed}"
                );
            } else {
                marched(&what, &got);
            }
        }
    }
}

/// Row `PF5195`: the corner's front round first at 2, then its other two edges and its end
/// curve at a radius just inside it, under `Proofs::Sample` (SolidCraft's). The end curve's
/// normal plane at the top holds no ball on the front round and the wall: its run starts at
/// the seam ball where the round's rail reaches the top face (row `PF2076`, the cylinder pair
/// bounded, row `PF5143`), and the arc's round, which runs on the top face, takes that ball as
/// their one Join section (the pin's `join::rolled_sides`), running on past its edge's end to
/// it. The pin builds each (ten faces) and its removal is the check: within the resolution's
/// approximation over the ball's surface and a rib's length (as `issue_851`'s knife). Under
/// `Proofs::Prove` the end curve keeps its plane: the hollow wall's builds to the same volume, the
/// crown's march refuses (`a_second_radius_off_the_first_is_no_still_ball`, row PF5194).
#[test]
fn a_chain_just_inside_the_first_round_takes_the_seam_ball_as_its_join_when_sampled() {
    let settings = Settings::new().with_proofs(scx_num::cert::Proofs::Sample);
    // the pin's removed volume (solidcore at 0c0da31e54, `fillet` of the three picks)
    let cases = [
        (Wall::Hollow, 1.999, 12.344_255_482),
        (Wall::Hollow, 1.99, 12.240_195_288),
        (Wall::Hollow, 1.98, 12.125_034_308),
        (Wall::Crown, 1.999, 17.271_397_451),
    ];
    for (wall, r, pin) in cases {
        let what = format!("{wall:?} {r}");
        let one = round(&wall.part(), &[wall.edge(First::Front)], 2.0).unwrap();
        let ask = BlendAsk {
            edges: chain(wall, First::Front, 2.0)
                .iter()
                .map(|p| edge_at(&one, *p))
                .collect(),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let doc = Document::default();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = blend_with(&one, &[ask], &BlendOptions::default(), &mut cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let found = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
        assert!(found.is_clean(), "{what}: {found:?}");
        assert_eq!(found.class, Class::Solid, "{what}");
        assert_eq!(made.faces().count(), 10, "{what}");
        let tol = one.resolution().approx().mm() * (4.0 * PI * r * r + PI * r);
        let removed = mass(&one) - mass(&made);
        assert!(
            (removed - pin).abs() < tol,
            "{what}: removed {removed}, the pin {pin}"
        );
    }
}

/// A first round that is a NURBS surface is read as the cylinder or torus it is, while twice
/// its distance from that and the radii's difference, summed, is within a thousandth of the
/// part's approximation tolerance (`5e-9` at the default): each alone, and the two together.
#[test]
fn a_nurbs_round_is_read_to_a_share_of_the_tolerance() {
    for (wall, first) in corners().filter(|(_, f)| *f != First::Upright) {
        let one = round(&wall.part(), &[wall.edge(first)], 2.0).unwrap();
        let go = |lift: f64, d: f64| {
            round(
                &as_nurbs(&one, 2.0, lift),
                &chain(wall, first, 2.0),
                2.0 + d,
            )
        };
        let what = format!("{wall:?} {first:?}");
        for (lift, d) in [
            (0.0, 0.0),
            (0.0, 2.4e-9),
            (0.0, -2.4e-9),
            (1e-9, 0.0),
            (1e-9, 1e-9),
        ] {
            match go(lift, d) {
                Ok(b) => judge(&format!("{what} {lift:e} {d:e}"), &b, wall, 2.0, None),
                Err(e) => panic!("{what} {lift:e} {d:e}: {e:?}"),
            }
        }
        // over the share: today's path, which marches no still ball; or, where a turn's range
        // a few ulps past it is the turn (PF1062: the crown at 4e-9 and 2.4e-9), a round that
        // builds and is judged as those within it
        for (lift, d) in [(0.0, 2.6e-9), (0.0, -2.6e-9), (4e-9, 2.4e-9)] {
            let got = go(lift, d);
            if let Ok(b) = &got {
                judge(&format!("{what} {lift:e} {d:e}"), b, wall, 2.0, None);
                continue;
            }
            assert!(
                matches!(
                    got,
                    Err(InsertError::Plan(PlanError::Trace {
                        cause: TraceError::Station { .. },
                        ..
                    }))
                ),
                "{what} {lift:e} {d:e}: {got:?}"
            );
        }
    }
}

/// A chain that ends at the still ball, at one end or both, stays refused: the pin refuses
/// each of these too. Where the end the first link would join at is open, the ball's zone is
/// open there (the plane square to the edge misses the centre): refused before the march as
/// a collapsed offset, naming the first round's radius less the fit margin (row `PF952`,
/// `ball_zone_open_at_an_end`). Where just below that radius every ball on the middle edge's
/// faces still lies past an end (the crown's front corner), the size named is the one at
/// which the round first has a section between the ends, the past-an-end refusal's (#14846).
/// Either is named only where the round builds at it, Full clean, else none (row `PF3343`).
/// Joined there, and open only at the other end, whose plane holds the centre, the zone is
/// closed, the closed form (which needs both ends joined) does not build it, and it is
/// refused before the march as standing still (row `PF3263`).
#[test]
fn an_open_end_at_the_still_ball_is_refused() {
    for (wall, first) in corners().filter(|(_, f)| *f != First::Upright) {
        let one = round(&wall.part(), &[wall.edge(first)], 2.0).unwrap();
        let [a, m, b] = chain(wall, first, 2.0);
        // the past-an-end refusal's size just below the first round's radius, if any
        let past = match round(&one, &[m], 1.99) {
            Err(InsertError::Plan(PlanError::Trace {
                cause: TraceError::RollsPastEnd { fits, .. },
                ..
            })) => fits,
            _ => None,
        };
        for (n, picks) in [vec![m], vec![a, m], vec![m, b]].iter().enumerate() {
            let what = format!("{wall:?} {first:?} {n}");
            let got = round(&one, picks, 2.0);
            if n == 1 {
                stands_still(&what, &got);
                continue;
            }
            match got {
                // a size is named only where the round builds at it (row PF3343): the
                // past-an-end size, or the face's radius less the fit margin, 1.99
                Err(InsertError::Plan(PlanError::Trace {
                    cause: TraceError::OffsetCollapses { fits, .. },
                    ..
                })) if fits > 0.0 => {
                    if let Some(p) = past {
                        assert!((fits - p).abs() <= 1e-12, "{what}: {fits} against {p}");
                    }
                    let built = round(&one, picks, fits)
                        .unwrap_or_else(|e| panic!("{what}: the named {fits}: {e}"));
                    crate::sc::b3::full_clean(&built, &what);
                }
                Err(InsertError::Plan(PlanError::Trace {
                    cause: TraceError::OffsetCollapses { .. },
                    ..
                })) => {
                    let fit = past.unwrap_or(1.99);
                    assert!(round(&one, picks, fit).is_err(), "{what}: {fit} built");
                }
                got => panic!("{what}: {got:?}"),
            }
        }
    }
}

/// From the middle of its end curve on, the first round is cut by a cylinder square to the
/// wall that touches the end curve there: the chain runs on smoothly along the wall, but the
/// round ends on a curve across its axis, so the ball's circle leaves its face. Refused before
/// the march as standing still (row `PF3263`).
#[test]
fn a_still_ball_whose_circle_leaves_its_face_is_refused() {
    let (a, r) = (2.2, 2.0);
    let wall = Wall::Slant(a);
    let one = round(&wall.part(), &[wall.edge(First::Front)], r).unwrap();
    let at = |phi: f64| {
        let y = r * (1.0 - fmath::cos(phi));
        Point3::new(R + y / fmath::tan(a), y, H - r + r * fmath::sin(phi))
    };
    let v = at(FRAC_PI_4);
    let t = *Vec3::new(1.0 / fmath::tan(a), 1.0, 1.0)
        .normalized()
        .unwrap();
    let into = Vec3::new(fmath::sin(a), -fmath::cos(a), 0.0);
    // on the wall from `v`: `t` along the curve and `out` off the material
    let f = Frame::new(v, into, t).unwrap();
    let up = if f.y().z > 0.0 { 1.0 } else { -1.0 };
    let rho = 1.0;
    let p = |x: f64, out: f64| Point2::new(x, up * out);
    let sense = if up > 0.0 {
        Sense::Reversed
    } else {
        Sense::Forward
    };
    let segs = vec![
        Segment::arc(p(0.0, -rho), p(0.0, 0.0), p(rho, -rho), sense),
        Segment::line(p(rho, -rho), p(20.0, -rho)),
        Segment::line(p(20.0, -rho), p(20.0, 20.0)),
        Segment::line(p(20.0, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(-5.0), Length::from_mm(30.0));
    let tool = made::extrude(&region, &f, span, &doc).unwrap().body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cut = boolean(&one, &tool, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let h = 0.5 * FRAC_PI_4;
    let next = v + t * (rho * fmath::sin(h)) - *f.y() * (up * rho * (1.0 - fmath::cos(h)));
    let picks = [wall.edge(First::Upright), at(h), next];
    let got = round(&cut, &picks, r);
    stands_still("the cut round", &got);
}

/// The body with its first round (of radius `r`) a NURBS surface with a knot of
/// multiplicity `times` inserted across its turn at the share `at` of the face's box: the
/// same surface, its iso lines broken into two spans inside the face.
fn as_broken_nurbs(body: &Brep, r: f64, at: f64, times: usize) -> Brep {
    let f = first_round(body, r);
    let face = body.face(f).unwrap();
    let b = face.uv_box().unwrap();
    let image = face.surface().to_nurbs(&b).unwrap();
    let image = image
        .insert_knot(
            ParamAxis::U,
            b.x_min() + (b.x_max() - b.x_min()) * at,
            times,
        )
        .unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The still ball's circle on a NURBS round whose iso lines break into two spans inside the
/// face, a knot of multiplicity one or two across the turn (row `PF1021`): no one span's arc
/// carries the circle, and the run's pcurve on the round is traced from the ball's sections
/// with its gap certified. Each corner builds and is judged as on the round it is.
#[test]
fn a_still_ball_s_circle_across_a_span_break_of_a_nurbs_round_builds() {
    for (wall, first) in corners().filter(|(_, f)| *f != First::Upright) {
        let one = round(&wall.part(), &[wall.edge(first)], 2.0).unwrap();
        for times in [1, 2] {
            let what = format!("{wall:?} {first:?} {times}");
            let got = round(
                &as_broken_nurbs(&one, 2.0, 0.43, times),
                &chain(wall, first, 2.0),
                2.0,
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            judge(&what, &got, wall, 2.0, None);
        }
    }
}

/// A round across the top of a rounded upright, as wide as the upright.
/// Rounding the bottom first puts a procedural face across its far edge.
/// The top still takes the same sphere while the two rails are apart.
#[test]
fn the_still_ball_clears_a_smaller_round_at_the_other_end() {
    let doc = Document::default();
    let (a, r, s) = (20., 4.7, 2.5);
    let p = Point3::new;
    let rim = |z| {
        let k = r * (1. - FRAC_1_SQRT_2);
        [
            p(10., 0., z),
            p(20., 10., z),
            p(10., 20., z),
            p(0., 10., z),
            p(k, k, z),
            p(a - k, a - k, z),
        ]
    };
    let block = made::block(&Frame::WORLD, [Length::from_mm(a); 3], &doc)
        .unwrap()
        .body;
    let walls = round(&block, &[p(0., 0., 10.), p(a, a, 10.)], r).unwrap();
    let bottom = round(&walls, &rim(0.), s).unwrap();
    let both = round(&bottom, &rim(a), r).unwrap();
    let top = round(&walls, &rim(a), r).unwrap();
    let other = round(&top, &rim(0.), s).unwrap();
    // At inset d the section is a square of side a - 2d with two
    // corners of radius r - d. Along a round of radius b, the integrals
    // of d and d^2 are b^2 (1 - pi/4) and b^3 (5/3 - pi/2).
    let k = 1. - FRAC_PI_4;
    let change =
        |b: f64| 4. * (k * r - a) * k * b * b + (4. - 2. * k) * (5. / 3. - FRAC_PI_2) * b * b * b;
    let want = (a * a - 2. * k * r * r) * a + change(s) + change(r);
    for b in [&both, &other] {
        let v = mass(b);
        assert!((v - want).abs() < 1e-9 * want, "{v} {want}");
        for c in [p(r, r, a - r), p(a - r, a - r, a - r)] {
            assert!(b.faces().any(|f| {
                matches!(f.surface(), Surface::Sphere(ball)
                    if (ball.radius().mm() - r).abs() < 1e-8
                    && ball.frame().origin().distance(c) < 1e-8)
            }));
        }
        let report =
            scx_check::check(b, &mut scx_brep::op::PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(report.is_clean(), "{report:?}");
    }
}

/// Row `PF8010`: the hollow wall's corner with its front edge rounded 2 first, then the end curve
/// and the upright at a size just under it, the arc left sharp. The ball turns on 2 less its
/// radius about the first round's axis: the band's net is proved, so the solid's volume has a
/// sign, and it is the corner's. The volumes are a column integral made with no kernel: the part
/// less what the ball leaves outside it, run on along the arc to the end curve's end, good to 1e-3.
#[test]
fn a_ball_just_under_the_first_round_leaves_a_proved_solid() {
    leaves_a_proved_solid(&[(1.85, 1592.4975), (1.9, 1592.1976), (1.95, 1591.8930)]);
}

/// Row `PF8113`: the same with 3 to 1 hundredths left between the radii. The integral is on 640 by
/// 640 columns, within 7e-4 of its value on 400 by 400.
#[test]
fn a_ball_a_hundredth_under_the_first_round_leaves_a_proved_solid() {
    leaves_a_proved_solid(&[(1.97, 1591.7699), (1.98, 1591.7077), (1.99, 1591.6454)]);
}

/// Rounds the end curve and the upright of the hollow wall whose front edge is rounded 2 at each
/// radius of `sizes`, and holds the solid to the volume beside it, to 2e-3.
fn leaves_a_proved_solid(sizes: &[(f64, f64)]) {
    let (wall, first) = (Wall::Hollow, First::Front);
    let one = round(&wall.part(), &[wall.edge(first)], 2.0).unwrap();
    let [_, m, b] = chain(wall, first, 2.0);
    for &(r, want) in sizes {
        let got = round(&one, &[m, b], r).unwrap_or_else(|e| panic!("{r}: {e}"));
        crate::sc::b3::full_clean(&got, &format!("{r}"));
        assert_eq!(got.faces().count(), 11, "{r}");
        for shell in got.shells() {
            volume_sign(
                &got,
                shell.id(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{r}: {e:?}"));
        }
        let v = mass(&got);
        assert!((v - want).abs() < 2e-3, "{r}: {v} against {want}");
    }
}
