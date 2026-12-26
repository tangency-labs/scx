// Written for solidcorex. Apache-2.0.
//! Where a blend round the foot of a post ends, at the two ends of the post's round front (rows
//! `PF8740`, `PF8781`).
//!
//! A side less than the fillet tangency off the front's tangent, 10 degrees, continues the edge, and
//! the blend ends square where the picked edge does. Past it the vertex is a corner, and the blend
//! is cut by the side's plane, carried out. That plane meets the blend's outer foot circle twice,
//! and the end is at the crossing the vertex moves to as the blend grows from nothing: run on to
//! the other, the blend goes round the post's next corner. Which one was taken hung on the size.
//!
//! The post stands square on its plate, so the fill is a ring sector at every distance `q` from the
//! post's axis, `q` in `[r, r + d]`, and only how far it turns past the front's ends differs.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::float_cmp
)]

use scx_blend::{BlendAsk, Chamfer, GeomError, InsertError, Size, blend};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vol(b: &Brep) -> f64 {
    let mut scratch = scx_brep::op::Scratch::new();
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scratch,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The post's front has radius `r` over `arc` degrees about +x; its sides leave the front's ends
/// `sides` degrees inside the tangents and meet behind, or end 4 (r + d) out, one that turns back
/// under the front after `r`, with a flat back between. It stands on a plate turned 40 degrees
/// about the post's axis, so that no direction is an axis of the world.
fn post(arc: f64, r: f64, d: f64, sides: [f64; 2]) -> (Brep, EdgeId) {
    let doc = Document::default();
    let half = (0.5 * arc).to_radians();
    let at = |a: f64| Point2::new(r * fmath::cos(a), r * fmath::sin(a));
    let (low, high) = (at(-half), at(half));
    let quarter = core::f64::consts::FRAC_PI_2;
    let (a0, a1) = (
        -half - quarter - sides[0].to_radians(),
        half + quarter + sides[1].to_radians(),
    );
    let (d0, d1) = (
        [fmath::cos(a0), fmath::sin(a0)],
        [fmath::cos(a1), fmath::sin(a1)],
    );
    // where the two sides' lines meet
    let w = [high.x - low.x, high.y - low.y];
    let det = d1[0] * d0[1] - d0[0] * d1[1];
    let s0 = (d1[0] * w[1] - d1[1] * w[0]) / det;
    let s1 = (d0[0] * w[1] - d0[1] * w[0]) / det;
    let long = 4.0 * (r + d);
    let along = |p: Point2, d: [f64; 2], s: f64| Point2::new(p.x + d[0] * s, p.y + d[1] * s);
    let back = if (0.0..long).contains(&s0) && (0.0..long).contains(&s1) {
        vec![along(low, d0, s0)]
    } else {
        let len = |side: f64| if side > 180.0 - 0.5 * arc { r } else { long };
        vec![
            along(high, d1, len(sides[1])),
            along(low, d0, len(sides[0])),
        ]
    };
    let mut outline = vec![Segment::arc(
        Point2::new(0.0, 0.0),
        low,
        high,
        Sense::Forward,
    )];
    let corners: Vec<Point2> = [high].into_iter().chain(back).chain([low]).collect();
    outline.extend(corners.windows(2).map(|w| Segment::line(w[0], w[1])));
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let size = 12.0 * (r + d);
    let post = made::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(-0.5 * size), mm(0.5 * size)),
        &doc,
    )
    .unwrap()
    .body;
    let turn = 40.0_f64.to_radians();
    let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let corner = Point3::new(0.0, 0.0, 0.0) + (z + x + z.cross(x)) * (-2.0 * size);
    let plate = made::block(
        &Frame::new(corner, z, x).unwrap(),
        [4.0 * size, 4.0 * size, 2.0 * size].map(mm),
        &doc,
    )
    .unwrap()
    .body;
    let mut plain = scx_brep::op::PlainCx::new();
    let body = scx_boolean::boolean(
        &post,
        &plate,
        scx_boolean::BooleanOp::Union,
        &mut plain.cx(&doc),
    )
    .unwrap()
    .body;
    let foot = body
        .edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (curve.point(interval.mid()) - Point3::new(r, 0.0, 0.0)).length() < 1e-6 * r
        })
        .unwrap()
        .id();
    (body, foot)
}

/// A chamfer of `d`, or a round.
#[derive(Clone, Copy)]
enum Kind {
    Chamfer,
    Round,
}

/// A foot's blend: the front's sweep, its radius, the blend's size and the two sides' angles.
#[derive(Clone, Copy, Debug)]
struct Foot(f64, f64, f64, [f64; 2]);

/// The volume a blend on the foot of [`post`] adds, or why it is refused.
fn added(kind: Kind, Foot(arc, r, d, sides): Foot) -> Result<f64, InsertError> {
    let (before, foot) = post(arc, r, d, sides);
    let doc = Document::default();
    let mut plain = scx_brep::op::PlainCx::new();
    let mut cx = plain.cx(&doc);
    let (size, section) = match kind {
        Kind::Chamfer => (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
        Kind::Round => (Size::Radius(mm(d)), Section::Circle),
    };
    let ask = BlendAsk {
        edges: vec![foot],
        size,
        section,
    };
    let after = blend(&before, &[ask], &mut cx)?.done.body;
    let report = scx_check::check(&after, &mut cx, Scope::Full).unwrap();
    assert!(
        report.is_clean(),
        "arc {arc} r {r} d {d} sides {sides:?}: {report:?}"
    );
    Ok(vol(&after) - vol(&before))
}

/// The fill: over the front's sweep, less at each end `x` degrees off its tangent what the side's
/// plane, carried out, takes. That plane is at `r cos x` from the axis, so at distance `q` it stands
/// `acos(r cos x / q) - x` inside the front's end. A side within 10 degrees is a square end,
/// and one along the tangent is a wall the blend runs on to, `acos(r / q)` past the end.
fn fill(kind: Kind, Foot(arc, r, d, sides): Foot) -> f64 {
    let n = 20_000;
    (0..n)
        .map(|i| {
            // `q = r + d u^2` takes the root out of the integrand at `q = r`
            let u = (f64::from(i) + 0.5) / f64::from(n);
            let out = d * u * u;
            let q = r + out;
            let height = match kind {
                Kind::Chamfer => d - out,
                Kind::Round => d - (d * d - (d - out) * (d - out)).sqrt(),
            };
            let lost: f64 = sides
                .iter()
                .map(|&x| {
                    let turn = fmath::acos(r * fmath::cos(x.to_radians()) / q);
                    if x > 10.0 {
                        turn - x.to_radians()
                    } else if x == 0.0 {
                        -turn
                    } else {
                        0.0
                    }
                })
                .sum();
            height * q * (arc.to_radians() - lost).max(0.0) * 2.0 * d * u
        })
        .sum::<f64>()
        / f64::from(n)
}

/// The body's net follows the cone to the accuracy it records, of some 1e-5 of these volumes; the
/// ends differ by more than a tenth of them.
fn is_the_fill(kind: Kind, foot: Foot) {
    let (got, truth) = (added(kind, foot).unwrap(), fill(kind, foot));
    assert!(
        (got - truth).abs() < 1e-3 * truth,
        "{foot:?}: {got}, not {truth}"
    );
}

#[test]
fn a_side_at_ten_degrees_ends_the_chamfer_square_at_every_size() {
    for d in [2.0, 8.0] {
        for side in [9.9, 10.0] {
            for r in [0.05, 0.15, 0.5, 1.5, 5.0] {
                is_the_fill(Kind::Chamfer, Foot(120.0, r, d * r, [side, 60.0]));
            }
        }
    }
}

#[test]
fn a_side_past_ten_degrees_cuts_the_chamfer_by_its_plane() {
    for side in [10.000_001, 10.1, 12.0] {
        for r in [0.05, 0.5, 5.0] {
            is_the_fill(Kind::Chamfer, Foot(120.0, r, 8.0 * r, [side, 60.0]));
        }
    }
}

/// Row `PF8781`: the same post with a growing chamfer. The small one ended at the side's plane, and
/// from about 0.7 of the front's radius on it ran round both corners.
#[test]
fn a_foot_s_blend_ends_at_its_own_corner_at_every_size() {
    for d in [0.3, 0.6, 1.2, 3.0] {
        for kind in [Kind::Chamfer, Kind::Round] {
            is_the_fill(kind, Foot(120.0, 1.5, d, [30.0, 30.0]));
        }
    }
}

/// Row `PF8781`: a side square to the front's end or turned back under it, beside a shallow one that
/// the chamfer ran past.
#[test]
fn a_side_square_to_the_front_or_turned_back_ends_the_chamfer_too() {
    is_the_fill(Kind::Chamfer, Foot(90.0, 0.05, 0.1, [12.0, 90.0]));
    for side in [12.0, 30.0] {
        is_the_fill(Kind::Chamfer, Foot(90.0, 1.5, 3.0, [side, 130.0]));
    }
}

/// A square end's plane holds the front's axis and meets the foot circle again half a turn on.
/// Where the front's sweep and the other side add up to that half turn, the trace of the other end
/// may stop just there, and is no end of this one. The trace ran on by three times the size's angle,
/// so it was at a third of the side's angle that the blend was refused and just beside it built; the
/// trace that ends at its own turn (row `PF8781`) would stop there at every larger size.
#[test]
fn a_square_end_is_not_taken_half_a_turn_round() {
    let r = 1.5;
    for (arc, side) in [(90.0, 90.0), (120.0, 60.0_f64)] {
        let third = r * side.to_radians() / 3.0;
        for d in [0.99 * third, third, 1.01 * third, r, 2.0 * r] {
            for kind in [Kind::Chamfer, Kind::Round] {
                is_the_fill(kind, Foot(arc, r, d, [8.0, side]));
            }
        }
    }
}

/// A side square to the front runs at its axis. The plate's face under the blend was read as going
/// on round to that side's far crossing, half a turn on, by the last bits of the radius: the far
/// parts of the outline then stood in the blend's way. The other side runs on from the front.
#[test]
fn a_side_square_to_the_front_leaves_the_plate_free_round_it() {
    for (arc, r, d) in [
        (200.0, 0.5, 0.1),
        (182.0, 0.15, 0.1),
        (182.0, 0.5, 0.4),
        (182.0, 0.5, 1.0),
    ] {
        is_the_fill(Kind::Chamfer, Foot(arc, r, d, [0.0, 90.0]));
    }
}

/// Row `PF8781`: a side along the tangent is a wall the blend runs on to. Its far end, where the
/// other side's line meets it, stands `r / cos 60` from the axis here, and a rail farther out misses
/// the wall. Such a blend was ended on the wall's plane carried back into the front. Solidcore names
/// the same largest size.
#[test]
fn a_blend_runs_on_to_a_wall_as_far_as_the_wall_goes() {
    let r = 1.5;
    for kind in [Kind::Chamfer, Kind::Round] {
        is_the_fill(kind, Foot(120.0, r, 0.99 * r, [0.0, 90.0]));
        for d in [1.01 * r, 2.0 * r, 4.0 * r] {
            let got = added(kind, Foot(120.0, r, d, [0.0, 90.0]));
            let Err(InsertError::Geom {
                cause: GeomError::PastSideEdge { fits, .. },
                ..
            }) = got
            else {
                panic!("{d}: {got:?}")
            };
            assert!(fits <= r && fits > 0.99 * r, "{d}: {fits}, not {r}");
        }
    }
}

/// Row `PF8781`: on a short front the two cuts meet outside it, the lines of the sides or, at a
/// square end, the plane through the front's axis. Just inside that the chamfer is built. Just
/// outside nothing is left of it at its foot, and it is refused, not run round the corners, with a
/// size that is built.
#[test]
fn a_blend_reaches_as_far_as_where_its_two_cuts_meet() {
    // where the two lines meet, from the axis: with `x` and `y` the angles inside the tangents,
    // `r cos x / cos g` for the angle `g` at which both stand there
    let r = 1.5;
    let cos = |degrees: f64| fmath::cos(degrees.to_radians());
    for (sides, meet) in [
        ([30.0, 30.0], r * cos(30.0) / cos(40.0)),
        ([8.0, 30.0], r * cos(30.0) / cos(50.0)),
    ] {
        let reach = meet - r;
        for kind in [Kind::Chamfer, Kind::Round] {
            is_the_fill(kind, Foot(20.0, r, 0.999 * reach, sides));
            for past in [1.001, 4.0] {
                let got = added(kind, Foot(20.0, r, past * reach, sides));
                let Err(InsertError::Geom {
                    cause: GeomError::EndsCross { left, fits, .. },
                    ..
                }) = got
                else {
                    panic!("{sides:?} {past}: {got:?}")
                };
                assert!(left < 0.0, "{sides:?} {past}: {left}");
                assert!(
                    fits < reach && fits > 0.999 * reach,
                    "{sides:?} {past}: {fits}, not {reach}"
                );
                is_the_fill(kind, Foot(20.0, r, fits, sides));
            }
        }
    }
}
