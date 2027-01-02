// Written for solidcorex. Apache-2.0.
//! Rows PF12210 and PF12145: one plane of a slanting roof with a valley in it, moved in.
//!
//! The column |x|, |y| <= 10 stands on z = -40 and ends under four planes z = p x + q y + r: under the third
//! and the fourth, and under the higher one of the first two, so those two meet in a valley. As a plane goes in,
//! edges close on the way and others come in their place.
//!
//! Right is the integral of that height with the plane where it went to, worked out here without the kernel.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, PastEnd, direct, offset_faces_with};

/// The plane z = p x + q y + r.
type Plane = [f64; 3];
type Roof = [Plane; 4];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The roof with its plane `which` in by `d`, square to it.
fn moved(mut roof: Roof, which: usize, d: f64) -> Roof {
    let [p, q, _] = roof[which];
    roof[which][2] -= d * hypot(hypot(p, q), 1.0);
    roof
}

/// The integral over the square of the least of `planes`: each one over the part where it is the least.
fn least(planes: &[Plane]) -> f64 {
    let parts = planes.iter().enumerate().map(|(i, &a)| {
        let mut part = vec![[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]];
        for (_, &b) in planes.iter().enumerate().filter(|&(j, _)| j != i) {
            let over = |[x, y]: [f64; 2]| (b[0] - a[0]) * x + (b[1] - a[1]) * y + b[2] - a[2];
            let round = part.iter().zip(part.iter().cycle().skip(1));
            let cut = round.flat_map(|(&s, &e)| {
                let (h, k) = (over(s), over(e));
                let t = h / (h - k);
                let at = [s[0] + t * (e[0] - s[0]), s[1] + t * (e[1] - s[1])];
                let kept = (h >= 0.0).then_some(s);
                kept.into_iter()
                    .chain(((h > 0.0) != (k > 0.0)).then_some(at))
            });
            part = cut.collect();
        }
        let fan = part.windows(2).skip(1).map(|w| {
            let [o, s, e] = [part[0], w[0], w[1]];
            let area = (s[0] - o[0]) * (e[1] - o[1]) - (s[1] - o[1]) * (e[0] - o[0]);
            let mid = |k: usize| (o[k] + s[k] + e[k]) / 3.0;
            0.5 * area * (a[0] * mid(0) + a[1] * mid(1) + a[2])
        });
        fan.sum::<f64>()
    });
    parts.sum()
}

/// The volume under `roof`: what is under the higher of two is under either, less what is under both.
fn under([a, b, c, d]: Roof) -> f64 {
    40.0 * 400.0 + least(&[a, c, d]) + least(&[b, c, d]) - least(&[a, b, c, d])
}

/// What stays past the valley where the moved plane `to` stops at the end of `beside`: the stock over both of them and
/// under the `others`, of which one rises past the valley. Over the greater of two and under the least of the rest is
/// each once, less both.
pub(crate) fn stays(beside: Plane, to: Plane, others: &[Plane]) -> f64 {
    let with = |more: &[Plane]| least(&[others, more].concat());
    with(&[]) - with(&[beside]) - with(&[to]) + with(&[beside, to])
}

/// All that is under `plane`, far enough out.
fn below([p, q, r]: Plane, cx: &mut Cx<'_>) -> Brep {
    let down = Vec3::new(p, q, -1.0);
    let flat = Frame::new(Point3::new(0.0, 0.0, r), down, Vec3::X).unwrap();
    let corner = flat.origin() - (flat.x().as_vec() + flat.y().as_vec()) * 150.0;
    let frame = Frame::new(corner, down, Vec3::X).unwrap();
    let size = [300.0, 300.0, 150.0].map(mm);
    scx_make::block(&frame, size, cx).unwrap().body
}

fn column([a, b, c, d]: Roof) -> Brep {
    run(Proofs::Prove, |cx| {
        let at = Frame::new(Point3::new(-10.0, -10.0, -40.0), Vec3::Z, Vec3::X).unwrap();
        let size = [20.0, 20.0, 90.0].map(mm);
        let mut body = scx_make::block(&at, size, cx).unwrap().body;
        let [a, b, c, d] = [a, b, c, d].map(|p| below(p, cx));
        let two = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
        for tool in [two, c, d] {
            body = boolean(&body, &tool, BooleanOp::Intersect, cx)
                .unwrap()
                .body;
        }
        body
    })
}

/// The faces on the roof's plane `which`.
fn faces_on(body: &Brep, [p, q, _]: Plane) -> Vec<FaceId> {
    let n = Vec3::new(-p, -q, 1.0);
    let n = n / n.length();
    let is = |f: &scx_brep::Face<'_>| f.outward_flat().is_some_and(|o| (o.1 - n).length() < 1e-9);
    body.faces().filter(is).map(scx_brep::Face::id).collect()
}

/// The entry points that move a plane.
#[derive(Clone, Copy, Debug)]
enum By {
    Offset,
    Direct,
    Plain,
}
const ALL: [By; 3] = [By::Offset, By::Direct, By::Plain];

fn go(
    body: &Brep,
    faces: &[FaceId],
    d: f64,
    (by, past): (By, PastEnd),
    proofs: Proofs,
) -> Result<Brep, OffsetError> {
    let motion = Motion::Offset(mm(-d));
    run(proofs, |cx| match by {
        By::Offset => {
            let asks: Vec<_> = faces.iter().map(|&f| (f, mm(-d))).collect();
            offset_faces_with(body, &asks, Join::Extend, past, cx).map(|x| x.body)
        }
        By::Direct => direct::move_faces_with(body, faces, motion, past, cx).map(|x| x.body),
        By::Plain => scx_local::move_faces_with(body, faces, motion, past, cx)
            .map(|x| x.body)
            .map_err(OffsetError::Local),
    })
}

fn size(body: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-11).unwrap();
    volume(body, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The plane `which` of `roof` in by `d`: a clean body of the volume `want`ed, in both proof modes.
fn goes(roof: Roof, which: usize, d: f64, want: f64, bys: &[By]) {
    goes_past(roof, (which, d, PastEnd::Stop), want, bys);
}

/// [`goes`], with the choice past an end.
fn goes_past(roof: Roof, (which, d, past): (usize, f64, PastEnd), want: f64, bys: &[By]) {
    let body = column(roof);
    let was = size(&body) - under(roof);
    assert!(was.abs() < 1e-7, "{roof:?} as given: off by {was:e}");
    let faces = faces_on(&body, roof[which]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for &by in bys {
            let name = format!("{roof:?}, plane {which} in by {d}, {past:?}, {by:?}, {proofs:?}");
            let made =
                go(&body, &faces, d, (by, past), proofs).unwrap_or_else(|e| panic!("{name}: {e}"));
            let checked = run(proofs, |cx| {
                scx_check::check(&made, cx, scx_check::Scope::Full)
            });
            assert!(checked.unwrap().is_clean(), "{name}");
            let off = size(&made) - want;
            assert!(off.abs() < 1e-7, "{name}: off by {off:e}");
        }
    }
}

const VALLEY: Roof = [
    [0.0, 1.0, -3.0],
    [-0.1, 0.3, 0.4],
    [-0.3, 1.1, -0.9],
    [-0.9, 1.1, 2.3],
];

/// Edges close on the way and a piece counted wrong shows in the body, so these were refused.
///
/// The face touches the first plane alone of the two that meet in the valley, and goes past that one's end there. It stops on
/// its plane, and the stock under the second one stays; saved features keep the cut to the second.
#[test]
fn a_plane_goes_in_past_the_edges_that_close() {
    let roof = [
        [-0.4, -0.6, 0.7],
        [-0.9, -0.2, -0.2],
        [0.5, 0.8, 2.0],
        [0.9, 1.0, 2.4],
    ];
    for d in [0.7, 1.5, 2.5] {
        let through = under(moved(roof, 2, d));
        goes_past(roof, (2, d, PastEnd::AsBefore), through, &[By::Offset]);
        let left = stays(roof[0], moved(roof, 2, d)[2], &[roof[1], roof[2], roof[3]]);
        goes(roof, 2, d, through + left, &[By::Offset]);
    }
    let roof = [
        [-0.5, 0.7, 1.3],
        [-0.1, 0.1, -0.6],
        [0.8, 0.6, 0.5],
        [0.6, -0.9, -2.5],
    ];
    for d in [1.1, 2.0] {
        let through = under(moved(roof, 3, d));
        goes_past(roof, (3, d, PastEnd::AsBefore), through, &[By::Offset]);
        let left = stays(roof[0], moved(roof, 3, d)[3], &[roof[1], roof[2], roof[3]]);
        goes(roof, 3, d, through + left, &[By::Offset]);
    }
}

/// Before the first edge closes.
#[test]
fn a_plane_goes_in_short_of_the_valley() {
    goes(VALLEY, 2, 0.3, under(moved(VALLEY, 2, 0.3)), &ALL);
}

/// A plane that lies under the others all over is no face of the body, and none comes of it.
#[test]
fn a_valley_plane_that_is_buried_does_not_come_up() {
    let roof = [
        [-0.2, -0.1, 1.5],
        [0.3, 0.9, -1.3],
        [-0.7, -0.9, -0.1],
        [-0.5, 1.0, 0.0],
    ];
    let [a, _, c, d] = moved(roof, 0, 2.5);
    let want = 40.0 * 400.0 + least(&[a, c, d]);
    goes(roof, 0, 2.5, want, &[By::Offset]);
}

/// The moved plane is under the roof in a corner across the valley too, where its face does not come.
#[test]
fn a_plane_cuts_only_where_its_face_comes() {
    goes(PARTED, 2, 1.0, 15_433.694_078_7, &[By::Offset]);
}

const PARTED: Roof = [
    [-0.4, -0.2, 1.1],
    [1.0, 0.5, 0.0],
    [0.2, 0.5, 2.8],
    [-0.6, 0.8, 0.5],
];
