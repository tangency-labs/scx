// Written for solidcorex. Apache-2.0.
//! A round that closes to a point at a vertex on a pipe's seam (row `PF920`): the closing
//! piece runs to the vertex's foot on the turn its last station is on, so the round does not
//! depend on where the pipes' seams are.
//!
//! The tee: a pipe of radius `R = 8` along `z`, 40 long, and one of the same radius from its
//! middle 20 along `x`. They meet along two half ellipses in the planes `z = ±x`, which run
//! tangent into each other at `(0, ±8, 0)`: a round of one of them closes there at both ends.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Chain, Size, blend, trace};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const R: f64 = 8.0;

/// The middle of the asked edge, in the plane `z = x`.
const MIDDLE: Point3 = Point3::new(R, 0.0, R);

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// Where the pipe along `z` and the one along `x` have their seams. The last five have one
/// through a vertex the round closes at.
fn placements() -> [(&'static str, Vec3, Vec3); 6] {
    [
        ("neither at a vertex", -X, -Z),
        ("main at +y", Y, -Z),
        ("main at -y", -Y, -Z),
        ("branch at +y", -X, Y),
        ("branch at -y", -X, -Y),
        ("both at +y", Y, Y),
    ]
}

/// The tee with a ball of radius `r` rolled along one edge, to 1e-8: the pipes' own
/// `pi R² (40 + 20) - 8 R³ / 3` and what the ball leaves uncovered. That is the divergence
/// theorem over the ball's contact arcs about the centres `((R+r) cos t, (R+r) sin t,
/// (R+r) cos t)` and the two pipes between them and the edge, by Gauss' rule of 30 and of 50
/// points a side, which agree. At r 0.25 (the pin's `rounds_the_half_ellipse_r_quarter`,
/// #2952) a rail meets its face's boundary within the tolerance of the vertex it closes at
/// (1.4e-6 off it): the fill over the normal planes of the centres' path, `|c'| - w . c'' /
/// |c'|` over the section between the ball and the pipes, by Gauss' rule of 30 and of 50
/// points on pieces graded toward the ends, which agree to 1e-15 (and give r 1 and 2 to 1e-8).
const TRUTHS: [(f64, f64); 3] = [
    (1.0, 10_700.529_988_909),
    (2.0, 10_706.909_673_490),
    (0.25, 10_698.517_414_490),
];

/// `f` in a context of its own.
fn within<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn tee(main: Vec3, branch: Vec3) -> Brep {
    let pipe = |from: Point3, axis: Vec3, seam: Vec3, h: f64| {
        let f = Frame::new(from, axis, seam).unwrap();
        made::cylinder(
            &f,
            Length::from_mm(R),
            Length::from_mm(h),
            &Document::default(),
        )
        .unwrap()
        .body
    };
    let main = pipe(Point3::new(0.0, 0.0, -20.0), Z, main, 40.0);
    let branch = pipe(Point3::ORIGIN, X, branch, 20.0);
    within(|cx| boolean(&main, &branch, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The edge through [`MIDDLE`], which no seam here cuts.
fn asked(body: &Brep) -> EdgeId {
    let through = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            (curve.point(interval.mid()) - MIDDLE).length() < 1e-6
        }
        EdgeShape::Collapsed => false,
    };
    body.edges().find(through).unwrap().id()
}

fn mass(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Every placement builds the one round: a solid under the full contract, of the volume
/// integrated on its own. At every placement and radius its net has spans that stopped at the
/// bisection floor: its two rails say so (row `PF8087`), and nothing else is sampled.
#[test]
fn a_round_closing_on_a_pipes_seam_is_the_round_off_it() {
    for (name, main, branch) in placements() {
        let body = tee(main, branch);
        for (r, v) in TRUTHS {
            let ask = BlendAsk {
                edges: vec![asked(&body)],
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            };
            let out = within(|cx| blend(&body, &[ask], cx))
                .unwrap_or_else(|e| panic!("{name}, r {r}: {e:?}"));
            let out = &out.done.body;
            within(|cx| {
                let report = scx_check::check(out, cx, Scope::Import).unwrap();
                assert_eq!(report.class, Class::Solid, "{name}, r {r}: {report:?}");
                scx_check::contract(out, cx, Contacts::Refused).unwrap();
            });
            let owed: Vec<_> = sampled_warnings(out).iter().map(|w| w.kind).collect();
            let floor = WarningKind::Sampled {
                owed: Owed::NetSpanFloor,
            };
            assert_eq!(owed, [floor; 2], "{name}, r {r}");
            let got = mass(out);
            assert!((got - v).abs() < 1e-7, "{name}, r {r}: {got}, {v}");
        }
    }
}

/// The closing pieces start at the last station's feet and go on from there: no piece, nor
/// step of a rail, is anywhere near a turn long, and each ends at the vertex.
#[test]
fn a_closing_piece_runs_on_from_the_last_station() {
    for (name, main, branch) in placements() {
        let body = tee(main, branch);
        for (r, _) in TRUTHS {
            let chain = Chain::new(&body, &[asked(&body)]).unwrap();
            let t = trace(
                &body,
                &chain,
                &Size::Radius(Length::from_mm(r)),
                Section::Circle,
                Length::from_mm(1e-4),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{name}, r {r}: {e:?}"));
            let run = &t.runs()[0];
            let faces: [FaceId; 2] = run.faces();
            for (k, close) in run.closes().iter().enumerate() {
                let close = close.unwrap_or_else(|| panic!("{name}, r {r}: end {k} open"));
                for (j, s) in run.blend().supports().iter().enumerate() {
                    let at = format!("{name}, r {r}, end {k}, on {:?}", faces[j]);
                    let (from, to) = (close.from()[j], close.to()[j]);
                    let on = s.rail().point(close.t()[0]);
                    assert!((on - from).length() < 1e-9, "{at}: {on:?}, {from:?}");
                    assert!((to - from).length() < 1.0, "{at}: {from:?} to {to:?}");
                    let end = s.surface().point(to);
                    let y = if end.y > 0.0 { R } else { -R };
                    let off = (end - Point3::new(0.0, y, 0.0)).length();
                    assert!(off < 1e-9, "{at}: {end:?}");
                }
            }
            for (s, [lo, hi]) in run.blend().supports().iter().zip(run.rails()) {
                let p = |i: i32| s.rail().point(lo + (hi - lo) * f64::from(i) / 512.0);
                for i in 0..512 {
                    let step = (p(i + 1) - p(i)).length();
                    assert!(step < 0.5, "{name}, r {r}: a step of {step} at {i}");
                }
            }
        }
    }
}
