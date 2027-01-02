// Written for solidcorex. Apache-2.0.
//! Round parts whose axes nearly agree: a rod through a ring, a ball in a bore, a plug in its seat, a ring on a
//! cone. A whole circle or ruling of points is almost as near as the nearest, so cells part only once they are
//! smaller than the gap asked for: a rod leaned by 1e-9 ran out of memory after 170 s. `contact/wall.rs` bounds the
//! two whole faces at once. Each bracket is judged by the closed form, in both orders, turned and moved, within a
//! work limit that the cells alone pass many times over.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{Interiors, contact};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{hypot, sin_cos};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Aim;
use scx_testkit::bodies::made::{Hole, cone, countersink, cylinder, plate, sphere, torus};

/// The work a search may take here.
const WORK: u64 = 5_000;

const LEANS: [f64; 8] = [0.0, 1e-12, 1e-10, 1e-9, 1e-8, 1e-6, 1e-4, 1e-2];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The world frame and a turned and moved one.
fn places() -> [Frame; 2] {
    let (z, x) = (Vec3::new(1.0, 2.0, 3.0), Vec3::new(3.0, 0.0, -1.0));
    [
        Frame::WORLD,
        Frame::new(Point3::new(-40.0, 25.0, 8.0), z, x).unwrap(),
    ]
}

/// The frame at `o` of `at`, its z leaned by `lean` about x.
fn leaned(at: &Frame, o: [f64; 3], lean: f64) -> Frame {
    let (s, c) = sin_cos(lean);
    let [x, y, z] = [at.x(), at.y(), at.z()].map(UnitVec3::as_vec);
    Frame::new(
        at.origin() + x * o[0] + y * o[1] + z * o[2],
        z * c - y * s,
        x,
    )
    .unwrap()
}

/// `b` in a plane that stands askew to every axis here: a mirrored face keeps its frame, and its heights run the
/// other way.
fn mirrored(b: &Brep) -> Brep {
    let (at, n) = (Point3::new(3.0, -2.0, 1.0), Vec3::new(1.0, 1.0, 2.0));
    let doc = Document::default();
    let mut draft = b.clone().edit();
    draft
        .transform(&Affine::reflection(at, n).unwrap(), &doc)
        .unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The gap of `a` and `b` is `want`, to 1e-9, in both orders and mirrored, and neither is inside the other.
fn apart(a: &Brep, b: &Brep, want: f64, what: &str) {
    let (ma, mb) = (mirrored(a), mirrored(b));
    for (a, b) in [(a, b), (b, a), (&ma, &mb)] {
        let mut budget = Budget::new(WORK);
        let c = contact(a, b, Aim::Width(1e-9), &mut budget, &Stop::new())
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        let g = c.closest.gap;
        assert!(
            g.lower() <= want + 1e-12 && want - 1e-12 <= g.upper() && g.width() <= 1e-9,
            "{what}: {g:?} for {want}"
        );
        assert_eq!(c.interiors, Interiors::Disjoint, "{what}");
    }
}

/// The least distance of a point of the circle of radius 10 about z from the line through `(off, 0, 0)` leaned by
/// `lean` about x: its square is `100 - 20 off cos u + off^2 - (10 sin u sin lean)^2`, least where
/// `cos u = off / (10 sin^2 lean)`, held to 1.
fn from_ring(lean: f64, off: f64) -> f64 {
    let (s, _) = sin_cos(lean);
    let c = (off / (10.0 * s * s)).min(1.0);
    let c = if c.is_nan() { 1.0 } else { c };
    let sin2 = 1.0 - c * c;
    (100.0 - 20.0 * off * c + off * off - 100.0 * sin2 * s * s).sqrt()
}

#[test]
fn a_rod_through_a_ring_closes_however_little_it_leans() {
    for at in places() {
        let ring = torus(&at, mm(10.0), mm(2.0), &Document::default())
            .unwrap()
            .body;
        for lean in LEANS {
            for off in [0.0, 1e-6, 0.5] {
                let (s, c) = sin_cos(lean);
                let foot = leaned(&at, [off, 20.0 * s, -20.0 * c], lean);
                let rod = cylinder(&foot, mm(5.0), mm(40.0), &Document::default())
                    .unwrap()
                    .body;
                let want = from_ring(lean, off) - 7.0;
                apart(&ring, &rod, want, &format!("lean {lean}, off {off}"));
            }
        }
    }
}

#[test]
fn a_ball_in_its_bore_closes_however_little_it_is_off() {
    for at in places() {
        let corner = leaned(&at, [-20.0, -20.0, 0.0], 0.0);
        let hole = Hole {
            centre: [20.0, 20.0],
            radius: 5.0,
        };
        let block = plate(
            &corner,
            [40.0, 40.0],
            mm(20.0),
            &[hole],
            &Document::default(),
        )
        .unwrap()
        .body;
        for off in [0.0, 1e-12, 1e-9, 1e-7, 1e-6, 1e-3] {
            for way in [0.0, 0.6131, 2.5] {
                let (s, c) = sin_cos(way);
                let centre = leaned(&at, [off * c, off * s, 10.0], 0.0);
                let ball = sphere(&centre, mm(4.9), &Document::default()).unwrap().body;
                apart(&block, &ball, 0.1 - off, &format!("off {off}, way {way}"));
            }
        }
    }
}

/// The plug's top edge comes nearest: at radius 14.5 and height 10 about its own axis it moves out by
/// `10 sin + 14.5 cos` and down by `14.5 sin`.
#[test]
fn a_plug_in_its_seat_closes_however_little_it_leans() {
    for at in places() {
        let radii = [mm(10.0), mm(15.0)];
        let seat = countersink(&at, radii, mm(10.0), mm(20.0), &Document::default())
            .unwrap()
            .body;
        for lean in LEANS.into_iter().filter(|&l| l < 1e-2) {
            let (s, c) = sin_cos(lean);
            let radii = [mm(9.5), mm(14.5)];
            let plug = cone(
                &leaned(&at, [0.0; 3], lean),
                radii,
                mm(10.0),
                &Document::default(),
            )
            .unwrap()
            .body;
            let (rho, h) = (14.5 * c + 10.0 * s, 10.0 * c - 14.5 * s);
            let want = (10.0 + 0.5 * h - rho) / hypot(1.0, 0.5);
            apart(&seat, &plug, want, &format!("lean {lean}"));
        }
    }
}

/// The ring's spine, 10 about z at the height 5, from the cone of radius `10 - h / 2`: about the cone's axis, the
/// spine's point toward the lean is `10 cos - 5 sin` out and `5 cos + 10 sin` up, the one away from it
/// `10 cos + 5 sin` out and `5 cos - 10 sin` up.
#[test]
fn a_ring_about_a_cone_closes_however_little_it_leans() {
    for at in places() {
        let middle = leaned(&at, [0.0, 0.0, 5.0], 0.0);
        let ring = torus(&middle, mm(10.0), mm(1.0), &Document::default())
            .unwrap()
            .body;
        for lean in LEANS {
            let (s, c) = sin_cos(lean);
            let radii = [mm(10.0), mm(5.0)];
            let post = cone(
                &leaned(&at, [0.0; 3], lean),
                radii,
                mm(10.0),
                &Document::default(),
            )
            .unwrap()
            .body;
            let side = |rho: f64, h: f64| (rho - 10.0 + 0.5 * h) / hypot(1.0, 0.5) - 1.0;
            let toward = side(10.0 * c - 5.0 * s, 5.0 * c + 10.0 * s);
            let away = side(10.0 * c + 5.0 * s, 5.0 * c - 10.0 * s);
            apart(&ring, &post, toward.min(away), &format!("lean {lean}"));
        }
    }
}
