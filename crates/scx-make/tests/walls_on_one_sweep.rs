// Written for solidcorex. Apache-2.0.
//! Two crossing ovals raised along one line and joined (row PF7702), each drawn as arcs of its
//! own: with a seam of both walls on the line where they cross, as one sketch cuts them there,
//! with a seam of one or of neither on it, and with the seams a little off it. The walls meet in
//! a ruling whatever its place on them; before, the crossing at both seams was refused as a
//! region "neither proved apart nor loop-free".
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Span, extrude_joined};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};

/// An oval: the ellipse about `(0, y)` of semi-axes `s`.
#[derive(Clone, Copy)]
struct Oval {
    y: f64,
    s: [f64; 2],
}

const TALL: Oval = Oval {
    y: 0.0,
    s: [10.0, 15.0],
};
const WIDE: Oval = Oval {
    y: 7.5,
    s: [20.0, 7.5],
};

impl Oval {
    /// The angle of its point at the height `y` on the right.
    fn angle(self, y: f64) -> f64 {
        fmath::asin((y - self.y) / self.s[1])
    }

    /// Its area under the height `y`.
    fn under(self, y: f64) -> f64 {
        let t = self.angle(y);
        self.s[0] * self.s[1] * (0.5 * PI + t + fmath::sin(t) * fmath::cos(t))
    }

    /// It raised over `z`, drawn from the angles `cuts`, increasing within a turn: a wall each,
    /// or, `joined`, one wall with its seam at the first.
    fn raised(self, cuts: &[f64], joined: bool, z: [f64; 2], doc: Document) -> Brep {
        let at = |t: f64| {
            Point2::new(
                self.s[0] * fmath::cos(t),
                self.y + self.s[1] * fmath::sin(t),
            )
        };
        let ends: Vec<Point2> = cuts.iter().map(|&t| at(t)).collect();
        let next = ends.iter().cycle().skip(1);
        let segs = ends.iter().zip(next).map(|(&p, &q)| {
            let o = Point2::new(0.0, self.y);
            let major = Vec2::new(self.s[0], 0.0);
            Segment::ellipse(o, major, self.s[1] / self.s[0], [p, q], Sense::Forward)
        });
        let region = Region::new(segs.collect(), vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(z[0]), Length::from_mm(z[1]));
        let joins = [vec![joined; cuts.len()]];
        let cx = &mut PlainCx::new();
        extrude_joined(&region, &joins, &Frame::WORLD, span, &mut cx.cx(&doc))
            .unwrap()
            .body
    }

    /// Its seams at its two points of the height `y` moved round by `off`, and at its top.
    fn cuts(self, y: f64, off: f64) -> Vec<f64> {
        let t = self.angle(y) + off;
        vec![t, 0.5 * PI, PI - t]
    }
}

/// The ovals cross at the height 1 and touch at the tall one's top, where both have a seam:
/// what the tall one adds is what lies under the wide one, its part under the height 1 less the
/// wide one's.
#[test]
fn crossed_ovals_join_wherever_their_seams_stand() {
    let doc = Document::default();
    let added = TALL.under(1.0) - WIDE.under(1.0);
    let base = PI * 150.0 * 20.0;
    for h in [10.0, 20.0, 25.0] {
        for (i, (da, db)) in [
            (0.0, 0.0),
            (0.0, 0.0),
            (0.2, 0.0),
            (0.0, -0.2),
            (0.2, -0.2),
            (1e-3, 0.0),
            (-1e-3, 1e-3),
            (1e-5, -1e-5),
        ]
        .into_iter()
        .enumerate()
        {
            let joined = [false, true][i % 2];
            let a = TALL.raised(&TALL.cuts(1.0, da), joined, [0.0, h], doc);
            let b = WIDE.raised(&WIDE.cuts(1.0, db), joined, [0.0, 20.0], doc);
            let truth = base + added * h.min(20.0) + (h - 20.0).max(0.0) * PI * 150.0;
            for (x, y) in [(&a, &b), (&b, &a)] {
                let made = boolean(x, y, BooleanOp::Union, &mut PlainCx::new().cx(&doc));
                let body = made.unwrap_or_else(|e| panic!("{h} {da} {db}: {e}")).body;
                let found =
                    scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
                assert!(
                    found.is_clean(),
                    "{h} {da} {db}: {:?} {:?}",
                    found.list,
                    found.undecided
                );
                let spec =
                    MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
                let v = mass(
                    &body,
                    &spec,
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .volume;
                // the resolution over the crossing's lines and the rims
                assert!((v - truth).abs() < 1e-4, "{h} {da} {db}: {v} for {truth}");
            }
        }
    }
}
