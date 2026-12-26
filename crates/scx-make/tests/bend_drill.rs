// Written for solidcorex. Apache-2.0.
//! A drill that touches a bent plate's flange along a line, to where the bend begins (row PF9018).
//! The line is opened; at its end each of the two thin ends has a vertex of its own, where the plate is
//! joined elsewhere.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Findings, Scope};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A sheet `t` thick and 100 long along x, bent about (y, z) = (r + t, r + t) with the inner radius
/// `r`: a flange 30 high on y = 0 and a base on z = 0 out to y = `out`.
struct Sheet {
    t: f64,
    r: f64,
    out: f64,
}

impl Sheet {
    fn body(&self, cx: &mut Cx<'_>) -> Brep {
        let p = Point2::new;
        let (t, c, x) = (self.t, self.r + self.t, self.out);
        let arc = |start, end, sense| Segment::Arc {
            centre: p(c, c),
            start,
            end,
            sense,
        };
        let outline = vec![
            Segment::line(p(c, 0.), p(x, 0.)),
            Segment::line(p(x, 0.), p(x, t)),
            Segment::line(p(x, t), p(c, t)),
            arc(p(c, t), p(t, c), Sense::Reversed),
            Segment::line(p(t, c), p(t, 30.)),
            Segment::line(p(t, 30.), p(0., 30.)),
            Segment::line(p(0., 30.), p(0., c)),
            arc(p(0., c), p(c, 0.), Sense::Forward),
        ];
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        let on = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(100.));
        scx_make::extrude(&region, &on, span, cx).unwrap().body
    }

    /// The sheet's height over `y`.
    fn height(&self, y: f64) -> f64 {
        let (t, r, c) = (self.t, self.r, self.r + self.t);
        let arc = |r: f64| c - (r * r - (c - y) * (c - y)).max(0.).sqrt();
        match y {
            y if y < 0. || y > self.out => 0.,
            y if y < t => 30. - arc(c),
            y if y < c => arc(r) - arc(c),
            _ => t,
        }
    }

    /// The volume left by a drill of radius `d` through it at `y`, by midpoints round the drill.
    fn less(&self, d: f64, y: f64) -> f64 {
        let (c, pi) = (self.r + self.t, core::f64::consts::PI);
        let whole =
            100. * (self.t * (self.out - c + 30. - c) + 0.25 * pi * (c * c - self.r * self.r));
        // cut where the height bends sharply, each stretch by midpoints of a half turn, which its
        // ends' square roots do not trouble
        let n = 20_000;
        let step = pi / f64::from(n);
        let ends = [y - d, 0., self.t, c, self.out, y + d].map(|x| x.clamp(y - d, y + d));
        let bored: f64 = ends
            .windows(2)
            .map(|e| {
                let (mid, half) = (0.5 * (e[0] + e[1]), 0.5 * (e[1] - e[0]));
                let at = |i: i32| {
                    let a = (f64::from(i) + 0.5) * step;
                    let x = mid - half * cos(a);
                    let wide = 2. * (d * d - (x - y) * (x - y)).max(0.).sqrt();
                    wide * self.height(x) * half * sin(a)
                };
                (0..n).map(at).sum::<f64>()
            })
            .sum();
        whole - bored * step
    }
}

fn drilled(s: &Sheet, d: f64, y: f64, cx: &mut Cx<'_>) -> Result<Done<NoItems>, String> {
    let at = Frame::new(Point3::new(40., y, -10.), Vec3::Z, Vec3::X).unwrap();
    let (radius, long) = (Length::from_mm(d), Length::from_mm(50.));
    let drill = scx_make::cylinder(&at, radius, long, cx).unwrap().body;
    let sheet = s.body(cx);
    boolean(&sheet, &drill, BooleanOp::Subtract, cx).map_err(|e| format!("{e:?}"))
}

fn full(b: &Brep, cx: &mut Cx<'_>) -> Findings {
    scx_check::check(b, cx, Scope::Full).unwrap()
}

fn volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    scx_mass::volume(b, acc, cx.scratch, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .value
}

/// The drills of radius `d`, from `off` past the flange's outer face to short of it, against the volume by
/// quadrature: the full check, and how many lumps are left.
fn right(sheet: &Sheet, d: f64, offs: &[f64], lumps: usize) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        // one plate under both
        if proofs == Proofs::Sample && (sheet.r, d) != (2., 3.) {
            continue;
        }
        for &off in offs {
            run(proofs, |cx| {
                let at = format!("r {} t {} d {d} at {off:e}", sheet.r, sheet.t);
                let done = drilled(sheet, d, d - off, cx).unwrap_or_else(|e| panic!("{at}: {e}"));
                let v = volume(&done.body, cx);
                let truth = sheet.less(d, d - off);
                assert!((v - truth).abs() < 4e-6, "{at}: {v} for {truth}");
                let found = full(&done.body, cx);
                assert!(found.is_clean(), "{at}: {found:?}");
                assert_eq!(done.body.lumps().count(), lumps, "{at}");
                let opened = WarningKind::FeatureRemoved {
                    how: Removal::Opened,
                };
                let said = done.report.warnings.iter().any(|w| w.kind == opened);
                assert_eq!(said, off.abs() < 2e-5 && lumps == 1, "{at}");
            });
        }
    }
}

/// On the line and past it by up to the zone, where the drill comes through the flange's face. Short
/// of it by up to the zone a drill of the bend's own outer radius does as well; the check cannot decide
/// others yet.
#[test]
fn a_drill_along_a_flange_to_its_bend_leaves_each_end_its_own_vertex() {
    let thin = |r| Sheet { t: 1., r, out: 60. };
    for d in [3., 2.5, 4.] {
        right(&thin(2.), d, &[0., 1e-7, 1e-6, 1e-5, 1e-4], 1);
    }
    right(&thin(2.), 3., &[-1e-7, -1e-6, -1e-4], 1);
    // a bend wider than the drill, and a thicker sheet
    right(&thin(9.), 3., &[0., 1e-6, 1e-5], 1);
    right(&thin(19.), 2.5, &[0., 1e-6], 1);
    right(
        &Sheet {
            t: 2.,
            r: 3.,
            out: 60.,
        },
        3.,
        &[0., 1e-6, 1e-5],
        1,
    );
}

/// The base cut short of the drill's far side: only the line holds the two halves, and it stays.
#[test]
fn a_line_that_alone_holds_the_two_halves_stays() {
    let short = Sheet {
        t: 1.,
        r: 2.,
        out: 5.,
    };
    run(Proofs::Prove, |cx| {
        let done = drilled(&short, 3., 3., cx).unwrap();
        assert!(full(&done.body, cx).is_clean());
        let shared = done.body.edges().filter(|e| e.fins().len() == 4).count();
        assert_eq!(shared, 1);
        let v = volume(&done.body, cx);
        assert!((v - short.less(3., 3.)).abs() < 1e-6, "{v}");
    });
}
