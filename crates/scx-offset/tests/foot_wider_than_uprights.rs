// Written for solidcorex. Apache-2.0.
//! Inward shells, open at the foot, of a box whose foot round is wider than its upright rounds (row
//! `PF13178`). The corner between two foot rounds is then a patch that meets the opening in one
//! point, where the opening's two straight edges and the patch's two edges come together. The cavity
//! goes on from there to the opening straight down, in two flat steps that meet under that point.
//!
//! Each volume is held to an integral of what the body's own faces sweep moving in by the wall.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_offset::{Join, OffsetError, shell};
use scx_surface::Surface;

use crate::sc_b11::{block, face_at, fillet, mm, vol};

/// The box's half sides and height.
const HALF: [f64; 2] = [30.0, 20.0];
const HIGH: f64 = 20.0;

/// The box with every upright rounded by `round` and its foot by `foot`.
fn part(round: f64, foot: f64) -> Brep {
    let [x, y] = HALF;
    let boxed = block([-x, -y, 0.0], [2.0 * x, 2.0 * y, HIGH]);
    let m = 0.5 * HIGH;
    let uprights = [[-x, -y, m], [x, -y, m], [x, y, m], [-x, y, m]];
    fillet(&fillet(&boxed, &uprights, round), &[[0.0, -y, 0.0]], foot)
}

/// Gauss's five points on each of `n` pieces of the unit stretch.
fn gauss(n: u32) -> Vec<(f64, f64)> {
    let (near, far) = (
        sqrt(5.0 - 2.0 * sqrt(10.0 / 7.0)) / 3.0,
        sqrt(5.0 + 2.0 * sqrt(10.0 / 7.0)) / 3.0,
    );
    let (heavy, light) = (
        (322.0 + 13.0 * sqrt(70.0)) / 900.0,
        (322.0 - 13.0 * sqrt(70.0)) / 900.0,
    );
    let rule = [
        (-far, light),
        (-near, heavy),
        (0.0, 128.0 / 225.0),
        (near, heavy),
        (far, light),
    ];
    let h = 1.0 / f64::from(n);
    (0..n)
        .flat_map(|i| rule.map(|(x, w)| (h * (f64::from(i) + 0.5 + 0.5 * x), 0.5 * h * w)))
        .collect()
}

/// What a patch over its whole net sweeps moving in by `w`: its area, less half the sum of its two
/// bends times `w w`, and a third of their product times `w w w`.
fn swept(patch: &Surface, w: f64) -> f64 {
    let rule = gauss(24);
    let mut sum = 0.0;
    for &(u, wu) in &rule {
        for &(v, wv) in &rule {
            let j = patch.jet::<2>(Point2::new(u, v), [Approach::Above; 2]);
            let d = |a: usize, b: usize| j.get(a, b).unwrap();
            let (su, sv) = (d(1, 0), d(0, 1));
            let across = su.cross(sv);
            let area = across.length();
            let n = across * (1.0 / area);
            let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
            let (l, m, k) = (d(2, 0).dot(n), d(1, 1).dot(n), d(0, 2).dot(n));
            let det = e * g - f * f;
            let both = ((e * k - 2.0 * f * m + g * l) / det).abs();
            let product = (l * k - m * m) / det;
            sum += wu * wv * area * (w - 0.5 * both * w * w + product * w * w * w / 3.0);
        }
    }
    sum
}

/// The volume of the shell of `body` = `part(round, foot)`, `w` thick and open at the foot: what each
/// face but the opening sweeps moving in by `w`, the top's plate standing inside the moved sides.
///
/// A foot round is cut short along the patches beside it, so its run is read off that edge; the
/// patches are read off the body.
fn walls(body: &Brep, round: f64, foot: f64, w: f64) -> f64 {
    let [x, y] = HALF;
    let left = round - w;
    let plate = 4.0 * (x - w) * (y - w) - (4.0 - PI) * left * left;
    let ring = |r: f64| 0.5 * (r * r - (r - w) * (r - w));
    let flat = 4.0 * ((x - round) + (y - round));
    let mut sum = w * plate + (HIGH - foot) * (w * flat + 2.0 * PI * ring(round));
    let mut feet = 0;
    for f in body.faces() {
        match f.surface() {
            Surface::Nurbs(_) => sum += swept(f.surface(), w),
            Surface::Cylinder(c) if c.frame().z().z.abs() < 0.5 => {
                feet += 1;
                sum += ring(foot) * turned_run(f, *c.frame().z(), foot);
            }
            _ => {}
        }
    }
    assert_eq!(feet, 4);
    sum
}

/// The run of a foot round along its axis `z`, summed over its quarter turn: over the two edges
/// across it, the place along the axis times the change of the angle.
fn turned_run(f: scx_brep::Face<'_>, z: Vec3, foot: f64) -> f64 {
    let mut sum = 0.0;
    for u in f.uses() {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            panic!("a pole on a foot round");
        };
        // the angle from straight down, by the height
        let angle = |p: Point3| scx_num::fmath::acos(((foot - p.z) / foot).clamp(-1.0, 1.0));
        let n = 20_000;
        let at =
            |i: u32| curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n));
        let run: f64 = (0..n)
            .map(|i| {
                let (p, q) = (at(i), at(i + 1));
                0.5 * ((p - Point3::ORIGIN).dot(z) + (q - Point3::ORIGIN).dot(z))
                    * (angle(q) - angle(p))
            })
            .sum();
        sum += if u.sense() == Sense::Forward {
            run
        } else {
            -run
        };
    }
    sum.abs()
}

/// `body` shelled `w` inward, open at `open`, with the work it took.
fn shelled(
    body: &Brep,
    open: FaceId,
    w: f64,
    (settings, stop): (&Settings, &Stop),
) -> Result<(Brep, u64), OffsetError> {
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    shell(body, &[open], mm(-w), Join::Extend, &mut cx).map(|d| (d.body, d.report.work))
}

/// The shell of `body`, a clean solid of volume `want` and 38 faces.
fn holds(case: &str, body: &Brep, open: FaceId, w: f64, want: f64, settings: &Settings) -> Brep {
    let stop = Stop::new();
    let (made, _) =
        shelled(body, open, w, (settings, &stop)).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
    let got = vol(&made);
    assert!((got - want).abs() < 1e-4, "{case}: {got} for {want}");
    assert_eq!(made.faces().count(), 38, "{case}");
    made
}

/// Both walls in both modes, uprights of 3.
fn opens(foot: f64) {
    let round = 3.0;
    let body = part(round, foot);
    let open = face_at(&body, [0.0; 3]);
    for w in [0.5, 1.5] {
        let want = walls(&body, round, foot, w);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("uprights {round}, foot {foot}, wall {w}, {proofs:?}");
            let settings = Settings::new().with_proofs(proofs);
            let made = holds(&case, &body, open, w, want, &settings);
            // The corners of the opening, and the cavity's straight above them.
            for x in [foot - HALF[0], HALF[0] - foot] {
                for y in [foot - HALF[1], HALF[1] - foot] {
                    for z in [0.0, w] {
                        let p = Point3::new(x, y, z);
                        let near = made.vertices().any(|v| v.point().distance(p) < 1e-5);
                        assert!(near, "{case}: {p:?}");
                    }
                }
            }
        }
    }
}

#[test]
fn a_foot_a_little_wider_than_the_uprights_is_shelled_open() {
    opens(4.0);
}

#[test]
fn a_foot_twice_as_wide_as_the_uprights_is_shelled_open() {
    opens(6.0);
}

/// Turned in space.
#[test]
fn a_turned_part_is_shelled_alike() {
    let body = part(3.0, 4.0);
    let open = face_at(&body, [0.0; 3]);
    let want = walls(&body, 3.0, 4.0, 0.5);
    let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 2.0, 2.0), 0.7).unwrap();
    let doc = Document::default();
    let mut d = body.edit();
    d.transform(&turn, &doc).unwrap();
    let turned = d.finish(&doc).unwrap().0;
    let settings = Settings::new().with_proofs(Proofs::Sample);
    holds("turned", &turned, open, 0.5, want, &settings);
}

/// On exact spline copies of all its faces, read back as what they are.
#[test]
fn a_spline_copy_is_shelled_alike() {
    let body = part(3.0, 4.0);
    let open = face_at(&body, [0.0; 3]);
    let want = walls(&body, 3.0, 4.0, 0.5);
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let mut d = body.edit();
    for f in body.faces() {
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    for f in body.faces() {
        d.write_pcurves_fitting(f.id(), &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    let nets = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let settings = Settings::new().with_proofs(Proofs::Sample);
    holds("a copy", &nets, open, 0.5, want, &settings);
}

/// Grown outward the walls would hang under the opening's plane, where they must end (D195): that is
/// not made, and the shell is refused by name.
#[test]
fn an_outward_wall_does_not_hang_under_the_opening() {
    let body = part(3.0, 4.0);
    let open = face_at(&body, [0.0; 3]);
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let made = shelled(&body, open, -0.5, (&settings, &Stop::new()));
    assert!(
        matches!(&made, Err(e) if e.kind() == ErrorKind::Unsupported),
        "{:?}",
        made.map(|(b, _)| vol(&b))
    );
}

/// What the shell charges is enough for it and nothing is not; a stop ends it as a stop.
#[test]
fn a_short_budget_and_a_stop_come_out_as_themselves() {
    let body = part(3.0, 4.0);
    let open = face_at(&body, [0.0; 3]);
    let run = |limit: Option<u64>, stop: &Stop| {
        let own = Settings::new().with_proofs(Proofs::Sample);
        let settings = limit.map_or(own, |l| own.with_budget(l));
        shelled(&body, open, 0.5, (&settings, stop))
            .map(|(_, work)| work)
            .map_err(|e| e.kind())
    };
    let go = Stop::new();
    let work = run(None, &go).unwrap();
    assert_eq!(run(Some(work), &go), Ok(work));
    assert_eq!(run(Some(0), &go), Err(ErrorKind::Exhausted));
    go.set();
    assert_eq!(run(None, &go), Err(ErrorKind::Cancelled));
}
