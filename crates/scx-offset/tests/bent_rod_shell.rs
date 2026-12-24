// Written for solidcorex. Apache-2.0.
//! A round rod bent at mitred corners, shelled (row PF7485, SolidCraft's
//! `a_shelled_bent_rod_saved_by_0_69_0_reopens_as_saved`): a circle of radius 5 swept along
//! (0, 0, 0), (0, 0, -30), (25, 0, -30), (25, 20, -30), wall 1, open at its start.
//!
//! The legs' cylinders are equal, so two of them meet in two ellipses, which cross in the line
//! square to both axes. The rod's seams stand at the profile's angle; where the second bend's
//! seam stands on that line, the bend's one vertex is on both ellipses.
//!
//! By hand: the section is symmetric about the path, so a mitred corner adds outside the wedge
//! it takes inside, and a round of radius `r` along a path `l` long holds `pi r^2 l`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// SolidCraft's path, 75 long.
const BENT: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [0.0, 0.0, -30.0],
    [25.0, 0.0, -30.0],
    [25.0, 20.0, -30.0],
];

/// The circle of radius `r`, its seam at `seam` radians, swept along `legs`.
fn rod(legs: &[[f64; 3]], r: f64, seam: f64) -> Brep {
    let doc = Document::default();
    let p = |q: [f64; 3]| Point3::new(q[0], q[1], q[2]);
    let pieces: Vec<Piece> = legs
        .iter()
        .zip(legs.iter().skip(1))
        .map(|(&a, &b)| Piece::Line {
            from: p(a),
            to: p(b),
        })
        .collect();
    let profile = Region::new(
        vec![
            Segment::circle_seamed_at(
                Point2::new(0.0, 0.0),
                r,
                Point2::new(r * cos(seam), r * sin(seam)),
                Sense::Forward,
            )
            .unwrap(),
        ],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    sweep(
        &profile,
        &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        &Path::new(&pieces, doc.resolution()).unwrap(),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The face on z = 0.
fn start(body: &Brep) -> FaceId {
    body.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                p.frame().origin().z.abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.5
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// What is wrong with the shell of `body` by `t` as a clean solid of volume `want` and
/// `faces` faces; `None` where it is right.
fn wrong(
    body: &Brep,
    open: &[FaceId],
    t: f64,
    (want, faces): (f64, usize),
    proofs: Proofs,
) -> Option<String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = match shell(body, open, Length::from_mm(t), Join::Extend, &mut cx) {
        Ok(done) => done.body,
        Err(e) => return Some(format!("refused: {e:?}")),
    };
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    if report.class != Class::Solid || !report.list.is_empty() {
        return Some(format!("not clean: {report:?}"));
    }
    let got = volume(
        &made,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let n = made.faces().count();
    ((got - want).abs() > 1e-9 * want || n != faces)
        .then(|| format!("{got} in {n} faces, not {want} in {faces}"))
}

/// Every wrong case of `body` over both modes, `cases` of `(open, wall, volume, faces)`.
fn table(what: &str, body: &Brep, cases: &[(bool, f64, f64, usize)], bad: &mut Vec<String>) {
    for &(open, t, want, faces) in cases {
        let open = if open { vec![start(body)] } else { Vec::new() };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            if let Some(w) = wrong(body, &open, t, (want, faces), proofs) {
                bad.push(format!("{what}, open {open:?}, {t}, {proofs:?}: {w}"));
            }
        }
    }
}

/// Inward the cavity is a rod of `5 - t`, short of each closed end by the wall; outward the
/// skin is one of `5 + t`, longer by it. Wherever the seam stands: at 0 on the second bend's
/// crossing, at a quarter turn on the first's.
#[test]
fn a_bent_rod_is_shelled_wherever_its_seam_stands() {
    let mut bad = Vec::new();
    for seam in [0.0, 0.5 * PI, PI, 0.6131] {
        let body = rod(&BENT, 5.0, seam);
        let solid = 25.0 * PI * 75.0;
        let mut cases = vec![(true, 1.0, 691.0 * PI, 9)];
        cases.extend([1.0, 4.0, 4.9].map(|t| {
            let r = 5.0 - t;
            (false, t, solid - PI * r * r * (75.0 - 2.0 * t), 10)
        }));
        cases.extend([4.0, 4.9].map(|t| {
            let r = 5.0 - t;
            (true, t, solid - PI * r * r * (75.0 - t), 9)
        }));
        for c in &mut cases {
            c.1 = -c.1;
        }
        cases.push((true, 1.0, PI * 36.0 * 76.0 - solid, 9));
        table(&format!("seam {seam}"), &body, &cases, &mut bad);
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// One bend that is not square: its two ellipses are of unlike lengths, and the seam stands on
/// their crossing on either side, or off it.
#[test]
fn a_rod_bent_at_a_slant_is_shelled_wherever_its_seam_stands() {
    let mut bad = Vec::new();
    for turn in [PI / 6.0, PI / 3.0, 2.0 * PI / 3.0] {
        let end = [25.0 * sin(turn), 0.0, -30.0 - 25.0 * cos(turn)];
        for seam in [0.5 * PI, 1.5 * PI, 0.6131] {
            let body = rod(&[[0.0, 0.0, 0.0], [0.0, 0.0, -30.0], end], 5.0, seam);
            let solid = 25.0 * PI * 55.0;
            let cases = [
                (true, -1.0, solid - PI * 16.0 * 54.0, 7),
                (false, -1.0, solid - PI * 16.0 * 53.0, 8),
                (true, -4.0, solid - PI * 51.0, 7),
                (true, 1.0, PI * 36.0 * 56.0 - solid, 7),
            ];
            table(
                &format!("turn {turn}, seam {seam}"),
                &body,
                &cases,
                &mut bad,
            );
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
