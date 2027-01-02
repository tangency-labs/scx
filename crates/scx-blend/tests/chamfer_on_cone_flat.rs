// Written for solidcorex. Apache-2.0.
//! PF14361 (issue 2697). A flat cut into a cone, or leaning in a shaft, narrows to a tip, and its
//! edge turns round that tip just past the end of the part. A chamfer along the edge was built with
//! the right volume on a surface that ran on round the tip, where it folds over itself, and the
//! Full check found the fold.
//!
//! The volumes are worked out without the kernel, by integrating over the height: at each station
//! of the edge a foot on the flat at the distance asked and one on the wall at that length along
//! the wall's section, both square to the edge, and the straight lines between them.
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, GeomError, InsertError, Size, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::plan::as_nurbs;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A shaft or a cone on z = 0, everything with x above `at - z tan(lean)` cut away.
struct Part {
    radii: [f64; 2],
    height: f64,
    at: f64,
    /// In degrees.
    lean: f64,
}

/// The issue's cone, its flat through (9, 0, 12).
fn cone() -> Part {
    let lean = 9f64;
    Part {
        radii: [14., 6.],
        height: 32.,
        at: 9. + 12. * fmath::tan(lean.to_radians()),
        lean,
    }
}

fn shaft(radius: f64, height: f64, at: f64, lean: f64) -> Part {
    Part {
        radii: [radius; 2],
        height,
        at,
        lean,
    }
}

impl Part {
    /// The part, its seam at `turn` from x.
    fn body(&self, turn: f64, cx: &mut Cx<'_>) -> Brep {
        let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.);
        let f = Frame::new(Point3::new(0., 0., 0.), Vec3::Z, x).unwrap();
        let [low, high] = self.radii;
        let whole = if low > high {
            scx_make::cone(&f, [low, high].map(mm), mm(self.height), cx)
                .unwrap()
                .body
        } else {
            scx_make::cylinder(&f, mm(low), mm(self.height), cx)
                .unwrap()
                .body
        };
        let (s, c) = fmath::sin_cos(self.lean.to_radians());
        let (n, x) = (Vec3::new(c, 0., s), Vec3::new(-s, 0., c));
        let o = Point3::new(self.at, 0., 0.) - x * 200. - n.cross(x) * 200.;
        let tool = scx_make::block(&Frame::new(o, n, x).unwrap(), [mm(400.); 3], cx).unwrap();
        boolean(&whole, &tool.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    }

    /// The long edges of the flat on the side of y that `side` has the sign of: two where the seam
    /// parts the edge.
    fn edges(&self, b: &Brep, side: f64) -> Vec<EdgeId> {
        let lean = fmath::tan(self.lean.to_radians());
        b.edges()
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                let [p, q, m] = [0., 1., 0.5]
                    .map(|t| curve.point(interval.min() + (interval.max() - interval.min()) * t));
                let on = |p: Point3| (p.x + p.z * lean - self.at).abs() < 1e-6;
                (p.z - q.z).abs() > 0.1 && on(p) && on(q) && on(m) && m.y * side > 0.
            })
            .map(scx_brep::Edge::id)
            .collect()
    }
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let acc = RelAccuracy::new(1e-12).unwrap();
    volume(b, acc, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn chamfered(
    part: &Part,
    b: &Brep,
    side: f64,
    size: f64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: part.edges(b, side),
        size: Size::Chamfer(Chamfer::Equal(mm(size))),
        section: Section::Chord,
    };
    blend_with(b, &[ask], &BlendOptions::default(), cx)
}

/// What is wrong with a chamfer of `size` along the edge on `side` of `b`, if anything.
fn wrong(
    part: &Part,
    b: &Brep,
    side: f64,
    (size, want): (f64, f64),
    proofs: Proofs,
) -> Option<String> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = match chamfered(part, b, side, size, &mut cx) {
        Ok(made) => made.done.body,
        Err(e) => return Some(format!("refused {e:?}")),
    };
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    if !(report.is_clean() && report.class == Class::Solid) {
        return Some(format!("{report:?}"));
    }
    let got = vol(&made);
    ((got - want).abs() > 1e-4).then(|| format!("{got}, not {want}"))
}

fn run(parts: &[(Part, &[(f64, f64)])], turns: &[f64], proofs: &[Proofs], copies: bool) {
    let mut bad = Vec::new();
    for (part, sizes) in parts {
        for &turn in turns {
            let (doc, settings) = (Document::default(), Settings::new());
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = part.body(turn, &mut cx);
            let mut bodies = vec![("as made", made.clone())];
            if copies {
                let walls = |on: &dyn Fn(&Surface) -> bool| -> Brep {
                    let of: Vec<FaceId> = (made.faces().filter(|f| on(f.surface())))
                        .map(scx_brep::Face::id)
                        .collect();
                    of.into_iter().fold(made.clone(), |b, f| as_nurbs(&b, f))
                };
                let plane = |s: &Surface| matches!(s, Surface::Plane(_));
                bodies = vec![
                    ("round wall a spline", walls(&|s| !plane(s))),
                    ("flat faces splines", walls(&plane)),
                    ("all splines", walls(&|_| true)),
                ];
            }
            for (copy, b) in &bodies {
                for &size in *sizes {
                    for side in [1., -1.] {
                        for &p in proofs {
                            if let Some(e) = wrong(part, b, side, size, p) {
                                let (r, a, s) = (part.radii[0], part.lean, size.0);
                                bad.push(format!("{r} at {a}, {s}, {copy}, turn {turn}, side {side}, {p:?}: {e:.600}"));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

const ON_CONE: [(f64, f64); 6] = [
    (0.4, 10_129.358_256),
    (0.8, 10_124.824_645),
    (1.2, 10_116.816_823),
    (2.1, 10_084.251_590),
    (2.25, 10_076.661_221),
    (2.3, 10_073.984_244),
];

#[test]
fn a_chamfer_beside_a_cones_leaning_flat_has_no_fold() {
    run(&[(cone(), &ON_CONE)], &[3.1], &BOTH, false);
}

#[test]
fn a_chamfer_beside_a_cones_leaning_flat_is_the_same_wherever_the_seam_is() {
    // the seam at 0.4 crosses one of the two edges
    let sizes = [ON_CONE[2], ON_CONE[3]];
    run(
        &[(cone(), &sizes)],
        &[0., 0.4, 0.6131, 1.9, 4.2],
        &[Proofs::Sample],
        false,
    );
}

#[test]
fn a_chamfer_beside_a_shafts_leaning_flat_has_no_fold() {
    let parts: [(Part, &[(f64, f64)]); 3] = [
        (
            shaft(16., 36., 15.0351, 3.),
            &[
                (1., 28_220.838_750),
                (2.6, 28_160.799_051),
                (4.2, 28_031.471_656),
            ],
        ),
        (
            shaft(16., 36., 15.706, 6.5),
            &[
                (1., 27_903.599_393),
                (2., 27_870.923_877),
                (2.6, 27_838.948_729),
            ],
        ),
        (
            shaft(22., 45., 21.5192, 6.),
            &[
                (1., 66_385.426_857),
                (2., 66_347.860_233),
                (2.6, 66_311.494_174),
                (4.2, 66_157.580_600),
            ],
        ),
    ];
    run(&parts, &[3.1], &BOTH, false);
}

#[test]
fn a_chamfer_beside_a_leaning_flat_is_the_same_on_spline_copies() {
    let sizes = [ON_CONE[1], ON_CONE[3]];
    let on_shaft = [(2.6, 66_311.494_174)];
    let parts: [(Part, &[(f64, f64)]); 2] =
        [(cone(), &sizes), (shaft(22., 45., 21.5192, 6.), &on_shaft)];
    run(&parts, &[3.1], &BOTH, true);
}

/// The search for where the strip folds is paid for: a short grant ends in a spent budget,
/// never in another refusal or another body, and a stop as a stop.
#[test]
fn a_short_grant_or_a_stop_is_told_as_itself() {
    let (doc, stop) = (Document::default(), Stop::new());
    let part = cone();
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let b = part.body(
        3.1,
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    );
    let go = |limit: u64, stop: &Stop| {
        let (settings, mut scratch) = (Settings::new().with_budget(limit), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let ask = BlendAsk {
            edges: part.edges(&b, 1.),
            size: Size::Chamfer(Chamfer::Equal(mm(1.2))),
            section: Section::Chord,
        };
        blend_with(&b, &[ask], &BlendOptions::default(), &mut cx)
            .map(|m| (vol(&m.done.body), m.done.report.work))
            .map_err(|e| e.kind())
    };
    let (want, used) = go(u64::MAX, &stop).unwrap();
    let mut built = false;
    for grant in (1..=40).map(|k| used * k / 40) {
        match go(grant, &stop) {
            // the blend's last reading, of what it made, is left out where the grant ends in it
            Ok((got, work)) => {
                assert!(work <= used && (got - want).abs() < 1e-9, "{grant}: {got}");
                built = true;
            }
            Err(e) => assert!(!built && e == ErrorKind::Exhausted, "{grant}: {e:?}"),
        }
    }
    assert!(built && go(used / 40, &stop).is_err());
    stop.set();
    assert_eq!(go(u64::MAX, &stop), Err(ErrorKind::Cancelled));
}

/// The size on the issue's cone whose foot on the flat just reaches the top and no farther: held `d` off
/// the edge in the flat, `u = tan 9`, `x = 9 + (12 - z) u`, `r = 14 - z / 4`, `y = sqrt(r^2 - x^2)`, the
/// foot is at the height `z + d y' / (sqrt(1 + u^2) sqrt(1 + u^2 + y'^2))`, `y' = (u x - r / 4) / y`,
/// and the largest of that, from `z` about 33.414, is 32. (The two edges of the flat meet farther up,
/// at `z` 33.830.)
const LIMIT: f64 = 2.311_422_049_292_495;

/// Up to a hundred-thousandth of the limit the strip is clear of the top where its foot turns back.
/// Nearer, the curve fitted to its rail on the flat is not shown to pass the check's tests of an edge over the
/// spans it reads, and it is refused by name. The exact rail has room there: at `LIMIT - 1e-5` it still bends
/// to a radius of about 0.0124 at the top. Past the limit the foot never reaches the top, refused by name
/// too. No body the full check finds fault with comes out at these sizes.
#[test]
fn a_chamfer_near_the_size_that_just_reaches_the_top_is_clean_or_refused_by_name() {
    let clean = [
        (2.31, 10_073.439_931),
        (2.3112, 10_073.374_413),
        (LIMIT - 3e-5, 10_073.363_923),
        (LIMIT - 2e-5, 10_073.363_377),
    ];
    run(&[(cone(), &clean)], &[3.1], &BOTH, false);
    let part = cone();
    let (doc, stop) = (Document::default(), Stop::new());
    for proofs in BOTH {
        let (settings, mut scratch) = (Settings::new().with_proofs(proofs), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = part.body(3.1, &mut cx);
        for side in [1., -1.] {
            let refused = |size: f64, cx: &mut Cx<'_>| match chamfered(&part, &b, side, size, cx) {
                Err(InsertError::Geom { cause, .. }) => cause,
                other => panic!("{size}, side {side}, {proofs:?}: {other:?}"),
            };
            for size in [LIMIT - 1e-5, 2.311_42, LIMIT, 2.311_43, LIMIT + 2e-5] {
                let e = refused(size, &mut cx);
                assert!(matches!(e, GeomError::TurnsBack { .. }), "{size}: {e:?}");
                assert_eq!(
                    e.to_string(),
                    "the chamfer's edge turns back on itself close to the end of the part, and the \
                     surface or an edge fitted there is not shown to be sound; a smaller chamfer may build"
                );
                assert_eq!(e.kind(), ErrorKind::Refused);
            }
            for size in [LIMIT + 5e-5, 2.312, 2.32, 2.6] {
                let e = refused(size, &mut cx);
                assert!(matches!(e, GeomError::PastSideEdge { .. }), "{size}: {e:?}");
                assert_eq!(e.kind(), ErrorKind::Refused);
            }
        }
    }
}

/// Issue 2697's first case: a shaft of radius 20 and a flat leaning 30 degrees, all of the edge between them
/// chamfered by 5, the shaft cut off by the flat and standing on it. Clean, with one volume wherever
/// the seam crosses the edge. The volumes are worked out apart from the kernel, by the divergence theorem over
/// the strips between the edge, the two feet and the chords.
#[test]
fn a_chamfer_where_a_shaft_meets_a_leaning_flat_is_the_same_wherever_the_seam_is() {
    let (s, c) = fmath::sin_cos(30f64.to_radians());
    let (n, across) = (Vec3::new(s, 0., c), Vec3::new(c, 0., -s));
    let middle = Point3::new(0., 0., 40.);
    for proofs in BOTH {
        let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        for turn in [0., 0.4, 0.6131, 1.9, 3.1, 4.2] {
            let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.);
            let f = Frame::new(Point3::new(0., 0., 0.), Vec3::Z, x).unwrap();
            let round = scx_make::cylinder(&f, mm(20.), mm(80.), &mut cx)
                .unwrap()
                .body;
            let mut plate = |from: f64, high: f64| {
                let o = middle + n * from - across * 100. - n.cross(across) * 100.;
                let f = Frame::new(o, n, across).unwrap();
                let size = [mm(200.), mm(200.), mm(high)];
                scx_make::block(&f, size, &mut cx).unwrap().body
            };
            let (over, under) = (plate(0., 200.), plate(-20., 20.));
            for (tool, op, change) in [
                (over, BooleanOp::Subtract, -1_473.022_639),
                (under, BooleanOp::Union, 1_696.684_638),
            ] {
                let b = boolean(&round, &tool, op, &mut cx).unwrap().body;
                let on = |p: Point3| {
                    (p - middle).dot(n).abs() < 1e-5 && (p.x * p.x + p.y * p.y - 400.).abs() < 1e-3
                };
                let edges: Vec<EdgeId> = b
                    .edges()
                    .filter(|e| {
                        let EdgeShape::Curve { curve, interval } = e.shape() else {
                            return false;
                        };
                        let at = |t: f64| interval.min() + (interval.max() - interval.min()) * t;
                        [0., 0.37, 0.71, 1.].iter().all(|&t| on(curve.point(at(t))))
                    })
                    .map(scx_brep::Edge::id)
                    .collect();
                let ask = BlendAsk {
                    edges,
                    size: Size::Chamfer(Chamfer::Equal(mm(5.))),
                    section: Section::Chord,
                };
                let made = blend_with(&b, &[ask], &BlendOptions::default(), &mut cx)
                    .unwrap()
                    .done
                    .body;
                let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
                assert!(report.is_clean(), "{turn}, {proofs:?}: {report:?}");
                let got = vol(&made) - vol(&b);
                assert!((got - change).abs() < 3e-4, "{turn}, {proofs:?}: {got}");
            }
        }
    }
}
