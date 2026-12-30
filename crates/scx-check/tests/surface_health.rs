// Written for solidcorex. Apache-2.0.
//! The health of a body's NURBS surfaces (row `PT35`): [`Finding::SurfaceFlaw`] names a
//! face whose surface the pin's `SmBSplineSurface::AssertValid` would refuse, and a body
//! whose NURBS surfaces are sound has none. The flawed surface is built so the flaw is a
//! fact of the surface, checked here from the surface itself.
//!
//! The memo (row `PF4571`): a surface's verdict is kept in the caller's scratch by its record
//! bits, and a check that meets the same bits reads it back. A warm check gives the cold
//! check's findings, work spent included, under every mode and scope, stops where the cold one
//! stops on a short budget, and a rebuilt twin's surfaces hit while a moved control point misses.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{CheckError, Finding, Findings, Scope};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed};
use scx_num::extent2d::Extent2d;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Flaw, Surface};
use scx_testkit::bodies::{Kind, generate, pole_patch};

fn finish(d: scx_brep::Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn found(b: &Brep, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let mut scratch = Scratch::default();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, scope).unwrap()
}

/// The NURBS image of `f`'s plane over its uv box: bilinear, its domain the box.
fn image(f: &scx_brep::Face<'_>) -> NurbsSurface<3> {
    let b = f.uv_box().unwrap();
    let over = Extent2d::from_bounds(
        b.x_interval().min(),
        b.y_interval().min(),
        b.x_interval().max(),
        b.y_interval().max(),
    )
    .unwrap();
    f.surface().to_nurbs(&over).unwrap()
}

/// A block with every face its plane's NURBS image, and `flawed` applied to the first.
fn block(flawed: impl Fn(&NurbsSurface<3>) -> NurbsSurface<3>) -> (Brep, FaceId) {
    let body = finish(generate(Kind::Block, 1, 1).unwrap().draft);
    let mut first = None;
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .map(|f| {
            let mut s = image(&f);
            if first.is_none() {
                first = Some(f.id());
                s = flawed(&s);
            }
            (f.id(), Surface::Nurbs(Arc::new(s)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).unwrap().surface = s;
    }
    (finish(draft), first.unwrap())
}

/// The face's bilinear image over [a, b] in u, continued linearly to 2b - a with its
/// third row half way back between the first two: past u = b the sheet runs back over
/// itself, so S(u, v) = S(u', v) for two u (checked below).
fn fold(s: &NurbsSurface<3>) -> NurbsSurface<3> {
    assert!(s.weights().is_none() && s.degree(ParamAxis::U) == 1);
    let (a, b) = s.knot_vector(ParamAxis::U).ends();
    let u = KnotVector::new(1, vec![a, a, b, 2.0 * b - a, 2.0 * b - a]).unwrap();
    let rows: Vec<Vec<[f64; 3]>> = s.points().rows().map(<[_]>::to_vec).collect();
    let back: Vec<[f64; 3]> = rows[0]
        .iter()
        .zip(&rows[1])
        .map(|(p, q)| [0, 1, 2].map(|k| p[k] + (q[k] - p[k]) * 0.5))
        .collect();
    let cols = back.len();
    let points: Vec<[f64; 3]> = rows.into_iter().flatten().chain(back).collect();
    let n = Net::new(3, cols, points).unwrap();
    let folded = NurbsSurface::new(u, s.knot_vector(ParamAxis::V).clone(), n, None).unwrap();
    // the same point at u = a + 3/4 (b - a) and at u = b + 1/2 (b - a)
    let v = s.knot_vector(ParamAxis::V).ends().0;
    let at = |t: f64| folded.point([t, v], [Approach::Above; 2]).unwrap();
    let w = b - a;
    let (p, q) = (at(a + 0.75 * w), at(b + 0.5 * w));
    assert!((0..3).all(|k| (p[k] - q[k]).abs() <= 1e-12 * (1.0 + p[k].abs())));
    folded
}

fn flaws(f: &Findings) -> Vec<(FaceId, Flaw, Basis)> {
    f.list
        .iter()
        .filter_map(|x| match x {
            Finding::SurfaceFlaw { face, flaw, basis } => Some((*face, *flaw, *basis)),
            _ => None,
        })
        .collect()
}

#[test]
fn sound_nurbs_faces_have_no_flaw() {
    let (b, _) = block(Clone::clone);
    for scope in [Scope::Import, Scope::Full] {
        let f = found(&b, scope);
        assert!(f.is_clean(), "{:?} {:?}", f.list, f.undecided);
    }
}

#[test]
fn a_surface_that_doubles_back_past_its_face_is_flagged() {
    let (b, face) = block(fold);
    let sampled = Basis::Sampled {
        owed: Owed::SurfaceHealth,
    };
    for scope in [Scope::Import, Scope::Full] {
        // the sheet turns back on itself across the knot u = b: a crease (base test 4) as
        // well as the fold
        let got = flaws(&found(&b, scope));
        let [(f0, Flaw::Crease { axis, .. }, b0), (f1, Flaw::Folds, b1)] = &got[..] else {
            panic!("{got:?}");
        };
        assert_eq!((*f0, *axis, b0), (face, ParamAxis::U, &sampled));
        assert_eq!((*f1, b1), (face, &sampled));
    }
}

/// The face's bilinear image over [a, b] x [c, d] run on, degree 1, to a - (b - a) and
/// c - (d - c), its corner there put on the line through its two neighbours so `Su` and `Sv`
/// are parallel: a flat corner (base test 1) off the face, the face itself unchanged.
fn flat_off(s: &NurbsSurface<3>) -> NurbsSurface<3> {
    assert!(s.weights().is_none() && s.degree(ParamAxis::U) == 1);
    let (a, b) = s.knot_vector(ParamAxis::U).ends();
    let (c, d) = s.knot_vector(ParamAxis::V).ends();
    // the bilinear map, run on past its domain
    let q = s.points().points();
    let at = |u: f64, v: f64| {
        let (x, y) = ((u - a) / (b - a), (v - c) / (d - c));
        let w = [(1.0 - x) * (1.0 - y), (1.0 - x) * y, x * (1.0 - y), x * y];
        [0, 1, 2].map(|k| (0..4).map(|i| w[i] * q[i][k]).sum::<f64>())
    };
    let (u, v) = ([2.0 * a - b, a, b], [2.0 * c - d, c, d]);
    let mut points: Vec<[f64; 3]> = u
        .iter()
        .flat_map(|&x| v.iter().map(move |&y| (x, y)))
        .map(|(x, y)| at(x, y))
        .collect();
    // rows run along u: (u0, v1) is point 1, (u1, v0) point 3
    let (p01, p10) = (points[1], points[3]);
    points[0] = [0, 1, 2].map(|k| 2.0 * p10[k] - p01[k]);
    let knots = |lo: f64, m: f64, hi: f64| KnotVector::new(1, vec![lo, lo, m, hi, hi]).unwrap();
    let n = Net::new(3, 3, points).unwrap();
    NurbsSurface::new(knots(u[0], a, b), knots(v[0], c, d), n, None).unwrap()
}

/// The check accepts a flat corner only where a sharp edge fades out into its face (row
/// `PF5177`, `scx-blend` `setback_saddle.rs`); one off the face, at no vertex, is still flagged.
#[test]
fn a_flat_corner_off_a_fading_sharp_edge_is_still_flagged() {
    let (b, face) = block(flat_off);
    for scope in [Scope::Import, Scope::Full] {
        let got = flaws(&found(&b, scope));
        assert!(
            got.iter().any(|(f, flaw, _)| *f == face
                && *flaw
                    == Flaw::FlatCorner {
                        u_max: false,
                        v_max: false
                    }),
            "{got:?}"
        );
    }
}

/// Put both cuts of a periodic net through the middle of a quadrilateral.
/// The face runs across the cuts. Its four sides stay straight, but moving
/// the shared centre onto the line through its two lower neighbours makes
/// the derivatives from below parallel at the net's upper corner.
#[test]
fn a_flat_corner_inside_a_sheet_is_still_found() {
    use scx_brep::UvSide;
    use scx_num::vector2d::Point2;

    let sheet = finish(generate(Kind::QuadSheet, 0, 1).unwrap().draft);
    let face = sheet.faces().next().unwrap();
    let id = face.id();
    let bounds = face.uv_box().unwrap();
    let (a, m, b) = (bounds.min(), bounds.mid(), bounds.max());
    let knots = |lo: f64, mid: f64, hi: f64| {
        let period = 2.0 * (hi - lo);
        let end = mid + period;
        KnotVector::new(1, vec![mid, mid, hi, lo + period, end, end]).unwrap()
    };
    let mut points = Vec::new();
    for x in [m.x, b.x, a.x, m.x] {
        for y in [m.y, b.y, a.y, m.y] {
            let uv = if x == m.x && y == m.y {
                Point2::new(f64::midpoint(a.x, m.x), f64::midpoint(a.y, m.y))
            } else {
                Point2::new(x, y)
            };
            points.push(face.surface().point(uv).to_array());
        }
    }
    let s = NurbsSurface::new(
        knots(a.x, m.x, b.x),
        knots(a.y, m.y, b.y),
        Net::new(4, 4, points).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap()
    .with_period(ParamAxis::V)
    .unwrap();
    let high = s.domain().max();
    let mut draft = sheet.into_draft();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(s));
    let body = finish(draft);
    let f = body.face(id).unwrap();
    assert_eq!(scx_surface::flat_corner_params(f.surface()), [high]);
    assert_eq!(f.contains_uv(high), Some(UvSide::Inside));
    for scope in [Scope::Import, Scope::Full] {
        let got: Vec<_> = flaws(&found(&body, scope))
            .into_iter()
            .filter(|(_, flaw, _)| matches!(flaw, Flaw::FlatCorner { .. }))
            .collect();
        assert_eq!(
            got,
            [(
                id,
                Flaw::FlatCorner {
                    u_max: true,
                    v_max: true
                },
                Basis::Sampled {
                    owed: Owed::SurfaceHealth
                }
            )]
        );
    }
}

/// `b` checked under `scope` and `proofs` with `budget` units, in `scratch`.
fn checked_in(
    b: &Brep,
    scratch: &mut Scratch,
    scope: Scope,
    proofs: Proofs,
    budget: Option<u64>,
) -> Result<Findings, CheckError> {
    let doc = Document::with_resolution(b.resolution());
    let mut settings = Settings::new().with_proofs(proofs);
    if let Some(limit) = budget {
        settings = settings.with_budget(limit);
    }
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, scope)
}

/// Whether `b` has a face whose surface takes the health test.
fn tested(b: &Brep) -> bool {
    b.faces()
        .any(|f| matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)))
}

/// The bodies the memo tests run on, each with the scopes it is checked at: the sound and
/// the folded NURBS block at every scope, and the pole patch (a NURBS face whose rows run into
/// a pole, order three) at `Import` only, its other scopes' crossing tests being slow.
fn bodies() -> Vec<(String, Brep, &'static [Scope])> {
    let doc = Document::default();
    let (pole, _) = pole_patch(3, &doc).unwrap();
    let out = vec![
        ("sound block".to_owned(), block(Clone::clone).0, &SCOPES[..]),
        ("folded block".to_owned(), block(fold).0, &SCOPES[..]),
        ("pole patch".to_owned(), finish(pole), &SCOPES[..1]),
    ];
    assert!(out.iter().all(|(_, b, _)| tested(b)));
    out
}

const PROOFS: [Proofs; 3] = [Proofs::Prove, Proofs::Defer, Proofs::Sample];
const SCOPES: [Scope; 3] = [Scope::Import, Scope::Stitched, Scope::Full];

#[test]
fn a_warm_check_gives_the_cold_answer() {
    for (what, b, scopes) in &bodies() {
        for proofs in PROOFS {
            for &scope in *scopes {
                let cold = checked_in(b, &mut Scratch::default(), scope, proofs, None);
                let mut warm_scratch = Scratch::default();
                let first = checked_in(b, &mut warm_scratch, scope, proofs, None);
                assert!(!warm_scratch.is_empty(), "{what}: nothing kept");
                let warm = checked_in(b, &mut warm_scratch, scope, proofs, None);
                assert_eq!(cold, first, "{what} {proofs:?} {scope:?}");
                assert_eq!(cold, warm, "{what} {proofs:?} {scope:?}");
            }
        }
    }
}

#[test]
fn the_folded_surface_s_flaws_and_owed_basis_replay() {
    let (b, face) = block(fold);
    let mut scratch = Scratch::default();
    let cold = checked_in(&b, &mut scratch, Scope::Full, Proofs::Prove, None).unwrap();
    let kept = scratch.len();
    let warm = checked_in(&b, &mut scratch, Scope::Full, Proofs::Prove, None).unwrap();
    assert_eq!(scratch.len(), kept, "the warm check keeps nothing new");
    let got = flaws(&warm);
    assert_eq!(got, flaws(&cold));
    let sampled = Basis::Sampled {
        owed: Owed::SurfaceHealth,
    };
    assert!(
        !got.is_empty()
            && got
                .iter()
                .all(|&(f, _, basis)| f == face && basis == sampled)
    );
}

#[test]
fn a_warm_check_stops_where_the_cold_one_stops() {
    let (b, _) = block(fold);
    let full = checked_in(
        &b,
        &mut Scratch::default(),
        Scope::Full,
        Proofs::Sample,
        None,
    )
    .unwrap()
    .spent
    .work;
    let mut warm = Scratch::default();
    checked_in(&b, &mut warm, Scope::Full, Proofs::Sample, None).unwrap();
    // every limit would take minutes: a stride over the whole run, then each of the last
    // units, where the surface health is charged (it runs after the gaps and the radial order)
    let step = (full / 50).max(1);
    let limits: Vec<u64> = (0..full)
        .step_by(step as usize)
        .chain(full.saturating_sub(32)..=full)
        .collect();
    let mut stopped = 0;
    for limit in limits {
        let cold = checked_in(
            &b,
            &mut Scratch::default(),
            Scope::Full,
            Proofs::Sample,
            Some(limit),
        );
        let hot = checked_in(&b, &mut warm, Scope::Full, Proofs::Sample, Some(limit));
        assert_eq!(cold, hot, "limit {limit}");
        stopped += usize::from(cold.is_err());
    }
    assert!(stopped > 0);
}

#[test]
fn a_rebuilt_twin_hits_and_a_moved_point_misses() {
    let mut scratch = Scratch::default();
    let (b, _) = block(Clone::clone);
    checked_in(&b, &mut scratch, Scope::Full, Proofs::Prove, None).unwrap();
    let kept = scratch.len();
    // built anew: other values with the same bits
    let (twin, _) = block(Clone::clone);
    checked_in(&twin, &mut scratch, Scope::Full, Proofs::Prove, None).unwrap();
    assert_eq!(scratch.len(), kept, "the twin's surfaces hit");
    // the first face's net with one control point moved by a part in 1e12
    let nudge = |s: &NurbsSurface<3>| {
        let mut points: Vec<[f64; 3]> = s.points().points().to_vec();
        points[0][2] += 1e-12 * (1.0 + points[0][2].abs());
        let cols = s.points().rows().next().unwrap().len();
        let n = Net::new(s.points().rows().count(), cols, points).unwrap();
        NurbsSurface::new(
            s.knot_vector(ParamAxis::U).clone(),
            s.knot_vector(ParamAxis::V).clone(),
            n,
            None,
        )
        .unwrap()
    };
    let (moved, _) = block(nudge);
    checked_in(&moved, &mut scratch, Scope::Full, Proofs::Prove, None).unwrap();
    assert_eq!(scratch.len(), kept + 1, "only the moved surface misses");
}
