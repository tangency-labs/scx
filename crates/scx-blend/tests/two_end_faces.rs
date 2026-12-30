// Written for solidcorex. Apache-2.0.
//! A round that ends on two end faces meeting along an edge (row `BL14h`), against closed
//! forms. The bar along `x` over `y, z in [-W, 0]` is cut at its near end by two planes,
//! `x = c z` (meeting the top `z = 0`) and `x = c y` (meeting the front `y = 0`), which meet
//! along the diagonal `y = z`. Its top front edge, rounded to radius `r`, ends on both
//! planes: each rail leaves onto its own, each plane cuts the round from that rail's end to
//! where the diagonal crosses the round, and the diagonal ends there.
//!
//! Truth: the material removed at each slice `x` is the corner region `D` (the square
//! `[-r, 0]^2` outside the round's circle) where `x >= c max(y, z)`. With `u = -y, v = -z`,
//! `∫∫_D min(u, v) = r^3 (1 + √2) / 3 - π r^3 / 4`, so the removed volume is
//! `L (1 - π/4) r^2 + c (r^3 (1 + √2) / 3 - π r^3 / 4)`, and the bar's is `L W^2 + c W^3 / 3`.
//! Each body passes the check as a solid and repeats byte for byte.
//!
//! The bar's far end is flat, or folded ([`Fold`]): two planes that meet along a line `deep`
//! under the top. The top front edge ends on the upper one alone, and where the round is deeper
//! than it the front rail runs on past it and leaves onto the lower one, or, where the lower one
//! comes further forward than the upper one's plane, stops at that plane, or flat at the fold where
//! the upper one leans forward. The far end takes
//! `∫ far(v) (r - √(2rv - v^2)) dv` more, `far` its distance past `x = L` at depth `v`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, SQRT_2};
use std::collections::BTreeMap;

use scx_blend::{
    BlendAsk, BlendFace, BlendOptions, Blended, CornerEvent, CornerRoute, EndKind, FaceEnd,
    InsertError, Size, blend, classify, faces, plan,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellRecord,
    VertexRecord,
};
use scx_check::{Class, Contacts, Scope};
use scx_curve::{Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::NetFit;
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

const L: f64 = 10.0;
const W: f64 = 4.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The solid bounded by `faces`, each a polygon of indices into `points` counter-clockwise
/// seen from outside, its edges lines.
pub(crate) fn polyhedron(points: &[Point3], faces: &[&[usize]]) -> Brep {
    let doc = Document::default();
    let mut draft = Draft::new();
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let region = draft.add_region(true).unwrap();
    let solid = draft.add_shell(ShellRecord::new(region)).unwrap();
    let vertices: Vec<_> = points
        .iter()
        .map(|&q| draft.add_vertex(VertexRecord::new(q)).unwrap())
        .collect();
    let mut edges: BTreeMap<(usize, usize), EdgeId> = BTreeMap::new();
    for face in faces {
        let mut uses = Vec::new();
        for k in 0..face.len() {
            let (a, b) = (face[k], face[(k + 1) % face.len()]);
            let (lo, hi) = (a.min(b), a.max(b));
            let edge = *edges.entry((lo, hi)).or_insert_with(|| {
                let line = Line::new(points[lo], points[hi] - points[lo]).unwrap();
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(line),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                draft
                    .add_edge(EdgeGeom::new(shape, [vertices[lo], vertices[hi]]))
                    .unwrap()
            });
            let sense = if a < b {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            uses.push((edge, sense));
        }
        let (p0, p1, p2) = (points[face[0]], points[face[1]], points[face[2]]);
        let normal = (p1 - p0).cross(p2 - p0);
        let surface = Surface::Plane(Plane::new(Frame::new(p0, normal, p1 - p0).unwrap()));
        let records = draft.exact_loops(&surface, &[uses], &doc).unwrap();
        draft
            .add_face(FaceRecord::new(surface, [outside, solid], records))
            .unwrap();
    }
    draft.finish(&doc).expect("a closed polyhedron").0
}

/// The far end's fold: `out` past `x = L` and `deep` under the top, the face under it going back
/// by `back` for each unit down.
#[derive(Debug, Clone, Copy)]
struct Fold {
    out: f64,
    deep: f64,
    back: f64,
}

impl Fold {
    /// The end's distance past `x = L` at depth `v`, as `from + by v`, above the fold and under it.
    fn lines(self) -> [[f64; 2]; 2] {
        let Self { out, deep, back } = self;
        [[0.0, out / deep], [out + back * deep, -back]]
    }

    /// Whether the lower face comes further forward than the upper one's plane: the round stops
    /// at that plane, and what stands out under it stays.
    fn stops(self) -> bool {
        -self.back > self.out / self.deep
    }
}

/// [`bar`] with its far end folded.
fn folded_bar(c: f64, fold: Fold) -> Brep {
    let far = L + fold.out - fold.back * (W - fold.deep);
    let pts = [
        p(0.0, 0.0, 0.0),
        p(0.0, -W, 0.0),
        p(-c * W, -W, -W),
        p(0.0, 0.0, -W),
        p(L, 0.0, 0.0),
        p(L, -W, 0.0),
        p(far, -W, -W),
        p(far, 0.0, -W),
        p(L + fold.out, 0.0, -fold.deep),
        p(L + fold.out, -W, -fold.deep),
    ];
    polyhedron(
        &pts,
        &[
            &[0, 1, 5, 4],
            &[0, 4, 8, 7, 3],
            &[1, 2, 6, 9, 5],
            &[3, 7, 6, 2],
            &[4, 5, 9, 8],
            &[8, 9, 6, 7],
            &[0, 2, 1],
            &[0, 3, 2],
        ],
    )
}

/// The bar `x >= c max(y, z)`, `x <= L`, `y, z in [-W, 0]`.
fn bar(c: f64) -> Brep {
    let pts = [
        p(0.0, 0.0, 0.0),
        p(0.0, -W, 0.0),
        p(-c * W, -W, -W),
        p(0.0, 0.0, -W),
        p(L, 0.0, 0.0),
        p(L, -W, 0.0),
        p(L, -W, -W),
        p(L, 0.0, -W),
    ];
    polyhedron(
        &pts,
        &[
            &[0, 1, 5, 4], // top, z = 0
            &[0, 4, 7, 3], // front, y = 0
            &[1, 2, 6, 5], // back, y = -W
            &[3, 7, 6, 2], // bottom, z = -W
            &[4, 5, 6, 7], // far end, x = L
            &[0, 2, 1],    // x = c z
            &[0, 3, 2],    // x = c y
        ],
    )
}

pub(crate) fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn ask(edge: EdgeId, r: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

pub(crate) fn vol(b: &Brep) -> f64 {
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

pub(crate) fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let full = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert!(
        full.class == Class::Solid && full.list.is_empty() && full.undecided.is_empty(),
        "{full:?}"
    );
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

pub(crate) fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// The bar's volume, and the volume the round of radius `r` removes from it.
fn truth(c: f64, r: f64) -> (f64, f64) {
    let bar = L * W * W + c * W * W * W / 3.0;
    let min_uv = r * r * r * (1.0 + SQRT_2) / 3.0 - FRAC_PI_4 * r * r * r;
    (bar, L * (1.0 - FRAC_PI_4) * r * r + c * min_uv)
}

#[test]
fn the_corner_of_two_end_faces_routes_to_the_built_end() {
    let body = bar(0.5);
    let e = edge_at(&body, p(L / 2.0, 0.0, 0.0));
    let asks = [ask(e, 1.0)];
    let pl = plan(
        &body,
        &asks,
        mm(1e-5),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let near = pl
        .corners()
        .iter()
        .find(|c| (body.vertex(c.vertex()).unwrap().point() - p(0.0, 0.0, 0.0)).length() < 1e-9)
        .unwrap();
    assert_eq!(near.others().len(), 3);
    let route = classify(&body, &pl, &asks, near, &BlendOptions::default());
    assert_eq!(
        route,
        CornerRoute::Built(CornerEvent::End(EndKind::OnEndFace))
    );
    // the near end is two cuts, each by its rail's face, through the diagonal
    let got = faces(
        &body,
        &pl,
        0,
        mm(1e-5),
        NetFit::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let ends: Vec<_> = got.iter().flat_map(BlendFace::ends).collect();
    let cuts = ends
        .iter()
        .find_map(|e| match e {
            FaceEnd::Cuts { edges, cuts, .. } => Some((edges[0], cuts)),
            _ => None,
        })
        .expect("a two-face end");
    assert_eq!(cuts.0, edge_at(&body, p(-0.25 * W, -W / 2.0, -W / 2.0)));
    let s = 1.0 - 1.0 / SQRT_2;
    let crossing = p(-0.5 * s, -s, -s);
    for (k, (_, rib)) in cuts.1.iter().enumerate() {
        let o = rib.over();
        let ends = [rib.curve().point(o.min()), rib.curve().point(o.max())];
        let rail = if k == 0 {
            p(0.0, -1.0, 0.0)
        } else {
            p(0.0, 0.0, -1.0)
        };
        for q in [rail, crossing] {
            assert!(
                ends.iter().any(|x| (*x - q).length() < 1e-9),
                "rib {k} misses {q:?}: {ends:?}"
            );
        }
    }
}

#[test]
fn a_round_ending_on_two_end_faces_removes_the_clipped_corner() {
    for (c, r) in [(0.5, 1.0), (0.25, 2.0), (1.0, 0.5)] {
        let body = bar(c);
        let (bar_vol, removed) = truth(c, r);
        close(vol(&body), bar_vol);
        let e = edge_at(&body, p(L / 2.0, 0.0, 0.0));
        let asks = [ask(e, r)];
        let a = run(&body, &asks).unwrap().done.body;
        let b = run(&body, &asks).unwrap().done.body;
        sound(&a);
        assert_eq!(
            scx_record::encode(&a).unwrap(),
            scx_record::encode(&b).unwrap()
        );
        close(vol(&a), bar_vol - removed);
        // the round joins the bar's seven faces; the diagonal ends where it crosses it
        assert_eq!(a.faces().len(), 8);
        let s = r * (1.0 - 1.0 / SQRT_2);
        let crossing = p(-c * s, -s, -s);
        assert!(a.vertices().any(|v| (v.point() - crossing).length() < 1e-9));
        assert!(
            !a.vertices()
                .any(|v| (v.point() - p(0.0, 0.0, 0.0)).length() < 1e-6)
        );
    }
}

/// What [`Fold`] adds to [`truth`]: to the bar's volume, and to what the round removes.
fn folded_truth(fold: Fold, r: f64) -> (f64, f64) {
    // of the depth `v`: the integrals of 1 and `v`, and of those times the round's width there
    let [bar, round] = [
        |v: f64, _: f64| [v, 0.5 * v * v],
        |v: f64, r: f64| {
            let s = r - v;
            let q = (r * r - s * s).max(0.0).sqrt();
            let under = 0.5 * (s * q + r * r * fmath::asin(s / r));
            [r * v + under, 0.5 * r * v * v + r * under + q * q * q / 3.0]
        },
    ];
    let [upper, lower] = fold.lines();
    let cut = [upper, if fold.stops() { upper } else { lower }];
    let upto = |of: fn(f64, f64) -> [f64; 2], lines: [[f64; 2]; 2], deep: f64| {
        let at = [0.0, fold.deep.min(deep), deep];
        let mut sum = 0.0;
        for (k, [from, by]) in lines.into_iter().enumerate() {
            let ([a0, a1], [b0, b1]) = (of(at[k], r), of(at[k + 1], r));
            sum += from * (b0 - a0) + by * (b1 - a1);
        }
        sum
    };
    (W * upto(bar, [upper, lower], W), upto(round, cut, r))
}

/// The folds, each with the round's radius and the slant of the near end: the lower face going
/// back, both going back, both coming forward, and the lower one coming further forward.
const FOLDS: [(Fold, f64, f64); 5] = [
    (fold(0.15, 0.4, 0.6), 1.0, 0.5),
    (fold(0.15, 0.4, 0.6), 1.9, 0.25),
    (fold(-0.1, 0.4, 0.6), 1.0, 0.5),
    (fold(0.3, 0.4, -0.2), 1.0, 0.5),
    (fold(0.0, 0.4, -0.6), 1.0, 0.5),
];

const fn fold(out: f64, deep: f64, back: f64) -> Fold {
    Fold { out, deep, back }
}

/// The round of `r` on the folded bar builds and takes what it should; its body.
fn folded(fold: Fold, r: f64, c: f64) -> Brep {
    let body = folded_bar(c, fold);
    let ((bar_vol, removed), (more, past)) = (truth(c, r), folded_truth(fold, r));
    close(vol(&body), bar_vol + more);
    let e = edge_at(&body, p(L / 2.0, 0.0, 0.0));
    let made = run(&body, &[ask(e, r)])
        .unwrap_or_else(|e| panic!("{fold:?} {r}: {e:?}"))
        .done
        .body;
    sound(&made);
    close(vol(&made), bar_vol + more - removed - past);
    made
}

/// The end is cut by the upper face down to the fold and by the lower one from there (once
/// refused as a rail leaving its face partway), or by the upper one's plane alone where the
/// lower one comes further forward.
#[test]
fn a_round_deeper_than_its_end_faces_fold_is_cut_by_both_faces() {
    for (fold, r, c) in FOLDS {
        let made = folded(fold, r, c);
        if fold.stops() {
            // the upper one's plane goes on to the front rail
            let at = p(L + fold.out * r / fold.deep, 0.0, -r);
            assert!(
                made.vertices().any(|v| (v.point() - at).length() < 1e-9),
                "{fold:?}"
            );
            continue;
        }
        assert_eq!(made.faces().len(), 9, "{fold:?}");
        // the fold ends on the round, `deep` under the top
        let s = r - fold.deep;
        let at = p(L + fold.out, (r * r - s * s).sqrt() - r, -fold.deep);
        assert!(
            made.vertices().any(|v| (v.point() - at).length() < 1e-9),
            "{fold:?}"
        );
    }
}

/// A stop whose upper face leans forward is that face's own narrow end: the round runs on past it and
/// ends flat where it ends, at the fold, as beside a plain near end (row `PF8133`). Where the near end
/// is on two faces it was refused (`Unrolled`, row `PF12152`).
#[test]
fn a_stop_at_a_leaning_upper_face_ends_flat_at_its_fold() {
    let fold = fold(0.1, 0.4, -0.6);
    for (r, c) in [(1.0, 0.5), (1.9, 0.25)] {
        let body = folded_bar(c, fold);
        let (_, removed) = truth(c, r);
        // past `x = L`: as far as the upper face down to the fold, and `out` from there on
        let flat = Fold { back: 0.0, ..fold };
        assert!(!flat.stops());
        let (_, past) = folded_truth(flat, r);
        let e = edge_at(&body, p(L / 2.0, 0.0, 0.0));
        let made = run(&body, &[ask(e, r)]).unwrap().done.body;
        sound(&made);
        close(vol(&made), vol(&body) - removed - past);
        let at = p(L + fold.out, 0.0, -r);
        assert!(made.vertices().any(|v| (v.point() - at).length() < 1e-9));
    }
}

/// The limit: a fold at or under the round's depth, where the upper face alone cuts it.
#[test]
fn a_round_no_deeper_than_its_end_faces_fold_is_cut_by_the_upper_face() {
    for deep in [1.0 + 1e-3, 1.3] {
        let made = folded(fold(0.15, deep, 0.6), 1.0, 0.5);
        let corner = p(L + 0.15, 0.0, -deep);
        assert!(
            made.vertices()
                .any(|v| (v.point() - corner).length() < 1e-9)
        );
    }
}
