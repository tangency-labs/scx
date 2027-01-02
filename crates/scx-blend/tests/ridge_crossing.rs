// Written for solidcorex. Apache-2.0.
//! Two roof ridges crossing at one height, the eight edges at the crossing rounded (row
//! `PF5994`, the minimal case of Brett's `two_rotated_boxes` report d67d9ad3, `edges` both).
//!
//! Each roof is a prism of the triangle `(-10, 0), (10, 0), (0, 10)` (its two slopes at 45
//! degrees, square at the ridge), 40 long, centred on the origin, its ridge at height 10: the
//! first along x, the second turned `angle` about z. Joined, the ridges cross at `(0, 0, 10)`:
//! four convex half-ridges and, between them, four concave edges where a slope of one roof
//! meets a slope of the other, eight plane faces about the vertex. At 60 degrees (the
//! ridges' directions at `|dot| = 1/2`, as eight of the cubes' ten crossings) the rails of a
//! round cross the rails beside it at different distances along it, so no round ends on its
//! section at the crossings (the pin's convex N x N topology, row `PF5933`): every round is set
//! back past both its crossings and the hole filled by the n-sided patch.
//!
//! **Truth.** Each convex round is a cylinder of radius `r` whose axis lies `r` under both its
//! slopes, each concave round one `r` over both of its: the four supporting planes of each
//! round are known in closed form, so every round's axis, radius and two tangent feet are
//! checked against them independently of the blend.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{
    BlendAsk, BlendOptions, FillError, HoleError, InsertError, SetBack, SetbackError, Size,
    blend_with,
};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{extrude_in, frame, mm, polygon, union, vertex_at, vol, with_cx};

/// A roof of half width and height 10, 40 long, its ridge along `(cos a, sin a, 0)` at height
/// 10 through the z axis.
fn roof(deg: f64) -> Brep {
    roof_at(deg, 0.0, 40.0)
}

/// [`roof`] `long`, moved `x` along the x axis.
fn roof_at(deg: f64, x0: f64, long: f64) -> Brep {
    let a = deg.to_radians();
    let d = [fmath::cos(a), fmath::sin(a), 0.0];
    let x = [-fmath::sin(a), fmath::cos(a), 0.0];
    let f = frame([x0 - 0.5 * long * d[0], -0.5 * long * d[1], 0.0], d, x);
    extrude_in(
        &f,
        polygon(&[[-10.0, 0.0], [10.0, 0.0], [0.0, 10.0]]),
        Vec::new(),
        0.0,
        long,
    )
}

/// The two roofs joined, the second turned `deg` about z.
fn crossed(deg: f64) -> Brep {
    union(&roof(0.0), &roof(deg))
}

/// `edges` of `b` rounded `r` under `proofs`, `setbacks` asked, within `limit` units; and the
/// units charged.
fn round_with(
    b: &Brep,
    edges: &[EdgeId],
    r: f64,
    proofs: Proofs,
    setbacks: Vec<SetBack>,
    limit: Option<u64>,
) -> (Result<Brep, InsertError>, u64) {
    let (out, charged) = blended_with(b, edges, r, proofs, setbacks, limit);
    (out.map(|d| d.done.body), charged)
}

/// [`round_with`], with the report.
fn blended_with(
    b: &Brep,
    edges: &[EdgeId],
    r: f64,
    proofs: Proofs,
    setbacks: Vec<SetBack>,
    limit: Option<u64>,
) -> (Result<scx_blend::Blended, InsertError>, u64) {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    if let Some(limit) = limit {
        settings = settings.with_budget(limit);
    }
    let opts = BlendOptions {
        setbacks,
        ..BlendOptions::default()
    };
    let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(b, &[ask], &opts, &mut cx);
    (out, scratch.charged())
}

/// `edges` of `b` rounded `r` under `proofs`.
fn round_under(b: &Brep, edges: &[EdgeId], r: f64, proofs: Proofs) -> Brep {
    round_with(b, edges, r, proofs, Vec::new(), None)
        .0
        .unwrap_or_else(|e| panic!("{proofs:?}: {e}"))
}

/// The edges at the crossing vertex.
fn at_crossing(b: &Brep) -> Vec<EdgeId> {
    edges_at(b, vertex_at(b, [0.0, 0.0, 10.0]))
}

/// The edges at `v`.
fn edges_at(b: &Brep, v: VertexId) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| e.ends().contains(&v))
        .map(scx_brep::Edge::id)
        .collect()
}

/// The unit normal of a roof slope: the roof turned `deg`, on the side `side` (+1 or -1) of
/// its ridge, pointing out of the roof.
fn slope(deg: f64, side: f64) -> Vec3 {
    let a = deg.to_radians();
    let across = Vec3::new(-fmath::sin(a), fmath::cos(a), 0.0) * side;
    let n = across + Vec3::new(0.0, 0.0, 1.0);
    n * (1.0 / n.length())
}

/// Every cylinder face of `b` against the closed form: the axis `r` from both planes of one
/// of `planes` (each a unit outward normal through the crossing point `(0, 0, 10)`), on the
/// planes' inner side for a convex round, the outer for a concave one, along their line;
/// radius `r`. Returns how many cylinders matched each pair.
fn rounds_match(b: &Brep, r: f64, pairs: &[(Vec3, Vec3, bool)]) -> Vec<usize> {
    let top = Point3::new(0.0, 0.0, 10.0);
    let mut hits = vec![0; pairs.len()];
    for f in b.faces() {
        let Surface::Cylinder(c) = f.surface() else {
            continue;
        };
        assert!(
            (c.radius().mm() - r).abs() <= 1e-9,
            "radius {}",
            c.radius().mm()
        );
        let o = c.frame().origin();
        let z = c.frame().z().as_vec();
        let found = pairs.iter().position(|&(n0, n1, convex)| {
            let s = if convex { -r } else { r };
            // the axis's point and direction against the closed form
            let along = n0.cross(n1);
            let parallel = along.cross(z).length() <= 1e-9 * along.length();
            let d0 = (o - top).dot(n0) - s;
            let d1 = (o - top).dot(n1) - s;
            parallel && d0.abs() <= 1e-9 && d1.abs() <= 1e-9
        });
        let k =
            found.unwrap_or_else(|| panic!("a cylinder about {o:?} along {z:?} rounds no edge"));
        hits[k] += 1;
    }
    hits
}

/// Row `PF5994`: the ridges crossing at 60 degrees, the eight edges at the crossing rounded
/// r 1 under Sample and under Prove: a sound solid (any undecided an unresolved intersection); every round the closed form's cylinder,
/// one face each; less material than the join (the convex rounds take more than the concave
/// ones add, as the join's own convex rounds there do), and the same under both modes.
#[test]
fn two_ridges_crossing_at_sixty_degrees_round_past_their_crossings() {
    let b = crossed(60.0);
    let edges = at_crossing(&b);
    assert_eq!(edges.len(), 8, "the crossing's edges");
    let v0 = vol(&b);
    let mut vols = Vec::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let x = round_under(&b, &edges, 1.0, proofs);
        // sound under the Full check: no finding, one solid; the patch's intersections with
        // its neighbours the checker cannot resolve left undecided (SsiRefused), as
        // `two_rotated_boxes`'s inside rounds are, and nothing else undecided
        let report = with_cx(|cx| scx_check::check(&x, cx, scx_check::Scope::Full).unwrap());
        assert!(
            report.list.is_empty() && report.class == scx_check::Class::Solid,
            "{proofs:?}: {:?}",
            report.list
        );
        for u in &report.undecided {
            assert!(
                matches!(u, scx_check::Undecided::SsiRefused { .. }),
                "{proofs:?}: {u:?}"
            );
        }
        // the round pairs: ridge 1 (0 deg) and ridge 2 (60 deg) convex, the four valleys
        // between a slope of each concave
        let mut pairs = vec![
            (slope(0.0, 1.0), slope(0.0, -1.0), true),
            (slope(60.0, 1.0), slope(60.0, -1.0), true),
        ];
        for s0 in [1.0, -1.0] {
            for s1 in [1.0, -1.0] {
                pairs.push((slope(0.0, s0), slope(60.0, s1), false));
            }
        }
        let hits = rounds_match(&x, 1.0, &pairs);
        assert_eq!(hits, vec![2, 2, 1, 1, 1, 1], "cylinders per round");
        vols.push(vol(&x));
    }
    assert!(vols[0] < v0, "volume {} against the join's {v0}", vols[0]);
    assert!(
        (vols[0] - vols[1]).abs() <= 1e-9 * v0,
        "Sample {} against Prove {}",
        vols[0],
        vols[1]
    );
}

/// The most the room along an edge keeps back at its ends, mm: a thousand times its accuracy
/// (`corner::room`), 0.01 here, with the rounding of the lengths.
const ROOM: f64 = 1e-2 + 1e-9;

/// The least setback along a ridge's half at a 60 degree crossing (r 1): on its slope towards
/// the nearer half of the other ridge, 30 degrees of plan from the valley between, its rail 1
/// (a right angle's) and the valley's `sqrt(3/5)` (normals at `cos = 1/4`) cross at
/// `(e + d cos t) / sin t`, `t` the angle from ridge to valley, `cos t = sqrt(3/5)`.
fn ridge_least() -> f64 {
    let e = 0.6f64.sqrt();
    2.0 * e / 0.4f64.sqrt()
}

/// The stations along unit `a` from `c` of the arcs that end `x`'s rounds between fill and
/// cylinder, on the half ridge along `a` (its axis 1 under the ridge's line, slopes at 45
/// degrees), each arc at one station.
fn ends_along(x: &Brep, c: Point3, a: Vec3) -> Vec<f64> {
    let mut out = Vec::new();
    let axis = c + Vec3::new(0.0, 0.0, -(2.0f64.sqrt()));
    for e in x.edges() {
        let kinds: Vec<bool> = e
            .fins()
            .map(|f| matches!(x.face(f.face).unwrap().surface(), Surface::Nurbs(_)))
            .collect();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if kinds.iter().filter(|k| **k).count() != 1 {
            continue;
        }
        let pts: Vec<Point3> = (0..9)
            .map(|k| {
                curve.point(interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0)
            })
            .collect();
        let s = (pts[0] - c).dot(a);
        if s > 0.0
            && pts.iter().all(|p| {
                let w = *p - axis;
                ((w - a * w.dot(a)).length() - 1.0).abs() <= 1e-7
                    && ((*p - c).dot(a) - s).abs() <= 1e-7
            })
        {
            out.push(s);
        }
    }
    out
}

/// A sound solid under the Full check: no finding, nothing undecided but an intersection.
fn sound(x: &Brep) {
    let report = with_cx(|cx| scx_check::check(x, cx, scx_check::Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == scx_check::Class::Solid,
        "{:?}",
        report.list
    );
}

/// The edge of `b` at `v` running along `a`.
fn edge_along(b: &Brep, v: VertexId, a: Vec3) -> EdgeId {
    let at = b.vertex(v).unwrap().point();
    edges_at(b, v)
        .into_iter()
        .find(|&e| {
            let [s, t] = b.edge(e).unwrap().ends();
            let d = b.vertex(if s == v { t } else { s }).unwrap().point() - at;
            (d * (1.0 / d.length()) - a).length() < 1e-9
        })
        .unwrap()
}

/// A setback asked along one half ridge is the one its round ends at: 5 asked on the half along
/// +x, the others at their default, `max(3/2, least + 1/4)`; one under the least is refused
/// naming the least, and one longer than the half ridge, 20, refused naming the largest it
/// holds, never shortened to it (t2 1221zzTZ).
#[test]
fn an_asked_setback_is_the_one_the_round_ends_at() {
    let b = crossed(60.0);
    let edges = at_crossing(&b);
    let c = Point3::new(0.0, 0.0, 10.0);
    let v = vertex_at(&b, [0.0, 0.0, 10.0]);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let ask = |d: f64| {
        vec![SetBack {
            edge: edge_along(&b, v, x),
            vertex: Some(v),
            distance: mm(d),
        }]
    };
    let built = round_with(&b, &edges, 1.0, Proofs::Sample, ask(5.0), None)
        .0
        .unwrap();
    sound(&built);
    let default = ridge_least() + 0.25;
    for (a, want) in [(x, 5.0), (x * -1.0, default)] {
        let got = ends_along(&built, c, a);
        assert!(!got.is_empty(), "no round ends along {a:?}");
        for s in got {
            assert!((s - want).abs() <= 1e-7, "along {a:?} at {s}, not {want}");
        }
    }
    let short = round_with(
        &b,
        &edges,
        1.0,
        Proofs::Sample,
        ask(ridge_least() - 0.1),
        None,
    )
    .0;
    match short {
        Err(InsertError::Fill {
            cause: FillError::Hole(HoleError::Setback(SetbackError::TooShort { least, .. })),
            ..
        }) => assert!(
            (least.mm() - ridge_least()).abs() <= 1e-7,
            "least {}",
            least.mm()
        ),
        other => panic!("{:?}", other.map(|_| ())),
    }
    let long = round_with(&b, &edges, 1.0, Proofs::Sample, ask(20.5), None).0;
    match long {
        Err(InsertError::Fill {
            cause: FillError::Hole(HoleError::Setback(SetbackError::TooLong { edge, largest })),
            ..
        }) => {
            assert_eq!(edge, edge_along(&b, v, x));
            assert!(
                (0.0..=ROOM).contains(&(20.0 - largest.mm())),
                "largest {}",
                largest.mm()
            );
        }
        other => panic!("{:?}", other.map(|_| ())),
    }
}

/// Two crossings on one ridge, 30 apart, the rounds at both. With 5 asked at one end of the
/// ridge between them the two claims fit and both fills build. 12 asked there fits too, but the
/// patch it makes is not proved tangent: refused by that name. With an eighth more asked than
/// the other end's default leaves, that end's least alone would leave room and its default does
/// not: refused as too long, the largest what the default leaves (t2 1221zzRT, zzTZ).
#[test]
fn claims_from_both_ends_of_a_ridge_are_held_together() {
    let long = roof_at(0.0, 0.0, 80.0);
    let b = union(
        &union(&long, &roof_at(60.0, -15.0, 40.0)),
        &roof_at(60.0, 15.0, 40.0),
    );
    let [v, w] = [-15.0, 15.0].map(|x| vertex_at(&b, [x, 0.0, 10.0]));
    let ridge = edge_along(&b, v, Vec3::new(1.0, 0.0, 0.0));
    assert!(b.edge(ridge).unwrap().ends().contains(&w), "one ridge");
    let mut edges = edges_at(&b, v);
    edges.extend(edges_at(&b, w).into_iter().filter(|&e| e != ridge));
    assert_eq!(edges.len(), 15, "the edges at the crossings");
    let run = |at: VertexId, d: f64| {
        let ask = SetBack {
            edge: ridge,
            vertex: Some(at),
            distance: mm(d),
        };
        round_with(&b, &edges, 1.0, Proofs::Sample, vec![ask], None).0
    };
    let default = ridge_least() + 0.25;
    let built = run(v, 5.0).unwrap();
    sound(&built);
    let mut got = ends_along(
        &built,
        Point3::new(-15.0, 0.0, 10.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    got.sort_by(f64::total_cmp);
    got.dedup_by(|a, b| (*a - *b).abs() <= 1e-7);
    // the asked end, the far end's default, and the far crossing's other half
    for want in [5.0, 30.0 - default] {
        assert!(
            got.iter().any(|s| (s - want).abs() <= 1e-7),
            "no round ends at {want}: {got:?}"
        );
    }
    // 12 fits the ridge (15 to its middle) and is refused for the patch, by name: a side so much
    // longer than its neighbours leaves its joins past the G1 angle or not proved within it
    match run(v, 12.0) {
        Err(InsertError::Fill {
            cause: FillError::ConvexNxNNotG1 { vertex },
            ..
        }) => assert_eq!(vertex, v),
        other => panic!("{:?}", other.map(|_| ())),
    }
    // over long by a hair or by far, and asked at either end: the asked end's limit is named,
    // and it is one the ridge holds (not refused as too long, whatever its patch)
    let mut named = Vec::new();
    for (at, asked) in [
        (v, 30.0 - (default - 0.125)),
        (v, 29.0),
        (w, 30.0 - (default - 0.125)),
        (w, 29.0),
    ] {
        match run(at, asked) {
            Err(InsertError::Fill {
                cause: FillError::Hole(HoleError::Setback(SetbackError::TooLong { edge, largest })),
                ..
            }) => {
                assert_eq!(edge, ridge);
                let slack = 30.0 - default - largest.mm();
                assert!(
                    (0.0..=ROOM).contains(&slack),
                    "asked {asked}: largest {} against {}",
                    largest.mm(),
                    30.0 - default
                );
                named.push((at, largest.mm()));
            }
            other => panic!("{:?}", other.map(|_| ())),
        }
    }
    for (at, d) in named {
        let r = run(at, d - 1e-6);
        assert!(
            !matches!(
                r,
                Err(InsertError::Fill {
                    cause: FillError::Hole(HoleError::Setback(_)),
                    ..
                })
            ),
            "the limit named, {d}, is refused: {:?}",
            r.map(|_| ())
        );
    }
}

/// A budget spent anywhere in the operation says it was spent, never a defect or another
/// refusal (t2 1221zzTZ).
#[test]
fn a_spent_budget_is_said_wherever_it_runs_out() {
    let b = crossed(60.0);
    let edges = at_crossing(&b);
    let (built, used) = round_with(&b, &edges, 1.0, Proofs::Sample, Vec::new(), None);
    assert!(built.is_ok());
    for k in 0..12 {
        let limit = used * k / 12;
        let e = round_with(&b, &edges, 1.0, Proofs::Sample, Vec::new(), Some(limit))
            .0
            .unwrap_err();
        assert_eq!(
            e.kind(),
            scx_num::error::ErrorKind::Exhausted,
            "{limit} of {used}: {e}"
        );
    }
}

/// Row `PF7557`: the four half ridges alone rounded, the four valleys between them sharp, each
/// fading out into the corner. The fill's patch at a valley's end is narrow where the ridges
/// cross at a small angle, and at 30, 60 and 70 degrees folded before this row. At 75 the corner
/// is made as before (the switch is [`the_corner_s_law_changes_with_one_measured_jump`]'s): a
/// square lead's part across the valley is 3.9 times the middle's distance from it there, 4.7 at
/// 70. Every point sampled looks out of the body: its normal is within a right angle of the sum
/// of the valley's two outward normals, read here from the slopes. The Full check finds nothing
/// and leaves no fold open; the face pairs whose intersection it refused stay undecided.
#[test]
fn a_sharp_valley_fades_out_between_rounded_ridges_without_a_fold() {
    use scx_nurbs::Approach;
    let top = Point3::new(0.0, 0.0, 10.0);
    for deg in [30.0, 60.0, 70.0, 75.0] {
        let b = crossed(deg);
        let ridges = half_ridges(&b);
        assert_eq!(ridges.len(), 4, "{deg}");
        let x = round_under(&b, &ridges, 1.0, Proofs::Sample);
        // one Full check: it is most of the test's time
        let report = with_cx(|cx| scx_check::check(&x, cx, scx_check::Scope::Full).unwrap());
        assert!(
            report.list.is_empty() && report.class == scx_check::Class::Solid,
            "{deg}: {:?}",
            report.list
        );
        for u in &report.undecided {
            assert!(
                matches!(u, scx_check::Undecided::SsiRefused { .. }),
                "{deg}: {u:?}"
            );
        }
        let slopes = [
            slope(0.0, 1.0),
            slope(0.0, -1.0),
            slope(deg, 1.0),
            slope(deg, -1.0),
        ];
        let mut narrow = 0;
        for f in x.faces() {
            let s = f.surface();
            let Surface::Nurbs(_) = s else { continue };
            let [tip] = scx_surface::flat_corners(s)[..] else {
                continue;
            };
            narrow += 1;
            // the valley's two slopes: the planes its end lies on
            let on: Vec<Vec3> = slopes
                .iter()
                .copied()
                .filter(|n| (tip - top).dot(*n).abs() < 1e-9)
                .collect();
            assert_eq!(on.len(), 2, "{deg}: {tip:?}");
            let out = on[0] + on[1];
            let looks: Vec<f64> = (1..60)
                .flat_map(|i| (1..60).map(move |j| (i, j)))
                .map(|(i, j)| {
                    let uv = Point2::new(f64::from(i) / 60.0, f64::from(j) / 60.0);
                    let n = s.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
                    n.dot(out)
                })
                .collect();
            assert!(
                looks.iter().all(|d| *d > 0.0) || looks.iter().all(|d| *d < 0.0),
                "{deg}: the patch at {tip:?} turns back"
            );
        }
        assert_eq!(narrow, 4, "{deg}: a narrow patch at each valley");
    }
}

/// The four half ridges of [`crossed`] roofs.
fn half_ridges(b: &Brep) -> Vec<EdgeId> {
    at_crossing(b)
        .into_iter()
        .filter(|&e| {
            let [s, t] = b.edge(e).unwrap().ends();
            let d = b.vertex(s).unwrap().point() - b.vertex(t).unwrap().point();
            d.z.abs() < 1e-9
        })
        .collect()
}

/// The farthest two bodies' NURBS faces, taken in order, stand apart at one parameter.
fn apart(a: &Brep, b: &Brep) -> f64 {
    let nets = |x: &Brep| -> Vec<Surface> {
        x.faces()
            .map(|f| f.surface().clone())
            .filter(|s| matches!(s, Surface::Nurbs(_)))
            .collect()
    };
    let (a, b) = (nets(a), nets(b));
    assert_eq!(a.len(), b.len());
    let mut most = 0.0_f64;
    for (s, t) in a.iter().zip(&b) {
        for i in 0..=32 {
            for j in 0..=32 {
                let uv = Point2::new(f64::from(i) / 32.0, f64::from(j) / 32.0);
                most = most.max((s.point(uv) - t.point(uv)).length());
            }
        }
    }
    most
}

/// Row `PF7557`: the corner's law changes at one angle, and its shape jumps there. The ridges
/// rounded 1, the angle halved in on from 74 and 74.25 degrees until both sides are 1e-7 apart: the
/// law of 70 degrees on one side, that of 75 on the other. What is left between the two bodies is
/// the jump, the farthest two patches stand apart at one parameter: 0.0351 mm, measured by this
/// test's first run, no bound derived. A copy moved and turned, one mirrored (the loop runs the
/// other way) and one with its edges picked in reverse change at the same angle by as much.
#[test]
fn the_corner_s_law_changes_with_one_measured_jump() {
    let moved = Affine::translation(Vec3::new(100.0, -200.0, 50.0))
        * Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let mirrored = Affine::reflection(Point3::new(10.0, 0.0, 0.0), Vec3::X).unwrap();
    let mut got = Vec::new();
    for (what, map, reversed) in [
        ("as drawn", None, false),
        ("moved", Some(moved), false),
        ("mirrored", Some(mirrored), false),
        ("picked in reverse", None, true),
    ] {
        let made = |deg: f64| {
            let b = crossed(deg);
            let mut ridges = half_ridges(&b);
            if reversed {
                ridges.reverse();
            }
            let Some(map) = &map else {
                return round_under(&b, &ridges, 1.0, Proofs::Sample);
            };
            let mut d = b.edit();
            d.transform(map, &Document::default()).unwrap();
            let c = d.finish(&Document::default()).unwrap().0;
            // the ridges are the same edges: from the crossing's image to their far ends'
            let ends = |b: &Brep, e: EdgeId| {
                let [s, t] = b.edge(e).unwrap().ends();
                [s, t].map(|v| b.vertex(v).unwrap().point())
            };
            for &e in &ridges {
                let (from, to) = (ends(&b, e), ends(&c, e));
                for p in from.map(|p| map.apply(p)) {
                    assert!(to.iter().any(|q| (*q - p).length() < 1e-9), "{what}: {e:?}");
                }
            }
            round_under(&c, &ridges, 1.0, Proofs::Sample)
        };
        let (mut lo, mut hi) = ((74.0, made(74.0)), (74.25, made(74.25)));
        while hi.0 - lo.0 > 1e-7 {
            let mid = 0.5 * (lo.0 + hi.0);
            let x = made(mid);
            if apart(&lo.1, &x) < apart(&x, &hi.1) {
                lo = (mid, x);
            } else {
                hi = (mid, x);
            }
        }
        let jump = apart(&lo.1, &hi.1);
        println!(
            "{what}: {} {} jump {jump}, volume {}",
            lo.0,
            hi.0,
            vol(&hi.1) - vol(&lo.1)
        );
        got.push((what, lo.0, jump));
    }
    for (what, at, jump) in got {
        assert!((at - 74.143_760_5).abs() <= 1e-6, "{what}: at {at}");
        assert!((jump - 0.035_114_354).abs() <= 1e-6, "{what}: jump {jump}");
    }
}

/// A budget that runs out in the crossing test of the new faces is said (row `PF8245`): at each
/// limit asked, up to what the round spends with none, it is refused as spent, or built owing the proof
/// on the walls it grew, never built without either. Where only the last reading, whether the round keeps
/// its contacts, ran short, the crossing test is done, and a warning says what was not read. At 4347 units a pair of the round itself is
/// lost, which no debt stood for: it was built there, and is refused. The round's own spend is enough
/// for it: a pair's share is the same whatever is left (row PF13345).
#[test]
fn a_budget_spent_in_the_crossing_test_is_said_at_every_limit() {
    let b = crossed(60.0);
    let edges = at_crossing(&b);
    let owes = |b: &Brep| {
        scx_brep::op::deferred(b)
            .iter()
            .any(|(_, owed)| *owed == scx_num::cert::Owed::CrossPairs)
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let ask = |limit| blended_with(&b, &edges, 1.0, proofs, Vec::new(), limit);
        let unread = |d: &scx_blend::Blended| {
            let mut warnings = d.done.report.warnings.iter();
            warnings.any(|w| w.kind == scx_brep::op::WarningKind::BlendContactsUnread)
        };
        let (built, used) = ask(None);
        let built = built.unwrap();
        assert!(!owes(&built.done.body) && !unread(&built), "{proofs:?}");
        assert!(used > 4347, "{proofs:?}: {used}");
        // every limit about the first and in the last readings, and one in 17 between
        let near = |limit: u64| limit < 4347 + 32 || limit + 64 >= used;
        for limit in (4347..used).filter(|&l| near(l) || l % 17 == 0) {
            match ask(Some(limit)).0 {
                Ok(out) => {
                    assert!(limit > 4347, "{proofs:?}: built at {limit}");
                    let said = owes(&out.done.body) || unread(&out);
                    assert!(said, "{proofs:?}, {limit} of {used}: built, not said");
                }
                Err(e) => assert_eq!(
                    e.kind(),
                    scx_num::error::ErrorKind::Exhausted,
                    "{proofs:?}, {limit} of {used}: {e}"
                ),
            }
        }
        let (ample, spent) = ask(Some(used));
        let ample = ample.unwrap();
        assert!(
            !owes(&ample.done.body) && !unread(&ample),
            "{proofs:?}: on {used}"
        );
        assert_eq!(spent, used, "{proofs:?}");
    }
}
