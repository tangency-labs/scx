// Written for solidcorex. Apache-2.0.
//! Separate ends (row `PT36`, the pin's `blend_corner::separate_ends` and its `post_foot`
//! tests, ported as truths): a 10 x 10 post on a 50 x 50 x 4 plate, a 5 x 5 opening through
//! the plate whose corner touches the post's at (10, 10, 4), both foot edges blended. Each
//! blend ends on its own cap ([`scx_blend::TurnKind::Apart`]), so the body is the plate and
//! post with the section along the two 10-long foot edges: `s² (1 - pi/4)` for a round of
//! radius `s`, `s²/2` for a chamfer of distance `s`.
//!
//! - built at 2 (round) and 5 (chamfer), in both orders;
//! - asked 6, refused naming 5 (the rim's length), and built at 5;
//! - a boss on the floor across the sweep (at x = 10.5): built at 0.25; from 4.75 up the boss
//!   lies in the foot round's band and stands through its fill (a kept boss, ruled 12-05), so
//!   it builds at 4.75 and 5 and is refused naming 5 at 6, as without the boss; a boss away
//!   from it does not change the answers;
//! - two posts with openings, one rim 3 long: asked 6, refused naming 3 at the short rim's
//!   edge, and built at 3; with equal openings both corners build in one call;
//! - with no opening the turn is the ordinary mitre: `13000 + arms + mitre`, the mitre's
//!   volume the integral of the square of the section's width over the height.
//!
//! Test change: D60 mitre (12-17). (10, 10, 4) is a saddle vertex: the two foot edges and the
//! opening's upright below it are concave, the post's upright and the opening's two rims convex.
//! Two equal chamfers there mitre over the opening's corner (rows `PF5183`, `PF5184`, rulings
//! D58 and D60; the pin builds them flush, docs/12 `chamfers-meeting-at-a-saddle-vertex-not-mitred`),
//! adding [`Kind::mitre`]; rounds still end apart.
//!
//! Test change: D60 mitre (12-17, row `PF5214`): every such pair, including where the size is
//! the rim's length (5 here, 3 at the second post: the piece's foot on the rim's corner, the
//! far wall touching it there), the triangular opening (its slanted wall beside the piece, clear
//! of it) and the post foot turned about z: the gate tests the other faces against the piece
//! itself, no longer against its box, so these mitre too, `+ s^3 / 6` per corner.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, TurnChoice};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Contacts, Undecided};
use scx_curve::Line;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{asin, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const QUARTER: f64 = 1.0 - std::f64::consts::FRAC_PI_4;

#[derive(Clone, Copy, Debug)]
enum Kind {
    Round,
    Chamfer,
}

impl Kind {
    fn ask(self, edges: &[EdgeId], s: f64) -> BlendAsk {
        let l = Length::from_mm(s);
        let (size, section) = match self {
            Self::Round => (Size::Radius(l), Section::Circle),
            Self::Chamfer => (Size::Chamfer(Chamfer::Equal(l)), Section::Chord),
        };
        BlendAsk {
            edges: edges.to_vec(),
            size,
            section,
        }
    }

    /// The section's area at size `s`.
    fn area(self, s: f64) -> f64 {
        match self {
            Self::Round => QUARTER * s * s,
            Self::Chamfer => s * s / 2.0,
        }
    }

    /// What two blends of size `s` on the foot edges add at the saddle vertex (10, 10, 4) over
    /// their flush ends (ruling D60): for chamfers the mitre over the opening's corner. In
    /// `a = x - 10`, `b = y - 10`, `c = z - 4` the chamfer planes are `a + c = s` and
    /// `b + c = s`, the opening upright's `a + b = s`; they meet at `M = (s/2, s/2, s/2)`.
    /// Each chamfer carries on over the tetrahedron of `P`, its cap's feet and `M` (along
    /// x = 10: `(s, 0, 0)`, `(0, 0, s)`, `|det| / 6 = (s^3 / 2) / 6 = s^3 / 12`), two of them
    /// `s^3 / 6`. Rounds end apart: nothing.
    fn mitre(self, s: f64) -> f64 {
        match self {
            Self::Round => 0.0,
            Self::Chamfer => s * s * s / 6.0,
        }
    }
}

fn moved_block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

/// The pin's `post_foot`: the plate and post, with the opening at the post's corner.
pub(crate) fn post_foot(opening: bool) -> Brep {
    let plate = moved_block([0.0; 3], [50.0, 50.0, 4.0]);
    let post = moved_block([0.0, 0.0, 4.0], [10.0, 10.0, 30.0]);
    let joined = combine(&plate, &post, BooleanOp::Union);
    if opening {
        let cut = moved_block([10.0, 10.0, -1.0], [5.0, 5.0, 6.0]);
        combine(&joined, &cut, BooleanOp::Subtract)
    } else {
        joined
    }
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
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

/// The line edge whose segment holds `q`.
fn edge_through(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let (Some(a), Some(z)) = (body.vertex(e.ends()[0]), body.vertex(e.ends()[1])) else {
                return false;
            };
            let (a, z) = (a.point(), z.point());
            let (d, p) = (z - a, q - a);
            let t = p.dot(d) / d.dot(d);
            (0.0..=1.0).contains(&t) && (p - d * t).length() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "edges through {q:?}: {found:?}");
    found[0]
}

pub(crate) fn foot_edges(b: &Brep) -> [EdgeId; 2] {
    [edge_at(b, [10.0, 5.0, 4.0]), edge_at(b, [5.0, 10.0, 4.0])]
}

/// The body built, checked against the contract and for crossing faces, or the refusal.
fn run(b: &Brep, asks: &[BlendAsk]) -> Result<Brep, InsertError> {
    run_turn(b, asks, TurnChoice::default())
}

/// The blend with the turn asked, checked against the contract and for crossing faces; the
/// intersector may leave undecided only two faces that meet along an edge (a round and the
/// ball's torus at their tangent seam): the pairs the room check skips as meeting by
/// construction.
fn run_turn(b: &Brep, asks: &[BlendAsk], turn: TurnChoice) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_budget(1_000_000_000);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    let out = scx_blend::blend_with(b, asks, &opts, &mut cx)?.done.body;
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    let f = scx_check::faces_cross(&out, &mut cx).unwrap();
    assert!(f.list.is_empty(), "{f:?}");
    for u in &f.undecided {
        let Undecided::SsiRefused { a, b, .. } = u else {
            panic!("{u:?}")
        };
        let edges = |x| {
            out.face(x)
                .unwrap()
                .uses()
                .map(|u| u.edge().id())
                .collect::<Vec<_>>()
        };
        let (ea, eb) = (edges(*a), edges(*b));
        assert!(ea.iter().any(|e| eb.contains(e)), "{u:?}");
    }
    Ok(out)
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn assert_vol(b: &Brep, want: f64, what: &str) {
    let got = vol(b);
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} != {want}");
}

fn too_large(e: &InsertError) -> (EdgeId, f64) {
    assert_eq!(e.kind(), ErrorKind::Refused, "{e}");
    match e {
        InsertError::TooLarge { edge, fits, .. } => (*edge, *fits),
        other => panic!("{other}"),
    }
}

fn has_vertex(b: &Brep, q: [f64; 3]) -> bool {
    let q = Point3::new(q[0], q[1], q[2]);
    b.vertices().any(|v| (v.point() - q).length() < 1e-9)
}

const BASE: f64 = 50.0 * 50.0 * 4.0 + 10.0 * 10.0 * 30.0 - 5.0 * 5.0 * 4.0;

#[test]
fn foot_blends_stop_at_a_through_cut_corner() {
    for (kind, s) in [(Kind::Round, 2.0), (Kind::Chamfer, 5.0)] {
        for reverse in [false, true] {
            let b = post_foot(true);
            let mut es = foot_edges(&b);
            if reverse {
                es.reverse();
            }
            let built = run(&b, &[kind.ask(&es, s)]).unwrap();
            // Test change: D60 mitre (PF5214): the chamfer of the rim's length mitres too
            assert_vol(
                &built,
                BASE + 20.0 * kind.area(s) + kind.mitre(s),
                &format!("{kind:?}"),
            );
            // both ends meet the post's upright at the height of the size; the opening's
            // upright below the plate's top and the post's above stay apart
            assert!(has_vertex(&built, [10.0, 10.0, 4.0 + s]), "{kind:?}");
            assert_ne!(
                edge_through(&built, [10.0, 10.0, 2.0]),
                edge_through(&built, [10.0, 10.0, 5.0 + s])
            );
        }
    }
}

/// The z range of the vertices of the faces lying in the plane `axis = 10` (x for 0, y for
/// 1) with x and y in [10, 15]: the opening's wall there, and a cap beside it.
fn on_wall_plane(b: &Brep, axis: usize) -> Vec<[f64; 2]> {
    on_plane(b, axis, 10.0)
}

/// The z range of the vertices of the faces lying in the plane `axis = at` with the other of
/// x and y in [10, 15].
fn on_plane(b: &Brep, axis: usize, at: f64) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    for f in b.faces() {
        let pts: Vec<Point3> = f
            .uses()
            .flat_map(|u| u.edge().ends())
            .filter_map(|v| b.vertex(v).map(scx_brep::Vertex::point))
            .collect();
        let c = |p: &Point3| [p.x, p.y, p.z];
        let flat = pts.iter().all(|p| (c(p)[axis] - at).abs() < 1e-9);
        let across = pts
            .iter()
            .all(|p| (10.0 - 1e-9..=15.0 + 1e-9).contains(&c(p)[1 - axis]));
        if flat && across && !pts.is_empty() {
            let lo = pts.iter().map(|p| p.z).fold(f64::INFINITY, f64::min);
            let hi = pts.iter().map(|p| p.z).fold(f64::NEG_INFINITY, f64::max);
            out.push([lo, hi]);
        }
    }
    out.sort_by(|a, b| a[0].total_cmp(&b[0]));
    out
}

/// The pin blends the two foot edges in two passes, the one earlier in the body's edge list
/// first (`SeparateEndGroups::build`), and builds the second round's cap into the opening's
/// wall flush with it, while at 5, where each floor spoke is the whole rim, the first cap
/// stays a face of its own beside its wall (row `PF993`). scx builds the later round's (the
/// larger edge id's) cap into its wall: the wall then runs from the plate's bottom up to the
/// cap's top, the other cap stands on its wall, and the counts are the pin's, in both orders.
/// (Short of the rim both caps go into their walls, row `PF1018`:
/// [`caps_on_split_spokes_are_both_built_into_their_walls`].) Test change: D60 mitre (row
/// `PF5214`): the chamfer pair at 5 mitres instead, [`chamfers_of_the_rims_length_mitre`].
#[test]
fn the_later_rounds_cap_is_built_into_its_wall() {
    {
        let (kind, s, counts) = (Kind::Round, 5.0, [16, 39, 24]);
        for reverse in [false, true] {
            let b = post_foot(true);
            let mut es = foot_edges(&b);
            // the round along x = 10 caps on y = 10, the one along y = 10 on x = 10
            let later = usize::from(es[0] > es[1]);
            if reverse {
                es.reverse();
            }
            let built = run(&b, &[kind.ask(&es, s)]).unwrap();
            let what = format!("{kind:?} {s} reverse {reverse}");
            assert_vol(&built, BASE + 20.0 * kind.area(s), &what);
            let got = [
                built.faces().len(),
                built.edges().len(),
                built.vertices().count(),
            ];
            assert_eq!(got, counts, "{what}");
            let top = 4.0 + s;
            let near =
                |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).abs() < 1e-9 && (a[1] - b[1]).abs() < 1e-9;
            let grown = on_wall_plane(&built, later);
            assert!(
                grown.len() == 1 && near(grown[0], [0.0, top]),
                "{what}: {grown:?}"
            );
            let apart = on_wall_plane(&built, 1 - later);
            assert!(
                apart.len() == 2 && near(apart[0], [0.0, 4.0]) && near(apart[1], [4.0, top]),
                "{what}: {apart:?}"
            );
        }
    }
}

/// Row `PF5214` (ruling D60): the chamfer pair of the rim's length, 5, mitres like any shorter
/// one. Each cap's foot on the floor is the rim's corner, `(15, 10, 4)` and `(10, 15, 4)`, where
/// the far walls `x = 15` and `y = 15` meet the piece; every corner of the piece (`P`, the feet,
/// `M`) has `x <= 15` and `y <= 15`, so the walls touch it on its boundary and do not enter it.
/// The piece adds `5^3 / 6` ([`Kind::mitre`]) and its top meets at `M = (12.5, 12.5, 6.5)`; the
/// far walls stay whole, from the plate's bottom to its top.
#[test]
fn chamfers_of_the_rims_length_mitre() {
    let near = |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).abs() < 1e-9 && (a[1] - b[1]).abs() < 1e-9;
    for reverse in [false, true] {
        let b = post_foot(true);
        let mut es = foot_edges(&b);
        if reverse {
            es.reverse();
        }
        let built = run(&b, &[Kind::Chamfer.ask(&es, 5.0)]).unwrap();
        let what = format!("reverse {reverse}");
        assert_vol(
            &built,
            BASE + 20.0 * Kind::Chamfer.area(5.0) + Kind::Chamfer.mitre(5.0),
            &what,
        );
        assert!(has_vertex(&built, [12.5, 12.5, 6.5]), "{what}");
        assert!(has_vertex(&built, [10.0, 10.0, 4.0]), "{what}");
        for axis in [0, 1] {
            let wall = on_plane(&built, axis, 15.0);
            assert!(
                wall.len() == 1 && near(wall[0], [0.0, 4.0]),
                "{what}: {wall:?}"
            );
        }
    }
}

#[test]
fn foot_blends_past_the_rim_name_its_length_and_build_at_it() {
    for kind in [Kind::Round, Kind::Chamfer] {
        let b = post_foot(true);
        let es = foot_edges(&b);
        let err = run(&b, &[kind.ask(&es, 6.0)]).unwrap_err();
        let (edge, fits) = too_large(&err);
        assert!(es.contains(&edge), "{kind:?}: {edge:?}");
        assert!((fits - 5.0).abs() <= 1e-9, "{kind:?}: {fits}");
        let built = run(&b, &[kind.ask(&es, fits)]).unwrap();
        // Test change: D60 mitre (PF5214)
        assert_vol(
            &built,
            12_900.0 + 20.0 * kind.area(5.0) + kind.mitre(5.0),
            &format!("{kind:?}"),
        );
    }
}

#[test]
fn foot_blends_name_no_fit_past_a_boss_across_the_sweep() {
    for kind in [Kind::Round, Kind::Chamfer] {
        for (at, across) in [([10.5, 4.0, 4.0], true), ([20.0, 20.0, 4.0], false)] {
            let boss = moved_block(at, [1.0, 2.0, 2.0]);
            let b = combine(&post_foot(true), &boss, BooleanOp::Union);
            let es = foot_edges(&b);
            for asked in [0.25, 4.75, 5.0, 6.0] {
                let what = format!("{kind:?} boss at {at:?}, {asked}");
                let got = run(&b, &[kind.ask(&es, asked)]);
                // Test change: D60 mitre, at 5 (the rim's length) too (PF5214)
                let mitre = kind.mitre(asked);
                if across && (4.75..6.0).contains(&asked) {
                    // the boss lies in the band of the foot round along x = 10 and stands
                    // through its fill (a kept boss; the pin refuses it in its corridor):
                    // the plate, post and strips, and the boss's part above the fill
                    let built = got.unwrap();
                    let under = under_fill(kind, asked, |_| 2.0, 0.5, 1.5);
                    assert_vol(
                        &built,
                        12_904.0 + 20.0 * kind.area(asked) - under + mitre,
                        &what,
                    );
                } else if asked == 6.0 {
                    let (_, fits) = too_large(&got.expect_err(&what));
                    assert!((fits - 5.0).abs() <= 1e-9, "{what}: {fits}");
                } else {
                    // the boss stays apart from the two strips and adds its 4 mm³
                    let built = got.unwrap();
                    assert_vol(&built, 12_904.0 + 20.0 * kind.area(asked) + mitre, &what);
                }
            }
        }
    }
}

/// The fill of the foot round (or chamfer) of size `s` along x = 10 inside a boss on the floor:
/// the integral over `d = x - 10` from `a` to `b` of `width(d)` times the fill's height over
/// the floor, capped at the boss's height 2: `s - sqrt(s^2 - (s - d)^2)` for a round, `s - d`
/// for a chamfer. Simpson's rule on each side of the kink where the fill is 2 high, with
/// `d = c + h sin(phi)` (`c`, `h` the interval's middle and half-width), which takes a disc's
/// chord `width(d) = 2 sqrt(h^2 - (d - c)^2)` to a smooth integrand.
fn under_fill(kind: Kind, s: f64, width: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let height = |d: f64| {
        let h = match kind {
            Kind::Round => s - (s * s - (s - d) * (s - d)).sqrt(),
            Kind::Chamfer => s - d,
        };
        h.clamp(0.0, 2.0)
    };
    let (c, half) = (0.5 * (a + b), 0.5 * (b - a));
    let g = |phi: f64| {
        let d = c + half * sin(phi);
        width(d) * height(d) * half * cos(phi)
    };
    let kink = match kind {
        Kind::Round => s - (s * s - (s - 2.0) * (s - 2.0)).sqrt(),
        Kind::Chamfer => s - 2.0,
    };
    let simpson = |lo: f64, hi: f64| {
        let n = 4000_u32;
        let h = (hi - lo) / f64::from(n);
        let inner: f64 = (1..n)
            .map(|i| g(lo + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        (g(lo) + g(hi) + inner) * h / 3.0
    };
    let (lo, hi) = (-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2);
    let k = (kink - c) / half;
    if k.abs() < 1.0 {
        let m = asin(k);
        simpson(lo, m) + simpson(m, hi)
    } else {
        simpson(lo, hi)
    }
}

/// Two posts, each with an opening at its corner: the second's rim is `rim` long.
fn two_posts(rim: f64) -> (Brep, [EdgeId; 4]) {
    let post = moved_block([40.0, 0.0, 4.0], [10.0, 10.0, 30.0]);
    let cut = moved_block([40.0 - rim, 10.0, -1.0], [rim, 5.0, 6.0]);
    let joined = combine(&post_foot(true), &post, BooleanOp::Union);
    let b = combine(&joined, &cut, BooleanOp::Subtract);
    let es = [
        [10.0, 5.0, 4.0],
        [40.0, 5.0, 4.0],
        [5.0, 10.0, 4.0],
        [45.0, 10.0, 4.0],
    ]
    .map(|q| edge_at(&b, q));
    (b, es)
}

#[test]
fn foot_blends_name_the_shortest_rim_across_two_corners() {
    for kind in [Kind::Round, Kind::Chamfer] {
        let (b, es) = two_posts(3.0);
        let err = run(&b, &[kind.ask(&es, 6.0)]).unwrap_err();
        let (edge, fits) = too_large(&err);
        assert_eq!(edge, es[1], "{kind:?}");
        assert!((fits - 3.0).abs() <= 1e-9, "{kind:?}: {fits}");
        let built = run(&b, &[kind.ask(&es, fits)]).unwrap();
        // Test change: D60 mitre at both posts' corners: the first's rim 5 long, the second's
        // the size, 3 (PF5214)
        assert_vol(
            &built,
            15_840.0 + 40.0 * kind.area(3.0) + 2.0 * kind.mitre(3.0),
            &format!("{kind:?}"),
        );
    }
}

#[test]
fn foot_blends_stop_at_two_corners_in_one_call() {
    for (kind, s) in [(Kind::Round, 2.0), (Kind::Chamfer, 5.0)] {
        let (b, es) = two_posts(5.0);
        let built = run(&b, &[kind.ask(&es, s)]).unwrap();
        let base = 50.0 * 50.0 * 4.0 + 2.0 * (10.0 * 10.0 * 30.0 - 5.0 * 5.0 * 4.0);
        // Test change: D60 mitre at both corners (PF5214)
        assert_vol(
            &built,
            base + 40.0 * kind.area(s) + 2.0 * kind.mitre(s),
            &format!("{kind:?}"),
        );
        for x in [10.0, 40.0] {
            assert!(has_vertex(&built, [x, 10.0, 4.0 + s]), "{kind:?} at {x}");
        }
    }
}

#[test]
fn foot_blends_keep_the_mitre_without_an_opening() {
    // size 1, the mitre asked (the pin's default turn): the arms add 20 sections; the mitre
    // adds the integral over z in [0, 1] of the section's width squared, (1 - z)² for the
    // chamfer and (1 - sqrt(1 - (1 - z)²))² for the round
    for (kind, mitre) in [
        (Kind::Chamfer, 1.0 / 3.0),
        (Kind::Round, 5.0 / 3.0 - std::f64::consts::FRAC_PI_2),
    ] {
        let b = post_foot(false);
        let built = run_turn(&b, &[kind.ask(&foot_edges(&b), 1.0)], TurnChoice::Mitre).unwrap();
        assert_vol(
            &built,
            13_000.0 + 20.0 * kind.area(1.0) + mitre,
            &format!("{kind:?}"),
        );
    }
}

#[test]
fn foot_rounds_swing_on_the_ball_round_the_post_by_default() {
    // the foot's rounds about the post's convex upright edge (row PF505): the ball swings round
    // it on a quarter horn torus, which adds pi / 4 of the mitre's (5/3 - pi/2) (Pappus); the
    // chamfer keeps the mitre
    let b = post_foot(false);
    let built = run(&b, &[Kind::Round.ask(&foot_edges(&b), 1.0)]).unwrap();
    let torus = std::f64::consts::FRAC_PI_4 * (5.0 / 3.0 - std::f64::consts::FRAC_PI_2);
    assert_vol(
        &built,
        13_000.0 + 20.0 * Kind::Round.area(1.0) + torus,
        "Round",
    );
}

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The opening's wall under the rim: the plane `y = 10` face holding `(12.5, 10, 2)`.
fn rim_wall(b: &Brep) -> scx_brep::FaceId {
    b.faces()
        .find(|f| {
            f.bounding_box().is_some_and(|x| {
                x.contains_point(Point3::new(12.5, 10.0, 2.0), 1e-9) && x.y_length() < 1e-3
            })
        })
        .unwrap()
        .id()
}

#[test]
fn foot_blends_name_no_fit_at_a_rim_that_runs_on() {
    // a line x = 13 imprinted on the opening's wall under the rim cuts the opening's rim at (13, 10, 4): the rim
    // beside the round now ends there, and the next edge runs on along the same line to
    // the opening's corner at x = 15. The vertex is no bound on the room (the pin's
    // `support_stops`), so asked 6 no fit is named at 3
    let b = post_foot(true);
    let line = Line::new(Point3::new(13.0, 10.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let cut = scx_boolean::Cut::whole(scx_curve::Curve::Line(line));
    let b = cx_run(|cx| scx_boolean::imprint_curves(&b, rim_wall(&b), &[cut], cx))
        .unwrap()
        .done
        .body;
    assert!(has_vertex(&b, [13.0, 10.0, 4.0]));
    let es = foot_edges(&b);
    for kind in [Kind::Round, Kind::Chamfer] {
        if let Err(InsertError::TooLarge { fits, .. }) = run(&b, &[kind.ask(&es, 6.0)]) {
            assert!((fits - 3.0).abs() > 1e-6, "{kind:?}: named {fits}");
        }
    }
}

/// An upright cylinder of radius `r` on the floor from z = 4 to 6, centred on `(x, y)`.
fn upright_cylinder(x: f64, y: f64, r: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(x, y, 4.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::cylinder(
        &frame,
        Length::from_mm(r),
        Length::from_mm(2.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

#[test]
fn foot_blends_name_no_fit_past_a_cylinder_boss_across_the_sweep() {
    // an upright cylinder boss of radius 0.5 at (11, 5) on the floor: inside the sweep of
    // the round along x = 10 from size 1.5 up (its near side at x = 10.5, its top at z =
    // 6). Its wall and its cap (a plane bounded by a circle) are curved-bounded faces the
    // pin leaves unproven. From 4.75 it lies in the foot round's band and stands through its
    // fill (a kept boss, ruled 12-05): built at 4.75, refused naming 5 at 6 as without it.
    // At 0.25 it is proved off the sweep and the body is the plate, post and boss with the
    // two strips
    let boss = upright_cylinder(11.0, 5.0, 0.5);
    let b = combine(&post_foot(true), &boss, BooleanOp::Union);
    let es = foot_edges(&b);
    let pi = std::f64::consts::PI;
    for kind in [Kind::Round, Kind::Chamfer] {
        for asked in [0.25, 4.75, 6.0] {
            let what = format!("{kind:?} {asked}");
            let got = run(&b, &[kind.ask(&es, asked)]);
            if asked == 6.0 {
                let (_, fits) = too_large(&got.expect_err(&what));
                assert!((fits - 5.0).abs() <= 1e-9, "{what}: {fits}");
            } else if asked > 1.0 {
                let built = got.unwrap();
                let chord = |d: f64| 2.0 * (0.25 - (d - 1.0) * (d - 1.0)).max(0.0).sqrt();
                let under = under_fill(kind, asked, chord, 0.5, 1.5);
                // Test change: D60 mitre
                assert_vol(
                    &built,
                    12_900.0 + pi * 0.5 + 20.0 * kind.area(asked) - under + kind.mitre(asked),
                    &what,
                );
            } else {
                let built = got.unwrap();
                assert_vol(
                    &built,
                    12_900.0 + pi * 0.5 + 20.0 * kind.area(asked) + kind.mitre(asked),
                    &what,
                );
            }
        }
    }
}

#[test]
fn foot_blends_build_beside_a_curved_face_their_box_test_cannot_clear() {
    // a horizontal cylinder of radius 1 along y over 2..8, its axis at x = 12.8, z = 6.8,
    // held on a block x in [12.5, 13.1], z in [4, 6.8] under it. The cylinder's box reaches
    // into the sweep of size 2 (x in [10, 12], z in [4, 6]) past its corner at (12, 6), but
    // the circle passes the corner at 0.8 sqrt(2) > 1 from its axis: its cells prove it off
    // the sweep and both foot blends build. The block takes the circle's strip |x| <= 0.3
    // below the axis: a sqrt(1 - a^2) + asin(a) per unit length, a = 0.3
    let frame = Frame::new(
        Point3::new(12.8, 2.0, 6.8),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl = made::cylinder(
        &frame,
        Length::from_mm(1.0),
        Length::from_mm(6.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let block = moved_block([12.5, 2.0, 4.0], [0.6, 6.0, 2.8]);
    let held = combine(&cyl, &block, BooleanOp::Union);
    let b = combine(&post_foot(true), &held, BooleanOp::Union);
    let es = foot_edges(&b);
    let a: f64 = 0.3;
    let overlap = 6.0 * (a * (1.0 - a * a).sqrt() + asin(a));
    let extra = 6.0 * std::f64::consts::PI + 0.6 * 6.0 * 2.8 - overlap;
    for kind in [Kind::Round, Kind::Chamfer] {
        let built = run(&b, &[kind.ask(&es, 2.0)]).unwrap();
        // Test change: D60 mitre
        assert_vol(
            &built,
            12_900.0 + extra + 20.0 * kind.area(2.0) + kind.mitre(2.0),
            &format!("{kind:?}"),
        );
    }
}

/// The pin's `post_foot_blends_at_a_triangular_opening`: the opening a right triangle with
/// its right angle at the post's corner, its legs along the opening's two walls there.
fn post_foot_triangle() -> Brep {
    use scx_num::vector2d::Point2;
    use scx_testkit::bodies::made::{Region, Segment, Span};
    let doc = Document::default();
    let p = [
        Point2::new(10.0, 10.0),
        Point2::new(15.0, 10.0),
        Point2::new(10.0, 15.0),
    ];
    let sides = (0..3)
        .map(|i| Segment::line(p[i], p[(i + 1) % 3]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(-1.0), Length::from_mm(5.0));
    let cut = made::extrude(&region, &frame, span, &doc).unwrap().body;
    combine(&post_foot(false), &cut, BooleanOp::Subtract)
}

/// Where each floor spoke splits the rim (any size short of 5), the pin builds both caps into
/// their walls (row `PF1018`): the triangular opening, the pin's own test at 4.2, and the
/// square one read from its record, at 2, 3, 4.2 and 4.99, all have both caps in their walls
/// and no vertex where the post's foot met the opening, the walls meeting along one edge
/// from the plate's bottom to the caps' tops. Counts measured with the pin's own build:
/// 15/39/25 for the square, 14/36/23 for the triangle (one wall fewer). The volume is the
/// plate and post less the opening with the section along both 10-long foot edges.
///
/// Test change: D60 mitre (12-17). The square opening's chamfer pair at 4.2 mitres instead
/// ([`Kind::mitre`], `4.2^3 / 6 = 12.348`): the two caps become the mitre's two tetrahedra
/// and its two closing faces through `P`, `M` and the lone feet: two faces, four edges and two
/// vertices more (`P` kept, `M` new; Euler's change 2 - 4 + 2 = 0), 17/43/27 as built. The
/// opening's walls stay whole up to the plate's top (no cap in them) and the opening's upright
/// runs sharp up to `P`. The triangle's pair mitres the same way (row `PF5214`: its slanted
/// wall, `x + y = 25`, stays clear of the piece, `x + y <= 24.2`), 16/40/25 as built.
#[test]
fn caps_on_split_spokes_are_both_built_into_their_walls() {
    let near = |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).abs() < 1e-9 && (a[1] - b[1]).abs() < 1e-9;
    for (triangle, kind, s, counts, mitred) in [
        (false, Kind::Round, 2.0, [15, 39, 25], false),
        (false, Kind::Chamfer, 4.2, [17, 43, 27], true),
        (true, Kind::Chamfer, 4.2, [16, 40, 25], true),
        (true, Kind::Round, 4.2, [14, 36, 23], false),
        (true, Kind::Round, 2.0, [14, 36, 23], false),
    ] {
        for reverse in [false, true] {
            let b = if triangle {
                post_foot_triangle()
            } else {
                post_foot(true)
            };
            let mut es = foot_edges(&b);
            if reverse {
                es.reverse();
            }
            let built = run(&b, &[kind.ask(&es, s)]).unwrap();
            let what = format!("{kind:?} {s} triangle {triangle} reverse {reverse}");
            // the triangle takes half the square's 5 x 5 x 4 from the plate
            let base = if triangle { BASE + 50.0 } else { BASE };
            let mitre = if mitred { kind.mitre(s) } else { 0.0 };
            assert_vol(&built, base + 20.0 * kind.area(s) + mitre, &what);
            let got = [
                built.faces().len(),
                built.edges().len(),
                built.vertices().count(),
            ];
            assert_eq!(got, counts, "{what}");
            // mitred: each wall the opening's own, up to the plate's top
            let top = if mitred { 4.0 } else { 4.0 + s };
            for axis in [0, 1] {
                let wall = on_wall_plane(&built, axis);
                assert!(
                    wall.len() == 1 && near(wall[0], [0.0, top]),
                    "{what}: {wall:?}"
                );
            }
            assert_eq!(has_vertex(&built, [10.0, 10.0, 4.0]), mitred, "{what}");
        }
    }
}

/// `p` turned by `t` radians about the z axis.
fn turned(t: f64, p: [f64; 3]) -> [f64; 3] {
    let (c, s) = (cos(t), sin(t));
    [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]]
}

/// [`post_foot`] with the opening, turned by `t` radians about the z axis.
fn turned_post_foot(t: f64) -> Brep {
    let block = |lo: [f64; 3], size: [f64; 3]| {
        let o = turned(t, lo);
        let frame = Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(cos(t), sin(t), 0.0),
        )
        .unwrap();
        made::block(&frame, size.map(Length::from_mm), &Document::default())
            .unwrap()
            .body
    };
    let plate = block([0.0; 3], [50.0, 50.0, 4.0]);
    let post = block([0.0, 0.0, 4.0], [10.0, 10.0, 30.0]);
    let joined = combine(&plate, &post, BooleanOp::Union);
    combine(
        &joined,
        &block([10.0, 10.0, -1.0], [5.0, 5.0, 6.0]),
        BooleanOp::Subtract,
    )
}

/// The pin's separate ends read the corner's vertices exactly only where every face at
/// them is a plane square to a world axis (its `resolved_vertex`, #21240: one coordinate
/// from each of three cardinal planes); elsewhere it reads placed polygons in a turned
/// frame, and there it fits the turned foot 6e-5 short of the rim (4.99994, and refuses the
/// chamfer of 5; probed 12-05). scx reads every face in the sweep's own frame with the
/// body's tolerances, so the post foot turned 30 degrees about z builds, refuses and fits as
/// the square one does.
#[test]
fn a_turned_post_foot_blends_as_the_square_one() {
    let t = 30.0_f64.to_radians();
    let b = turned_post_foot(t);
    let es = [
        edge_at(&b, turned(t, [10.0, 5.0, 4.0])),
        edge_at(&b, turned(t, [5.0, 10.0, 4.0])),
    ];
    for (kind, s) in [
        (Kind::Round, 2.0),
        (Kind::Chamfer, 2.0),
        (Kind::Chamfer, 5.0),
    ] {
        let built = run(&b, &[kind.ask(&es, s)]).unwrap();
        // Test change: D60 mitre, turned as the square one (PF5214)
        assert_vol(
            &built,
            BASE + 20.0 * kind.area(s) + kind.mitre(s),
            &format!("{kind:?}"),
        );
        assert!(
            has_vertex(&built, turned(t, [10.0, 10.0, 4.0 + s])),
            "{kind:?}"
        );
    }
    for kind in [Kind::Round, Kind::Chamfer] {
        let err = run(&b, &[kind.ask(&es, 6.0)]).unwrap_err();
        let (edge, fits) = too_large(&err);
        assert!(es.contains(&edge), "{kind:?}: {edge:?}");
        assert!((fits - 5.0).abs() <= 1e-9, "{kind:?}: {fits}");
    }
}
