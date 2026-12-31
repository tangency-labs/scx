// Written for solidcorex. Apache-2.0.
//! Two solids a known gap apart (PF6524): faces of shells apart that share no vertex touch
//! where the distance between them, each closed and trimmed, is within the pair's
//! coincidence allowance, and nowhere else. Every body is built directly, two made solids in
//! one record, so no operation decides the gap; the gap of each is its construction's.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeId, FaceRecord, RegionId, ShellRecord, VertexId};
use scx_check::{Finding, Findings, Scope, Undecided};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

/// The zone, and so the allowance (less the rounding of the places).
const A: f64 = 1e-5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn upright(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// How [`beside`] writes the solids' faces.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Form {
    /// On their own surfaces.
    Own,
    /// Each on its surface's exact net.
    Net,
    /// As [`Form::Net`], a curved face's rims kept ([`twin`]).
    Twin,
}

/// The solids as one body, each its own solid region with its own two shells; a vertex of a later solid at a point of an earlier one's is that vertex where `share`.
fn beside(solids: &[Brep], form: Form, share: bool) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let mut at: Vec<(Point3, VertexId)> = Vec::new();
    for b in solids {
        let front = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let region = d.add_region(true).unwrap();
        let back = d.add_shell(ShellRecord::new(region)).unwrap();
        let mut vs = BTreeMap::new();
        for v in b.vertices() {
            let held = at.iter().find(|x| share && x.0 == v.point()).map(|x| x.1);
            let id = held.unwrap_or_else(|| d.add_vertex(v.record().clone()).unwrap());
            at.push((v.point(), id));
            vs.insert(v.id(), id);
        }
        let mut es = BTreeMap::new();
        for e in b.edges() {
            let mut g = e.geometry().clone();
            g.ends = g.ends.map(|v| vs[&v]);
            es.insert(e.id(), d.add_edge(g).unwrap());
        }
        for f in b.faces() {
            let on = match f.surface() {
                s if form != Form::Net => s.clone(),
                s => Surface::Nurbs(Arc::new(s.to_nurbs(&f.uv_box().unwrap()).unwrap())),
            };
            let loops: Vec<Vec<(EdgeId, Sense)>> = f
                .record()
                .loops
                .iter()
                .map(|l| l.uses.iter().map(|u| (es[&u.edge], u.sense)).collect())
                .collect();
            let loops = d.exact_loops(&on, &loops, &doc).unwrap();
            d.add_face(FaceRecord::new(on, [front, back], loops))
                .unwrap();
        }
    }
    let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    if form == Form::Twin { twin(&b) } else { b }
}

fn full(b: &Brep, proofs: Proofs) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Full).unwrap()
}

fn block_on(f: &Frame, size: [f64; 3]) -> Brep {
    made::block(f, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    block_on(&upright(lo), size)
}

/// A 10 x 10 x 1 plate whose top is at height 0.
fn base() -> Brep {
    block([0.0, 0.0, -1.0], [10.0, 10.0, 1.0])
}

/// A block of side 2 whose corner over (5, 5) at height `z` is its lowest point: its diagonal
/// upright.
fn block_on_corner(z: f64) -> Brep {
    let up = 1.0 / 3.0f64.sqrt();
    // an orthonormal triad with every axis leaning up the same
    let (a, b) = (1.0 / 2.0f64.sqrt(), 1.0 / 6.0f64.sqrt());
    block_on(
        &frame([5.0, 5.0, z], [0.0, -2.0 * b, up], [a, b, up]),
        [2.0; 3],
    )
}

fn ball(o: [f64; 3], r: f64) -> Brep {
    made::sphere(&upright(o), mm(r), &Document::default())
        .unwrap()
        .body
}

fn cylinder(f: &Frame, r: f64, len: f64) -> Brep {
    made::cylinder(f, mm(r), mm(len), &Document::default())
        .unwrap()
        .body
}

/// A cylinder lying along `y` with its axis at height `z`.
fn rod(z: f64, r: f64) -> Brep {
    cylinder(
        &frame([5.0, 2.0, z], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        r,
        5.0,
    )
}

/// The plate of [`base`] raised by 1, with a hole of radius 2 through its middle.
fn holed() -> Brep {
    let hole = made::Hole {
        centre: [5.0, 5.0],
        radius: 2.0,
    };
    made::plate(
        &upright([0.0; 3]),
        [10.0, 10.0],
        mm(1.0),
        &[hole],
        &Document::default(),
    )
    .unwrap()
    .body
}

/// `body` with every face on its surface's exact net over the face's uv box, in the same uv, so
/// the pcurves hold: the way to a curved face's net, whose rims [`beside`] cannot write as
/// lines.
fn twin(body: &Brep) -> Brep {
    // a box's end a rounding off a pole's
    let snap = |x: f64, to: f64| if (x - to).abs() < 1e-12 { to } else { x };
    let swaps: Vec<_> = body
        .faces()
        .map(|f| {
            let b = f.uv_box().unwrap();
            let over = Extent2d::from_bounds(
                snap(b.x_interval().min(), 0.0),
                snap(b.y_interval().min(), 0.0),
                b.x_interval().max(),
                b.y_interval().max(),
            )
            .unwrap();
            let net = f.surface().to_nurbs(&over).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(net)))
        })
        .collect();
    let mut d = body.clone().into_draft();
    for (id, s) in swaps {
        d.face_mut(id).unwrap().surface = s;
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A pair of solids the distance `g` apart.
type Pair = fn(f64) -> [Brep; 2];

/// The shapes whose nearest places at a gap of exactly the resolution are rims that neither a plane beside
/// the faces nor their radii part: no finding there, but left undecided (PF10945).
/// Owed (PF11148): a proof that such a rim stands the resolution off, by the rim's own distance in closed form.
const UNTOLD: [&str; 3] = [
    "ball on a hole's rim",
    "rod in its bore, all round",
    "two corners in a hole",
];

/// What the body says at each gap, against the truth: a touch where the gap is under the
/// resolution, none at it (Brett's D190, PF10945) nor past it, nothing left open. Both orders of the solids. The lines that
/// are wrong.
fn wrong(name: &str, make: Pair, form: Form, gaps: &[f64]) -> Vec<String> {
    let mut out = Vec::new();
    for &k in gaps {
        for turned in [false, true] {
            let mut two = make(k * A);
            if turned {
                two.reverse();
            }
            let b = beside(&two, form, false);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let f = full(&b, proofs);
                let (touches, open) = read(&f);
                // What the search is left with at the resolution itself it may not tell under Prove.
                let tie = k == 1.0 && proofs == Proofs::Prove && UNTOLD.contains(&name);
                if (touches > 0) != (k < 1.0) || !(open.is_empty() || tie) {
                    out.push(format!(
                        "{name} {form:?} at {k} (turned {turned}, {proofs:?}): {touches} touches, \
                         open {open:?}, work {}",
                        f.spent.work
                    ));
                }
            }
        }
    }
    out
}

/// The radius of the rod about the line through `o` along `d` (a unit vector) that stands `g`
/// off the torus of radii `major` and `minor` about `z` at the origin: the least distance from
/// the torus's centre circle to the line, less `minor` and `g`. That least has no closed form;
/// it is found over the circle's angle, by samples and then thirds.
fn rod_beside_torus(o: [f64; 3], d: [f64; 3], [major, minor]: [f64; 2], g: f64) -> f64 {
    let off = |t: f64| {
        let p = [major * cos(t) - o[0], major * sin(t) - o[1], -o[2]];
        let along = p[0] * d[0] + p[1] * d[1] + p[2] * d[2];
        let q = [0, 1, 2].map(|i| p[i] - along * d[i]);
        (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt()
    };
    let step = core::f64::consts::TAU / 4096.0;
    let near = (0..4096)
        .map(|i| f64::from(i) * step)
        .min_by(|a, b| off(*a).total_cmp(&off(*b)))
        .unwrap();
    let (mut lo, mut hi) = (near - step, near + step);
    for _ in 0..80 {
        let third = (hi - lo) / 3.0;
        if off(lo + third) < off(hi - third) {
            hi -= third;
        } else {
            lo += third;
        }
    }
    off(0.5 * (lo + hi)) - minor - g
}

fn read(f: &Findings) -> (usize, Vec<String>) {
    let touches = |x: &&Finding| matches!(x, Finding::ShellsTouch { .. });
    let open = f.undecided.iter().filter_map(|x| match x {
        Undecided::ShellsTouch { a, b, why, .. } => Some(format!("{a:?} {b:?} {why:?}")),
        _ => None,
    });
    (f.list.iter().filter(touches).count(), open.collect())
}

/// The gaps asked, in allowances: one of exactly the allowance is a gap that stays.
const GAPS: [f64; 8] = [0.0, 0.5, 0.99, 1.0, 1.05, 1.5, 2.0, 3.0];

fn right(rows: &[(&str, Pair)], forms: &[Form], gaps: &[f64]) {
    let mut bad = Vec::new();
    for &(name, make) in rows {
        for &form in forms {
            bad.extend(wrong(name, make, form, gaps));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

fn unit(lo: [f64; 3]) -> Brep {
    block(lo, [1.0; 3])
}

/// Flat faces: each contact is an overlap, a corner, or an edge. Diagonal gaps are shared
/// equally by the axes they cross.
#[test]
fn blocks_touch_by_their_distance() {
    let rows: [(&str, Pair); 6] = [
        ("block over block", |g| [base(), unit([4.0, 4.0, g])]),
        ("flush sides", |g| {
            [unit([0.0; 3]), unit([1.0 + g, 0.0, 0.0])]
        }),
        ("edges diagonal", |g| {
            let s = 1.0 + g / 2.0f64.sqrt();
            [unit([0.0; 3]), unit([s, s, 0.0])]
        }),
        ("corners diagonal", |g| {
            let s = 1.0 + g / 3.0f64.sqrt();
            [unit([0.0; 3]), unit([s, s, s])]
        }),
        ("corner over face", |g| [base(), block_on_corner(g)]),
        ("tilted 45 degrees, low edge over a face", |g| {
            let s = 0.5f64.sqrt();
            [
                base(),
                block_on(&frame([5.0, 3.0, g], [-s, 0.0, s], [s, 0.0, s]), [2.0; 3]),
            ]
        }),
    ];
    right(&rows, &[Form::Own, Form::Net], &GAPS);
}

/// A block tilted by one degree, its low edge along a face: decided a hundredth of the allowance
/// to either side of it, and at the allowance itself by the plate's own normal, where no search can place the
/// distance on one side (PF10945; it was a touch or left undecided).
#[test]
fn a_block_tilted_one_degree_over_a_face_touches_by_its_distance() {
    let tilted: Pair = |g| {
        let t = 1.0f64.to_radians();
        let (s, c) = (sin(t), cos(t));
        [
            base(),
            block_on(&frame([3.0, 3.0, g], [-s, 0.0, c], [c, 0.0, s]), [2.0; 3]),
        ]
    };
    let forms = [Form::Own, Form::Net];
    right(&[("tilted 1 degree", tilted)], &forms, &GAPS);
}

/// A rod lying under a slab, its caps' charts turned about its axis: a cap's rim is the part of
/// it nearest the slab whichever way its `u` and `v` lie, so the turned rod costs about what the
/// straight one does, not cells of the gap's size all along the rim (18 000 pairs of them).
#[test]
fn a_rod_turned_about_its_axis_touches_by_its_distance() {
    fn under(psi: f64, g: f64) -> [Brep; 2] {
        let (s, c) = (sin(psi), cos(psi));
        let along = frame([5.0, 10.0, 8.0 - g], [1.0, 0.0, 0.0], [0.0, -s, c]);
        [
            cylinder(&along, 2.0, 10.0),
            block([0.0, 0.0, 10.0], [20.0, 20.0, 1.0]),
        ]
    }
    let rows: [(&str, Pair); 3] = [
        ("straight", |g| under(0.0, g)),
        ("a quarter", |g| under(core::f64::consts::FRAC_PI_2, g)),
        ("37 degrees", |g| under(0.645_771_823_237_902, g)),
    ];
    right(&rows, &[Form::Own], &GAPS);
    let work = |psi: f64| {
        let f = full(
            &beside(&under(psi, 2.0 * A), Form::Own, false),
            Proofs::Prove,
        );
        f.spent.work
    };
    let (straight, turned) = (work(0.0), work(0.645_771_823_237_902));
    assert!(turned <= 2 * straight, "{turned} against {straight}");
}

/// A torus about the axis of what it nears: the gap is the same all round a circle, where no
/// pair of points stands out for the search to close on.
#[test]
fn a_torus_about_a_shared_axis_touches_by_its_distance() {
    fn torus(z: f64, big: f64, small: f64) -> Brep {
        let f = upright([5.0, 5.0, z]);
        made::torus(&f, mm(big), mm(small), &Document::default())
            .unwrap()
            .body
    }
    let rows: [(&str, Pair); 4] = [
        ("on a slab", |g| [base(), torus(1.0 + g, 3.0, 1.0)]),
        ("round a rod", |g| {
            let rod = cylinder(&upright([5.0, 5.0, -3.0]), 2.0 - g, 6.0);
            [rod, torus(0.0, 3.0, 1.0)]
        }),
        ("on a torus", |g| {
            [torus(0.0, 3.0, 1.0), torus(2.0 + g, 3.0, 1.0)]
        }),
        ("round a ball", |g| {
            [ball([5.0, 5.0, 0.0], 2.0 - g), torus(0.0, 3.0, 1.0)]
        }),
    ];
    let gaps = [0.0, 0.5, 0.99, 1.01, 1.5, 3.0, 100.0];
    right(&rows, &[Form::Own], &gaps);
}

/// Curved faces with a common normal at the gap inside both, or all along a line or band.
#[test]
fn round_faces_touch_by_their_distance() {
    let rows: [(&str, Pair); 6] = [
        ("two balls", |g| {
            [ball([0.0; 3], 10.0), ball([20.0 + g, 0.0, 0.0], 10.0)]
        }),
        ("rod over a face", |g| [base(), rod(2.0 + g, 2.0)]),
        ("rod beside a side face", |g| {
            [
                block([-5.0, 0.0, -1.0], [8.0 - g, 10.0, 5.0]),
                rod(2.0, 2.0),
            ]
        }),
        ("rods end to end", |g| {
            [
                cylinder(&upright([0.0; 3]), 2.0, 5.0),
                cylinder(&upright([0.0, 0.0, 5.0 + g]), 2.0, 5.0),
            ]
        }),
        ("rod in its bore, all round", |g| {
            [holed(), cylinder(&upright([5.0, 5.0, -1.0]), 2.0 - g, 3.0)]
        }),
        ("rods crossed", |g| {
            [
                rod(0.0, 2.0),
                cylinder(
                    &frame([0.0, 5.0, 3.0 + g], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                    1.0,
                    10.0,
                ),
            ]
        }),
    ];
    right(&rows, &[Form::Own], &GAPS);
}

/// The same truth where both faces are nets, curved: one common normal inside both, or a line
/// of them.
#[test]
fn curved_nets_touch_by_their_distance() {
    let rows: [(&str, Pair); 3] = [
        ("two balls", |g| {
            [ball([0.0; 3], 10.0), ball([20.0 + g, 0.0, 0.0], 10.0)]
        }),
        ("rod over a face", |g| [base(), rod(2.0 + g, 2.0)]),
        ("rods crossed", |g| {
            [
                rod(0.0, 2.0),
                cylinder(
                    &frame([0.0, 5.0, 3.0 + g], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                    1.0,
                    10.0,
                ),
            ]
        }),
    ];
    right(&rows, &[Form::Twin], &[0.5, 0.99, 1.05, 1.5, 3.0]);
}

/// A torus and a rod askew over it: one common normal inside both faces, on neither's
/// symmetry, whose place and length no closed form gives.
#[test]
fn a_rod_askew_over_a_torus_touches_by_its_distance() {
    let row: (&str, Pair) = ("rod askew over a torus", |g| {
        let doc = Document::default();
        let torus = made::torus(&upright([0.0; 3]), mm(6.0), mm(1.5), &doc)
            .unwrap()
            .body;
        let n = (0.09f64 + 0.81 + 0.01).sqrt();
        let d = [0.3 / n, 0.9 / n, 0.1 / n];
        let (o, side) = ([5.0, 0.5, 4.0], (0.09f64 + 0.81).sqrt());
        let r = rod_beside_torus(o, d, [6.0, 1.5], g);
        let foot = [0, 1, 2].map(|i| o[i] - 8.0 * d[i]);
        let f = frame(foot, d, [-0.9 / side, 0.3 / side, 0.0]);
        [torus, cylinder(&f, r, 16.0)]
    });
    // (the rod's radius is a rounding off: no gap of exactly the allowance)
    right(&[row], &[Form::Own, Form::Twin], &[0.5, 0.99, 1.05, 1.5]);
}

/// Two edges whose faces' planes meet up to 1.41 allowances from each: past the allowance they
/// do not touch, though the line where the planes meet is within it of both faces.
#[test]
fn edges_just_past_the_allowance_do_not_touch() {
    for (k, touch) in [(0.999, true), (1.001, false), (1.1, false), (1.4, false)] {
        let s = 1.0 + k * A / 2.0f64.sqrt();
        let b = beside(&[unit([0.0; 3]), unit([s, s, 0.0])], Form::Own, false);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (touches, open) = read(&full(&b, proofs));
            assert_eq!(touches > 0, touch, "{k} {proofs:?}");
            assert!(open.is_empty(), "{k} {proofs:?}: {open:?}");
        }
    }
}

/// The witness is a point of the lower face, the first solid's, and within the allowance of
/// the second solid, both by closed form.
#[test]
fn a_witness_lies_on_the_lower_face_within_the_allowance_of_the_other() {
    // how far a point is outside a block standing on its low corner, and off a ball's skin
    let off_block = |p: Point3, lo: [f64; 3], hi: [f64; 3]| {
        let out = |x: f64, i: usize| (lo[i] - x).max(x - hi[i]).max(0.0);
        let q = [out(p.x, 0), out(p.y, 1), out(p.z, 2)];
        (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt()
    };
    let off_ball = |p: Point3, x: f64, r: f64| {
        (((p.x - x) * (p.x - x) + p.y * p.y + p.z * p.z).sqrt() - r).abs()
    };
    let round = 1e-12;
    for k in [0.5, 0.99] {
        let g = k * A;
        let s = 1.0 + g / 3.0f64.sqrt();
        let corners = beside(&[unit([0.0; 3]), unit([s; 3])], Form::Own, false);
        let balls = [ball([0.0; 3], 10.0), ball([20.0 + g, 0.0, 0.0], 10.0)];
        let balls = beside(&balls, Form::Own, false);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let at = |b: &Brep| -> Vec<Point3> {
                let f = full(b, proofs);
                let of = |x: &Finding| match x {
                    Finding::ShellsTouch { witness, .. } => Some(*witness),
                    _ => None,
                };
                f.list.iter().filter_map(of).collect()
            };
            let (c, r) = (at(&corners), at(&balls));
            assert!(!c.is_empty() && !r.is_empty(), "{k} {proofs:?}");
            for p in c {
                assert!(off_block(p, [0.0; 3], [1.0; 3]) <= round, "{k}: {p:?}");
                assert!(
                    off_block(p, [s; 3], [s + 1.0; 3]) <= A + round,
                    "{k}: {p:?}"
                );
            }
            for p in r {
                assert!(off_ball(p, 0.0, 10.0) <= round, "{k}: {p:?}");
                assert!(off_ball(p, 20.0 + g, 10.0) <= A + round, "{k}: {p:?}");
            }
        }
    }
}

/// A face against a hole's rim, a corner over an apex, and a hole wall with two near corners.
#[test]
fn rims_and_apexes_touch_by_their_distance() {
    let rows: [(&str, Pair); 3] = [
        // the ball of radius 3 rests on the rim of radius 2, all round it
        ("ball on a hole's rim", |g| {
            let up = ((3.0 + g) * (3.0 + g) - 4.0).sqrt();
            [holed(), ball([5.0, 5.0, 1.0 + up], 3.0)]
        }),
        // every point round the apex is as near
        ("corner over a cone's apex", |g| {
            let cone = made::cone(
                &upright([5.0, 5.0, -3.0]),
                [mm(2.0), mm(0.0)],
                mm(3.0),
                &Document::default(),
            )
            .unwrap()
            .body;
            [cone, block_on_corner(g)]
        }),
        // a bar's side whose two edges are both near the wall, the second 3 A further off (a
        // corner `e` less out to the side is `e / 4` nearer the axis)
        ("two corners in a hole", |g| {
            let near = ((2.0 - g) * (2.0 - g) - 0.25).sqrt();
            let size = [2.0 * near - 0.1, 1.0 - 12.0 * A, 3.0];
            [holed(), block([5.1 - near, 4.5, -1.0], size)]
        }),
    ];
    right(&rows, &[Form::Own], &GAPS);
}

/// Two half-ball bowls rim over rim: the round outsides, and the flat rims, are apart by the
/// gap all round (PF6524's own case, a ball less a strip just under two allowances wide, whose
/// two halves were read as touching).
#[test]
fn bowls_rim_over_rim_touch_by_their_distance() {
    let row: (&str, Pair) = ("bowls", |g| {
        let doc = Document::default();
        [1.0, -1.0].map(|up| {
            let f = frame([0.0, 0.0, -0.5 * up * g], [0.0, 0.0, up], [1.0, 0.0, 0.0]);
            made::bowl(&f, mm(8.0), mm(10.0), &doc).unwrap().body
        })
    });
    right(
        &[row],
        &[Form::Own],
        &[0.5, 0.99, 1.05, 1.5, 1.98, 1.99, 3.0],
    );
}

/// Two blocks that share the vertex where their corners meet hold their contact there: no
/// touch, as before PF6524. The same two with a vertex each do touch.
#[test]
fn a_shared_vertex_holds_its_contact() {
    let two = || [unit([0.0; 3]), unit([1.0; 3])];
    for (share, touch) in [(true, false), (false, true)] {
        let f = full(&beside(&two(), Form::Own, share), Proofs::Prove);
        let (touches, open) = read(&f);
        assert_eq!(touches > 0, touch, "shared {share}: {:?}", f.list);
        assert!(open.is_empty(), "shared {share}: {open:?}");
    }
}
