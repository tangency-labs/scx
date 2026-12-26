// Written for solidcorex. Apache-2.0.
//! A round along the foot of a valley whose two walls end on end faces split below the foot (row
//! PF7944). In mm: the block over `x` in `[-8, 8]`, `y` in `[-10, 10]` from `z = -10` up to
//! `z = m max(y, 0)`, its faces parted along `y = 0`, so each end is two faces of one plane that
//! share the edge running down from the foot's end. The round fills the valley: its section ends
//! on the end faces above that edge, which runs on up to it.
//!
//! Truth: the walls open by `pi` less `a = atan m`, so a round of radius `r` adds
//! `r^2 (tan(a / 2) - a / 2)` a unit of length to the block's `16 (200 + 50 m)`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeMap;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_check::{Class, Contacts, Scope};
use scx_curve::{Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{atan, sin, tan};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_stitch::{Want, stitch};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

type P = [f64; 3];

/// The bilinear net on the corners `a`, `b`, `c`, `d` in turn round it.
fn net([a, b, c, d]: [P; 4]) -> Brep {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(k(), k(), Net::new(2, 2, vec![a, d, b, c]).unwrap(), None).unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The solid of nets on `quads`.
fn nets(quads: &[[P; 4]]) -> Brep {
    let sheets: Vec<Brep> = quads.iter().map(|&q| net(q)).collect();
    let sheets: Vec<&Brep> = sheets.iter().collect();
    stitch(
        &sheets,
        Want::Solid,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .done
    .body
}

/// The solid of planes on `quads`, all seen from outside of `(0, 0, -5)`.
fn planes(quads: &[[P; 4]]) -> Brep {
    let doc = Document::default();
    let mut draft = Draft::new();
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let region = draft.add_region(true).unwrap();
    let solid = draft.add_shell(ShellRecord::new(region)).unwrap();
    let mut verts: Vec<(Point3, VertexId)> = Vec::new();
    let mut edges: BTreeMap<(usize, usize), EdgeId> = BTreeMap::new();
    for quad in quads {
        let mut q = quad.map(|[x, y, z]| Point3::new(x, y, z));
        if (q[1] - q[0])
            .cross(q[3] - q[0])
            .dot(q[0] - Point3::new(0.0, 0.0, -5.0))
            < 0.0
        {
            q.reverse();
        }
        let at = q.map(|p| {
            verts
                .iter()
                .position(|v| (v.0 - p).length() < 1e-9)
                .unwrap_or_else(|| {
                    verts.push((p, draft.add_vertex(VertexRecord::new(p)).unwrap()));
                    verts.len() - 1
                })
        });
        let uses = (0..4).map(|k| (at[k], at[(k + 1) % 4])).map(|(a, b)| {
            let (lo, hi) = (a.min(b), a.max(b));
            let edge = *edges.entry((lo, hi)).or_insert_with(|| {
                let line = Line::new(verts[lo].0, verts[hi].0 - verts[lo].0).unwrap();
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(line),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                draft
                    .add_edge(EdgeGeom::new(shape, [verts[lo].1, verts[hi].1]))
                    .unwrap()
            });
            (
                edge,
                if a < b {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
            )
        });
        let uses: Vec<_> = uses.collect();
        let normal = (q[1] - q[0]).cross(q[3] - q[0]);
        let surface = Surface::Plane(Plane::new(Frame::new(q[0], normal, q[1] - q[0]).unwrap()));
        let records = draft.exact_loops(&surface, &[uses], &doc).unwrap();
        draft
            .add_face(FaceRecord::new(surface, [outside, solid], records))
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// The block's faces, parted across x at `cuts` as well.
fn block(cuts: &[f64], m: f64) -> Vec<[P; 4]> {
    let top = |x: f64, y: f64| [x, y, y.max(0.0) * m];
    let low = |x: f64, y: f64| [x, y, -10.0];
    let mut quads = Vec::new();
    for w in cuts.windows(2) {
        let (a, b) = (w[0], w[1]);
        for (s, t) in [(-10.0, 0.0), (0.0, 10.0)] {
            quads.push([top(a, s), top(b, s), top(b, t), top(a, t)]);
            quads.push([low(a, s), low(b, s), low(b, t), low(a, t)]);
        }
        for y in [-10.0, 10.0] {
            quads.push([top(a, y), top(b, y), low(b, y), low(a, y)]);
        }
    }
    for x in [cuts[0], cuts[cuts.len() - 1]] {
        for (s, t) in [(-10.0, 0.0), (0.0, 10.0)] {
            quads.push([top(x, s), top(x, t), low(x, t), low(x, s)]);
        }
    }
    quads
}

fn foot(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            e.ends().iter().all(|v| {
                let p: Point3 = body.vertex(*v).unwrap().point();
                p.y.abs() + p.z.abs() < 1e-9
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn run(body: &Brep, size: Size, section: Section, proofs: Proofs) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: foot(body),
        size,
        section,
    }];
    blend(body, &asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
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

/// The body passes the check as a solid.
fn sound(b: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// Each block, as planes and as nets and in both modes, with `size` along its foot: a solid of
/// the volume the block's and `adds(a)` a unit more, its faces, edges and vertices `one` where the
/// foot is one edge, and where it is two `two`, as planes and as nets. No vertex is left on the
/// edge that runs on up to the fill.
fn each(
    size: impl Fn(f64) -> Size,
    section: Section,
    adds: impl Fn(f64, f64) -> f64,
    two: [[usize; 3]; 2],
) {
    let one = [11, 25, 16];
    let mut wrong = Vec::new();
    for m in [0.5_f64, 1.5] {
        for (cuts, counts) in [(&[-8.0, 8.0][..], [one, one]), (&[-8.0, 0.0, 8.0], two)] {
            let quads = block(cuts, m);
            let forms = [("planes", planes(&quads)), ("nets", nets(&quads))];
            for ((form, body), counts) in forms.iter().zip(counts) {
                for (r, proofs) in [
                    (1.0, Proofs::Prove),
                    (1.0, Proofs::Sample),
                    (2.0, Proofs::Prove),
                    (2.0, Proofs::Sample),
                ] {
                    let name = format!("{form} m {m} parts {} {r} {proofs:?}", cuts.len() - 1);
                    let done = match run(body, size(r), section, proofs) {
                        Ok(b) => b.done.body,
                        Err(e) => {
                            wrong.push(format!("{name}: {e:?}"));
                            continue;
                        }
                    };
                    sound(&done);
                    let want = 16.0 * (200.0 + 50.0 * m + adds(atan(m), r));
                    let off = vol(&done) - want;
                    let got = [
                        done.faces().count(),
                        done.edges().count(),
                        done.vertices().count(),
                    ];
                    if off.abs() > 1e-9 || got != counts {
                        wrong.push(format!("{name}: off {off:e}, {got:?}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The two parts of a wall that is one plane become one face, as solidcore's; two nets stay two.
#[test]
fn a_round_along_a_valley_ends_on_split_end_faces() {
    each(
        |r| Size::Radius(Length::from_mm(r)),
        Section::Circle,
        |a, r| r * r * (tan(a / 2.0) - a / 2.0),
        [[15, 34, 21], [18, 39, 23]],
    );
}

/// A chamfer of setback `d` fills the triangle of the two setbacks, `d^2 sin(a) / 2`.
#[test]
fn a_chamfer_along_a_valley_ends_on_split_end_faces() {
    each(
        |d| Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        Section::Chord,
        |a, d| 0.5 * d * d * sin(a),
        [[17, 38, 23], [18, 39, 23]],
    );
}
