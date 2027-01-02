// Written for solidcorex. Apache-2.0.
//! The pin's `fillet_corner_pole_check` (#36227), on scx's finish and Full check: a box 10 a
//! side with every edge rounded 1, one corner's ball patch damaged.
//!
//! The pin charts a corner's ball with a pole at one of the patch's vertices, and its check
//! asks that a vertex marks the pole. scx turns the ball's axis square to the patch's middle,
//! so neither pole is on the patch ([`the_poles_are_off_the_patch_as_built`]); on another
//! chart a pole at a vertex is marked by a collapsed edge there. The pin's cases are run on
//! the patch as built and on the same patch charted as the pin's ([`pole_at`]).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceId, FinishCause, GeometryCause,
    PcurveWriteError, UseGeom, VertexId,
};
use scx_check::{Class, Findings, Scope, Undecided, Why};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Sphere, Surface};

use crate::sc::{block, mm, round, with_cx};

fn rounded_box() -> Brep {
    let b = block([0.0; 3], [10.0; 3]);
    let edges: Vec<_> = b.edges().map(scx_brep::Edge::id).collect();
    assert_eq!(edges.len(), 12);
    round(&b, &edges, 1.0).unwrap()
}

/// A corner's ball patch: its face, the ball, the direction of the patch's middle from the
/// ball's centre, and its vertices.
struct Corner {
    face: FaceId,
    ball: Sphere,
    middle: Vec3,
    vertices: Vec<(VertexId, Point3)>,
}

impl Corner {
    fn centre(&self) -> Point3 {
        self.ball.frame().origin()
    }
}

fn corners(b: &Brep) -> Vec<Corner> {
    b.faces()
        .filter_map(|f| {
            let Surface::Sphere(ball) = f.surface() else {
                return None;
            };
            let centre = ball.frame().origin();
            let out = centre - Point3::new(5.0, 5.0, 5.0);
            let mut vertices: Vec<_> = f
                .uses()
                .map(|u| (u.start().id(), u.start().point()))
                .collect();
            vertices.dedup_by_key(|v| v.0);
            Some(Corner {
                face: f.id(),
                ball: *ball,
                middle: *out.normalized().unwrap(),
                vertices,
            })
        })
        .collect()
}

/// What the finish or the Full check says of a body.
#[derive(Debug)]
enum Said {
    Finish(FinishCause),
    Check(Findings),
}

impl Said {
    fn is_sound(&self) -> bool {
        matches!(self, Self::Check(r) if r.is_clean() && r.class == Class::Solid)
    }
}

fn said(d: Draft) -> Said {
    match d.finish(&Document::default()) {
        Ok((b, _)) => Said::Check(with_cx(|cx| scx_check::check(&b, cx, Scope::Full).unwrap())),
        Err(e) => Said::Finish(e.cause),
    }
}

/// `b` with `c`'s ball charted with its axis along `z`, the seam away from the patch's middle,
/// and its uses not yet written.
fn charted(b: &Brep, c: &Corner, z: Vec3) -> Draft {
    let away = if z.cross(c.middle).length() > 1e-6 {
        -c.middle
    } else {
        z.cross(Vec3::X)
    };
    let frame = Frame::new(c.centre(), z, away).unwrap();
    let ball = Sphere::new(frame, mm(1.0), c.ball.sense()).unwrap();
    let mut d = b.edit();
    d.face_mut(c.face).unwrap().surface = Surface::Sphere(ball);
    d
}

/// The same body with a pole of `c`'s ball at its vertex `v`, marked by a collapsed edge.
fn pole_at(b: &Brep, c: &Corner, v: (VertexId, Point3)) -> Draft {
    let mut d = charted(b, c, v.1 - c.centre());
    let mark = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v.0, v.0]))
        .unwrap();
    let at = b
        .face(c.face)
        .unwrap()
        .uses()
        .position(|u| u.start().id() == v.0)
        .unwrap();
    let mark = EdgeUse::new(mark, Sense::Forward, UseGeom::Point(Point2::new(0.0, 1.0)));
    d.edit_face(c.face, |rec| rec.loops[0].uses.insert(at, mark))
        .unwrap();
    d.write_pcurves(c.face, &Document::default()).unwrap();
    d
}

fn turned(b: &Brep, f: FaceId, map: &Affine) -> Said {
    let mut d = b.edit();
    let rec = d.face_mut(f).unwrap();
    rec.surface = rec.surface.transformed(map).unwrap().0;
    said(d)
}

/// `b` with vertex `v` moved by `by` along x.
fn vertex_moved(b: &Brep, v: VertexId, by: f64) -> Said {
    let mut d = b.edit();
    d.vertex_mut(v).unwrap().point += Vec3::new(by, 0.0, 0.0);
    said(d)
}

/// Whether `s` is the finish's refusal of `c`'s patch for a trim that ends `gap` off its vertex
/// (half of it or more: the first end the finish asks may lie nearer the turn's axis).
fn leaves_a_vertex(s: &Said, c: &Corner, gap: f64) -> bool {
    matches!(s, Said::Finish(FinishCause::Geometry(GeometryCause::UseEndOffVertex { face, gap: g, .. }))
        if *face == c.face && g.mm() <= gap * (1.0 + 1e-6) && g.mm() >= 0.5 * gap)
}

/// Whether the Full check finds nothing wrong and leaves undecided only trims of `c`'s patch
/// whose gap from their edge is the allowance itself.
fn is_at_the_allowance(s: &Said, c: &Corner) -> bool {
    matches!(s, Said::Check(r) if r.class == Class::Solid
    && r.list.is_empty()
    && !r.undecided.is_empty()
    && r.undecided.iter().all(|u| {
        matches!(u, Undecided::PcurveOffEdge { fin, why: Why::AtAllowance, .. }
            if fin.face == c.face)
    }))
}

/// A body, its name, and the vertex it is damaged at.
type Named = (String, Brep, (VertexId, Point3));

/// The rounded box, one of its corners, and the bodies the damage is done to, each with the
/// vertex it is done at: as built, and with a pole at each of the patch's vertices.
fn sound_bodies() -> (Corner, Vec<Named>) {
    let b = rounded_box();
    let c = corners(&b).swap_remove(0);
    assert_eq!(c.vertices.len(), 3);
    let mut out = vec![("as built".to_owned(), b.clone(), c.vertices[0])];
    for &v in &c.vertices {
        let marked = pole_at(&b, &c, v).finish(&Document::default());
        let marked = marked.map_err(|e| e.cause).unwrap().0;
        out.push((format!("pole at {:?}", v.0), marked, v));
    }
    (c, out)
}

/// The representation difference: the pin's eight patches have a pole at a vertex, scx's have
/// both a quarter turn from the patch's middle, and the patch reaches `acos(1 / sqrt 3)` from
/// it.
#[test]
fn the_poles_are_off_the_patch_as_built() {
    let b = rounded_box();
    let all = corners(&b);
    assert_eq!(all.len(), 8);
    for c in &all {
        for p in c.ball.poles() {
            assert!((p.point - c.centre()).dot(c.middle).abs() <= 1e-12);
        }
        assert_eq!(c.vertices.len(), 3);
        for v in &c.vertices {
            let along = (v.1 - c.centre()).dot(c.middle);
            assert!((along - 1.0 / 3f64.sqrt()).abs() <= 1e-12, "{along}");
        }
    }
}

/// Clean as built, and clean with a pole at a vertex that marks it.
#[test]
fn a_rounded_box_passes() {
    for (name, b, _) in sound_bodies().1 {
        let got = said(b.edit());
        assert!(got.is_sound(), "{name}: {got:?}");
    }
}

/// A pole at a vertex with no collapsed edge to mark it: the trims cannot be written.
#[test]
fn a_pole_at_a_vertex_must_be_marked() {
    let b = rounded_box();
    let c = corners(&b).swap_remove(0);
    for (i, v) in c.vertices.iter().enumerate() {
        let got = charted(&b, &c, v.1 - c.centre()).write_pcurves(c.face, &Document::default());
        assert!(
            matches!(got, Err(PcurveWriteError::PoleNeedsEdge { lp: 0, at, .. }) if at == i),
            "{got:?}"
        );
    }
}

/// The same ball turned so a pole is in the middle of the patch: the loop winds round it, so
/// its trims cannot be written, and with the old ones the finish refuses the patch.
#[test]
fn a_corner_whose_pole_is_inside_the_patch_is_refused() {
    let b = rounded_box();
    let c = corners(&b).swap_remove(0);
    for z in [c.middle, -c.middle] {
        let got = charted(&b, &c, z).write_pcurves(c.face, &Document::default());
        assert!(
            matches!(got, Err(PcurveWriteError::Winds { lp: 0 })),
            "{got:?}"
        );
        let got = said(charted(&b, &c, z));
        assert!(
            leaves_a_vertex(&got, &c, 2.0) || leaves_a_vertex(&got, &c, 1.0),
            "{got:?}"
        );
    }
}

/// A patch moved off its edges by 0.05, and a vertex moved by 0.05: each refused for that gap.
#[test]
fn a_corner_moved_off_its_edges_or_its_vertex_is_refused() {
    let (c, bodies) = sound_bodies();
    let shift = Affine::from_axes(Vec3::X, Vec3::Y, Vec3::Z, Point3::new(0.05, 0.0, 0.0));
    for (name, b, v) in &bodies {
        let got = turned(b, c.face, &shift);
        assert!(leaves_a_vertex(&got, &c, 0.05), "{name}: {got:?}");
        let got = vertex_moved(b, v.0, 0.05);
        assert!(
            matches!(&got, Said::Finish(FinishCause::Geometry(GeometryCause::EdgeEndOffVertex {
                vertex, gap, .. })) if *vertex == v.0 && (gap.mm() - 0.05).abs() <= 1e-12),
            "{name}: {got:?}"
        );
    }
}

/// A vertex moved by the pin's shares of its tolerance (here the resolution) is sound.
#[test]
fn a_vertex_well_within_its_tolerance_of_the_pole_passes() {
    for (name, b, v) in &sound_bodies().1 {
        let zone = b.resolution().zone().mm();
        for share in [0.001, 0.005, 0.02, 0.1] {
            let got = vertex_moved(b, v.0, share * zone);
            assert!(
                got.is_sound(),
                "{name} by {share} of the resolution: {got:?}"
            );
        }
    }
}

/// The patch turned on its own ball under its trims, towards its middle and away. The pin finds
/// 1e-5 sound; in scx that is the trims' allowance itself, so the check leaves it undecided.
#[test]
fn a_corner_turned_past_its_tolerance_is_refused() {
    let (c, bodies) = sound_bodies();
    let mut failures = Vec::new();
    for (name, b, v) in &bodies {
        let axis = (v.1 - c.centre()).cross(c.middle);
        for arc in [1e-7, 1e-6, 5e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1] {
            for way in [1.0, -1.0] {
                let turn = Affine::rotation(c.centre(), axis, way * arc).unwrap();
                let got = turned(b, c.face, &turn);
                let ok = if arc < 1e-5 {
                    got.is_sound()
                } else if arc < 1e-4 {
                    is_at_the_allowance(&got, &c)
                } else {
                    leaves_a_vertex(&got, &c, arc)
                };
                if !ok {
                    failures.push(format!("{name} turned {}: {got:?}", way * arc));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
