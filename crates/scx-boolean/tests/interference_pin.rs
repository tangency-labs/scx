// Written for solidcorex. Apache-2.0.
//! [`interference`] of a pin of ⌀9.8 with the plate, 10 thick, round its bore of ⌀10 (issue 521): apart, touching or
//! sunk in the wall, where no plane parts the two and the depth is the push across the axes that frees the pin. Judged
//! by closed forms in four frames, the plate first and the pin first.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_boolean::{Interference, interference};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, Face, Use, UseGeom};
use scx_curve::{Circle, Circle2, Curve, Curve2, Line};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Bracket, Surface};
use scx_testkit::bodies::made::{Region, Segment, Span, cylinder, extrude};

/// The bore's radius, the pin's, and half the plate's thickness.
const BORE: f64 = 5.0;
const PIN: f64 = 4.9;
const HALF: f64 = 5.0;

/// The coincidence of bodies made to the document's resolution.
const COIN: f64 = 1e-5;

/// The units a straight pin takes at most, the search that finds the overlap among them.
const MOST: u64 = 5_000;

/// The world frame and three turned and moved ones. The origin is the middle of the bore's end.
fn frames() -> [Frame; 4] {
    let f = |o: [f64; 3], z: Vec3, x: Vec3| Frame::new(Point3::from(o), z, x).unwrap();
    [
        Frame::WORLD,
        f([13.0, -7.0, 21.0], Vec3::X, Vec3::Y),
        f(
            [-40.0, 25.0, 8.0],
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(3.0, 0.0, -1.0),
        ),
        f(
            [250.0, 130.0, -90.0],
            Vec3::new(-0.3, 0.8, 0.45),
            Vec3::new(0.9, 0.2, 0.1),
        ),
    ]
}

/// The plate, 40 x 40 x 10, its bore about the frame's `z`.
fn plate(at: &Frame) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let c = 20.0;
    let corners = [p(-c, -c), p(c, -c), p(c, c), p(-c, c)];
    let rect = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let hole = vec![Segment::circle(p(0.0, 0.0), BORE, Sense::Forward)];
    let region = Region::new(rect, vec![hole], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(2.0 * HALF));
    extrude(&region, at, span, &doc).unwrap().body
}

/// The cosine and the sine of `degrees`.
fn turn(degrees: f64) -> (f64, f64) {
    let t = degrees.to_radians();
    (fmath::cos(t), fmath::sin(t))
}

/// The pin, 20 long, its middle in the plate's: moved by `across` along the frame's `x`, then turned by `degrees` about
/// its middle toward the way `way` degrees round from `x`.
fn pin(at: &Frame, across: f64, degrees: f64, way: f64) -> Brep {
    let (x, y, z) = (at.x().as_vec(), at.y().as_vec(), at.z().as_vec());
    let ((cw, sw), (c, s)) = (turn(way), turn(degrees));
    let toward = x * cw + y * sw;
    let axis = z * c + toward * s;
    let side = toward * c - z * s;
    let middle = at.origin() + x * across + z * HALF;
    let base = Frame::new(middle - axis * 10.0, axis, side).unwrap();
    let (r, h) = (Length::from_mm(PIN), Length::from_mm(20.0));
    cylinder(&base, r, h, &Document::default()).unwrap().body
}

fn proved(claim: Claim, off: f64) -> Arc<Recorded> {
    let bound = Length::from_mm(off + 1e-13);
    Arc::new(Recorded {
        acc: Accuracy::new(bound).unwrap(),
        basis: Basis::Certified(Cert {
            claim,
            bound,
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    })
}

/// `body` with the rims, the seam and the vertices of its one cylinder wall stored `off` further from the axis than the
/// wall is, each within its recorded accuracy, and its plane faces trimmed there: an imported body's edges.
fn loose(body: &Brep, off: f64) -> Brep {
    let wall = |f: Face<'_>| match f.surface() {
        Surface::Cylinder(c) => Some((f.id(), *c)),
        _ => None,
    };
    let (wall, c) = body.faces().find_map(wall).unwrap();
    let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
    let (r, e) = (c.radius().mm(), c.radius().mm() + off);
    let out = |p: Point3| {
        let foot = o + z * (p - o).dot(z);
        foot + (p - foot) * (e / r)
    };
    let edges: Vec<_> = body.face(wall).unwrap().uses().map(Use::edge).collect();
    let mut vertices: Vec<_> = edges.iter().map(|e| e.start().id()).collect();
    vertices.extend(edges.iter().map(|e| e.end().id()));
    let mut edges: Vec<_> = edges.iter().map(|e| e.id()).collect();
    vertices.sort_unstable();
    vertices.dedup();
    edges.sort_unstable();
    edges.dedup();
    let faces: Vec<_> = body.faces().map(Face::id).collect();
    let mut d = body.edit();
    for id in vertices {
        let v = d.vertex_mut(id).unwrap();
        v.point = out(v.point);
    }
    for id in &edges {
        let edge = d.edge_mut(*id).unwrap();
        edge.accuracy = Some(proved(Claim::CurveOnSurfaces, off.abs()));
        let EdgeShape::Curve { curve, .. } = &mut edge.shape else {
            panic!("a round wall has no collapsed edge");
        };
        *curve = match &*curve {
            Curve::Circle(k) => {
                Curve::Circle(Circle::new(*k.frame(), Length::from_mm(e), k.sense()).unwrap())
            }
            Curve::Line(l) => Curve::Line(Line::new(out(l.origin()), l.direction()).unwrap()),
            _ => panic!("a round wall's edges are circles and a line"),
        };
    }
    for id in faces {
        let face = d.face_mut(id).unwrap();
        for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if id == wall {
                u.bound = Some(proved(Claim::PcurveOnSurface, off.abs()));
            } else if let UseGeom::Pcurve {
                curve: Curve2::Circle(k),
                ..
            } = &mut u.geom
            {
                *k = Circle2::new(*k.frame(), Length::from_mm(e), k.sense()).unwrap();
            }
        }
    }
    let doc = Document::default();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn run(a: &Brep, b: &Brep, most: u64) -> Interference {
    let doc = Document::default();
    let settings = Settings::new().with_budget(most);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = interference(a, b, &mut cx).unwrap();
    assert_eq!(scratch.overruns(), 0, "an answer within its budget");
    got
}

/// The answer in every frame, the plate first and the pin first.
fn each(across: f64, degrees: f64, way: f64, most: u64, check: impl Fn(Interference)) {
    for at in frames() {
        let (a, b) = (plate(&at), pin(&at, across, degrees, way));
        check(run(&a, &b, most));
        check(run(&b, &a, most));
    }
}

fn holds(b: Bracket, want: f64) {
    assert!(
        b.lower() <= want + 1e-9 && want - 1e-9 <= b.upper(),
        "{b:?} does not hold {want}"
    );
}

fn depth(i: &Interference) -> Bracket {
    match i {
        Interference::Overlap { depth } => *depth,
        other => panic!("not overlapping: {other:?}"),
    }
}

/// The play is 0.1 all round: a hair within it the pin is clear, at it it touches.
#[test]
fn a_pin_within_its_play_is_clear_and_at_it_touches() {
    each(0.099, 0.0, 0.0, MOST, |got| match got {
        Interference::Apart { gap } => holds(gap, 0.001),
        other => panic!("not apart: {other:?}"),
    });
    each(0.1, 0.0, 0.0, MOST, |got| {
        assert!(matches!(got, Interference::Touch { .. }), "{got:?}");
    });
}

/// The depth is what the pin is off past its play, however far: its bracket was `[0, 15]`, the push out of the plate.
#[test]
fn a_pin_past_its_play_is_as_deep_as_it_is_off_past_it() {
    for off in [0.101, 0.15, 1.0] {
        each(off, 0.0, 0.0, MOST, |got| {
            let d = depth(&got);
            holds(d, off - 0.1);
            assert!(d.width() <= 3.0 * COIN, "{off}: {d:?}");
        });
    }
}

/// A pin 6 long that ends inside the bore at both ends, off by 0.15: as deep as one that runs through, whichever body
/// is first.
#[test]
fn a_pin_that_ends_inside_its_bore_is_as_deep_as_one_through_it() {
    for at in frames() {
        let middle = at.origin() + at.x().as_vec() * 0.15 + at.z().as_vec() * 2.0;
        let base = Frame::new(middle, at.z().as_vec(), at.x().as_vec()).unwrap();
        let (r, h) = (Length::from_mm(PIN), Length::from_mm(6.0));
        let short = cylinder(&base, r, h, &Document::default()).unwrap().body;
        let plate = plate(&at);
        for got in [
            run(&plate, &short, 40 * MOST),
            run(&short, &plate, 40 * MOST),
        ] {
            let d = depth(&got);
            holds(d, 0.05);
            assert!(d.width() <= 3.0 * COIN, "{d:?}");
        }
    }
}

/// A plate whose planes are nets round a stored bore, moved or not: the push that frees the pin is as short as with
/// planes. (The lower end is not as high: a point's clearance from a net may be read by the net's box. In a turned frame
/// the search over the nets may end first, and the bracket stays as wide as it was.)
#[test]
fn a_plate_of_nets_gives_the_push_out_of_its_bore() {
    for (i, at) in frames().iter().enumerate() {
        let plate = plate(at);
        let bore = |f: Face<'_>| matches!(f.surface(), Surface::Cylinder(_)).then(|| f.id());
        let bore: Vec<_> = plate.faces().filter_map(bore).collect();
        let nets = scx_bodyq::nurbs_twin(&plate, &bore).unwrap().body;
        let pin = pin(at, 0.15, 0.0, 0.0);
        for got in [run(&nets, &pin, 40 * MOST), run(&pin, &nets, 40 * MOST)] {
            let d = depth(&got);
            holds(d, 0.05);
            assert!(i > 0 || d.upper() <= 0.05 + 3.0 * COIN, "{d:?}");
        }
    }
}

/// Off along the way it leans, the pin is pushed back square to its own axis until its nearer rim is clear.
#[test]
fn a_leaning_pin_past_its_play_is_as_deep_as_its_nearer_rim() {
    for (off, degrees) in [(0.15, 0.25), (0.05, 1.0)] {
        let (c, s) = turn(degrees);
        let want = PIN - ((BORE - off) * c - HALF * s);
        each(off, degrees, 0.0, 4 * MOST, |got| {
            let d = depth(&got);
            holds(d, want);
            assert!(d.width() <= 3.0 * COIN, "{degrees}: {want} {d:?}");
        });
    }
}

/// Leaning across the way it is off, the pin comes free where it touches both rims at once. To first order in the lean
/// its axis is then the play off the bore's at both ends of it, `HALF tan` to either side. The upper end is that push;
/// the lower is how deep one rim lies, which is less.
#[test]
fn a_pin_leaning_across_the_way_it_is_off_is_pushed_clear_of_both_rims() {
    let (c, s) = turn(0.25);
    let (side, play) = (HALF * s / c, BORE - PIN);
    let want = 0.15 - (play * play - side * side).sqrt();
    each(0.15, 0.25, 90.0, 16 * MOST, |got| {
        let d = depth(&got);
        assert!(d.lower() <= want && want <= d.upper(), "{want}: {d:?}");
        assert!(d.upper() - want <= COIN && d.width() <= 0.002, "{d:?}");
    });
}

/// `pin`, 20 long, with its seam bowed out `off` at the middle of its height, within its recorded accuracy: a parabola
/// between its two rims, which stay on the wall.
fn bowed(pin: &Brep, off: f64) -> Brep {
    let (id, start, end) = pin
        .edges()
        .find(|e| e.start().id() != e.end().id())
        .map(|e| (e.id(), e.start().point(), e.end().point()))
        .unwrap();
    let wall = pin.faces().find_map(|f| match f.surface() {
        Surface::Cylinder(c) => Some(c.frame().origin()),
        _ => None,
    });
    let axis = (end - start).normalized().unwrap().as_vec();
    let from = start - wall.unwrap();
    let out = (from - axis * from.dot(axis)) * (1.0 / PIN);
    let mut d = pin.edit();
    let edge = d.edge_mut(id).unwrap();
    edge.accuracy = Some(proved(Claim::CurveOnSurfaces, off));
    let EdgeShape::Curve { curve, interval } = &mut edge.shape else {
        panic!("a seam is a curve");
    };
    let (a, b) = (interval.min(), interval.max());
    let (p, q) = (curve.point(a), curve.point(b));
    let knots = KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
    let points = [p, p.lerp(q, 0.5) + out * (2.0 * off), q].map(|p| [p.x, p.y, p.z]);
    *curve = Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
    ));
    let faces: Vec<_> = pin.faces().map(Face::id).collect();
    for f in faces {
        for u in d
            .face_mut(f)
            .unwrap()
            .loops
            .iter_mut()
            .flat_map(|l| &mut l.uses)
        {
            if u.edge == id {
                u.bound = Some(proved(Claim::PcurveOnSurface, off));
            }
        }
    }
    let doc = Document::default();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The pin's seam bowed out 0.0005 where it is sunk deepest, half way up the plate: the search's nearest point is on
/// the seam, 0.0505 deep, with the pin's wall 0.05 deep behind it.
#[test]
fn a_bowed_seam_s_point_is_not_the_wall_s_depth() {
    let off = 5e-4;
    for at in frames() {
        let (a, b) = (plate(&at), bowed(&pin(&at, 0.15, 0.0, 0.0), off));
        for got in [run(&a, &b, 40 * MOST), run(&b, &a, 40 * MOST)] {
            let d = depth(&got);
            holds(d, 0.05);
            assert!(d.width() <= 2.0 * off + 3.0 * COIN, "{d:?}");
        }
    }
}

/// The seam of the pin's wall, of the bore's or of both, stored 0.0005 off the wall on the side that meets: an edge's
/// point is nearest there, and is as far off the material as its record says. What the lower end counts is less by
/// that, so it is no more than the depth of the walls.
#[test]
fn a_seam_stored_off_its_wall_counts_for_no_depth() {
    let off = 5e-4;
    for at in frames() {
        // (the bore's seam is where the pin's is)
        let (a, b) = (plate(&at), pin(&at, 0.15, 0.0, 0.0));
        for (of_a, of_b) in [
            (0.0, off),
            (0.0, -off),
            (off, 0.0),
            (-off, 0.0),
            (-off, off),
        ] {
            let of = |body: &Brep, off: f64| {
                if off == 0.0 {
                    body.clone()
                } else {
                    loose(body, off)
                }
            };
            let (a, b) = (of(&a, of_a), of(&b, of_b));
            for got in [run(&a, &b, 4 * MOST), run(&b, &a, 4 * MOST)] {
                let d = depth(&got);
                holds(d, 0.05);
                assert!(d.width() <= 2.0 * off + 3.0 * COIN, "{of_a} {of_b}: {d:?}");
            }
        }
    }
}

/// Past 1.134753 degrees the pin is caught at both rims, and no push across the axes frees it.
#[test]
fn a_pin_leaning_too_far_overlaps() {
    each(0.0, 1.2, 0.0, MOST, |got| {
        let d = depth(&got);
        assert!(d.lower() <= d.upper(), "{d:?}");
    });
}

/// A budget that found the overlap and has nothing left to narrow the depth with still gives the answer it gave.
#[test]
fn a_depth_the_budget_cannot_narrow_is_still_answered() {
    let at = Frame::WORLD;
    let (a, b) = (plate(&at), pin(&at, 0.15, 0.0, 0.0));
    let d = depth(&run(&a, &b, 400));
    holds(d, 0.05);
    assert!(d.width() > 1.0, "{d:?}");
}
