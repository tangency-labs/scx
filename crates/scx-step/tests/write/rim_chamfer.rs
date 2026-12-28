// Written for solidcorex (docs/research/88-pin-port-inventory.md, PF5146). Apache-2.0.
//! The equal chamfer on a bore: as made, and as a held chord on a blend net (#1699).

use super::*;
use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::EdgeShape;
use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Circle2, Curve, Curve2, Line2};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame2, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs_surface::ParamAxis;
use scx_surface::blend::{Blend, NetFit, Section, Side, Size as Law, Support};
use scx_surface::{BlendSurface, Cylinder, Plane, Procedural, Surface};

fn clean(body: &Brep, class: Class) {
    let report = run(|cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, class);
    assert!(report.list.is_empty(), "{:?}", report.list);
}

/// Check the actual surface referenced by the face, independently of any recognition
/// on import. The bore opens upwards, from r = 5 at z = 9 to r = 6 at z = 10.
fn cone(ex: &Exchange, face: u64) {
    let f = get(ex, face);
    assert_eq!(f.name(), "ADVANCED_FACE");
    assert_eq!(f.params()[3].as_bool(), Some(false));
    let c = get(ex, rid(&f.params()[2]));
    assert_eq!(c.name(), "CONICAL_SURFACE");
    let p = c.params();
    let (origin, axis, _) = placement(ex, rid(&p[1]));
    close(origin[0], 20.0, 1e-12);
    close(origin[1], 20.0, 1e-12);
    close(axis[2], 1.0, 1e-12);
    close(p[2].as_f64().unwrap() + 9.0 - origin[2], 5.0, 1e-12);
    close(p[3].as_f64().unwrap(), PI / 4.0, 1e-12);
}

#[test]
fn the_plate_with_a_one_mm_chamfer_keeps_the_cone_and_the_volume() {
    let plate = block([0.0; 3], [40.0, 40.0, 10.0]);
    let hole = run(|cx| scx_make::cylinder(&at([20.0, 20.0, -1.0]), mm(5.0), mm(12.0), cx))
        .unwrap()
        .body;
    let cut = run(|cx| boolean(&plate, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let edges: Vec<_> = cut
        .edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let p = curve.point(interval.mid());
            ((p.z - 10.0).abs() < 1e-9 && (fmath::hypot(p.x - 20.0, p.y - 20.0) - 5.0).abs() < 1e-9)
                .then_some(e.id())
        })
        .collect();
    assert!(!edges.is_empty());
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    };
    let body = run(|cx| blend_with(&cut, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body;
    // The square sections of the plane and cylinder are straight: the ordinary
    // operation can already put the cone on the face.
    let native: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cone(_)))
        .collect();
    assert_eq!(native.len(), 1);
    let w = written(&body, "plate");
    let id = w.faces[0][0]
        .iter()
        .find(|f| f.0 == native[0].id())
        .unwrap()
        .1;
    let (ex, read) = read_back(&w.into_parts().0.text);
    cone(&ex, id);
    assert!(read.unbuilt.is_empty());
    let [one] = &read.built[..] else {
        panic!("expected one plate")
    };
    let back = &one.body;
    assert_eq!(
        back.faces()
            .filter(|f| matches!(f.surface(), Surface::Cone(_)))
            .count(),
        1
    );
    clean(back, Class::Solid);
    // The removed right triangle has area 1/2 and its centroid runs at radius 5 + 1/3.
    let volume = 16_000.0 - PI * (250.0 + 16.0 / 3.0);
    close(measure(&body).0, volume, 1e-9);
    close(measure(back).0, volume, 1e-9);
}

/// The same rim as a stored blend, independently of the operation's analytic shortcut.
/// Its spine runs at r = 6, z = 9. The feet are on the top and the reversed bore.
fn band(section: Section) -> Procedural {
    let plane = Surface::Plane(Plane::new(at([20.0, 20.0, 10.0])));
    let bore =
        Surface::Cylinder(Cylinder::new(at([20.0, 20.0, 0.0]), mm(5.0), Sense::Reversed).unwrap());
    let top = Curve2::Circle(Circle2::new(Frame2::WORLD, mm(6.0), Sense::Forward).unwrap());
    let wall = Curve2::Line(Line2::new(Point2::new(0.0, -9.0), Vec2::new(5.0, 0.0)).unwrap());
    let spine = Curve::Circle(Circle::new(at([20.0, 20.0, 9.0]), mm(6.0), Sense::Forward).unwrap());
    let size = if section == Section::Chord {
        Law::Setbacks([mm(1.0); 2])
    } else {
        Law::Constant(mm(1.0))
    };
    let blend = Blend::new(
        [
            Support::new(Arc::new(plane), Side::Back, top),
            Support::new(Arc::new(bore), Side::Back, wall),
        ],
        spine,
        size,
        section,
    )
    .unwrap();
    let net = blend
        .to_nurbs(
            Extent1d::new(0.0, 0.5).unwrap(),
            1e-7,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    Procedural::new(BlendSurface::from(net)).unwrap()
}

fn sheet(band: &Procedural) -> Brep {
    let s = Surface::Procedural(Arc::new(band.clone()));
    let net = band.net();
    let loops = box_loops(&net.domain()).unwrap();
    iso_sheet(&s, net, loops, true, &mut Budget::unlimited(), doc())
        .unwrap()
        .0
}

#[test]
fn a_held_chord_writes_its_proved_cone_and_charges_the_rim_once() {
    let body = sheet(&band(Section::Chord));
    let face = body.faces().next().unwrap();
    let Some((Surface::Cone(_), bound)) = run(|cx| scx_blend::kept(face, cx)) else {
        panic!("expected the net to be proved on its cone");
    };
    assert!(bound.mm() > 0.0);
    let zone = body.resolution().zone().mm();
    let rim = face
        .rim_accuracy()
        .map_or(zone, |a| a.length().mm().max(zone));
    let expected = scx_num::interval::round_up(rim + bound.mm());
    for how in [ContextUncertainty::Resolution, ContextUncertainty::Loosest] {
        let options = WriteOptions::default().stating(how);
        let bodies = [Body::new("one", &body), Body::new("two", &body)];
        let w = run(|cx| write_bodies("bands", &bodies, &options, cx)).unwrap();
        assert_eq!(w.uncertainty, expected);
        let ids = [w.faces[0][0][0].1, w.faces[0][1][0].1];
        for id in ids {
            assert!(
                w.accuracies
                    .iter()
                    .any(|a| a.entity == id && a.accuracy == expected)
            );
        }
        let (ex, read) = read_back(&w.into_parts().0.text);
        for id in ids {
            cone(&ex, id);
        }
        assert_eq!(
            read.read.bodies[0].context.uncertainty,
            Uncertainty::Stated(expected)
        );
        assert!(read.unbuilt.is_empty(), "{:?}", read.unbuilt);
        assert_eq!(read.built.len(), 2);
        for one in &read.built {
            assert!(matches!(
                one.body.faces().next().unwrap().surface(),
                Surface::Cone(_)
            ));
            clean(&one.body, Class::Sheet);
        }
    }
}

#[test]
fn a_wrong_side_cone_and_a_round_stay_splines() {
    // Reversing just one parameter leaves the candidate cone but defeats the normal check.
    let reversed = band(Section::Chord).reversed(ParamAxis::V).0;
    for (p, candidate) in [(reversed, true), (band(Section::Circle), false)] {
        let scx_surface::Definition::Blend(b) = p.definition() else {
            panic!()
        };
        assert_eq!(matches!(b.kept(), Some(Surface::Cone(_))), candidate);
        let body = sheet(&p);
        assert!(run(|cx| scx_blend::kept(body.faces().next().unwrap(), cx)).is_none());
        let w = written(&body, "net");
        assert_eq!(w.uncertainty, doc().resolution().zone().mm());
        let id = w.faces[0][0][0].1;
        let ex = parse(&w.into_parts().0.text).unwrap().exchange;
        let surface = get(&ex, rid(&get(&ex, id).params()[2]));
        assert!(surface.has("B_SPLINE_SURFACE_WITH_KNOTS"));
    }
}
