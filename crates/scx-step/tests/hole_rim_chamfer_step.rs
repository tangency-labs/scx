// Written for solidcorex. Apache-2.0.
//! A hole's rim chamfered by its wall's height and a little more, over a round of that same
//! radius (row `PF5548`), written to STEP and read back. The chamfer's faces end on the floor,
//! where the row they end at stands still beside the round: the file holds the part of each
//! above the floor, and what is read is clean and of the volume written.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};
use scx_surface::blend::Section;

fn frame(o: Point3) -> Frame {
    Frame::new(o, Vec3::Z, Vec3::X).unwrap()
}

/// The edges of `body` whose every fifth point is `on`.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4)
                .map(|k| interval.min() + interval.length() * f64::from(k) / 4.0)
                .all(|t| on(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The block `[0, 50] x [0, 50] x [0, 10]` with a hole r 5 at `(10, 25)`, its top edge at
/// `x = 0` rounded 10 and the hole's rim chamfered by `d`.
fn chamfered(d: f64, cx: &mut Cx<'_>) -> Brep {
    let mm = Length::from_mm;
    let plate = block(&frame(Point3::ORIGIN), [mm(50.0), mm(50.0), mm(10.0)], cx)
        .unwrap()
        .body;
    let bore = cylinder(&frame(Point3::new(10.0, 25.0, -1.0)), mm(5.0), mm(12.0), cx)
        .unwrap()
        .body;
    let holed = boolean(&plate, &bore, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let mut blend = |body: &Brep, edges: Vec<EdgeId>, size: Size, section: Section| {
        blend_with(
            body,
            &[BlendAsk {
                edges,
                size,
                section,
            }],
            &BlendOptions::default(),
            cx,
        )
        .unwrap_or_else(|e| panic!("{d}: {e}"))
        .done
        .body
    };
    let top = edges(&holed, |q| q.x.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    let round = blend(&holed, top, Size::Radius(mm(10.0)), Section::Circle);
    let rim = edges(&round, |q| {
        (hypot(q.x - 10.0, q.y - 25.0) - 5.0).abs() < 1e-7 && q.z > 1.0
    });
    let size = Size::Chamfer(Chamfer::Equal(mm(d)));
    blend(&round, rim, size, Section::Chord)
}

#[test]
fn a_rim_chamfer_of_the_walls_height_reads_back_as_it_was() {
    for d in [10.0, 10.0001, 10.001] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = chamfered(d, &mut cx);
        let file = write_bodies(
            "part",
            &[Body::new("rim", &body)],
            &WriteOptions::default(),
            &mut cx,
        )
        .unwrap();
        let ex = scx_p21::parse(&file.into_parts().0.text).unwrap().exchange;
        let read = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
        assert!(read.unbuilt.is_empty(), "{d}: {:?}", read.unbuilt);
        let [one] = read.built.as_slice() else {
            panic!("{d}: {} bodies", read.built.len());
        };
        let back = &one.body;
        let found = scx_check::check(back, &mut cx, Scope::Full).unwrap();
        assert_eq!(found.class, Class::Solid, "{d}");
        assert!(found.list.is_empty(), "{d}: {:?}", found.list);
        let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
        let mut volume = |b: &Brep| {
            mass(b, &spec, cx.scratch, &mut cx.budget(), cx.stop)
                .unwrap()
                .volume
        };
        let (was, is) = (volume(&body), volume(back));
        assert!((was - is).abs() <= 1e-6 * was, "{d}: {was} {is}");
        assert_eq!(back.faces().len(), body.faces().len(), "{d}");
    }
}
