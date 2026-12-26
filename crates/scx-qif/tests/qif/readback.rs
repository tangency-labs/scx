// Written for solidcorex. Apache-2.0.
//! What is written is the body: its area, volume and place come back from the document's numbers.

use std::f64::consts::PI;

use scx_bodyq::nurbs_twin;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_qif::{Body, Header, LengthUnit, Part, QifError, write};

use crate::bodies::{self, V, all, ball, block, cone, cut, cylinder, run, tilted, torus};
use crate::measure::{Measured, measured};
use crate::model::{document, kept, near_by};
use crate::tree::Node;

/// `body` as written in `unit` and measured there, in mm.
fn back(name: &str, body: &Brep, unit: LengthUnit) -> Measured {
    let part = Part::new(name, vec![Body::new(name, body)]);
    let header = Header::default().in_unit(unit);
    let w = run(|cx| write(&document(), &header, &part, cx)).unwrap();
    let (file, k) = match unit {
        LengthUnit::Inch => (format!("back-{name}-inch"), 25.4),
        _ => (format!("back-{name}"), 1.0),
    };
    let m = measured(&Node::read(&kept(&file, w.into_parts().0)));
    Measured {
        area: m.area * k * k,
        volume: m.volume * k * k * k,
        centre: m.centre.map(|x| x * k),
    }
}

fn kernels(body: &Brep) -> Measured {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let m = run(|cx| {
        let mut budget = cx.budget();
        mass(body, &spec, cx.scratch, &mut budget, cx.stop)
    })
    .unwrap();
    let c = m.centroid().unwrap();
    Measured {
        area: m.area,
        volume: m.volume,
        centre: [c.x, c.y, c.z],
    }
}

fn same(name: &str, a: Measured, b: Measured) {
    let near = |x: f64, y: f64| (x - y).abs() <= 1e-6 * y.abs();
    assert!(near(a.area, b.area), "{name}: area {} {}", a.area, b.area);
    assert!(
        near(a.volume, b.volume),
        "{name}: volume {} {}",
        a.volume,
        b.volume
    );
    let size = b.area.sqrt();
    assert!(
        near_by(a.centre, b.centre, 1e-6 * size),
        "{name}: {:?} {:?}",
        a.centre,
        b.centre
    );
}

/// Bodies whose faces are parts of a ball, a ring and a cone: caps with a pole and without, a
/// ball with a bore, half a ring.
fn cuts() -> Vec<(&'static str, Brep)> {
    let up = bodies::frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let below = bodies::frame([0.0, 0.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let side = bodies::frame([0.0, -10.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let ball = ball(&up, 4.0);
    let ring = torus(&up, 6.0, 2.0);
    let slab = |lo: V| block(lo, [20.0; 3]);
    vec![
        ("ball-top-off", cut(&ball, &slab([-10.0, -10.0, 1.0]))),
        ("ball-bottom-off", cut(&ball, &slab([-10.0, -10.0, -19.0]))),
        ("ball-side-off", cut(&ball, &slab([1.5, -10.0, -10.0]))),
        ("ball-bored", cut(&ball, &cylinder(&below, 1.0, 20.0))),
        ("ball-bored-across", cut(&ball, &cylinder(&side, 1.0, 20.0))),
        ("ring-half", cut(&ring, &slab([0.0, -10.0, -10.0]))),
        ("ring-top-off", cut(&ring, &slab([-10.0, -10.0, 0.5]))),
        (
            "cone-halved",
            cut(&cone(&up, [3.0, 0.0], 5.0), &slab([0.0, -10.0, -10.0])),
        ),
        (
            "tube",
            cut(&cylinder(&up, 3.0, 5.0), &cylinder(&below, 2.0, 20.0)),
        ),
    ]
}

/// Every solid of these tests, its spline twin where it has one, in mm and in inches.
#[test]
fn a_document_measures_what_its_body_does() {
    let solids = all().into_iter().filter(|(.., form)| *form == "SOLID");
    let solids = solids.map(|(name, b, _)| (name, b)).chain(cuts());
    for (name, body) in solids {
        let own = kernels(&body);
        for unit in [LengthUnit::Millimetre, LengthUnit::Inch] {
            same(name, back(name, &body, unit), own);
        }
        let twin = nurbs_twin(&body, &[]).unwrap().body;
        let name = format!("{name}-spline");
        same(&name, back(&name, &twin, LengthUnit::Millimetre), own);
    }
}

/// The measure itself, against closed forms: nothing of the kernel's but the writer.
#[test]
fn a_document_measures_the_closed_form() {
    let f = tilted();
    let o = f.origin();
    let up = |h: f64| {
        let q = o + *f.z() * h;
        [q.x, q.y, q.z]
    };
    let cases = [
        (
            "ball",
            ball(&f, 2.5),
            [25.0 * PI, 4.0 / 3.0 * PI * 15.625],
            0.0,
        ),
        (
            "torus",
            torus(&f, 5.0, 1.5),
            [30.0 * PI * PI, 22.5 * PI * PI],
            0.0,
        ),
        (
            "cone",
            cone(&f, [3.0, 0.0], 4.0),
            [24.0 * PI, 12.0 * PI],
            1.0,
        ),
        (
            "cylinder",
            cylinder(&f, 2.0, 5.0),
            [28.0 * PI, 20.0 * PI],
            2.5,
        ),
    ];
    for (name, body, [area, volume], height) in cases {
        let truth = Measured {
            area,
            volume,
            centre: up(height),
        };
        same(name, back(name, &body, LengthUnit::Inch), truth);
    }
}

/// A set stop ends the export, with no document.
#[test]
fn a_set_stop_ends_the_export() {
    let body = bodies::plate();
    let part = Part::new("plate", vec![Body::new("plate", &body)]);
    let stop = Stop::new();
    stop.set();
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    let mut cx = plain.cx_stopping(&doc, &stop);
    let e = write(&document(), &Header::default(), &part, &mut cx);
    assert_eq!(e.unwrap_err(), QifError::Cancelled);
}
