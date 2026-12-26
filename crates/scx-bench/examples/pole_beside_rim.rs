// Written for solidcorex. Apache-2.0.
//! Row PF8318: the wall of a capsule (radius 5, 10 high, under a half ball) moved in by 1, with the
//! ball's pole a few resolutions off the wall's new rim, on scx and on the pin. The ball's seam
//! goes straight to that rim or straight away from it: the two signs of a quarter turn. The check
//! that the ball's loop does not meet itself was nearly all of the cost.
//!
//! ```text
//! cargo build --release --manifest-path crates/scx-bench/Cargo.toml --example pole_beside_rim
//! perf stat -e instructions:u pole_beside_rim scx|pin load|move|show OVER QUARTERS
//! ```
//!
//! `OVER` is how far the pole is over the new rim's plane (8e-6 is one resolution off the rim,
//! the row's case), `QUARTERS` the seam's turn (1 or -1). `load` builds the capsule only, so the
//! move's own cost is `move` less `load`. `show` prints the moved body's volume as well.

// A command-line tool over fixed inputs: printing is its output.
#![allow(
    clippy::print_stdout,
    clippy::disallowed_macros,
    clippy::disallowed_types,
    clippy::disallowed_methods,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::missing_docs_in_private_items,
    missing_docs
)]

use std::f64::consts::{FRAC_PI_2, PI};
use std::time::Instant;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

/// The ball's z axis and its x axis (to the seam), leaning by `lean` and turned by `seam`.
fn axes(lean: f64, seam: f64) -> [[f64; 3]; 2] {
    let ((sl, cl), (ss, cs)) = (lean.sin_cos(), seam.sin_cos());
    [[0.0, -sl, cl], [cs, ss * cl, ss * sl]]
}

fn scx(lean: f64, seam: f64, what: &str) {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mm = Length::from_mm;
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    let at =
        |z: f64, [up, x]: [[f64; 3]; 2]| Frame::new(Point3::new(0.0, 0.0, z), v(up), v(x)).unwrap();
    let rod = scx_make::cylinder(&at(0.0, axes(0.0, 0.0)), mm(5.0), mm(10.0), &mut cx).unwrap();
    let ball = scx_make::sphere(&at(10.0, axes(lean, seam)), mm(5.0), &mut cx).unwrap();
    let whole = boolean(&rod.body, &ball.body, BooleanOp::Union, &mut cx).unwrap();
    let asks: Vec<_> = (whole.body.faces())
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(|f| (f.id(), mm(-1.0)))
        .collect();
    if what == "load" {
        return;
    }
    let start = Instant::now();
    let made = scx_offset::offset_faces(&whole.body, &asks, scx_offset::Join::Extend, &mut cx);
    let took = start.elapsed();
    let made = made.unwrap().body;
    if what != "show" {
        return println!("scx in {took:?}");
    }
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let vol = scx_mass::volume(&made, acc, &mut scratch, &mut Budget::unlimited(), &stop);
    println!("scx {:.9} pi in {took:?}", vol.unwrap().value / PI);
}

fn pin(lean: f64, seam: f64, what: &str) {
    use solidcore::kernel::UpstreamFixes;
    use solidcore_ops as ops;
    ops::session::set_thread_fixes(UpstreamFixes::NAMES.iter().copied()).unwrap();
    let rod = ops::make_cylinder([0.0; 3], 5.0, 10.0).unwrap();
    let ball = ops::make_sphere([0.0; 3], 5.0).unwrap();
    let [z, x] = axes(lean, seam);
    let y = [
        z[1] * x[2] - z[2] * x[1],
        z[2] * x[0] - z[0] * x[2],
        z[0] * x[1] - z[1] * x[0],
    ];
    let row = |a: [f64; 3], w: f64| [a[0], a[1], a[2], w];
    let to = [
        row(x, 0.0),
        row(y, 0.0),
        row(z, 0.0),
        row([0.0, 0.0, 10.0], 1.0),
    ];
    ball.transform(&to).unwrap();
    let whole = ops::boolean::boolean(rod, ball, ops::BooleanOp::Union);
    let whole = whole.unwrap().unwrap();
    let (record, order) = whole.to_record().unwrap();
    let walls: Vec<usize> = (0..record.faces.len())
        .filter(|&i| {
            matches!(
                record.faces[i].surface,
                solidcore_record::brep::Surface::Cylinder { .. }
            )
        })
        .collect();
    if what == "load" {
        return;
    }
    let start = Instant::now();
    let made = ops::offset_faces(&whole, &order, &walls, -1.0);
    let took = start.elapsed();
    match made {
        Ok(()) if what != "show" => println!("pin in {took:?}"),
        Ok(()) => println!(
            "pin {:.9} pi in {took:?}",
            whole.volume(1e-10).unwrap() / PI
        ),
        Err(e) => println!("pin refused in {took:?}: {e:?}"),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [side, what, over, quarters] = args.as_slice() else {
        panic!("scx|pin load|move|show OVER QUARTERS");
    };
    let lean = ((3.0 + over.parse::<f64>().unwrap()) / 5.0).acos();
    let seam = quarters.parse::<f64>().unwrap() * FRAC_PI_2;
    match side.as_str() {
        "scx" => scx(lean, seam, what),
        "pin" => pin(lean, seam, what),
        _ => panic!("scx or pin"),
    }
}
