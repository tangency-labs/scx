// Written for solidcorex. Apache-2.0.
//! Signed ranges, reports and distances against solids whose distance is known by formula: trims at
//! and round the poles of a ball, a ball's wall seen from its hollow, a cone, a ring and a thin plate,
//! each at the origin, turned, and far away.
use scx_boolean::BooleanOp;
use scx_brep::{Brep, Document, op::PlainCx};
use scx_field::Error;
use scx_hybrid::native::{BrepSolid, DistanceReport};
use scx_num::{
    budget::{Budget, Stop},
    fmath::hypot,
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};

type Truth = Box<dyn Fn(Point3) -> f64>;

fn say(e: &dyn std::fmt::Debug) -> String {
    format!("{e:?}")
}

/// The length of the vector `v`.
fn len(v: &[f64]) -> f64 {
    v.iter().fold(0., |s, x| hypot(s, *x))
}

/// The distance to the segment from `a` to `b`.
fn segment(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let (d, q) = ([b[0] - a[0], b[1] - a[1]], [p[0] - a[0], p[1] - a[1]]);
    let t = ((q[0] * d[0] + q[1] * d[1]) / (d[0] * d[0] + d[1] * d[1])).clamp(0., 1.);
    len(&[q[0] - t * d[0], q[1] - t * d[1]])
}

/// The distance to the box from `lo` to `hi`, negative inside.
fn boxed(p: Point3, lo: [f64; 3], hi: [f64; 3]) -> f64 {
    let mut gap = p.to_array();
    for ((x, lo), hi) in gap.iter_mut().zip(lo).zip(hi) {
        *x = (lo - *x).max(*x - hi);
    }
    let out = len(&gap.map(|g| g.max(0.)));
    if out > 0. {
        out
    } else {
        gap.into_iter().fold(f64::NEG_INFINITY, f64::max)
    }
}

/// The part of the ball of radius 3 under `z = h`.
fn under(p: Point3, h: f64) -> f64 {
    let (out, r) = (hypot(p.x, p.y), p.to_vec().length());
    if r <= 3. && p.z <= h {
        return -(3. - r).min(h - p.z);
    }
    let rim = (9. - h * h).sqrt();
    let mut best = hypot(out - rim, p.z - h);
    if out <= rim {
        best = best.min((p.z - h).abs());
    }
    if r > 0. && p.z * 3. / r <= h {
        best = best.min((r - 3.).abs());
    }
    best
}

/// The block 16 wide and 8 deep under `z = 0`, less the ball of radius 3 about `z = c` above the
/// block's floor.
fn dimpled(p: Point3, c: f64) -> f64 {
    let whole = boxed(p, [-8., -8., -8.], [8., 8., 0.]);
    let (out, up) = (hypot(p.x, p.y), p.z - c);
    let r = hypot(out, up);
    let rim = (9. - c * c).sqrt();
    let edge = hypot(out - rim, p.z);
    let mut best = edge;
    if r > 0. && c + up * 3. / r <= 0. {
        best = best.min((r - 3.).abs());
    }
    // The top without its hole, then the other sides.
    if out >= rim {
        let side = [p.x, p.y].map(|v| (v.abs() - 8.).max(0.));
        best = best.min(hypot(hypot(side[0], side[1]), p.z));
    }
    let (x, y) = (p.x.abs(), p.y.abs());
    let past = |v: f64, lo: f64, hi: f64| (lo - v).max(v - hi).max(0.);
    best = best.min(len(&[past(x, 0., 8.), past(y, 0., 8.), p.z + 8.]));
    for (a, b) in [(x, y), (y, x)] {
        best = best.min(len(&[a - 8., past(b, 0., 8.), past(p.z, -8., 0.)]));
    }
    if whole < 0. && r > 3. { -best } else { best }
}

fn made(name: &str, frame: &Frame) -> Result<(Brep, Truth), String> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(100_000_000);
    let mut cx = plain.cx(&doc);
    let mm = Length::from_mm;
    let on = |at: [f64; 3], z: Vec3, x: Vec3| {
        let o = frame.to_world(Point3::from(at));
        let turn = |v: Vec3| frame.to_world(Point3::ORIGIN + v) - frame.to_world(Point3::ORIGIN);
        Frame::new(o, turn(z), turn(x)).ok_or_else(|| "no frame".to_string())
    };
    let block = |at: [f64; 3], size: [f64; 3], cx: &mut _| {
        scx_make::block(&on(at, Vec3::Z, Vec3::X)?, size.map(mm), cx)
            .map(|m| m.body)
            .map_err(|e| say(&e))
    };
    let (kind, axis) = name.split_once(' ').unwrap_or((name, "up"));
    let axis = match axis {
        "up" => Vec3::Z,
        "down" => Vec3::Z * -1.,
        "across" => Vec3::X,
        // Its pole is on the rim of the cut at z = 1.8.
        "rim" => Vec3::new(2.4, 0., 1.8),
        _ => Vec3::new(1., 2., 3.),
    };
    let ball = |c: f64, cx: &mut _| {
        scx_make::sphere(&on([0., 0., c], axis, Vec3::Y)?, mm(3.), cx)
            .map(|m| m.body)
            .map_err(|e| say(&e))
    };
    let join = |a: &Brep, b: &Brep, op, cx: &mut _| {
        scx_boolean::boolean(a, b, op, cx)
            .map(|m| m.body)
            .map_err(|e| say(&e))
    };
    Ok(match kind {
        "ball" => (ball(0., &mut cx)?, Box::new(|p| p.to_vec().length() - 3.)),
        "cap" => {
            let (a, b) = (
                ball(0., &mut cx)?,
                block([-8., -8., -8.], [16., 16., 9.8], &mut cx)?,
            );
            let body = join(&a, &b, BooleanOp::Intersect, &mut cx)?;
            (body, Box::new(|p| under(p, 1.8)))
        }
        "dimple" => {
            let (a, b) = (
                block([-8., -8., -8.], [16., 16., 8.], &mut cx)?,
                ball(-1.8, &mut cx)?,
            );
            let body = join(&a, &b, BooleanOp::Subtract, &mut cx)?;
            (body, Box::new(|p| dimpled(p, -1.8)))
        }
        "hollow" => {
            let (a, b) = (
                block([-4., -4., -4.], [8., 8., 8.], &mut cx)?,
                ball(0., &mut cx)?,
            );
            let body = join(&a, &b, BooleanOp::Subtract, &mut cx)?;
            let truth = |p: Point3| {
                let hole = 3. - p.to_vec().length();
                if hole > 0. {
                    hole
                } else {
                    boxed(p, [-4.; 3], [4.; 3]).max(hole)
                }
            };
            (body, Box::new(truth))
        }
        "plate" => (
            block([-4., -4., 0.], [8., 8., 1e-3], &mut cx)?,
            Box::new(|p| boxed(p, [-4., -4., 0.], [4., 4., 1e-3])),
        ),
        "cone" => {
            let body = scx_make::cone(
                &on([0.; 3], Vec3::Z, Vec3::X)?,
                [mm(3.), mm(1.)],
                mm(4.),
                &mut cx,
            )
            .map_err(|e| say(&e))?
            .body;
            let truth = |p: Point3| {
                let q = [hypot(p.x, p.y), p.z];
                let near = segment(q, [0., 0.], [3., 0.])
                    .min(segment(q, [3., 0.], [1., 4.]))
                    .min(segment(q, [1., 4.], [0., 4.]));
                let inside = q[1] > 0. && q[1] < 4. && q[0] < 3. - 0.5 * q[1];
                if inside { -near } else { near }
            };
            (body, Box::new(truth))
        }
        _ => {
            let body = scx_make::torus(&on([0.; 3], axis, Vec3::Y)?, mm(3.), mm(1.), &mut cx)
                .map_err(|e| say(&e))?
                .body;
            (body, Box::new(|p| hypot(hypot(p.x, p.y) - 3., p.z) - 1.))
        }
    })
}

/// The `i`-th place of a spread over the cube of half width `reach`.
fn spread(i: u32, reach: f64) -> Point3 {
    Point3::from([2, 3, 5].map(|base| {
        let (mut f, mut r, mut left) = (1., 0., i);
        while left > 0 {
            f /= f64::from(base);
            r += f * f64::from(left % base);
            left /= base;
        }
        reach * (2. * r - 1.)
    }))
}

const PLACES: u32 = 240;

/// `[answered, undecided with a settled sign, undecided across zero]`, each held to the formula.
fn read(solid: &BrepSolid, frame: &Frame, truth: &Truth) -> Result<[u32; 3], String> {
    let stop = Stop::new();
    let far = frame
        .origin()
        .to_array()
        .iter()
        .fold(8_f64, |m, x| m.max(x.abs()));
    let slack = 1e-10 + 64. * f64::EPSILON * far;
    let zone = solid.body().resolution().zone().mm();
    let mut many = [0; 3];
    for i in 1..=PLACES {
        let mut local = spread(i, 6.);
        // Every other place is brought beside the boundary, a few zones or a few hundred off.
        if i % 2 == 0 {
            let step = 1e-4;
            let at = |v: Vec3| truth(local + v * step);
            let up = Vec3::new(
                at(Vec3::X) - at(Vec3::X * -1.),
                at(Vec3::Y) - at(Vec3::Y * -1.),
                at(Vec3::Z) - at(Vec3::Z * -1.),
            );
            if up.length() > step {
                let off = zone
                    * match i / 2 % 5 {
                        0 => 3.,
                        1 => -3.,
                        2 => 300.,
                        3 => -300.,
                        _ => 0.5,
                    };
                local = local + up * ((off - truth(local)) / up.length());
            }
        }
        let p = frame.to_world(local);
        // The world point is rounded; the formula reads the place it is.
        let d = truth(frame.to_local(p));
        let mut budget = Budget::unlimited();
        let report = match solid.distance_report_at(p, &mut budget, &stop) {
            Ok(r) => r,
            Err(e) => return Err(say(&e)),
        };
        let mut ranges = vec![
            solid
                .distance_bounds_at(p, &mut Budget::unlimited(), &stop)
                .map_err(|e| say(&e))?,
        ];
        match report {
            DistanceReport::Value(got) => {
                many[0] += 1;
                assert!((got.mm() - d).abs() <= slack, "{local:?}: {got:?}, not {d}");
                assert!(got.mm() * d >= 0., "{local:?}: {got:?}, not {d}");
            }
            DistanceReport::Undecided { range, .. } => {
                if range.lo >= 0. || range.hi <= 0. {
                    many[1] += 1;
                } else {
                    many[2] += 1;
                }
                ranges.push(range);
            }
            other => return Err(say(&other)),
        }
        for r in ranges {
            assert!(
                r.lo <= d + slack && d - slack <= r.hi,
                "{local:?}: {r:?}, not {d}"
            );
        }
        let short = solid.distance_report_at(p, &mut Budget::new(budget.used() - 1), &stop);
        assert_eq!(short, Err(Error::Limit), "{local:?}");
    }
    Ok(many)
}

#[test]
fn ranges_and_reports_hold_the_distance_known_by_formula() -> Result<(), String> {
    let turned = |at: [f64; 3]| {
        Frame::new(
            Point3::from(at),
            Vec3::new(2., -1., 3.),
            Vec3::new(1., 1., 0.),
        )
        .ok_or_else(|| "no frame".to_string())
    };
    let frames = [
        ("here", Frame::WORLD),
        ("turned", turned([0.; 3])?),
        ("far", turned([3e4, -5e4, 1e4])?),
    ];
    for name in [
        "ball tilted",
        "cap up",
        "cap down",
        "cap across",
        "cap rim",
        "cap tilted",
        "dimple up",
        "dimple down",
        "dimple across",
        "dimple rim",
        "dimple tilted",
        "hollow up",
        "hollow tilted",
        "plate",
        "cone",
        "ring",
    ] {
        for (place, frame) in &frames {
            let of = |e: String| format!("{name}, {place}: {e}");
            let (body, truth) = made(name, frame).map_err(of)?;
            let solid = BrepSolid::metered_only(body).map_err(|e| of(say(&e)))?;
            let [answered, signed, open] = read(&solid, frame, &truth).map_err(of)?;
            println!("{name}, {place}: {answered} answered, {signed} signed, {open} open");
            // Only beside the boundary may the sign stay open.
            assert!(open <= PLACES / 6, "{name}, {place}: {open}");
        }
    }
    Ok(())
}
