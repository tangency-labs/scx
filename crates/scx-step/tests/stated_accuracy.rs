// Written for solidcorex. Apache-2.0.
//! What a file states as its accuracy says how far its edges and corners may miss, never what
//! kind of surface a face is on (#4145): a shallow cone, a nearly flat cone, a shallow cap of a
//! ball and a slightly swollen barrel read back as they were written, whatever accuracy the
//! file states, their volumes by hand. Each is read as written and with its faces written as
//! splines, under both proof modes.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::print_stdout
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_planar::{Region, Segment};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{BuildError, ReadOptions, import};
use scx_surface::Surface;

/// The accuracies a file may state, from the kernel's own to a tenth of a millimetre.
const STATED: [f64; 7] = [1e-5, 1e-4, 1e-3, 5e-3, 0.01, 0.05, 0.1];

fn run<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    run(Proofs::Prove, |cx| {
        let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
        let all = &mut cx.budget();
        mass(b, &spec, cx.scratch, all, cx.stop).unwrap().volume
    })
}

/// The outer side of a turned part, from its foot on `z = 0` to its top.
#[derive(Clone, Copy, Debug)]
enum Side {
    /// Straight, from the foot's radius to the top's.
    Straight,
    /// An arc that stands out by this much half way up.
    Swollen(f64),
}

/// A part turned about z: a foot of radius `foot`, its side up to radius `top` at `high`, and
/// over that a point (`straight`) or a cap of a ball, `rise` high.
#[derive(Clone, Copy, Debug)]
struct Part {
    foot: f64,
    top: f64,
    high: f64,
    side: Side,
    rise: f64,
    ball: bool,
}

/// The radius and the centre's distance behind the chord of the arc over a chord of half
/// length `half` that stands `out` past it.
fn arc(half: f64, out: f64) -> (f64, f64) {
    let r = (half * half + out * out) / (2.0 * out);
    (r, r - out)
}

impl Part {
    const fn pin(foot: f64, top: f64, high: f64) -> Self {
        let side = Side::Straight;
        Self {
            foot,
            top,
            high,
            side,
            rise: 0.0,
            ball: false,
        }
    }

    /// By hand: the side's part and the top's.
    fn volume(&self) -> f64 {
        let (a, b, h, d) = (self.foot, self.top, self.high, self.rise);
        let side = match self.side {
            Side::Straight => PI * h / 3.0 * (a * a + a * b + b * b),
            // The section is `(a - back) + sqrt(r^2 - x^2)` at `x` from the middle.
            Side::Swollen(out) => {
                let half = 0.5 * h;
                let (r, back) = arc(half, out);
                let c = a - back;
                let round = half * back + r * r * fmath::asin(half / r);
                let squares = 2.0 * (r * r * half - half * half * half / 3.0);
                PI * (2.0 * half * c * c + 2.0 * c * round + squares)
            }
        };
        let top = if self.ball {
            PI * d / 6.0 * (3.0 * b * b + d * d)
        } else {
            PI * b * b * d / 3.0
        };
        side + top
    }

    fn body(&self) -> Brep {
        let p = Point2::new;
        let (a, b, h, d) = (self.foot, self.top, self.high, self.rise);
        let mut sides = vec![Segment::line(p(0.0, 0.0), p(a, 0.0))];
        sides.push(match self.side {
            Side::Straight => Segment::line(p(a, 0.0), p(b, h)),
            Side::Swollen(out) => {
                let (_, back) = arc(0.5 * h, out);
                Segment::arc(p(a - back, 0.5 * h), p(a, 0.0), p(b, h), Sense::Forward)
            }
        });
        let tip = p(0.0, h + d);
        sides.push(if self.ball {
            let (_, back) = arc(b, d);
            Segment::arc(p(0.0, h - back), p(b, h), tip, Sense::Forward)
        } else {
            Segment::line(p(b, h), tip)
        });
        sides.push(Segment::line(tip, p(0.0, 0.0)));
        let doc = Document::default();
        let outline = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        // The plane with x along world y and y along world z.
        let yz = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let cx = &mut PlainCx::new();
        scx_make::revolve(&outline, &yz, scx_make::Turn::Full, &mut cx.cx(&doc))
            .unwrap()
            .body
    }
}

/// `b` as a file that states the accuracy `stated`.
fn text(b: &Brep, stated: f64) -> String {
    let text = run(Proofs::Prove, |cx| {
        write_bodies(
            "part",
            &[Body::new("part", b)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .into_parts()
    .0
    .text;
    let at = text.find("UNCERTAINTY_MEASURE_WITH_UNIT").unwrap();
    let from = at + text[at..].find("LENGTH_MEASURE(").unwrap() + "LENGTH_MEASURE(".len();
    let to = from + text[from..].find(')').unwrap();
    format!("{}{stated:.6E}{}", &text[..from], &text[to..])
}

/// The surfaces of a body's faces by kind, in order of name: a surface with no kind of its own
/// (the barrel's side, an arc swept about an axis inside its circle) is read back as a spline.
fn kinds(b: &Brep) -> String {
    let mut k: Vec<&str> = b
        .faces()
        .map(|f| match f.surface() {
            Surface::Plane(_) => "plane",
            Surface::Cylinder(_) => "cylinder",
            Surface::Cone(_) => "cone",
            Surface::Sphere(_) => "sphere",
            Surface::Torus(_) => "torus",
            _ => "spline",
        })
        .collect();
    k.sort_unstable();
    k.join(" ")
}

/// How many faces are planes, and how many cylinders.
fn flats(b: &Brep) -> [usize; 2] {
    let count = |f: fn(&Surface) -> bool| b.faces().filter(|b| f(b.surface())).count();
    [
        count(|s| matches!(s, Surface::Plane(_))),
        count(|s| matches!(s, Surface::Cylinder(_))),
    ]
}

/// Reads `part` back at every stated accuracy, as written and as splines, under both proof
/// modes: the rows whose volume is off by more than a face 1e-5 out of place makes, that have a
/// finding, that did not build or that have a face of a simpler kind than the part's.
fn wrong(part: Part, splines: bool) -> Vec<String> {
    let plain = part.body();
    let made = if splines {
        scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body
    } else {
        plain.clone()
    };
    let (want, first) = (part.volume(), volume(&made));
    // A face 1e-5 out of place all over: the foot, the top and the side.
    let around = 2.0 * PI * part.foot.max(part.top) * (part.foot + part.high);
    let near = 1e-5 * around + 1e-9 * want;
    assert!(
        (first - want).abs() <= near,
        "{part:?} made {first} not {want}"
    );
    let mut out = Vec::new();
    for stated in STATED {
        let ex = parse(&text(&made, stated)).unwrap().exchange;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let row = run(proofs, |cx| {
                let imp = import(&ex, &ReadOptions::default(), cx).unwrap();
                let [b] = &imp.built[..] else {
                    return Err(format!("not built: {:?}", imp.unbuilt));
                };
                let check = scx_check::check(&b.body, cx, scx_check::Scope::Full).unwrap();
                let v = volume(&b.body);
                let say = format!(
                    "{v:.7} ({:+.2E}) {} faces: {}; {} findings {} open",
                    v - want,
                    b.body.faces().len(),
                    kinds(&b.body),
                    check.list.len(),
                    check.undecided.len(),
                );
                let same =
                    flats(&b.body) == flats(&plain) && (splines || kinds(&b.body) == kinds(&plain));
                let clean = check.list.is_empty() && check.undecided.is_empty();
                if (v - want).abs() <= near && clean && same {
                    Ok(say)
                } else {
                    Err(say)
                }
            });
            let name = format!("{part:?} splines {splines} stated {stated} {proofs:?}");
            match row {
                Ok(r) => println!("ok    {name}: want {want:.7}: {r}"),
                Err(r) => {
                    println!("WRONG {name}: want {want:.7}: {r}");
                    out.push(format!("{name}: want {want:.7}: {r}"));
                }
            }
        }
    }
    out
}

fn all(parts: &[Part]) {
    let wrong: Vec<String> = [false, true]
        .into_iter()
        .flat_map(|s| parts.iter().flat_map(move |p| wrong(*p, s)))
        .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The four pins of #4145, and one of each size from 1 to 200 whose radius changes by from
/// under a thousandth to a twentieth.
#[test]
fn a_shallow_cone_stays_a_cone() {
    let narrowing = |foot: f64, degrees: f64, high: f64| {
        Part::pin(foot, foot + high * fmath::tan(degrees.to_radians()), high)
    };
    all(&[
        narrowing(4.5, 0.02, 18.0),
        narrowing(4.5, 0.12, 18.0),
        narrowing(3.0, 0.5, 2.0),
        narrowing(6.0, 0.001, 12.0),
        Part::pin(1.0, 0.995, 1.0),
        Part::pin(30.0, 30.04, 40.0),
        Part::pin(200.0, 199.95, 100.0),
        Part::pin(200.0, 200.001, 200.0),
    ]);
}

/// A disk whose top rises to a point in the middle by less than the file's accuracy.
#[test]
fn a_nearly_flat_cone_stays_a_cone() {
    let disk = |r: f64, high: f64, rise: f64| Part {
        rise,
        ..Part::pin(r, r, high)
    };
    all(&[
        disk(1.0, 1.0, 0.004),
        disk(30.0, 5.0, 0.006),
        disk(30.0, 5.0, 0.04),
        disk(200.0, 10.0, 0.0008),
        disk(200.0, 10.0, 0.05),
    ]);
}

/// A disk whose top is a shallow cap of a large ball.
#[test]
fn a_shallow_cap_of_a_ball_stays_round() {
    let disk = |r: f64, high: f64, rise: f64| Part {
        rise,
        ball: true,
        ..Part::pin(r, r, high)
    };
    all(&[
        disk(1.0, 1.0, 0.004),
        disk(30.0, 5.0, 0.006),
        disk(30.0, 5.0, 0.04),
        disk(200.0, 10.0, 0.05),
    ]);
}

/// A barrel whose side stands out half way up by less than the file's accuracy: a large ring.
#[test]
fn a_slightly_swollen_barrel_stays_swollen() {
    let barrel = |r: f64, high: f64, out: f64| Part {
        side: Side::Swollen(out),
        ..Part::pin(r, r, high)
    };
    all(&[
        barrel(1.0, 1.0, 0.004),
        barrel(4.5, 18.0, 0.006),
        barrel(30.0, 40.0, 0.04),
        barrel(200.0, 100.0, 0.05),
    ]);
}

/// A cone cut off just under its tip: the small flat stays.
#[test]
fn a_cones_cut_tip_keeps_its_flat() {
    all(&[
        Part::pin(1.0, 0.02, 1.0),
        Part::pin(5.0, 0.004, 10.0),
        Part::pin(50.0, 0.04, 20.0),
        Part::pin(200.0, 0.03, 100.0),
    ]);
}

/// The body of the entity `#id` in `file`, up to its semicolon.
fn entity(file: &str, id: &str) -> core::ops::Range<usize> {
    let from = file.find(&format!("\n{id}=")).unwrap() + id.len() + 2;
    from..from + file[from..].find(';').unwrap()
}

/// The three numbers of the point or direction `#id`.
fn triple(file: &str, id: &str) -> Vec3 {
    let body = &file[entity(file, id)];
    let list = &body[body.rfind('(').unwrap() + 1..body.find(')').unwrap()];
    let n: Vec<f64> = list.split(',').map(|v| v.parse().unwrap()).collect();
    Vec3::new(n[0], n[1], n[2])
}

/// `file` with its smallest circle written as the ellipse of the half axes `across` (`along` the
/// circle's own first axis, on which its seam lies), a closed rational quadratic whose arcs end
/// at the angles `at` (degrees, from 0 to 360). The control points of an arc over half a turn or
/// nearly so stand far off it.
fn with_rim(file: &str, [across, along]: [f64; 2], at: &[f64]) -> String {
    let radius = |l: &str| {
        l.rsplit(',')
            .next()?
            .strip_suffix(");")?
            .parse::<f64>()
            .ok()
    };
    let circle = file
        .lines()
        .filter(|l| l.contains("=CIRCLE("))
        .min_by(|a, b| radius(a).partial_cmp(&radius(b)).unwrap())
        .unwrap();
    assert_eq!(radius(circle), Some(along));
    let id = circle.split('=').next().unwrap();
    let refs = |body: &str| -> Vec<String> {
        let numbers = body.split(|c| ",()".contains(c));
        numbers
            .filter(|v| v.starts_with('#'))
            .map(str::to_owned)
            .collect()
    };
    let placed = refs(circle.split_once('=').unwrap().1);
    let place = refs(&file[entity(file, &placed[0])]);
    let [o, z, x] = [0, 1, 2].map(|k| triple(file, &place[k]));
    let y = z.cross(x);
    let ring = |degrees: f64, by: f64| {
        let t = degrees.to_radians();
        o + x * (along * by * fmath::cos(t)) + y * (across * by * fmath::sin(t))
    };
    let (mut poles, mut weights) = (vec![ring(0.0, 1.0)], vec![1.0]);
    for (k, w) in at.windows(2).enumerate() {
        let half = fmath::cos((0.5 * (w[1] - w[0])).to_radians());
        poles.push(ring(0.5 * (w[0] + w[1]), 1.0 / half));
        let last = k + 2 == at.len();
        poles.push(ring(if last { 0.0 } else { w[1] }, 1.0));
        weights.extend([half, 1.0]);
    }
    let first = 1_000_000;
    let points: Vec<String> = (first..)
        .zip(&poles)
        .map(|(k, p)| {
            format!(
                "#{k}=CARTESIAN_POINT('',({:.17E},{:.17E},{:.17E}));\n",
                p.x, p.y, p.z
            )
        })
        .collect();
    let list = |v: Vec<String>| v.join(",");
    let names = list(
        (first..first + poles.len())
            .map(|k| format!("#{k}"))
            .collect(),
    );
    let spans = at.len() - 1;
    let mult = |k: usize| if k == 0 || k == spans { "3" } else { "2" };
    let curve = format!(
        "(BOUNDED_CURVE() B_SPLINE_CURVE(2,({names}),.UNSPECIFIED.,.T.,.F.) \
         B_SPLINE_CURVE_WITH_KNOTS(({}),({}),.UNSPECIFIED.) CURVE() \
         GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({})) REPRESENTATION_ITEM(''))",
        list((0..=spans).map(|k| mult(k).to_owned()).collect()),
        list((0..=spans).map(|k| format!("{k}.")).collect()),
        list(weights.iter().map(|w| format!("{w:.17E}")).collect()),
    );
    let mut out = file.to_owned();
    out.replace_range(entity(file, id), &curve);
    let end = out.rfind("ENDSEC;").unwrap();
    out.insert_str(end, &points.concat());
    out
}

/// The small rim of a cut tip written as one ellipse in different arcs, 2e-7 off the circle:
/// however far its control points stand off, the flat stays, with either end down.
#[test]
fn a_cut_tip_keeps_its_flat_however_its_rim_is_divided() {
    let mut wrong = Vec::new();
    for part in [Part::pin(5.0, 0.004, 10.0), Part::pin(0.004, 5.0, 10.0)] {
        let splines = scx_bodyq::nurbs_twin(&part.body(), &[]).unwrap().body;
        for stated in STATED.into_iter().chain([0.02]) {
            let file = text(&splines, stated);
            for angle in [90.0, 120.0, 150.0, 160.0, 170.0, 175.0] {
                // Another fault, which the full check names: where the accuracy reaches the control
                // point of an arc of 170 degrees or more, the rim's own curve is taken for a line
                // with a wiggle and flattened (`geom::unfold::curve`). The tip keeps its flat, a little
                // smaller.
                let flattened = angle >= 170.0 && stated >= 0.05;
                for across in [0.0040002, 0.004] {
                    let at = [0.0, angle, 180.0, 270.0, 360.0];
                    let ex = parse(&with_rim(&file, [across, 0.004], &at)).unwrap();
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let name = format!("{part:?} {stated} {angle} {across} {proofs:?}");
                        run(proofs, |cx| {
                            let imp = import(&ex.exchange, &ReadOptions::default(), cx).unwrap();
                            let [b] = &imp.built[..] else {
                                panic!("{name}: {:?}", imp.unbuilt)
                            };
                            let v = volume(&b.body);
                            let f = scx_check::check(&b.body, cx, scx_check::Scope::Full).unwrap();
                            let clean = f.list.is_empty() && f.undecided.is_empty();
                            let near = if flattened { 1e-4 } else { 1e-6 };
                            let right =
                                (v - part.volume()).abs() < near && b.body.faces().len() == 3;
                            if !(right && (clean || flattened)) {
                                wrong.push(format!("{name}: {v}, {f:?}"));
                            }
                        });
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The look for a rim costs: on a short grant the read ends as exhausted and with the stop set as
/// cancelled, and on any grant it is never a part whose tip is a point.
#[test]
fn a_short_grant_never_takes_the_cut_tip_for_a_point() {
    let part = Part::pin(5.0, 0.004, 10.0);
    let splines = scx_bodyq::nurbs_twin(&part.body(), &[]).unwrap().body;
    let file = text(&splines, 0.01);
    stays_on_a_short_grant(&part, &file);
    // The rim as a rational spline of 1,000 spans, each of which is read and paid for.
    let even: Vec<f64> = (0..=1000).map(|k| f64::from(k) * 0.36).collect();
    stays_on_a_short_grant(&part, &with_rim(&file, [0.0040002, 0.004], &even));
}

fn stays_on_a_short_grant(part: &Part, file: &str) {
    let ex = parse(file).unwrap().exchange;
    let plan = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    let on = |grant: u64, stop: &Stop| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(grant);
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        scx_step::build(&ex, &plan.bodies[0], &mut cx)
    };
    let mut built = 0;
    for grant in (0..64).chain((6..24).map(|k| 1 << k)) {
        match on(grant, &Stop::new()) {
            Ok(b) => {
                let v = volume(&b.body);
                assert!((v - part.volume()).abs() < 1e-6, "grant {grant}: {v}");
                built += 1;
            }
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "grant {grant}: {e:?}"),
        }
    }
    assert!(built > 0);
    let stop = Stop::new();
    stop.set();
    assert!(matches!(on(1 << 23, &stop), Err(BuildError::Cancelled)));
}
