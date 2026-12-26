// Written for solidcorex. Apache-2.0.
//! A temporary table: a round face in patches beside a fixed one, moved, against a fresh cut.
#![allow(warnings, clippy::all, clippy::pedantic)]

use crate::common::{doc, mm};
use scx_boolean::{BooleanOp, Cut, boolean, imprint_curves};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_local::replace_faces;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

type R<T> = Result<T, String>;

fn cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (d, settings) = (doc(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn s<E: core::fmt::Debug>(e: E) -> String {
    let t = format!("{e:?}");
    t.chars()
        .take(130)
        .collect::<String>()
        .replace(['\n', '\t'], " ")
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    /// A bevel of a side's rim over a ball cut in a block.
    Bevel,
    /// A counterbore there: a cylinder.
    Bore,
    /// A bevel over a ring cut in the block.
    Ring,
    /// A bevel between two fixed balls.
    Shell,
    /// A pit with its tip inside a ball.
    Pit,
}

#[derive(Clone, Debug)]
struct Case {
    name: String,
    kind: Kind,
    /// The dividers, from straight down.
    div: Vec<f64>,
    /// The tool's own seam and the fixed face's, from the first divider.
    own: f64,
    seam: f64,
    /// The fixed ball cut along the first divider's meridian.
    cutball: bool,
    top: f64,
    /// The block's far side across, y.
    wall: f64,
    nets: bool,
    split: bool,
    place: Affine,
}

#[derive(Clone, Debug)]
struct Move {
    name: String,
    tool: Affine,
    /// The side's and the top's new place.
    x: f64,
    z: f64,
}

struct State {
    clean: bool,
    word: String,
    vol: f64,
    n: [usize; 3],
}

fn state(b: &Brep) -> State {
    let r = cx(Proofs::Prove, |cx| {
        scx_check::check(b, cx, scx_check::Scope::Full)
    });
    let vol = volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_or(f64::NAN, |v| v.value);
    let n = [b.faces().len(), b.edges().len(), b.vertices().len()];
    match r {
        Ok(r) => State {
            clean: r.is_clean() && r.class == scx_check::Class::Solid,
            word: if r.is_clean() {
                s(&r.class)
            } else {
                "notclean".into()
            },
            vol,
            n,
        },
        Err(e) => State {
            clean: false,
            word: s(e),
            vol,
            n,
        },
    }
}

fn judge(b: &Brep, want: &R<State>) -> (&'static str, String) {
    let g = state(b);
    match want {
        Err(_) => ("notruth", format!("{} {:.9} {:?}", g.word, g.vol, g.n)),
        Ok(w) => {
            let off = (g.vol - w.vol) / w.vol;
            let k = match (off.abs() <= 1e-9, g.clean, w.clean) {
                (_, _, false) => "notruth",
                (true, true, _) => "right",
                (true, false, _) => "unclean",
                (false, true, _) => "WRONG",
                (false, false, _) => "WRONG-unclean",
            };
            (
                k,
                format!("{} {:.9} {off:.1e} {:?}/{:?}", g.word, g.vol, g.n, w.n),
            )
        }
    }
}

const C: Point3 = Point3::new(6., 5., 8.);
fn down(a: f64) -> Vec3 {
    Vec3::new(0., a.sin(), -a.cos())
}

impl Case {
    /// The tool's tip along x, and its radius there and slope.
    fn law(&self) -> (f64, f64, f64) {
        match self.kind {
            Kind::Bevel | Kind::Shell => (4.1, 0., 1.),
            Kind::Bore => (8., 6.1, 0.),
            Kind::Ring => (2.5, 0., 1.),
            Kind::Pit => (8., 0., 1.),
        }
    }

    fn body(&self, m: &Move, cx: &mut Cx<'_>) -> R<Brep> {
        let g = self.place;
        let fr =
            |o: Point3, z: Vec3, x: Vec3| Frame::new(o, z, x).unwrap().transformed(&g).unwrap().0;
        let moved = |o: Point3, z: Vec3, x: Vec3| {
            Frame::new(o, z, x)
                .unwrap()
                .transformed(&(g * m.tool))
                .unwrap()
                .0
        };
        let scale = m.tool.axis_lengths()[0];
        let d = down(self.div[0] + self.seam);
        let own = down(self.div[0] + self.own);
        let ball = |r: f64, cx: &mut Cx<'_>| {
            scx_make::sphere(
                &(if self.cutball {
                    fr(C, Vec3::X.cross(d), -Vec3::X)
                } else {
                    fr(C, Vec3::X, d)
                }),
                mm(r),
                cx,
            )
            .map_err(s)
            .map(|m| m.body)
        };
        let slab = |x: f64, z: f64, cx: &mut Cx<'_>| {
            scx_make::block(
                &fr(Point3::new(-10., -14., -9.4), Vec3::Z, Vec3::X),
                [x + 10., self.wall + 14., z + 9.4].map(mm),
                cx,
            )
            .map_err(s)
            .map(|m| m.body)
        };
        let (tip, r0, slope) = self.law();
        let tool = |r: [f64; 2], cx: &mut Cx<'_>| {
            if slope == 0. {
                let f = moved(Point3::new(6.5, C.y, C.z), Vec3::X, own);
                return scx_make::cylinder(&f, mm(r0 * scale), mm(12.), cx)
                    .map_err(s)
                    .map(|m| m.body);
            }
            let f = moved(Point3::new(tip + r[0], C.y, C.z), Vec3::X, own);
            scx_make::cone(&f, r.map(|r| mm(r * scale)), mm((r[1] - r[0]) * scale), cx)
                .map_err(s)
                .map(|m| m.body)
        };
        let op = |a: &Brep, b: &Brep, op, cx: &mut Cx<'_>| {
            boolean(a, b, op, cx).map_err(s).map(|d| d.body)
        };
        use BooleanOp::{Intersect, Subtract};
        match self.kind {
            Kind::Bevel | Kind::Bore => {
                let b = slab(m.x, m.z, cx)?;
                let b = op(&b, &ball(7., cx)?, Subtract, cx)?;
                op(&b, &tool([4.5, 14.], cx)?, Subtract, cx)
            }
            Kind::Ring => {
                let b = slab(m.x, m.z, cx)?;
                let t = scx_make::torus(&fr(C + Vec3::X * 2., Vec3::X, d), mm(5.), mm(3.), cx)
                    .map_err(s)?
                    .body;
                let b = op(&b, &t, Subtract, cx)?;
                // The bevel takes only the rim: its inner cone stands clear of the core.
                let r = moved(Point3::new(2.5 + 6.5, C.y, C.z), Vec3::X, own);
                let _ = r;
                let outer = tool([6.5, 14.], cx)?;
                let core = scx_make::cylinder(
                    &fr(Point3::new(-5., C.y, C.z), Vec3::X, d),
                    mm(5.),
                    mm(40.),
                    cx,
                )
                .map_err(s)?
                .body;
                let outer = op(&outer, &core, Subtract, cx)?;
                op(&b, &outer, Subtract, cx)
            }
            Kind::Shell => {
                let b = op(&ball(8.5, cx)?, &ball(7., cx)?, Subtract, cx)?;
                let b = op(&b, &slab(30., m.z, cx)?, Intersect, cx)?;
                op(&b, &tool([1., 16.], cx)?, Subtract, cx)
            }
            Kind::Pit => op(&ball(8.5, cx)?, &tool([0., 16.], cx)?, Subtract, cx),
        }
    }

    fn round(&self, b: &Brep) -> Vec<FaceId> {
        b.faces()
            .filter(|f| match f.surface() {
                Surface::Cone(_) => true,
                Surface::Cylinder(c) => self.kind == Kind::Bore,
                _ => false,
            })
            .map(|f| f.id())
            .collect()
    }

    fn stock(&self, still: &Move, cx: &mut Cx<'_>) -> R<Brep> {
        let mut b = self.body(still, cx)?;
        let (tip, r0, slope) = self.law();
        for &a in &self.div {
            if !self.split {
                break;
            }
            let dir = Vec3::X + down(a) * slope;
            let line = Line::new(
                self.place
                    .apply(Point3::new(tip, C.y, C.z) + down(a) * r0 + dir * 2.),
                self.place.apply_vec(dir),
            )
            .map_err(s)?;
            let mut err = "no round face".to_string();
            let mut done = false;
            let run = match self.kind {
                Kind::Bore => [-5., 6.],
                Kind::Pit => [-2., 14.],
                _ => [-1.5, 14.],
            };
            let run = scx_num::extent1d::Extent1d::new(run[0], run[1]).unwrap();
            for f in self.round(&b) {
                match imprint_curves(&b, f, &[Cut::over(Curve::Line(line), run)], cx) {
                    Ok(d) if d.regions.len() > 1 => {
                        b = d.done.body;
                        done = true;
                        break;
                    }
                    Ok(_) => err = "slit".into(),
                    Err(e) => err = s(e),
                }
            }
            if !done {
                return Err(format!("divider: {err}"));
            }
        }
        if self.cutball {
            let n = Vec3::X.cross(down(self.div[0]));
            let f = Frame::new(C, n, -Vec3::X)
                .unwrap()
                .transformed(&self.place)
                .unwrap()
                .0;
            let c =
                Curve::Circle(Circle::new(f, mm(7.), scx_num::frame::Sense::Forward).map_err(s)?);
            let ball = b
                .faces()
                .find(|f| matches!(f.surface(), Surface::Sphere(x) if (x.radius().mm() - 7.).abs() < 1e-9))
                .ok_or("no ball")?
                .id();
            b = imprint_curves(&b, ball, &[Cut::whole(c)], cx)
                .map_err(s)?
                .done
                .body;
        }
        Ok(b)
    }
}

fn cases() -> Vec<Case> {
    let id = Affine::IDENTITY;
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap();
    let turn2 = Affine::rotation(Point3::ORIGIN, Vec3::new(-2., 1., 0.3), 2.2).unwrap();
    let far = |d: f64| Affine::translation(Vec3::new(d, -0.7 * d, 0.4 * d));
    let mut out = vec![];
    for kind in [Kind::Bevel, Kind::Bore, Kind::Ring, Kind::Shell, Kind::Pit] {
        let base = Case {
            name: String::new(),
            kind,
            div: vec![0.],
            own: PI,
            seam: 0.,
            cutball: false,
            top: 9.4,
            wall: 14.,
            nets: false,
            split: true,
            place: id,
        };
        let mut add = |n: &str, c: Case| {
            out.push(Case {
                name: format!("{kind:?}/{n}"),
                ..c
            })
        };
        add("base", base.clone());
        for own in [1e-3, -1e-3, 0.05, FRAC_PI_2] {
            add(
                &format!("own{own:.3}"),
                Case {
                    own,
                    ..base.clone()
                },
            );
        }
        for seam in [1e-3, 0.3, 2.] {
            add(
                &format!("seam{seam}"),
                Case {
                    seam,
                    ..base.clone()
                },
            );
        }
        if matches!(kind, Kind::Bevel | Kind::Bore) {
            add(
                "cutball",
                Case {
                    cutball: true,
                    ..base.clone()
                },
            );
        }
        for a in [0.7, 1.6, 1.75, -1.75] {
            add(
                &format!("div{a}"),
                Case {
                    div: vec![a],
                    ..base.clone()
                },
            );
        }
        add(
            "div1.6,own0.4",
            Case {
                div: vec![1.6],
                own: 0.4,
                ..base.clone()
            },
        );
        add(
            "div1.7,seam-0.2",
            Case {
                div: vec![1.7],
                seam: -0.2,
                ..base.clone()
            },
        );
        add(
            "two",
            Case {
                div: vec![0., 0.4],
                ..base.clone()
            },
        );
        add(
            "two-near",
            Case {
                div: vec![1.5, 1.7],
                ..base.clone()
            },
        );
        add(
            "whole",
            Case {
                div: vec![],
                ..base.clone()
            },
        );
        for (n, place) in [
            ("turned", turn),
            ("turned2", turn2),
            ("1e3", far(1e3)),
            ("1e5", far(1e5)),
        ] {
            add(
                n,
                Case {
                    place,
                    ..base.clone()
                },
            );
        }
        for top in [6., 12.5] {
            add(
                &format!("top{top}"),
                Case {
                    top,
                    ..base.clone()
                },
            );
        }
        add(
            "top12.5/div2.2",
            Case {
                top: 12.5,
                div: vec![2.2],
                ..base.clone()
            },
        );
        if matches!(kind, Kind::Bevel | Kind::Bore) {
            // A block's corner just inside the loop: a short arc, gone when the tool backs off.
            let r = if kind == Kind::Bevel { 5.55 } else { 5.85 };
            let a = -PI / 4.;
            let (wall, top) = (C.y + r * a.sin(), C.z - r * a.cos());
            for (n, own, seam) in [
                ("far", PI, 1.5),
                ("ball", PI, 0.),
                ("ballnear", 2.5, 0.03),
                ("both", 0.02, -0.03),
                ("cone", 0.02, 2.),
                ("same", 1e-3, 1e-3),
            ] {
                add(
                    &format!("corner-{n}"),
                    Case {
                        div: vec![a],
                        own,
                        seam,
                        wall,
                        top,
                        ..base.clone()
                    },
                );
                add(
                    &format!("cornerwhole-{n}"),
                    Case {
                        div: vec![a],
                        own,
                        seam,
                        wall,
                        top,
                        split: false,
                        ..base.clone()
                    },
                );
                add(
                    &format!("cornerturned-{n}"),
                    Case {
                        div: vec![a],
                        own,
                        seam,
                        wall,
                        top,
                        split: false,
                        place: turn,
                        ..base.clone()
                    },
                );
            }
            for (n, own, seam) in [
                ("a", 2., 1.),
                ("b", 1., 2.),
                ("c", -2., 1.),
                ("d", -1., -2.),
                ("e", 0.4, 0.8),
                ("f", 3., 0.),
            ] {
                for place in [id, turn, turn2] {
                    add(
                        &format!(
                            "seams-{n}{}",
                            if place == id {
                                ""
                            } else if place == turn {
                                "/t"
                            } else {
                                "/t2"
                            }
                        ),
                        Case {
                            own,
                            seam,
                            split: false,
                            place,
                            ..base.clone()
                        },
                    );
                }
            }
        }
        add(
            "nets",
            Case {
                nets: true,
                ..base.clone()
            },
        );
    }
    out
}

fn moves(top: f64, seed: u64) -> Vec<Move> {
    let mut out = vec![];
    let mut add = |name: String, tool, x, z| out.push(Move { name, tool, x, z });
    for k in [0.96, 0.9825, 0.99125, 0.9999, 1.0001, 1.00875, 1.0175, 1.05] {
        add(
            format!("k{k}"),
            Affine::uniform_scaling(Point3::ORIGIN, k).unwrap(),
            10. * k,
            top * k,
        );
    }
    let sh = |a: [f64; 3]| Affine::translation(Vec3::new(a[0], a[1], a[2]));
    for d in [
        [0., 0.05, 0.],
        [0., -0.2, 0.],
        [0., 0., -0.1],
        [0.05, 0.1, -0.05],
        [0.1, 0., 0.],
        [0., 0.6, 0.],
    ] {
        add(format!("t{d:?}").replace(' ', ""), sh(d), 10., top);
    }
    for dz in [0.6, -0.2, -0.5, -1.2] {
        add(format!("top{dz}"), sh([0.02, 0.05, 0.03]), 10., top + dz);
    }
    add("side0.1".into(), sh([0., 0.07, 0.]), 10.1, top);
    for d in [-0.6, -0.4, -0.3, -0.2, -0.1, 0.1, 0.3] {
        add(format!("diag{d}"), sh([0., d * 0.7, d * 0.7]), 10., top);
    }
    let mut k = seed;
    let mut next = || {
        k = k
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((k >> 33) as f64) / f64::from(1u32 << 31) * 2. - 1.
    };
    for i in 0..7 {
        let shift = sh([next() * 0.15, next() * 0.3, next() * 0.3]);
        let axis = Vec3::new(next(), next(), next());
        let r = Affine::rotation(C, axis, next() * [0.01, 0.06][i % 2]).unwrap();
        add(
            format!("x{i}"),
            shift * r,
            10. + next() * 0.05,
            top + next() * 0.2,
        );
    }
    out
}

fn run(c: &Case, seed: u64) -> String {
    let still = Move {
        name: "still".into(),
        tool: Affine::IDENTITY,
        x: 10.,
        z: c.top,
    };
    // "whole": no divider, the seams as with one straight down.
    let mut c = c.clone();
    let whole = c.div.is_empty();
    if whole {
        c.div = vec![0.];
    }
    let c = &c;
    let b = match cx(Proofs::Prove, |cx| {
        if whole {
            c.body(&still, cx)
        } else {
            c.stock(&still, cx)
        }
    }) {
        Ok(b) => b,
        Err(e) => return format!("PART\t{}\tNOBODY\t{e}\n", c.name),
    };
    let rounds = c.round(&b);
    let b = if c.nets {
        let keep: Vec<FaceId> = b
            .faces()
            .map(|f| f.id())
            .filter(|f| !rounds.contains(f))
            .collect();
        match scx_bodyq::nurbs_twin(&b, &keep) {
            Ok(t) => t.body,
            Err(e) => return format!("PART\t{}\tNOBODY\t{}\n", c.name, s(e)),
        }
    } else {
        b
    };
    // Mirrored: every cone's axis runs against its frame's z.
    let mirror = Affine::reflection(C, Vec3::Y).unwrap();
    let doc = scx_brep::Document::default();
    let mut d = b.edit();
    d.transform(&mirror, &doc).unwrap();
    let b = d.finish(&doc).unwrap().0;
    assert!(c.nets || rounds == c.round(&b));
    assert!(!rounds.is_empty());
    let turned = rounds.iter().filter(|f| matches!(b.face(**f).unwrap().surface(), Surface::Cone(k) if k.sense() == scx_num::frame::Sense::Reversed)).count();
    let place = mirror * c.place;
    let st = state(&b);
    let mut out = format!(
        "PART\t{}\t{}\t{:.9}\t{:?}\trounds {} reversed {turned}\n",
        c.name,
        st.word,
        st.vol,
        st.n,
        rounds.len()
    );
    let back = place.inverse().unwrap();
    let was = cx(Proofs::Prove, |cx| c.body(&still, cx))
        .map(|b| state(&b).n)
        .unwrap_or_default();
    for m in moves(c.top, seed) {
        let want = cx(Proofs::Prove, |cx| c.body(&m, cx)).map(|b| state(&b));
        let world = |f: &Surface, g: &Affine| -> Option<Surface> {
            Some(
                f.transformed(&back)
                    .ok()?
                    .0
                    .transformed(g)
                    .ok()?
                    .0
                    .transformed(&place)
                    .ok()?
                    .0,
            )
        };
        let mut with = vec![];
        let mut home = vec![];
        for f in b.faces() {
            let g = if rounds.contains(&f.id()) {
                m.tool
            } else {
                let Some((_, n)) = f.outward_flat() else {
                    continue;
                };
                let n = back.apply_vec(n);
                if n.x > 0.99
                    && matches!(c.kind, Kind::Bevel | Kind::Bore | Kind::Ring)
                    && m.x != 10.
                {
                    Affine::translation(Vec3::X * (m.x - 10.))
                } else if n.z > 0.99 && c.kind != Kind::Pit && m.z != c.top {
                    Affine::translation(Vec3::Z * (m.z - c.top))
                } else {
                    continue;
                }
            };
            let Some(w) = world(f.surface(), &g) else {
                continue;
            };
            with.push((f.id(), w));
            home.push((f.id(), f.surface().clone()));
        }
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = std::panic::catch_unwind(|| cx(proofs, |cx| replace_faces(&b, &with, cx)));
            let (k, t, h) = match done {
                Err(_) => ("PANIC", String::new(), String::new()),
                Ok(Err(e)) => ("no", s(e), String::new()),
                Ok(Ok(d)) => {
                    let (k, t) = judge(&d.body, &want);
                    let h = if proofs == Proofs::Sample {
                        String::new()
                    } else {
                        match cx(proofs, |cx| replace_faces(&d.body, &home, cx)) {
                            Err(e) => format!("home no {}", s(e)),
                            Ok(h) => {
                                let (k, t) = judge(&h.body, &Ok(state(&b)));
                                format!("home {k} {t}")
                            }
                        }
                    };
                    (k, t, h)
                }
            };
            let w = match &want {
                Ok(w) if w.clean && w.n == was => "same",
                Ok(w) if w.clean => "other",
                Ok(_) => "truth unclean",
                Err(_) => "no truth",
            };
            out += &format!(
                "ROW\t{}\t{}\t{proofs:?}\t{k}\t{t}\t{h}\t{w}\n",
                c.name, m.name
            );
        }
    }
    out
}

#[test]
fn arc_table() {
    let cases: Vec<Case> = cases()
        .into_iter()
        .filter(|c| c.kind != Kind::Bore && c.nets)
        .collect();
    let next = AtomicUsize::new(0);
    let gate = Mutex::new(());
    let n = std::thread::available_parallelism().map_or(4, |n| n.get());
    std::thread::scope(|sc| {
        for _ in 0..n {
            sc.spawn(|| {
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    let Some(c) = cases.get(i) else { break };
                    let t0 = std::time::Instant::now();
                    let text = std::panic::catch_unwind(|| run(c, 691))
                        .unwrap_or_else(|_| format!("PART\t{}\tPANIC\n", c.name));
                    let _g = gate.lock().unwrap();
                    print!("{text}");
                    println!("TIME\t{}\t{}", c.name, t0.elapsed().as_secs());
                }
            });
        }
    });
}
