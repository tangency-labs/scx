// Written for solidcorex. Apache-2.0.
//! The turn's own guards (row `PF9139`): turned twice, an item is the one it was, and a body whose
//! every closed-form member is turned before its face is built is the body built without.

use std::sync::Mutex;
use std::thread::{self, ThreadId};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

use super::super::Ready;
use super::super::groups::Item;
use crate::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};

/// The thread whose blends [`turn_every`] turns, and how many closed-form items it has turned there;
/// `None` while it is off. One test alone switches it on.
static TURNED: Mutex<Option<(ThreadId, usize)>> = Mutex::new(None);

/// Where a test has asked for it, every closed-form item of `items` turned, each first checked to
/// be the one it was when turned twice.
pub(in super::super) fn turn_every(items: &mut [Item<'_>]) {
    let me = thread::current().id();
    let Some((_, mut n)) = TURNED.lock().unwrap().filter(|(on, _)| *on == me) else {
        return;
    };
    for it in items.iter_mut().filter(|it| it.ready.exact.is_some()) {
        let Some(turned) = it.other_way() else {
            continue;
        };
        same(it, &turned.other_way().unwrap());
        assert_eq!(turned.run.faces(), {
            let [a, b] = it.run.faces();
            [b, a]
        });
        *it = turned;
        n += 1;
    }
    *TURNED.lock().unwrap() = Some((me, n));
}

/// `a` and `b` alike in every field.
fn same(a: &Item<'_>, b: &Item<'_>) {
    assert_eq!(*a.run, *b.run);
    assert_eq!((a.net, a.proofs), (b.net, b.proofs));
    let owes = |it: &Item<'_>| -> Vec<_> {
        let all = it.owes.iter();
        all.map(|o| (o.rail, o.end, o.owed, o.gap)).collect()
    };
    assert_eq!(owes(a), owes(b));
    let Ready {
        ends,
        caps,
        crossed,
        mixed,
        turned,
        fills,
        along,
        overs,
        on_plane,
        exact,
        ahead,
        owed,
        busy,
    } = &a.ready;
    let r = &b.ready;
    for (x, y) in ends.iter().zip(&r.ends) {
        assert_eq!(told(x), told(y));
    }
    assert_eq!(
        caps.each_ref().map(Option::is_some),
        r.caps.each_ref().map(Option::is_some)
    );
    assert_eq!((crossed, mixed, turned), (&r.crossed, &r.mixed, &r.turned));
    assert_eq!((fills, along, overs), (&r.fills, &r.along, &r.overs));
    assert_eq!((on_plane, exact), (&r.on_plane, &r.exact));
    assert_eq!((ahead, owed, busy), (&r.ahead, &r.owed, &r.busy));
}

/// What an end says, its rail numbers and its chain's order with it.
fn told(e: &super::EndAt) -> String {
    use super::EndAt as E;
    match e {
        E::Join(v, t) => format!("join {v:?} {t:?}"),
        E::Cut(v, f) => format!("cut {v:?} {f:?}"),
        E::Cuts(v, c) => format!("cuts {v:?} {:?} {:?} {:?}", c.faces, c.edges, c.head),
        E::Spoke(v, f, at) => format!("spoke {v:?} {f:?} {at:?}"),
        E::Crest(v, f, k) => format!("crest {v:?} {f:?} {k}"),
        E::Corner(v) => format!("corner {v:?}"),
        E::Capped(v, t, f) => format!("capped {v:?} {t:?} {f:?}"),
        E::OnPlane(v, f) => format!("on plane {v:?} {f:?}"),
        E::Open(v, t) => format!("open {v:?} {t:?}"),
        E::OpenCut(v, f) => format!("open cut {v:?} {f:?}"),
        E::OpenHermite(v, d) => format!("open hermite {v:?} {d:?}"),
        E::Square(v, f, p) => format!("square {v:?} {f:?} {p:?}"),
        E::Swept(v, f, p) => format!("swept {v:?} {f:?} {p:?}"),
        E::Seam(v, t) => format!("seam {v:?} {t:?}"),
        E::JoinCut(v, p) => format!("join cut {v:?} {p:?}"),
        E::Lens(v, f, l) => format!("lens {v:?} {f:?} {:?}", l.1),
        E::Valley(t, at, _) => format!("valley {t:?} {at:?}"),
    }
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    made::block(&at(o[0], o[1], o[2]), size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn pin(o: [f64; 3], r: f64, h: f64) -> Brep {
    made::cylinder(&at(o[0], o[1], o[2]), mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

fn cone(o: [f64; 3], radii: [f64; 2], h: f64) -> Brep {
    let f = at(o[0], o[1], o[2]);
    made::cone(&f, radii.map(mm), mm(h), &Document::default())
        .unwrap()
        .body
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    let ask = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (scx_brep::op::Scratch::new(), Budget::unlimited());
    volume(b, ask, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The edges whose curves lie at height `z`, every point of them.
fn level(b: &Brep, z: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4).all(|k| {
                let t = interval.min() + interval.length() * 0.23 * f64::from(k);
                (curve.point(t).z - z).abs() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Those of `edges` that are circles' arcs.
fn round_ones(b: &Brep, edges: Vec<EdgeId>) -> Vec<EdgeId> {
    let round = |e: &EdgeId| {
        let shape = b.edge(*e).unwrap().shape();
        matches!(
            shape,
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            }
        )
    };
    edges.into_iter().filter(round).collect()
}

/// The bodies, each with the edges blended and the face the first distance is measured along: a
/// line's round, a corner of three, a rim outside, in a hole, on a cone, at a sphere's cut and in a
/// torus's seat, and a hole's rim cut off at two corners.
fn cases() -> Vec<(&'static str, Brep, Vec<EdgeId>, FaceId)> {
    let mut out = Vec::new();
    let mut put = |name, b: Brep, edges: Vec<EdgeId>| {
        assert!(!edges.is_empty(), "{name}");
        let along = b.edge(edges[0]).unwrap().fins().next().unwrap().face;
        out.push((name, b, edges, along));
    };
    let b = block([0.0; 3], [20.0, 20.0, 10.0]);
    let top = level(&b, 10.0);
    put("line", b.clone(), vec![top[0]]);
    put("frame", b.clone(), top);
    let v = b.vertices().next().unwrap();
    let three = v.edges().map(scx_brep::Edge::id).collect();
    put("corner", b.clone(), three);
    let p = pin([0.0; 3], 5.0, 10.0);
    put("post", p.clone(), level(&p, 10.0));
    let holed = both(&b, &pin([10.0, 10.0, -1.0], 5.0, 20.0), BooleanOp::Subtract);
    put(
        "hole",
        holed.clone(),
        round_ones(&holed, level(&holed, 10.0)),
    );
    let c = cone([0.0; 3], [8.0, 5.0], 10.0);
    put("cone", c.clone(), level(&c, 10.0));
    let foot = both(&b, &pin([10.0, 10.0, 5.0], 5.0, 15.0), BooleanOp::Union);
    put("foot", foot.clone(), round_ones(&foot, level(&foot, 10.0)));
    let cut = both(
        &holed,
        &block([12.0, -1.0, 5.0], [20.0, 30.0, 20.0]),
        BooleanOp::Subtract,
    );
    put("cut hole", cut.clone(), round_ones(&cut, level(&cut, 10.0)));
    let s = made::cut_sphere(&at(0.0, 0.0, 0.0), mm(8.0), mm(3.0), &Document::default());
    let s = s.unwrap().body;
    let rim = s.edges().filter(|e| {
        e.fins().any(|f| {
            matches!(
                s.face(f.face).unwrap().surface(),
                scx_surface::Surface::Plane(_)
            )
        })
    });
    let rim = rim.map(scx_brep::Edge::id).collect();
    put("sphere", s.clone(), rim);
    let t = made::torus_seat(
        &at(0.0, 0.0, 0.0),
        mm(20.0),
        [4.0, 8.0].map(mm),
        &Document::default(),
    );
    let t = t.unwrap().body;
    put("torus", t.clone(), level(&t, 0.0));
    out
}

/// What a blended body is compared by: its volume, its counts, what each made face is named by, and
/// every gap an edge or a use states.
type Told = (
    f64,
    [usize; 3],
    Vec<(FaceId, EdgeId, usize, usize)>,
    Vec<f64>,
);

fn blended(b: &Brep, edges: &[EdgeId], size: &Size, section: Section) -> Result<Told, String> {
    let doc = Document::default();
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: size.clone(),
        section,
    };
    let done = blend_with(
        b,
        &[ask],
        &BlendOptions::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(|e| format!("{e:?}"))?;
    let out = &done.done.body;
    let made = done.made.iter();
    let mut names: Vec<_> = made.map(|m| (m.face, m.edge, m.chain, m.ask)).collect();
    names.sort();
    let edges = out.edges().filter_map(scx_brep::Edge::accuracy);
    let uses = out.faces().flat_map(scx_brep::Face::uses);
    let uses: Vec<_> = uses.filter_map(scx_brep::Use::bound).collect();
    let mut gaps: Vec<f64> = edges
        .chain(uses)
        .filter_map(scx_num::cert::Recorded::stated)
        .map(|a| a.length().mm())
        .collect();
    gaps.sort_by(f64::total_cmp);
    let counts = [
        out.faces().count(),
        out.edges().count(),
        out.vertices().count(),
    ];
    Ok((vol(out), counts, names, gaps))
}

/// Every closed-form member turned before its face is built: the same body, the same names and the
/// same gaps to rounding. A round, an equal chamfer and one of 1 by 2 measured either way.
#[test]
fn every_member_turned_builds_the_same_body() {
    let mut wrong = Vec::new();
    let mut turned = 0;
    for (name, b, edges, along) in cases() {
        let two = |first, second| {
            Size::Chamfer(Chamfer::Distances {
                first: mm(first),
                second: mm(second),
                along,
            })
        };
        for (what, size, section) in [
            ("round", Size::Radius(mm(1.0)), Section::Circle),
            (
                "equal",
                Size::Chamfer(Chamfer::Equal(mm(1.0))),
                Section::Chord,
            ),
            ("1 by 2", two(1.0, 2.0), Section::Chord),
            ("2 by 1", two(2.0, 1.0), Section::Chord),
        ] {
            let plain = blended(&b, &edges, &size, section);
            *TURNED.lock().unwrap() = Some((thread::current().id(), 0));
            let other = blended(&b, &edges, &size, section);
            let n = TURNED.lock().unwrap().take().map_or(0, |(_, n)| n);
            turned += n;
            println!(
                "CASE {name} {what}: turned {n} {:?}",
                plain
                    .as_ref()
                    .map(|p| (p.0, p.1))
                    .map_err(|e| e.chars().take(120).collect::<String>())
            );
            let agree = match (&plain, &other) {
                (Ok(p), Ok(o)) => {
                    (p.0 - o.0).abs() <= 1e-10 * p.0
                        && (p.1, &p.2, p.3.len()) == (o.1, &o.2, o.3.len())
                        && p.3.iter().zip(&o.3).all(|(x, y)| (x - y).abs() <= 1e-9)
                }
                (Err(p), Err(o)) => p == o,
                _ => false,
            };
            if !agree {
                wrong.push(format!(
                    "{name} {what} ({n} turned):\n  {plain:?}\n  {other:?}"
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    assert!(turned > 0);
}
