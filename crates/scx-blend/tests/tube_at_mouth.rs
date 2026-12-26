// Written for solidcorex. Apache-2.0.
//! A tube round the mouth of a bore that crosses the corner between a floor and a wall, under the blend that
//! fills the corner (row `PF8899`): the fill goes over the tube where the tube is lower, and the bore stays
//! open along its own axis.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use core::fmt::Write as _;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{block, cut, cylinder, edge_at, frame, mm, union, vol, with_cx};

/// How near what is added is held to the integral.
const NEAR: f64 = 3e-6;

#[derive(Clone, Copy, Debug)]
enum Fill {
    Round(f64),
    Chamfer(f64),
}

/// A tube on the floor z = 0, y < 0, before the wall that goes up from the edge y = z = 0 to
/// (`wall`, 12), and a bore along it. `lean` turns both about x, in degrees, to the wall.
#[derive(Clone, Copy, Debug)]
struct Case {
    wall: f64,
    at: f64,
    lean: f64,
    outer: f64,
    bore: f64,
    /// The tube's top and the bore's ends, along the axis from the floor.
    top: f64,
    run: [f64; 2],
    /// Where a second tube, on the wall, starts along the axis.
    back: Option<f64>,
}

impl Case {
    fn along(&self) -> [f64; 2] {
        let (s, c) = fmath::sin_cos(self.lean.to_radians());
        [s, c]
    }

    fn rod(&self, r: f64, run: [f64; 2]) -> Brep {
        let a = self.along();
        cylinder(
            [20.0, self.at + a[0] * run[0], a[1] * run[0]],
            [0.0, a[0], a[1]],
            r,
            run[1] - run[0],
        )
    }

    fn bar(&self) -> Brep {
        let p = [
            [-20.0, -5.0],
            [15.0, -5.0],
            [15.0, 12.0],
            [self.wall, 12.0],
            [0.0, 0.0],
            [-20.0, 0.0],
        ];
        let q = |i: usize| Point2::new(p[i % 6][0], p[i % 6][1]);
        with_cx(|cx| {
            let segs = (0..6).map(|i| Segment::line(q(i), q(i + 1))).collect();
            let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
            let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
            scx_make::extrude(&region, &f, Span::new(mm(0.0), mm(40.0)), cx)
                .unwrap()
                .body
        })
    }

    fn body(&self) -> Brep {
        let b = union(&self.bar(), &self.rod(self.outer, [-1.5, self.top]));
        let b = match self.back {
            Some(t) => union(&b, &self.rod(self.outer, [t, t + 3.0])),
            None => b,
        };
        cut(&b, &self.rod(self.bore, self.run))
    }

    /// The setback of `fill`.
    fn setback(&self, fill: Fill) -> f64 {
        match fill {
            Fill::Chamfer(c) => c,
            Fill::Round(r) => r / fmath::tan(self.half()),
        }
    }

    /// Half the angle between the floor and the wall.
    fn half(&self) -> f64 {
        0.5 * fmath::acos(-self.wall / fmath::hypot(self.wall, 12.0))
    }

    /// How much of the line at `n` beside the axis, from `lo` to `hi` along it, the fill holds.
    fn held(&self, fill: Fill, n: f64, [mut lo, mut hi]: [f64; 2]) -> f64 {
        let a = self.along();
        let o = [self.at - a[1] * n, a[0] * n];
        let l = fmath::hypot(self.wall, 12.0);
        let (d, half) = (self.setback(fill), self.half());
        let foot = [d * self.wall / l, d * 12.0 / l];
        // the ball's centre: over the floor's foot
        let c = [-d, d * fmath::tan(half)];
        let corners = match fill {
            Fill::Chamfer(_) => vec![[0.0, 0.0], foot, [-d, 0.0]],
            Fill::Round(_) => vec![[0.0, 0.0], foot, c, [-d, 0.0]],
        };
        for i in 0..corners.len() {
            // counterclockwise: the inside is to the left
            let (p, q) = (corners[i], corners[(i + 1) % corners.len()]);
            let e = [q[0] - p[0], q[1] - p[1]];
            let s0 = e[0] * (o[1] - p[1]) - e[1] * (o[0] - p[0]);
            let s1 = e[0] * a[1] - e[1] * a[0];
            if s1.abs() < 1e-14 {
                if s0 < 0.0 {
                    return 0.0;
                }
            } else if s1 > 0.0 {
                lo = lo.max(-s0 / s1);
            } else {
                hi = hi.min(-s0 / s1);
            }
        }
        if hi <= lo {
            return 0.0;
        }
        let mut out = hi - lo;
        if let Fill::Round(r) = fill {
            let v = [o[0] - c[0], o[1] - c[1]];
            let b = v[0] * a[0] + v[1] * a[1];
            let disc = b * b - (v[0] * v[0] + v[1] * v[1] - r * r);
            if disc > 0.0 {
                let s = disc.sqrt();
                out -= ((s - b).min(hi) - (-b - s).max(lo)).max(0.0);
            }
        }
        out
    }

    /// The integral of [`Case::held`] over the disc of radius `r` about the axis.
    fn over(&self, fill: Fill, r: f64, span: [f64; 2]) -> f64 {
        let n = 200_000_u32;
        let step = PI / f64::from(n);
        (0..n)
            .map(|i| {
                let (s, c) = fmath::sin_cos(step * (f64::from(i) + 0.5));
                2.0 * r * r * s * s * step * self.held(fill, r * c, span)
            })
            .sum()
    }

    /// What the blend adds: the fill less the tube in it up to its top, and less the bore above.
    fn want(&self, fill: Fill) -> f64 {
        let (d, half) = (self.setback(fill), self.half());
        let area = match fill {
            Fill::Chamfer(_) => 0.5 * d * d * fmath::sin(2.0 * half),
            Fill::Round(r) => d * r - r * r * (PI / 2.0 - half),
        };
        let far = 1e3;
        area * 40.0
            - self.over(fill, self.outer, [-far, self.top])
            - self.over(fill, self.bore, [self.top, self.back.unwrap_or(far)])
            - self
                .back
                .map_or(0.0, |t| self.over(fill, self.outer, [t, far]))
    }
}

/// What `fill` adds to `body` in the mode `proofs`: one solid that checks clean.
fn adds(body: &Brep, fill: Fill, proofs: Proofs) -> Result<f64, String> {
    adds_at(body, [1.0, 0.0, 0.0], fill, proofs)
}

/// [`adds`] with the edge through `at`.
fn adds_at(body: &Brep, at: [f64; 3], fill: Fill, proofs: Proofs) -> Result<f64, String> {
    let (size, section) = match fill {
        Fill::Round(r) => (Size::Radius(mm(r)), Section::Circle),
        Fill::Chamfer(c) => (Size::Chamfer(Chamfer::Equal(mm(c))), Section::Chord),
    };
    let ask = BlendAsk {
        edges: vec![edge_at(body, at)],
        size,
        section,
    };
    let settings = Settings::new().with_proofs(proofs);
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(body, &[ask], &BlendOptions::default(), cx)
        .map_err(|e| format!("refused {e:?}"))?
        .done
        .body;
    let report = scx_check::check(&out, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    let solids = out.regions().filter(|r| r.is_solid()).count();
    if report.class != Class::Solid || solids != 1 {
        return Err(format!("UNSOUND {solids} solids, {report:?}"));
    }
    Ok(vol(&out) - vol(body))
}

/// The curved walls in NURBS, the planes as they are.
fn twin(body: &Brep) -> Brep {
    let flat: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    scx_bodyq::nurbs_twin(body, &flat).unwrap().body
}

/// Asks for every fill in both modes on the walls as made and in one on NURBS for them, and holds what is
/// added to `want`.
fn hold(name: &str, body: &Brep, fills: &[Fill], want: impl Fn(Fill) -> f64) {
    let net = twin(body);
    let mut wrong = String::new();
    for &fill in fills {
        let want = want(fill);
        for (kind, b, proofs) in [
            ("", body, Proofs::Sample),
            ("", body, Proofs::Prove),
            (" in NURBS", &net, Proofs::Sample),
        ] {
            match adds(b, fill, proofs) {
                Ok(v) if (v - want).abs() < NEAR => {}
                Ok(v) => {
                    writeln!(wrong, "{fill:?}{kind}, {proofs:?}: adds {v}, not {want}").unwrap();
                }
                Err(e) => writeln!(
                    wrong,
                    "{fill:?}{kind}, {proofs:?}: {}",
                    &e[..e.len().min(300)]
                )
                .unwrap(),
            }
        }
    }
    assert!(wrong.is_empty(), "{name}\n{wrong}");
}

/// A tube 0.2 high round the mouth of an upright bore that goes on into the wall leaning over it.
const LOW: Case = Case {
    wall: -4.0,
    at: -1.0,
    lean: 0.0,
    outer: 0.5,
    bore: 0.25,
    top: 0.2,
    run: [-20.0, 40.0],
    back: None,
};

/// The chamfer goes over the tube's ring and leaves the bore open along its axis (Brett, D160). The bore's
/// mouth in the wall was carried along the wall's normal: 0.015406 too little at 3, 0.582783 at 4. The
/// volumes are an integral over level slices, each a disc between two chords.
#[test]
fn a_low_tube_round_the_bore_is_covered_and_the_bore_stays_open() {
    let table = [
        (1.0, 18.907_623),
        (2.0, 75.504_434),
        (2.75, 142.901_558),
        (3.0, 170.126_820),
        (3.1, 181.684_682),
        (3.2, 193.624_201),
        (3.5, 231.732_567),
        (4.0, 302.871_797),
    ];
    for (d, want) in table {
        let own = LOW.want(Fill::Chamfer(d));
        assert!(
            (own - want).abs() < 2e-6,
            "the integrals at {d}: {own}, {want}"
        );
    }
    let fills = table.map(|(d, _)| Fill::Chamfer(d));
    hold("low", &LOW.body(), &fills, |f| LOW.want(f));
}

/// Rounds, one of them (2) with its contact line across the wall's mouth, which was refused.
#[test]
fn a_low_tube_is_covered_by_a_round_too() {
    let fills = [1.5, 2.0, 3.0, 3.672, 5.0].map(Fill::Round);
    hold("low", &LOW.body(), &fills, |f| LOW.want(f));
}

/// Thin and thick tubes, one that stands higher, tubes and bores that lean to the wall and away from it.
#[test]
fn tubes_of_any_wall_and_lean_keep_their_bores_open() {
    let upright = Case {
        wall: 0.0,
        at: -2.0,
        ..LOW
    };
    for (name, c) in [
        ("thin", Case { bore: 0.45, ..LOW }),
        ("thick", Case { bore: 0.05, ..LOW }),
        ("higher", Case { top: 1.2, ..LOW }),
        (
            "45, leaning wall",
            Case {
                at: -2.0,
                lean: 45.0,
                top: 0.8,
                ..LOW
            },
        ),
        (
            "45, upright wall",
            Case {
                lean: 45.0,
                top: 1.2,
                ..upright
            },
        ),
        (
            "30, upright wall",
            Case {
                lean: 30.0,
                top: 1.0,
                ..upright
            },
        ),
        (
            "45 away",
            Case {
                lean: -45.0,
                top: 0.8,
                ..LOW
            },
        ),
    ] {
        let fills = [Fill::Chamfer(2.5), Fill::Chamfer(4.0), Fill::Round(3.0)];
        hold(name, &c.body(), &fills, |f| c.want(f));
    }
}

/// The tube on the wall, and one on each face: both mouths of the bore are in a tube's end.
#[test]
fn a_bore_between_a_tube_on_the_wall_and_the_floor_stays_open() {
    let on_wall = Case {
        wall: 0.0,
        at: -2.0,
        lean: 45.0,
        top: -1.0,
        back: Some(2.0),
        ..LOW
    };
    for (name, c) in [
        ("on the wall", on_wall),
        (
            "on each",
            Case {
                top: 1.2,
                ..on_wall
            },
        ),
    ] {
        let fills = [Fill::Chamfer(2.5), Fill::Chamfer(4.0), Fill::Round(4.0)];
        hold(name, &c.body(), &fills, |f| c.want(f));
    }
}

/// The fill reaches the bore's mouth in the wall and not the tube's foot: main took fill away along the
/// wall's normal and left the bore closed in part (0.055044 too much).
#[test]
fn a_bore_stays_open_where_the_fill_ends_short_of_its_tube() {
    let c = Case {
        at: -4.0,
        lean: 45.0,
        top: 0.8,
        ..LOW
    };
    let b = c.body();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for d in [3.0, 3.2] {
            let (got, want) = (
                adds(&b, Fill::Chamfer(d), proofs).unwrap(),
                c.want(Fill::Chamfer(d)),
            );
            assert!(
                (got - want).abs() < NEAR,
                "{d} {proofs:?}: adds {got}, not {want}"
            );
        }
    }
}

/// A tube with a shoulder, the bore's mouth in its upper end.
#[test]
fn a_stepped_tube_is_covered_and_its_bore_stays_open() {
    let c = Case {
        top: 0.6,
        outer: 0.4,
        ..LOW
    };
    let b = union(&c.bar(), &c.rod(0.6, [-1.5, 0.2]));
    let b = cut(&union(&b, &c.rod(0.4, [-1.5, 0.6])), &c.rod(c.bore, c.run));
    let shoulder = |f| c.over(f, 0.6, [-1e3, 0.2]) - c.over(f, 0.4, [-1e3, 0.2]);
    let fills = [Fill::Chamfer(1.5), Fill::Chamfer(4.0), Fill::Round(3.0)];
    hold("stepped", &b, &fills, |f| c.want(f) - shoulder(f));
}

/// The bore leans to an upright tube's axis and so to its top: it goes on along itself.
#[test]
fn a_bore_that_leans_in_its_tube_goes_on_along_itself() {
    let tube = Case {
        at: -2.0,
        outer: 0.6,
        top: 0.4,
        ..LOW
    };
    let bore = Case {
        lean: 20.0,
        bore: 0.2,
        ..tube
    };
    let b = union(&tube.bar(), &tube.rod(tube.outer, [-1.5, tube.top]));
    let b = cut(&b, &bore.rod(bore.bore, bore.run));
    let want = |fill| {
        let whole = Case {
            outer: 1e-6,
            bore: 1e-6,
            ..tube
        }
        .want(fill);
        // each line of the bore is open from the plane of the top on
        let (a, r, n) = (bore.along(), bore.bore, 20_000_u32);
        let step = PI / f64::from(n);
        let open: f64 = (0..n)
            .map(|i| {
                let (s, c) = fmath::sin_cos(step * (f64::from(i) + 0.5));
                let from = (tube.top - a[0] * r * c) / a[1];
                2.0 * r * r * s * s * step * bore.held(fill, r * c, [from, 1e3])
            })
            .sum();
        whole - tube.over(fill, tube.outer, [-1e3, tube.top]) - open
    };
    let fills = [Fill::Chamfer(2.5), Fill::Chamfer(4.0)];
    hold("leans", &b, &fills, want);
}

/// The tube whose foot the chamfer 3.2 does not reach.
const FAR: Case = Case {
    at: -4.0,
    lean: 45.0,
    top: 0.8,
    ..LOW
};

/// [`FAR`] with an arm on it that comes down to the floor beside it, clear of the fill and the bore: the tube
/// stands on the floor at two feet.
fn tied() -> [Brep; 3] {
    let base = FAR.body();
    let arm = union(&base, &block([20.4, -3.95, 0.1], [1.6, 0.1, 0.1]));
    let tied = union(&arm, &block([21.75, -3.95, -0.5], [0.25, 0.1, 0.65]));
    [base, arm, tied]
}

/// What the chamfer 3.2 adds to `body` is `want` in both modes, as drawn and turned in space.
fn holds_turned(name: &str, body: &Brep, want: f64) {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let (doc, mut draft) = (Document::default(), body.clone().into_draft());
    draft.transform(&turn, &doc).unwrap();
    let turned = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let at = turn.apply(Point3::new(1.0, 0.0, 0.0));
    for (body, at) in [(body, [1.0, 0.0, 0.0]), (&turned, [at.x, at.y, at.z])] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let got = adds_at(body, at, Fill::Chamfer(3.2), proofs)
                .unwrap_or_else(|e| panic!("{name}, {proofs:?}, at {at:?}: {e}"));
            assert!(
                (got - want).abs() < NEAR,
                "{name}, {proofs:?}, at {at:?}: adds {got}, not {want}"
            );
        }
    }
}

/// A tube with an arm, and one the arm ties to the floor at a second foot: the bore's mouth is found all the same. The
/// second foot hid it, and the bore was closed in part (0.055044 too much).
#[test]
fn a_tube_that_stands_at_two_feet_keeps_its_bore_open() {
    let want = FAR.want(Fill::Chamfer(3.2));
    for (name, body) in ["base", "arm", "tied"].iter().zip(&tied()) {
        holds_turned(name, body, want);
    }
}

/// A rib grown together with the tube on the floor and flush with the part's side, so that the tube's foot is in the floor's
/// outer outline and there is no foot inside it: the bore was closed in part (0.055044 too much). One that stops short of
/// the side leaves the foot inside.
#[test]
fn a_tube_with_a_rib_flush_with_the_side_keeps_its_bore_open() {
    let want = FAR.want(Fill::Chamfer(3.2));
    for long in [17.6, 19.6, 19.7] {
        let rib = block([20.4, -3.95, -0.05], [long, 0.1, 0.25]);
        holds_turned(&format!("rib {long}"), &union(&FAR.body(), &rib), want);
    }
}

/// Two tubes joined by a bridge, a bore in each.
#[test]
fn two_tubes_joined_by_a_bridge_keep_their_bores_open() {
    let two = cut(
        &union(&FAR.body(), &shifted(FAR.outer, [-1.5, FAR.top])),
        &shifted(FAR.bore, FAR.run),
    );
    let bridged = union(&two, &block([20.4, -3.95, 0.1], [3.2, 0.1, 0.1]));
    // a chamfer with one of them, twice, counts the fill twice
    let one = FAR.want(Fill::Chamfer(3.2));
    let bare = 0.5 * 3.2 * 3.2 * fmath::sin(2.0 * FAR.half()) * 40.0;
    holds_turned("bridged", &bridged, 2.0 * one - bare);
}

/// [`Case::rod`] of [`FAR`], 4 further along the wall.
fn shifted(r: f64, run: [f64; 2]) -> Brep {
    let a = FAR.along();
    cylinder(
        [24.0, FAR.at + a[0] * run[0], a[1] * run[0]],
        [0.0, a[0], a[1]],
        r,
        run[1] - run[0],
    )
}

/// A boss that stands at two feet or runs over the floor's far side and is not the tube's changes nothing: neither for the
/// tube nor for a bore in the wall alone, which goes on along the wall's normal.
#[test]
fn a_boss_that_is_not_the_tube_s_changes_nothing() {
    let arch = |b: &Brep| {
        let b = union(b, &block([5.0, -8.0, -0.5], [1.0, 1.0, 2.0]));
        let b = union(&b, &block([8.0, -8.0, -0.5], [1.0, 1.0, 2.0]));
        union(&b, &block([5.5, -7.9, 1.0], [3.0, 0.8, 0.4]))
    };
    // one foot inside the floor, and an arm over the floor's far edge and down its side
    let over = |b: &Brep| {
        let b = union(b, &block([5.0, -8.0, -0.5], [1.0, 1.0, 2.0]));
        let b = union(&b, &block([5.1, -21.0, 1.0], [0.8, 14.0, 0.4]));
        union(&b, &block([5.1, -21.0, -1.0], [0.8, 1.5, 2.2]))
    };
    let alone = cut(&FAR.bar(), &FAR.rod(FAR.bore, [1.5, 40.0]));
    let tube = FAR.body();
    for (name, body) in [("tube", &tube), ("bore in the wall", &alone)] {
        let want = adds(body, Fill::Chamfer(3.2), Proofs::Prove).unwrap();
        holds_turned(&format!("{name}, arch"), &arch(body), want);
        holds_turned(&format!("{name}, over the side"), &over(body), want);
    }
}

/// The tube itself runs over the floor's far edge, so its faces are not told from the part's: the bore's mouth is found by the
/// bore's own walls all the same.
#[test]
fn a_tube_not_told_from_the_part_keeps_its_bore_open() {
    let b = union(&FAR.body(), &block([20.4, -3.95, 0.1], [1.6, 0.1, 0.1]));
    let b = union(&b, &block([21.75, -21.0, 0.1], [0.25, 17.15, 0.1]));
    let b = union(&b, &block([21.75, -21.0, -1.0], [0.25, 1.5, 1.15]));
    holds_turned("over the side", &b, FAR.want(Fill::Chamfer(3.2)));
}

/// A bore that leaves the floor away from the wall does not cross the corner: a post on its line, bored through with it,
/// changes nothing.
#[test]
fn a_post_on_the_line_of_a_bore_that_goes_away_changes_nothing() {
    let c = Case { lean: -45.0, ..LOW };
    let bored = |b: &Brep| cut(b, &c.rod(c.bore, c.run));
    let post = union(&c.bar(), &block([18.0, -8.0, -0.5], [4.0, 2.0, 10.0]));
    let want = adds(&bored(&c.bar()), Fill::Chamfer(3.2), Proofs::Prove).unwrap();
    holds_turned("post", &bored(&post), want);
}

/// A counterbore round the bore's mouth in the floor, square to it, goes on up as wide as it is and opens the bore's mouth in the
/// wall with it: on NURBS walls too, where a prism of the bore's own was refused at 3.2 and 3.5.
#[test]
fn a_counterbore_opens_the_bore_in_it() {
    let c = Case { top: 1e3, ..LOW };
    let bored = cut(&c.bar(), &c.rod(c.bore, c.run));
    let b = cut(&bored, &c.rod(c.outer, [-1.0, 0.1]));
    let fills = [3.2, 3.5, 4.0].map(Fill::Chamfer);
    hold("counterbored", &b, &fills, |f| c.want(f));
}

/// `body` with the rim of the bore of `c` at `top` along its axis broken by `sink`.
fn sunk(c: Case, body: &Brep, top: f64, sink: f64) -> Brep {
    let a = c.along();
    let rim = [20.0 + c.bore, c.at + a[0] * top, a[1] * top];
    let ask = BlendAsk {
        edges: vec![edge_at(body, rim)],
        size: Size::Chamfer(Chamfer::Equal(mm(sink))),
        section: Section::Chord,
    };
    with_cx(|cx| {
        blend_with(body, &[ask], &BlendOptions::default(), cx)
            .unwrap()
            .done
            .body
    })
}

/// A countersunk mouth goes on as wide as its rim, along the axis where the face is square to it, and opens the bore's mouth in the
/// wall with it: in the floor and in a tube's end, one that leans too. Where the floor is not square to the bore the two do not run
/// together, and the bore is refused by name; it was closed in part (0.055044 too much at 3.2).
#[test]
fn a_countersunk_mouth_opens_the_bore_or_is_refused_by_name() {
    let bored = |c: Case| cut(&c.bar(), &c.rod(c.bore, c.run));
    let bare = Case {
        outer: 1e-6,
        top: 0.0,
        ..LOW
    };
    let mut wrong = String::new();
    for (name, c, b, sink) in [
        ("floor", bare, bored(LOW), 0.05),
        ("floor", bare, bored(LOW), 0.2),
        ("tube", LOW, LOW.body(), 0.05),
    ] {
        let b = sunk(c, &b, c.top, sink);
        let wide = Case {
            bore: c.bore + sink,
            ..c
        };
        for d in [2.5, 3.2, 4.0] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let want = wide.want(Fill::Chamfer(d));
                match adds(&b, Fill::Chamfer(d), proofs) {
                    Ok(v) if (v - want).abs() < NEAR => {}
                    got => writeln!(wrong, "{name} {sink}, {d} {proofs:?}: {got:?}, not {want}")
                        .unwrap(),
                }
            }
        }
    }
    // the leaning tube, whose chamfer 4 reaches its mouth: integrated along the axis too
    let wide = Case { bore: 0.3, ..FAR };
    let want = wide.want(Fill::Chamfer(4.0));
    assert!((want - 302.351_295_760).abs() < 1e-6, "{want}");
    let mouth = sunk(FAR, &FAR.body(), FAR.top, 0.05);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        match adds(&mouth, Fill::Chamfer(4.0), proofs) {
            Ok(v) if (v - want).abs() < NEAR => {}
            got => writeln!(wrong, "leaning tube, {proofs:?}: {got:?}, not {want}").unwrap(),
        }
    }
    let far = sunk(FAR, &bored(FAR), 0.0, 0.05);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        match adds(&far, Fill::Chamfer(3.2), proofs) {
            Err(e) if e.contains("BoreNotCarried") => {}
            got => writeln!(wrong, "leaning, {proofs:?}: {got:?}").unwrap(),
        }
    }
    assert!(wrong.is_empty(), "{wrong}");
}
