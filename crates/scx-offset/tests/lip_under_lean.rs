// Written for solidcorex. Apache-2.0.
//! The side wall under a lip thinner than the wall, below an opening that leans (row `PF9220`): a
//! bar 20 long between two end blocks, a lip 0.25 wide and 2.4 high along its foot, the side over
//! the lip open and leaning by the slope `s`. Every volume and thickness is worked out here from the section.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, NotHonoured, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath::hypot;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};

use crate::sc_b11::{
    block, chamfer, cut, extrude_in, extrude_xy, face_at, fillet, frame, inside, mm, polygon,
    sound, union, vol,
};

/// The lip's width and height, and the bar's.
const LIP: f64 = 0.25;
const FOOT: f64 = 2.4;

#[derive(Clone, Copy, Debug)]
enum Rim {
    Sharp,
    Round(f64),
    Bevel(f64),
}

/// The part, all of it `k` times the size: the bar's top at `top`, its opening's slope `s`, the
/// lip's outer edge as `rim`. The opening's plane moves by `taper` along the bar for each unit of its
/// length, so that the lip is wider at the far end. The part stands `up` from the origin along the bar.
#[derive(Clone, Copy, Debug)]
struct Lip {
    k: f64,
    top: f64,
    s: f64,
    rim: Rim,
    taper: f64,
    up: f64,
}

const fn lip(s: f64) -> Lip {
    Lip {
        k: 1.0,
        top: 5.0,
        s,
        rim: Rim::Sharp,
        taper: 0.0,
        up: 0.0,
    }
}

impl Lip {
    fn body(self) -> Brep {
        let Self {
            k,
            top,
            s,
            rim,
            taper,
            ..
        } = self;
        let outline = [
            [0.0, 0.0],
            [3.0, 0.0],
            [3.0, top],
            [LIP + (top - FOOT) * s, top],
            [LIP, FOOT],
            [0.0, FOOT],
        ];
        let bar = if taper == 0.0 {
            extrude_xy(polygon(&outline.map(|p| p.map(|x| x * k))), 0.0, 20.0 * k)
        } else {
            // what stands over the lip taken off by a prism along the line of the opening and the lip's top
            let along = frame([0.0; 3], [taper, 0.0, 1.0], [1.0, 0.0, -taper]);
            let over = [
                [-5.0, FOOT],
                [LIP, FOOT],
                [LIP + (8.0 - FOOT) * s, 8.0],
                [-5.0, 8.0],
            ];
            let over = polygon(&over.map(|p| p.map(|x| x * k)));
            cut(
                &block([0.0; 3], [3.0 * k, top * k, 20.0 * k]),
                &extrude_in(&along, over, Vec::new(), -5.0 * k, 25.0 * k),
            )
        };
        let b = [-4.0, 20.0].iter().fold(bar, |b, &z| {
            let end = block([0.0, 0.0, z * k], [3.0 * k, 8.0 * k, 4.0 * k]);
            union(&b, &end)
        });
        let edge = [[0.0, FOOT * k, 10.0 * k]];
        match rim {
            Rim::Sharp => b,
            Rim::Round(r) => fillet(&b, &edge, r * k),
            Rim::Bevel(c) => chamfer(&b, &edge, c * k),
        }
    }

    /// The volume shelled `t` (all for `k` 1) where the lip is kept, and where the wall ends on the opening.
    fn left(self, t: f64) -> [f64; 2] {
        let Self { top, s, rim, .. } = self;
        let over = top - FOOT;
        // the width half way along: the volume is linear in it but for the square of the taper
        let wide = LIP + 10.0 * self.taper;
        let off = match rim {
            Rim::Sharp => 0.0,
            Rim::Round(r) => (1.0 - core::f64::consts::FRAC_PI_4) * r * r,
            Rim::Bevel(c) => 0.5 * c * c,
        };
        let stock = 3.0 * 28.0 * top + 2.0 * 3.0 * 4.0 * (8.0 - top)
            - 20.0 * (wide * over + 0.5 * s * over * over + off);
        let cavity = (3.0 - 2.0 * t) * (28.0 - 2.0 * t) * (top - 2.0 * t)
            + 2.0 * (3.0 - 2.0 * t) * (4.0 - 2.0 * t) * (8.0 - top);
        // between the wall's inset and the opening's line, from the lip's top moved in to the bar's
        let beside = over * (t - wide) - 0.5 * s * ((over - t) * (over - t) - t * t);
        let past = (over - t - (t - wide) / s).max(0.0);
        let long = 20.0 + 2.0 * t;
        [
            stock - cavity - long * beside,
            stock - cavity + long * 0.5 * s * past * past,
        ]
    }

    /// The volume where the opening stays closed (all for `k` 1, a top of 5 and no taper): a hollow with a wall behind
    /// every side, the opening's `t` square to it.
    fn closed(self, t: f64) -> f64 {
        let over = self.top - FOOT;
        // the opening's inset along the cavity's, over the height between the insets of the ledge and the top
        let along = LIP + self.s * (0.5 * over - t) + t * hypot(self.s, 1.0) - t;
        // where the cavity ends on the opening's own line, `left` has the stock less the cavity
        let past = (over - t - (t - LIP) / self.s).max(0.0);
        let long = 20.0 + 2.0 * t;
        self.left(t)[1] - long * 0.5 * self.s * past * past + long * over * along
    }

    /// The volume with the lip kept and the wall whole up to its top: what the wall's inset and the opening's line
    /// have between them, from the lip's top moved in to the lip's top, stays solid too. So it does behind the end
    /// blocks' fronts, up to the sides they have beside the opening, over the lip's top.
    fn whole(self, t: f64) -> f64 {
        let wide = LIP + 10.0 * self.taper;
        // the width of that at the lip's top, and `t` under it
        let (a, b) = (t - wide, t - wide + self.s * t);
        let area = if b >= 0.0 {
            0.5 * t * (a + b)
        } else if a > 0.0 {
            0.5 * a * a / -self.s
        } else {
            0.0
        };
        // over the lip, `over` high to the cavity's far end, `a` wide at its foot and `s` less for each unit up
        let over = self.top - FOOT - t;
        let c = a - self.s * over;
        let beside = if a >= 0.0 && c >= 0.0 {
            0.5 * over * (a + c)
        } else if c > 0.0 {
            0.5 * c * c / -self.s
        } else if a > 0.0 {
            0.5 * a * a / self.s
        } else {
            0.0
        };
        self.left(t)[0] + (20.0 + 2.0 * t) * area + 2.0 * t * beside
    }

    /// The slope at which the wall's inset meets the opening just at the cavity's far end.
    fn limit(self, t: f64) -> f64 {
        (t - LIP) / (self.top - FOOT - t)
    }
}

#[derive(Clone, Copy, Debug)]
struct Way {
    spun: bool,
    net: bool,
    proofs: Proofs,
}

const PLAIN: Way = Way {
    spun: false,
    net: false,
    proofs: Proofs::Prove,
};

const WAYS: [Way; 4] = [
    PLAIN,
    Way {
        spun: true,
        proofs: Proofs::Sample,
        ..PLAIN
    },
    Way { net: true, ..PLAIN },
    Way {
        spun: true,
        net: true,
        proofs: Proofs::Sample,
    },
];

/// What a shell came to: the body, turned back, its volume for `k` 1, what is said of a thin wall, and whether the
/// opening is named as left closed.
struct Made {
    body: Brep,
    volume: f64,
    thin: Vec<[Option<f64>; 2]>,
    closed: bool,
}

/// `b` moved by `z` along the bar.
fn moved(b: &Brep, z: f64) -> Brep {
    placed(b, [Vec3::X, Vec3::Y, Vec3::Z], Point3::new(0.0, 0.0, z))
}

fn placed(b: &Brep, [x, y, z]: [Vec3; 3], at: Point3) -> Brep {
    let doc = Document::with_resolution(b.resolution());
    let mut d = b.edit();
    d.transform(&Affine::from_axes(x, y, z, at), &doc).unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

fn turned(b: &Brep, back: bool) -> Brep {
    let [x, y, z] = [
        [0.6, 0.8, 0.0],
        [-0.224, 0.168, 0.96],
        [0.768, -0.576, 0.28],
    ];
    let axes = if back {
        [0, 1, 2].map(|i| Vec3::new(x[i], y[i], z[i]))
    } else {
        [x, y, z].map(|a| Vec3::new(a[0], a[1], a[2]))
    };
    placed(b, axes, Point3::ORIGIN)
}

/// `p` shelled `t` (for `k` 1), its leaning side open.
fn made(p: Lip, t: f64, way: Way) -> Result<Made, OffsetError> {
    let name = format!("{p:?} wall {t} {way:?}");
    let b = p.body();
    let mid = 0.5 * (p.top - FOOT);
    let open = face_at(
        &b,
        [LIP + mid * p.s + 10.0 * p.taper, FOOT + mid, 10.0].map(|x| x * p.k),
    );
    // on what the rim leaves of the lip's top
    let top = face_at(&b, [0.24, FOOT, 10.0].map(|x| x * p.k));
    let b = if p.up == 0.0 { b } else { moved(&b, p.up) };
    let b = if way.spun { turned(&b, false) } else { b };
    let b = if way.net {
        scx_bodyq::nurbs_twin(&b, &[]).unwrap().body
    } else {
        b
    };
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(way.proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = shell(&b, &[open], mm(-t * p.k), Join::Extend, &mut cx)?;
    let body = if way.spun {
        turned(&done.body, true)
    } else {
        done.body
    };
    let body = if p.up == 0.0 {
        body
    } else {
        moved(&body, -p.up)
    };
    sound(&name, &body);
    let thin = done
        .report
        .warnings
        .iter()
        .filter_map(|w: &Warning| match w.kind {
            WarningKind::ThinBesideOpening { thinnest, largest } => {
                assert_eq!(w.entity, Entity::Face(top), "{name}");
                Some([thinnest.map(|x| x.mm() / p.k), Some(largest.mm() / p.k)])
            }
            _ => None,
        })
        .collect();
    let shut = WarningKind::PickNotHonoured {
        why: NotHonoured::ShellSealed,
    };
    let closed =
        (done.report.warnings.iter()).any(|w| w.entity == Entity::Face(open) && w.kind == shut);
    Ok(Made {
        volume: vol(&body) / (p.k * p.k * p.k),
        body,
        thin,
        closed,
    })
}

fn near(a: f64, b: f64, what: &str) {
    assert!(
        (a - b).abs() <= 1e-8 * b.abs().max(1.0),
        "{what}: {a} for {b}"
    );
}

/// The lip is kept, the wall beside it is whole up to the lip's top, and nothing is said, under a leaning opening as under an
/// upright one.
fn kept(p: Lip, t: f64, way: Way) {
    let name = format!("{p:?} wall {t} {way:?}");
    let m = made(p, t, way);
    let m = m.unwrap_or_else(|e| panic!("{name}: {e:?}"));
    near(m.volume, p.whole(t), &name);
    assert!(m.thin.is_empty(), "{name}: {:?}", m.thin);
    for (x, material) in [(t - 2e-3, true), (t + 2e-3, false)] {
        let q = [x, FOOT - 1e-3, 10.0].map(|x| x * p.k);
        assert_eq!(inside(&m.body, q), material, "{name}: {q:?}");
    }
}

/// Every lean at which the wall's inset misses the opening, none and the other way too, has the
/// lip kept and the wall beside it whole up to the lip's top, on planes and on nets, up to the very lean at
/// which the two meet at the cavity's far end. From there on the wall ends on the opening, whole, and
/// nothing is said, or the shell is refused by the lip's name.
#[test]
fn a_wall_that_misses_the_opening_is_whole_up_to_the_lip_or_refused() {
    for t in [0.3, 0.4, 0.5] {
        let limit = lip(0.0).limit(t);
        for s in [-0.09, -0.02, 0.0, 1e-3, 0.5 * limit, 0.99 * limit] {
            for way in WAYS {
                kept(lip(s), t, way);
            }
        }
        for s in [1.01 * limit, 0.5 * (limit + 0.1), 0.12, 0.2, 0.4] {
            for way in WAYS {
                let name = format!("slope {s} wall {t} {way:?}");
                // the lip's side meets the opening under the bar's foot
                let closes = LIP / s < FOOT;
                match made(lip(s), t, way) {
                    Ok(m) if closes && s > limit => {
                        near(m.volume, lip(s).left(t)[1], &name);
                        assert!(m.thin.is_empty(), "{name}: {:?}", m.thin);
                    }
                    Err(OffsetError::FaceCloses { largest, .. }) if !closes && s > limit => {
                        near(largest.mm(), LIP / (1.0 + s), &name);
                    }
                    Ok(m) if s < limit => {
                        near(m.volume, lip(s).whole(t), &name);
                        assert!(m.thin.is_empty(), "{name}: {:?}", m.thin);
                    }
                    other => panic!("{name}: {:?}", other.map(|m| m.volume)),
                }
            }
        }
    }
}

/// Where the bodies of the tests below stand.
const PLACES: [f64; 3] = [0.0, 1_048_576.0, -262_144.0];

/// An opening that runs along the bar to 4.8e-6 over its 20 only, half the zone: the shell
/// is the same wherever the part stands. Read at the point of
/// its line nearest the origin, the lip had no width 2^20 off and was 0.3125 wide at -2^18.
#[test]
fn a_lip_that_widens_a_little_is_read_at_its_own_ends() {
    let taper = 1.0 / 4_194_304.0;
    for up in PLACES {
        for s in [0.01, 0.05] {
            for way in WAYS {
                let p = Lip {
                    taper,
                    up,
                    ..lip(s)
                };
                kept(p, 0.4, way);
            }
        }
        // past the lean where the wall ends on the opening
        let p = Lip {
            taper,
            up,
            ..lip(0.2)
        };
        let m = made(p, 0.4, PLAIN).unwrap();
        near(m.volume, p.left(0.4)[1], &format!("{p:?}"));
        assert!(m.thin.is_empty(), "{p:?}: {:?}", m.thin);
    }
}

/// The widening lip at the lean where the wall's inset meets the opening just at the cavity's far end. Where
/// it meets it there on half of the bar only, the strip is offset as any other face: never refused by the
/// lip's name, as the wide end alone would be. Under that lean the lip is kept, over it the
/// name is given with the narrow end's size, each wherever the part stands.
#[test]
fn a_lip_past_the_switch_at_one_end_only_is_no_strip() {
    let taper = 1.0 / 4_194_304.0;
    // the lean of the switch falls by 20 taper / 2.2 = 2.2e-6 from the narrow end to the wide one
    let limit = lip(0.0).limit(0.4);
    for way in WAYS {
        for by in [-3e-5, -1.1e-6, 1e-6] {
            let s = limit + by;
            let mut answers = PLACES.map(|up| {
                let p = Lip {
                    taper,
                    up,
                    ..lip(s)
                };
                let name = format!("{p:?} {way:?}");
                if by < -1e-5 {
                    kept(p, 0.4, way);
                    return true;
                }
                match made(p, 0.4, way) {
                    Err(OffsetError::FaceCloses { largest, .. }) if by > 0.0 => {
                        near(largest.mm(), LIP / (1.0 + s), &name);
                        false
                    }
                    // the opening's end is narrower than the zone there: refused for that, or built
                    Err(OffsetError::Unsupported(_) | OffsetError::FaceCloses { .. })
                        if by < 0.0 =>
                    {
                        false
                    }
                    Ok(m) if by < 0.0 => {
                        near(m.volume, p.whole(0.4), &name);
                        assert!(m.thin.is_empty(), "{name}: {:?}", m.thin);
                        true
                    }
                    other => panic!("{name}: {:?}", other.map(|m| m.volume)),
                }
            });
            answers.sort_unstable();
            assert_eq!(answers[0], answers[2], "{by} {way:?} by place");
        }
    }
}

/// The same part with its planes read from nets on a body turned in space, which no longer run along one
/// direction to rounding, wherever it stands.
#[test]
fn a_turned_part_of_nets_is_read_the_same_wherever_it_stands() {
    for up in PLACES {
        for s in [0.0, 1e-3, 0.05] {
            let p = Lip { up, ..lip(s) };
            kept(p, 0.4, WAYS[3]);
        }
    }
}

/// A part ten times the size, walls 3 and 4: the same answers.
#[test]
fn a_part_ten_times_the_size_has_the_same_answers() {
    for (s, t) in [(-0.05_f64, 0.4), (0.0, 0.4), (0.05, 0.4), (0.02, 0.3)] {
        let p = Lip { k: 10.0, ..lip(s) };
        kept(p, t, WAYS[1]);
    }
}

/// An opening that leans out far over a thin lip: the lip's top, moved in, still faces the right way.
#[test]
fn a_wall_under_an_opening_leaning_out_is_never_thin() {
    for t in [0.3, 0.4] {
        let p = Lip {
            top: 3.0,
            ..lip(-0.4)
        };
        kept(p, t, PLAIN);
    }
}

/// At the wall where the lip's top closes, less a hair, the shell is whole; a hair more is as any wall over it.
#[test]
fn a_wall_a_hair_either_side_of_the_lips_width_is_never_thin() {
    for s in [-0.09_f64, 0.0, 0.03, 0.06] {
        let largest = LIP / (1.0 + s.max(0.0));
        // (leaning out, the end blocks' sides are narrower than the lip)
        let fits = made(lip(s), largest - 1e-4, PLAIN).unwrap();
        near(fits.volume, lip(s).whole(largest - 1e-4), "fits");
        assert!(fits.thin.is_empty(), "slope {s}: {:?}", fits.thin);
        let over = largest + 1e-3;
        if s <= lip(s).limit(over) {
            kept(lip(s), over, PLAIN);
        }
    }
}

/// A rounded or chamfered outer edge of the lip: a wall thinner than the lip is built. One thicker uses the lip up. Where
/// the wall's inset meets the opening in the cavity the wall ends on it, as with a sharp edge; where it doesn't, the
/// walls close the cavity before it: the opening gets a wall of its own and is named as left closed, or the shell is
/// refused. The chamfer is not moved in with a wall as thick as
/// that, so where the opening leans the wall square to it would be thinner than asked at its top edge: the three-cornered
/// piece that is lacking there is made whole (row `PF14065`).
#[test]
fn a_lip_with_its_edge_taken_off_is_whole_or_refused() {
    for rim in [Rim::Round(0.1), Rim::Round(0.2), Rim::Bevel(0.1)] {
        for s in [-0.05, 0.0, 0.05, 0.08, 0.2] {
            let p = Lip { rim, ..lip(s) };
            let name = format!("{p:?}");
            for way in WAYS {
                match made(p, 0.4, way) {
                    Ok(m) => {
                        let meets = s > p.limit(0.4);
                        let want = if meets { p.left(0.4)[1] } else { p.closed(0.4) };
                        near(m.volume, want, &format!("{name} {way:?}"));
                        assert_eq!(m.closed, !meets, "{name} {way:?}");
                        assert!(m.thin.is_empty(), "{name} {way:?}: {:?}", m.thin);
                    }
                    Err(e) => assert!(
                        matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                        "{name} {way:?}: {e:?}"
                    ),
                }
            }
            let m = made(p, 0.2, PLAIN);
            // square to the chamfer from its top edge, 0.1 along the lip's top, to the opening's line
            let square = match rim {
                Rim::Bevel(c) => (LIP - c) * core::f64::consts::SQRT_2 / (1.0 + s),
                _ => f64::INFINITY,
            };
            let m = m.unwrap_or_else(|e| panic!("{name}: {e:?}"));
            // what the wall square to the chamfer is short by, and the way the opening's line runs off from there
            let short = (0.2 - square).max(0.0);
            let piece = 0.5 * short * short * (1.0 + s) / (1.0 - s);
            near(m.volume, p.whole(0.2) + 20.4 * piece, &name);
            assert!(m.thin.is_empty(), "{name}: {:?}", m.thin);
        }
    }
}

/// An outward wall is whole beside the lip at every lean, and nothing is said.
#[test]
fn an_outward_wall_beside_a_leaning_opening_is_whole() {
    let t = 0.4;
    for s in [0.0, 0.05, 0.08, 0.2] {
        let m = made(lip(s), -t, PLAIN).unwrap();
        let grown = 3.8 * 28.8 * 5.8 + 2.0 * 3.8 * 4.8 * 3.0
            - 19.2 * (2.6 * (LIP + t) + 0.5 * s * (3.0 * 3.0 - t * t));
        let stock = 479.0 - 10.0 * s * 2.6 * 2.6;
        near(m.volume, grown - stock, &format!("slope {s}"));
        assert!(m.thin.is_empty(), "slope {s}: {:?}", m.thin);
    }
}
