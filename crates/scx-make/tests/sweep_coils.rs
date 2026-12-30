// Written for solidcorex. Apache-2.0.
//! A profile swept along a helix of more than one turn whose coils run into each other (issue
//! 2253): refused, naming the pitch and the pitch it needs, and never where the coils stay apart.
//!
//! The limits follow from the shape:
//!
//! - **A disc** square to the path. Two of its sections first touch along the shortest chord
//!   between two turns, which is square to the path at both ends and so lies in both sections:
//!   the coils meet where that chord is shorter than the disc's diameter ([`chord`]). The turns
//!   lean, so the chord is shorter than the pitch.
//! - **A rectangle kept upright** to the helix's axis is carried by the helix's own screw. Its
//!   corner at `(u, v)`, `u` outwards and `v` up its side, stands at the height
//!   `a v / c + b atan(b v / (c (a + u)))` once screwed back into the half-plane it started in
//!   (`a` the radius, `b` the rise a radian, `c = hypot(a, b)`). Of its top edge the inner corner
//!   stands highest, so the coils meet where twice that height is more than the pitch
//!   ([`upright`]).
//! - **A bar carried square to the path** turns about it as it goes, so two coils don't stand the
//!   same way. Two convex sections first touch at a corner of one of them, so its corners alone are
//!   followed in space onto the section of the next coil and of the one before ([`corners`]).
//!
//! A section square to the path with its centroid on it sweeps its area times the path's length
//! (Pappus).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{MakeError, Orientation, Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

/// How far apart, or into each other, the coils on either side of a limit lie (mm).
const NEAR: f64 = 1e-4;

fn doc() -> Document {
    Document::default()
}

fn circle(at: (f64, f64), r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(at.0, at.1), r, Sense::Forward)]
}

fn rectangle(u: (f64, f64), v: (f64, f64)) -> Vec<Segment> {
    let c = [(u.0, v.0), (u.1, v.0), (u.1, v.1), (u.0, v.1)].map(|(x, y)| Point2::new(x, y));
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

/// A helix of radius `a` about `axis` from `start`, `start` itself `out` from the axis.
#[derive(Clone, Copy)]
struct Helix {
    a: f64,
    /// Below nothing for a left-hand helix.
    pitch: f64,
    turns: f64,
    centre: Point3,
    axis: UnitVec3,
    out: UnitVec3,
}

impl Helix {
    /// About z through the origin, from the x axis.
    fn new(a: f64, pitch: f64, turns: f64) -> Self {
        Self {
            a,
            pitch,
            turns,
            centre: Point3::ORIGIN,
            axis: UnitVec3::Z,
            out: UnitVec3::X,
        }
    }

    fn rise(self) -> f64 {
        self.pitch / TAU
    }

    fn start(self) -> Point3 {
        self.centre + self.out.as_vec() * self.a
    }

    fn piece(self) -> Piece {
        Piece::Helix {
            centre: self.centre,
            axis: self.axis,
            start: self.start(),
            angle: self.turns * TAU,
            rise: self.rise(),
        }
    }

    /// The plane square to its start, x outwards.
    fn plane(self) -> Frame {
        let k = self.axis.as_vec();
        let t = k.cross(self.out.as_vec()) * self.a + k * self.rise();
        Frame::new(self.start(), t, self.out.as_vec()).unwrap()
    }

    fn length(self) -> f64 {
        self.turns * TAU * fmath::hypot(self.a, self.rise())
    }

    fn sweep(self, profile: &Region, shape: Shape) -> Result<Brep, MakeError> {
        along(profile, &self.plane(), &[self.piece()], shape)
    }
}

fn along(
    profile: &Region,
    plane: &Frame,
    pieces: &[Piece],
    shape: Shape,
) -> Result<Brep, MakeError> {
    let d = doc();
    let path = Path::new(pieces, d.resolution()).unwrap();
    let frame = PathFrame::Shaped(shape);
    sweep(profile, plane, &path, &frame, &mut PlainCx::new().cx(&d)).map(|m| m.body)
}

const UPRIGHT: Shape = Shape {
    orientation: Orientation::Direction {
        along: UnitVec3::Z,
        least_sine: 1e-3,
    },
    ..Shape::PLAIN
};

/// How far on the nearest place of the next turn lies, along a helix of radius `a` and pitch
/// `pitch`: where the slope `2 a^2 sin t + 2 b^2 t` of the chord's square
/// `4 a^2 sin^2(t / 2) + b^2 t^2` is nothing, short of a whole turn `t`.
fn nearest(a: f64, pitch: f64) -> f64 {
    let b = pitch / TAU;
    let slope = |t: f64| a * a * fmath::sin(t) + b * b * t;
    let (mut lo, mut hi) = (TAU - 1.0, TAU);
    assert!(slope(lo) < 0.0 && slope(hi) > 0.0);
    for _ in 0..100 {
        let t = 0.5 * (lo + hi);
        if slope(t) < 0.0 { lo = t } else { hi = t }
    }
    lo
}

/// The shortest chord between two turns: the one to [`nearest`].
fn chord(a: f64, pitch: f64) -> f64 {
    let t = nearest(a, pitch);
    fmath::hypot(2.0 * a * fmath::sin(0.5 * t), pitch / TAU * t)
}

/// How deep a corner of a section of the bar `2 u x 2 v`, carried square to `h` from flat, lies in
/// the section a turn on or a turn back at the most (below nothing while the coils stay apart):
/// each corner's place in space, the section whose plane holds it found by halving the turn, and
/// how far inside the four sides it lies there. The bar turns by `twist` more about the path and
/// grows to `scale` of its size, both evenly over the helix.
fn corners(h: Helix, (u, v): (f64, f64), (twist, scale): (f64, f64)) -> f64 {
    let (a, b, end) = (h.a, h.rise(), h.turns * TAU);
    let c = fmath::hypot(a, b);
    // the section at the turn `p`: its place, the tangent, and the bar's own two directions, which
    // turn back about the tangent by `b p / c` and on by the twist
    let section = |p: f64| {
        let ((s, co), (ts, tc)) = (
            fmath::sin_cos(p),
            fmath::sin_cos(twist * p / end - b * p / c),
        );
        let (out, on) = (Vec3::new(co, s, 0.0), Vec3::new(-s, co, 0.0));
        let t = (on * a + Vec3::Z * b) * (1.0 / c);
        let side = t.cross(out);
        let at = Point3::ORIGIN + out * a + Vec3::Z * (b * p);
        (at, t, out * tc + side * ts, side * tc - out * ts)
    };
    let size = |p: f64| 1.0 + (scale - 1.0) * p / end;
    let inside = |p: f64, (x, y): (f64, f64), way: f64| {
        let (at, _, ex, ey) = section(p);
        let q = at + (ex * x + ey * y) * size(p);
        let ahead = |p: f64| {
            let (at, t, ..) = section(p);
            t.dot(q - at) > 0.0
        };
        let (mut lo, mut hi) = (p + way * TAU - 1.2, p + way * TAU + 1.2);
        if !ahead(lo) || ahead(hi) {
            return f64::NEG_INFINITY;
        }
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            if ahead(mid) { lo = mid } else { hi = mid }
        }
        if !(0.0..=end).contains(&lo) {
            return f64::NEG_INFINITY;
        }
        let (at, _, ex, ey) = section(lo);
        let w = q - at;
        (u * size(lo) - w.dot(ex).abs()).min(v * size(lo) - w.dot(ey).abs())
    };
    let mut most = f64::NEG_INFINITY;
    for corner in [(u, v), (u, -v), (-u, v), (-u, -v)] {
        for way in [1.0, -1.0] {
            let step = end / 200.0;
            let read = |p: f64| inside(p, corner, way);
            let best = (0..=200)
                .map(|i| f64::from(i) * step)
                .max_by(|&p, &q| read(p).total_cmp(&read(q)))
                .unwrap();
            let (mut lo, mut hi) = ((best - step).max(0.0), (best + step).min(end));
            for _ in 0..60 {
                let (p, q) = (lo + 0.382 * (hi - lo), lo + 0.618 * (hi - lo));
                if read(p) > read(q) { hi = q } else { lo = p }
            }
            most = most.max(read(best)).max(read(0.5 * (lo + hi)));
        }
    }
    most
}

/// The height, screwed back, that an upright rectangle `tall` with its inner side at the radius
/// `inner` takes up (module docs).
fn upright(a: f64, pitch: f64, inner: f64, tall: f64) -> f64 {
    let b = pitch / TAU;
    let c = fmath::hypot(a, b);
    let v = 0.5 * tall;
    2.0 * (a * v / c + b * fmath::atan2(b * v, c * inner))
}

/// The `x` in `lo..hi` where `f`, rising, comes to `want`.
fn solve((mut lo, mut hi): (f64, f64), want: f64, f: impl Fn(f64) -> f64) -> f64 {
    assert!(f(lo) < want && f(hi) > want);
    for _ in 0..100 {
        let x = 0.5 * (lo + hi);
        if f(x) < want { lo = x } else { hi = x }
    }
    lo
}

fn full(body: &Brep, what: &str) {
    let d = doc();
    let found = scx_check::check(body, &mut PlainCx::new().cx(&d), Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}: {found:?}"
    );
    assert_eq!(found.class, Class::Solid, "{what}");
}

fn volume(body: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-7).unwrap());
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    mass(body, &spec, scratch, budget, &Stop::new())
        .unwrap()
        .volume
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!((got - want).abs() <= rel * want, "{what}: {got} for {want}");
}

/// Refused as coils that meet: its message.
fn refused(got: Result<Brep, MakeError>, what: &str) -> String {
    let Err(e) = got else {
        panic!("{what}: built");
    };
    assert_eq!(e.name(), "coils_meet", "{what}: {e}");
    e.to_string()
}

/// The issue's first shape: a disc of radius 3 along two turns of pitch 5 is 6 across, and the
/// turns are 4.984 apart. The refusal names the pitch and the one the disc needs, where the
/// chord is 6: 6.0276, more than the disc's 6, as the turns lean.
#[test]
fn a_disc_wider_than_the_way_between_two_turns_is_refused() {
    let disc = region(circle((0.0, 0.0), 3.0), Vec::new());
    let said = refused(
        Helix::new(10.0, 5.0, 2.0).sweep(&disc, Shape::PLAIN),
        "pitch 5",
    );
    assert!(said.contains("rises 5 mm a turn"), "{said}");
    let needs: f64 = said
        .rsplit("a pitch of ")
        .next()
        .and_then(|s| s.strip_suffix(" mm"))
        .and_then(|s| s.parse().ok())
        .unwrap_or_else(|| panic!("{said}"));
    let limit = solve((6.0, 7.0), 6.0, |p| chord(10.0, p));
    assert!((needs - limit).abs() <= NEAR, "{needs} for {limit}");
    // and the pitch it names builds
    let named = Helix::new(10.0, needs, 2.0);
    let body = named.sweep(&disc, Shape::PLAIN).unwrap();
    assert_eq!(body.faces().count(), 3, "at the pitch it names");
}

/// The issue's second shape: at a pitch of 8 the coils stay about 2 apart.
#[test]
fn a_disc_along_two_turns_that_stay_apart_builds() {
    let h = Helix::new(10.0, 8.0, 2.0);
    let disc = region(circle((0.0, 0.0), 3.0), Vec::new());
    let body = h.sweep(&disc, Shape::PLAIN).unwrap();
    full(&body, "pitch 8");
    near(volume(&body), 9.0 * PI * h.length(), 1e-6, "pitch 8");
}

/// Coils a ten thousandth apart build, and coils as far into each other are refused, on both
/// hands and with the helix moved and turned.
#[test]
fn the_limit_of_a_disc_is_the_way_between_two_turns() {
    let moved = Helix {
        centre: Point3::new(40.0, -70.0, 25.0),
        axis: Vec3::new(2.0, -1.0, 2.0).normalized().unwrap(),
        out: Vec3::new(1.0, 2.0, 0.0).normalized().unwrap(),
        ..Helix::new(10.0, 5.0, 2.0)
    };
    for (what, h) in [
        ("right hand", Helix::new(10.0, 5.0, 2.0)),
        ("left hand", Helix::new(10.0, -5.0, 2.0)),
        ("moved", moved),
        ("steep", Helix::new(5.0, 9.0, 3.5)),
    ] {
        // the nearest place lies short of a whole turn, the steeper the more
        let on = nearest(h.a, h.pitch.abs()) / TAU;
        let want = if what == "steep" { 0.9212 } else { 0.9937 };
        assert!((on - want).abs() < 1e-4, "{what}: {on} of a turn");
        let half = 0.5 * chord(h.a, h.pitch.abs());
        let disc = |r: f64| region(circle((0.0, 0.0), r), Vec::new());
        refused(h.sweep(&disc(half + 0.5 * NEAR), Shape::PLAIN), what);
        let body = h.sweep(&disc(half - 0.5 * NEAR), Shape::PLAIN).unwrap();
        assert_eq!(body.faces().count(), 3, "{what}");
    }
}

/// Coils a ten thousandth apart pass the Full check.
#[test]
fn coils_a_ten_thousandth_apart_are_clean() {
    let h = Helix::new(10.0, 5.0, 2.0);
    let r = 0.5 * (chord(10.0, 5.0) - NEAR);
    let disc = region(circle((0.0, 0.0), r), Vec::new());
    full(&h.sweep(&disc, Shape::PLAIN).unwrap(), "a ten thousandth");
}

/// A helix between two straight ends, which keep the end faces out of the coils' way.
#[test]
fn coils_between_straight_ends_are_read_too() {
    let disc = region(circle((0.0, 0.0), 3.0), Vec::new());
    let ended = |h: Helix| {
        let (s, c) = fmath::sin_cos(h.turns * TAU);
        let t0 = h.plane().z().as_vec();
        let end = Point3::new(h.a * c, h.a * s, h.pitch * h.turns);
        let t1 = Vec3::new(c * t0.x - s * t0.y, s * t0.x + c * t0.y, t0.z);
        let from = h.start() - t0 * 12.0;
        let lead = Piece::Line {
            from,
            to: h.start(),
        };
        let out = Piece::Line {
            from: end,
            to: end + t1 * 12.0,
        };
        let plane = Frame::new(from, t0, Vec3::X).unwrap();
        along(&disc, &plane, &[lead, h.piece(), out], Shape::PLAIN)
    };
    let said = refused(ended(Helix::new(10.0, 5.0, 2.0)), "pitch 5");
    assert!(said.starts_with("path piece 1's helix"), "{said}");
    let h = Helix::new(10.0, 8.0, 2.0);
    let body = ended(h).unwrap();
    full(&body, "pitch 8");
    let length = h.length() + 24.0;
    near(volume(&body), 9.0 * PI * length, 1e-6, "pitch 8");
}

/// A flat bar, 6 wide and 2 thick, lies flat at both ends of 6.3 turns: carried square to the
/// path it turns 28.6 degrees back in each, and half way it stands 6 tall on a pitch of 5.
#[test]
fn a_bar_that_stands_up_half_way_is_refused() {
    let bar = region(rectangle((-3.0, 3.0), (-1.0, 1.0)), Vec::new());
    let coil = |pitch: f64| Helix::new(10.0, pitch, 6.3);
    refused(coil(5.0).sweep(&bar, Shape::PLAIN), "6.3 turns");
    // the pitch at which it just fits, 6.35675, and two ten thousandths either side of it
    let half = (3.0, 1.0);
    let fits = solve((6.0, 7.0), 0.0, |p| -corners(coil(p), half, (0.0, 1.0)));
    assert!((fits - 6.356_75).abs() < 1e-4, "{fits}");
    let (under, over) = (coil(fits - 2.0 * NEAR), coil(fits + 2.0 * NEAR));
    assert!(corners(under, half, (0.0, 1.0)) > NEAR && corners(over, half, (0.0, 1.0)) < -NEAR);
    refused(under.sweep(&bar, Shape::PLAIN), "just too low a pitch");
    let body = over.sweep(&bar, Shape::PLAIN).unwrap();
    full(&body, "just fitting");
    // two turns end before it stands: its corners reach 3 sin 57 + cos 57 = 3.1 at the most
    let h = Helix::new(10.0, 7.0, 2.0);
    let body = h.sweep(&bar, Shape::PLAIN).unwrap();
    full(&body, "2 turns");
    near(volume(&body), 12.0 * h.length(), 1e-6, "2 turns");
}

/// A bar twisted along the helix, one that grows and one that does both and shrinks: the pitch at
/// which each just fits is followed in space, corner by corner ([`corners`]), and two ten
/// thousandths either side of it the sweep is refused and built.
#[test]
fn the_limit_of_a_twisted_and_of_a_growing_bar() {
    let half = (2.0, 1.0);
    let bar = region(rectangle((-half.0, half.0), (-half.1, half.1)), Vec::new());
    for (what, twist, scale) in [
        ("twisted", 2.0, 1.0),
        ("twisted back", -2.0, 1.0),
        ("growing", 0.0, 1.5),
        ("twisted and shrinking", 1.0, 0.7),
    ] {
        let coil = |pitch: f64| Helix::new(10.0, pitch, 3.3);
        let deep = |pitch: f64| corners(coil(pitch), half, (twist, scale));
        let fits = solve((2.0, 8.0), 0.0, |p| -deep(p));
        let (under, over) = (fits - 2.0 * NEAR, fits + 2.0 * NEAR);
        assert!(
            deep(under) > 0.5 * NEAR && deep(over) < -0.5 * NEAR,
            "{what}"
        );
        let shape = Shape {
            twist,
            end_scale: scale,
            ..Shape::PLAIN
        };
        refused(coil(under).sweep(&bar, shape), what);
        let body = coil(over)
            .sweep(&bar, shape)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(body.faces().count(), 6, "{what}");
    }
}

/// The search is paid from the call's budget: with a grant too short for it the sweep ends as a
/// limit, neither built nor refused.
#[test]
fn a_grant_too_short_for_the_search_ends_the_sweep_as_a_limit() {
    // read at every section: its corners reach 2.5, more than half the way between the turns,
    // and never face each other
    let growing = Shape {
        end_scale: 1.01,
        ..Shape::PLAIN
    };
    let h = Helix::new(10.0, 5.0, 3.0);
    let square = region(rectangle((-1.75, 1.75), (-1.75, 1.75)), Vec::new());
    let with = |own: &mut PlainCx| {
        let d = doc();
        let path = Path::new(&[h.piece()], d.resolution()).unwrap();
        let frame = PathFrame::Shaped(growing);
        sweep(&square, &h.plane(), &path, &frame, &mut own.cx(&d)).map(|_| ())
    };
    with(&mut PlainCx::new()).unwrap();
    let e = with(&mut PlainCx::with_budget(500)).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted, "{e}");
}

/// One turn or less is never refused for its coils, whatever the pitch. (A whole turn of pitch 5
/// has its last section run into its first, and is refused as that.)
#[test]
fn one_turn_is_never_refused_for_its_coils() {
    let disc = region(circle((0.0, 0.0), 3.0), Vec::new());
    for turns in [0.5, 0.9] {
        let body = Helix::new(10.0, 5.0, turns).sweep(&disc, Shape::PLAIN);
        assert_eq!(body.unwrap().faces().count(), 3, "{turns} turns");
    }
    let e = Helix::new(10.0, 5.0, 1.0).sweep(&disc, Shape::PLAIN);
    assert_ne!(e.map_or_else(|e| e.name(), |_| "built"), "coils_meet");
}

/// An upright rectangle on the path, beside it either way, and a tall thin one.
#[test]
fn the_limit_of_an_upright_rectangle_is_its_inner_corner() {
    for (a, pitch, from, to) in [
        (10.0, 6.0, -2.0, 2.0),
        (10.0, 6.0, 1.0, 4.0),
        (10.0, 12.0, -5.0, -1.0),
        (6.0, -4.0, -0.25, 0.25),
    ] {
        let what = format!("radius {a}, pitch {pitch}, {from} to {to}");
        let h = Helix::new(a, pitch, 2.25);
        let p = pitch.abs();
        let tall = solve((0.5 * p, 1.1 * p), p, |t| upright(a, p, a + from, t));
        let bar = |t: f64| region(rectangle((from, to), (-0.5 * t, 0.5 * t)), Vec::new());
        refused(h.sweep(&bar(tall + NEAR), UPRIGHT), &what);
        let body = h
            .sweep(&bar(tall - NEAR), UPRIGHT)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(body.faces().count(), 6, "{what}");
    }
}

/// A flat spring whose sides lie on the next coil's along their whole length, with no gap and no
/// overlap, builds; a ten thousandth higher it is refused. The same a hundredth and a thousand
/// times the size, and far from the origin.
#[test]
fn a_flat_spring_whose_coils_just_touch_builds() {
    let far = Point3::new(6e4, -7e4, 4e4);
    for (size, centre) in [
        (1.0, Point3::ORIGIN),
        (1.0, far),
        (0.01, Point3::ORIGIN),
        (1000.0, Point3::ORIGIN),
    ] {
        let what = format!("{size} times, about {centre:?}");
        let (a, pitch) = (8.0 * size, 3.0 * size);
        let h = Helix {
            centre,
            ..Helix::new(a, pitch, 2.25)
        };
        let tall = solve((0.5 * pitch, 1.1 * pitch), pitch, |t| {
            upright(a, pitch, a - size, t)
        });
        let spring = |t: f64| region(rectangle((-size, size), (-0.5 * t, 0.5 * t)), Vec::new());
        let body = h
            .sweep(&spring(tall), UPRIGHT)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(body.faces().count(), 6, "{what}");
        refused(h.sweep(&spring(tall + NEAR), UPRIGHT), &what);
    }
}

/// A square to the path turns against the helix as it goes, so its corners come to face the next
/// coil. Its sections lie between those of the discs in it and about it.
#[test]
fn a_square_is_refused_past_the_disc_in_it_and_built_within_the_one_about_it() {
    let h = Helix::new(10.0, 5.0, 3.0);
    let way = chord(10.0, 5.0);
    let square = |half: f64| region(rectangle((-half, half), (-half, half)), Vec::new());
    refused(
        h.sweep(&square(0.5 * way + NEAR), Shape::PLAIN),
        "disc in it",
    );
    let half = 0.5 * (way - NEAR) * core::f64::consts::FRAC_1_SQRT_2;
    let body = h.sweep(&square(half), Shape::PLAIN).unwrap();
    near(
        volume(&body),
        4.0 * half * half * h.length(),
        1e-6,
        "disc about it",
    );
}

/// A disc that reaches past the axis of a steep helix: its chords only grow with the turn
/// (`b^2 > a^2 / 4.6`, so their slope has no root), and its coils stay clear however wide it is
/// short of the centre of curvature, 10 from the path.
#[test]
fn a_disc_past_the_axis_of_a_steep_helix_builds() {
    let h = Helix::new(2.0, 4.0 * TAU, 2.0);
    let disc = region(circle((0.0, 0.0), 5.0), Vec::new());
    let body = h.sweep(&disc, Shape::PLAIN).unwrap();
    full(&body, "past the axis");
    near(volume(&body), 25.0 * PI * h.length(), 1e-6, "past the axis");
}

/// A pipe's coils meet as the rod's of its outer radius do.
#[test]
fn a_pipe_is_refused_as_the_rod_about_it() {
    let pipe = region(circle((0.0, 0.0), 3.0), vec![circle((0.0, 0.0), 2.0)]);
    refused(
        Helix::new(10.0, 5.0, 2.0).sweep(&pipe, Shape::PLAIN),
        "pipe",
    );
    let h = Helix::new(10.0, 8.0, 2.0);
    let body = h.sweep(&pipe, Shape::PLAIN).unwrap();
    near(volume(&body), 5.0 * PI * h.length(), 1e-6, "pipe");
}

/// A thin tube is refused as the rod is: the place found may lie in the next coil's hole, but the
/// outer walls cross. The message promises no more than that.
#[test]
fn a_thin_tube_is_refused_for_its_outer_walls() {
    let tube = region(circle((0.0, 0.0), 3.0), vec![circle((0.0, 0.0), 2.99)]);
    let said = refused(
        Helix::new(10.0, 5.0, 2.0).sweep(&tube, Shape::PLAIN),
        "tube",
    );
    assert!(
        said.contains("the samples indicate an outer-wall crossing of neighbouring coils"),
        "{said}"
    );
}

/// The helix may follow a line, and may be drawn in pieces of a turn or less.
#[test]
fn the_helix_may_be_one_of_more_pieces() {
    let h = Helix::new(10.0, 5.0, 2.0);
    let disc = region(circle((0.0, 0.0), 3.0), Vec::new());
    let t = h.plane().z().as_vec();
    let from = h.start() - t * 12.0;
    let line = Piece::Line {
        from,
        to: h.start(),
    };
    let lead = Frame::new(from, t, Vec3::X).unwrap();
    let got = along(&disc, &lead, &[line, h.piece()], Shape::PLAIN);
    let said = refused(got, "after a line");
    assert!(said.starts_with("path piece 1's helix"), "{said}");
    let one = Helix { turns: 1.0, ..h };
    let up = Helix {
        centre: Point3::new(0.0, 0.0, 5.0),
        ..one
    };
    let got = along(&disc, &h.plane(), &[one.piece(), up.piece()], Shape::PLAIN);
    let said = refused(got, "in two pieces");
    assert!(said.starts_with("path piece 0's helix"), "{said}");
}
