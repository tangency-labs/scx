// Written for solidcorex. Apache-2.0.
//! `groove_tip_in_sphere`'s hosts (PF6259): the rod's grooved body at its closed form, and the
//! rod's wrap threshold s* = (10 + zA) tan(half), where the rail's lowest point (the section
//! there is the rod's straight generator) reaches the slit's mid-plane.

use scx_brep::Brep;
use scx_curve::Curve;
use scx_lab::case::Value;
use scx_lab::run::{Mode, run, run_mode_body};
use scx_lab::{Point, load};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

const CASE: &str = include_str!("../cases/groove_tip_in_sphere.rhai");
const R: f64 = 10.0;

/// The rod (radius 10, 80 long) less the groove z >= zA, |x| <= (z - zA) tan(half):
/// `4 tan(half) int_zA^R (z - zA) sqrt(R^2 - z^2) dz`.
fn rod_grooved(z_a: f64, half_deg: f64) -> f64 {
    rod_grooved_tilted(z_a, half_deg, 0.0)
}

/// The same with the slit turned `tilt_deg` about z (PF6376). At height z the groove is the
/// strip |x cos t + y sin t| <= (z - zA) tan(half) and the rod the band |y| <= sqrt(R^2 - z^2)
/// (|x| <= 40 holds the strip's ends): their overlap is a parallelogram, the untilted
/// rectangle's area over cos t, so the cut is the untilted cut over cos(tilt).
fn rod_grooved_tilted(z_a: f64, half_deg: f64, tilt_deg: f64) -> f64 {
    let t = fmath::tan(half_deg.to_radians());
    let q = R * R - z_a * z_a;
    let circ = R * R * core::f64::consts::FRAC_PI_4
        - 0.5 * z_a * q.sqrt()
        - 0.5 * R * R * fmath::asin(z_a / R);
    core::f64::consts::PI * R * R * 80.0
        - 4.0 * t * (fmath::powf(q, 1.5) / 3.0 - z_a * circ) / fmath::cos(tilt_deg.to_radians())
}

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

#[test]
fn the_grooved_rod_is_its_closed_form() {
    for (z_a, half) in [(8.0, 45.0), (6.15, 5.0)] {
        let p = at(&[
            ("host", Value::Text("cylinder".into())),
            ("blend", Value::Text("none".into())),
            ("zA", Value::Num(z_a)),
            ("half", Value::Num(half)),
        ]);
        let case = load(CASE, &p).unwrap_or_default();
        let r = run(&case, &[Mode::Sample]);
        let want = rod_grooved(z_a, half);
        let m = r.modes.first();
        assert!(
            m.is_some_and(|m| m.unmet.is_empty()
                && m.volume
                    .is_some_and(|(v, _)| (v - want).abs() < 1e-7 * want)),
            "zA {z_a} half {half}: want {want}, {m:?}"
        );
    }
    // the values the points' notes quote
    assert!((rod_grooved(8.0, 45.0) - 25106.343002788).abs() < 1e-8);
    assert!((rod_grooved(6.15, 5.0) - 25121.118198404).abs() < 1e-8);
}

/// PF6376: `tilt` reaches the rod (it acted on the torus only, so a tilted rod was the
/// untilted body). The tilted grooved rod is its closed form, which differs from the untilted
/// one; the ball, round about z, keeps its volume when the slit turns.
#[test]
fn the_tilt_turns_the_slit_on_every_host() {
    let grooved = |host: &str, z_a: f64, half: f64, tilt: f64| {
        let p = at(&[
            ("host", Value::Text(host.into())),
            ("blend", Value::Text("none".into())),
            ("zA", Value::Num(z_a)),
            ("half", Value::Num(half)),
            ("tilt", Value::Num(tilt)),
        ]);
        let case = load(CASE, &p).unwrap_or_default();
        let r = run(&case, &[Mode::Sample]);
        r.modes
            .first()
            .filter(|m| m.unmet.is_empty())
            .and_then(|m| m.volume)
            .map(|(v, _)| v)
    };
    for (z_a, half, tilt) in [(6.0, 5.0, 20.0), (8.0, 45.0, 15.0)] {
        let want = rod_grooved_tilted(z_a, half, tilt);
        let flat = rod_grooved(z_a, half);
        let got = grooved("cylinder", z_a, half, tilt);
        assert!(
            got.is_some_and(|v| (v - want).abs() < 1e-7 * want),
            "rod zA {z_a} half {half} tilt {tilt}: want {want}, got {got:?}"
        );
        // the tilted cut is larger by the factor 1 / cos(tilt): well clear of the tolerance
        assert!((want - flat).abs() > 0.5, "{want} {flat}");
    }
    let (flat, turned) = (
        grooved("sphere", 8.0, 45.0, 0.0),
        grooved("sphere", 8.0, 45.0, 15.0),
    );
    assert!(
        flat.zip(turned)
            .is_some_and(|(a, b)| (a - b).abs() < 1e-7 * a),
        "ball: {flat:?} {turned:?}"
    );
}

/// The rod cut by wall a's plane alone (`cut plane`, PF6269), at every lean and tilt: what is
/// left is the rod from the plane to its end x = 40. The plane meets the axis at
/// x = -zA tan(half) / cos(tilt), so the volume is pi R^2 (40 + zA tan(half) / cos(tilt)). The cut
/// face is one whole ellipse, one edge from its seam vertex to itself: the section of the rod
/// over the cosine cos(half) cos(tilt) of the plane's normal to the axis in area, on the plane
/// through (0, 0, zA). (The box's corner did not turn with its axes: at half 45, tilt 15 its
/// face passed that point by 1.364.)
#[test]
fn the_rod_cut_by_the_tilted_plane_is_its_closed_form() {
    for (z_a, half, tilt) in [
        (8.0, 45.0, 0.0),
        (8.0, 45.0, 15.0),
        (9.5, 45.0, 20.0),
        (6.0, 5.0, 20.0),
    ] {
        let what = format!("zA {z_a} half {half} tilt {tilt}");
        let p = at(&[
            ("host", Value::Text("cylinder".into())),
            ("cut", Value::Text("plane".into())),
            ("blend", Value::Text("none".into())),
            ("zA", Value::Num(z_a)),
            ("half", Value::Num(half)),
            ("tilt", Value::Num(tilt)),
        ]);
        let case = load(CASE, &p).unwrap_or_default();
        let (report, body) = run_mode_body(&case, Mode::Sample);
        let ([sh, ch], [st, ct]) = (sin_cos(half), sin_cos(tilt));
        let section = core::f64::consts::PI * R * R;
        let want = section * (40.0 + z_a * sh / (ch * ct));
        assert!(
            report.unmet.is_empty()
                && report
                    .volume
                    .is_some_and(|(v, _)| (v - want).abs() < 1e-7 * want),
            "{what}: want {want}, {report:?}"
        );
        // the cut face: the plane whose normal is wall a's
        let normal = Vec3::new(ch * ct, ch * st, -sh);
        let body = body.as_ref();
        let cuts: Vec<_> = body
            .into_iter()
            .flat_map(Brep::faces)
            .filter(|f| match f.surface() {
                Surface::Plane(p) => Vec3::from(p.frame().z()).cross(normal).length() < 1e-9,
                _ => false,
            })
            .collect();
        let [cut] = cuts.as_slice() else {
            panic!("{what}: {} cut faces", cuts.len());
        };
        let Surface::Plane(plane) = cut.surface() else {
            unreachable!()
        };
        let apex = Point3::new(0.0, 0.0, z_a);
        let off = (plane.frame().origin() - apex).dot(normal);
        assert!(off.abs() < 1e-9, "{what}: {off}");
        let rims: Vec<_> = cut
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(scx_brep::Use::edge)
            .collect();
        let [rim] = rims.as_slice() else {
            panic!("{what}: {} rim edges", rims.len());
        };
        let scx_brep::EdgeShape::Curve {
            curve: Curve::Ellipse(e),
            interval,
        } = rim.shape()
        else {
            panic!("{what}: {:?}", rim.shape());
        };
        assert!((interval.length() - core::f64::consts::TAU).abs() < 1e-12);
        // semi-axes R and R over the cosine, about the axis's point on the plane
        let mut semi = [e.semi_x().mm(), e.semi_y().mm()];
        semi.sort_by(f64::total_cmp);
        assert!((semi[0] - R).abs() < 1e-9 && (semi[1] - R / (ch * ct)).abs() < 1e-9);
        let centre = Point3::new(-z_a * sh / (ch * ct), 0.0, 0.0);
        assert!((e.frame().origin() - centre).length() < 1e-9, "{what}");
    }
}

/// The sine and cosine of `deg` degrees.
fn sin_cos(deg: f64) -> [f64; 2] {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    [s, c]
}

#[test]
fn the_rod_wraps_past_its_threshold() {
    // At the rim's lowest point (0, 0, -R) the rim's tangent is along y, so the normal plane is
    // y = 0 and meets the rod in its bottom generator: the rail is the rim point moved s along
    // x. The rim there is at x = -(R + zA) tan(half), so the rail clears x = 0 past s*.
    let s_star = (R + 6.15) * fmath::tan(5.0_f64.to_radians());
    // the number tests/data/chamfer_wrap/sstar.py finds by bisection on the traced rails
    assert!((s_star - 1.412941916).abs() < 1e-8, "{s_star}");
}

/// PF6268: the rod's and the untilted torus's rims chamfered 0.3 (zA 8, half 45) at option F,
/// the D59 sections trimmed where the two walls' q are equal (the mirror plane):
/// `tests/data/chamfer_wrap/wrap_truth.py`, checked by t2 at 1024/24, 2048/48 and 4096/96. scx
/// removed 0.22817 and 0.22423 more until the torus's groove chamfer was built from each wall's
/// whole-rim chamfer (`groove_tip::host`); a known point only records scx's body (it says
/// that the body moved, not that it is right), so these tests hold the tight bound.
/// (Measured, release: 2e-6 on the torus.)
#[test]
fn the_rim_chamfer_on_a_torus_is_option_f() {
    rim_chamfer_at_option_f("torus", 69059.89578);
}

/// The rod's half of the above, the blend's own: each foot stands its distance at every station of
/// the rim (row PF1992).
#[test]
fn the_rim_chamfer_on_a_rod_is_option_f() {
    rim_chamfer_at_option_f("cylinder", 25105.41100);
}

/// The groove's rims on `host` chamfered 0.3 (zA 8, half 45), at option F's `want` to 2e-4.
fn rim_chamfer_at_option_f(host: &str, want: f64) {
    let p = at(&[("host", Value::Text(host.into()))]);
    let case = load(CASE, &p).unwrap_or_default();
    let r = run(&case, &[Mode::Sample]);
    let m = r.modes.first();
    assert!(
        m.is_some_and(
            |m| m.unmet.is_empty() && m.volume.is_some_and(|(v, _)| (v - want).abs() < 2e-4)
        ),
        "{host}: want {want}, {m:?}"
    );
}

/// PF6270 and PF6109's torus, and PF6375's rod: the slit at 5 degrees, zA 6.15, chamfered 1.2 (below
/// s* = 1.412942, the two chamfers meet on the mirror plane) and 1.5 (past it, each runs on
/// round the host and closes on itself), at option F's truths from the points' notes
/// (`wrap_truth.py`; both hosts' to 1e-5). Each rail lies within the zone (1e-5) of its exact
/// curve, which moves a section of legs `s` by at most `s * 1e-5` of area, along two rims each
/// no longer than the host's section `2 pi R / cos(5 deg)`: `4 pi R s 1e-5 / cos 5` (1.5e-3 at
/// 1.2, 1.9e-3 at 1.5), with the torus's truth's 1e-5 on top. (Measured, release: 1.1e-4 to
/// 1.7e-4.)
#[test]
fn the_slits_chamfers_close_and_wrap_at_option_f() {
    for (host, s, want) in [
        ("torus", 1.2, 69_036.954_41),
        ("torus", 1.5, 69_010.152_43),
        ("cylinder", 1.2, 25_082.417_399),
        ("cylinder", 1.5, 25_055.554_362),
    ] {
        let p = at(&[
            ("host", Value::Text(host.into())),
            ("zA", Value::Num(6.15)),
            ("half", Value::Num(5.0)),
            ("s", Value::Num(s)),
        ]);
        let case = load(CASE, &p).unwrap_or_default();
        let r = run(&case, &[Mode::Sample]);
        let tol =
            4.0 * core::f64::consts::PI * R * s * 1e-5 / fmath::cos(5.0_f64.to_radians()) + 1e-5;
        let m = r.modes.first();
        assert!(
            m.is_some_and(
                |m| m.unmet.is_empty() && m.volume.is_some_and(|(v, _)| (v - want).abs() < tol)
            ),
            "{host} s {s}: want {want} within {tol}, {m:?}"
        );
    }
}

/// PF6374, PF7095: the torus's slit turned 20 and 15 degrees, its rims chamfered. The truth is the
/// D59 bevels trimmed on their own intersection (`tests/data/chamfer_wrap/exposed.py`; its grids
/// agree to 3e-4, and `union_truth.py` to 3e-4; held here to 0.01). The blend's own mitre held
/// one offset round each rim and cut 11.68 and 0.243 too much (the pin the 0.243 too).
#[test]
fn the_tilted_torus_rims_are_chamfered_at_their_setback() {
    let mut off = Vec::new();
    for (z_a, half, s, tilt, want) in [
        (7.2, 32.5, 1.5, 20.0, 69_011.654_594),
        (7.2, 32.5, 1.5, 0.0, 69_015.426_567),
        (8.0, 45.0, 0.3, 15.0, 69_058.922_889),
    ] {
        let p = at(&[
            ("host", Value::Text("torus".into())),
            ("zA", Value::Num(z_a)),
            ("half", Value::Num(half)),
            ("s", Value::Num(s)),
            ("tilt", Value::Num(tilt)),
        ]);
        let r = run(
            &load(CASE, &p).unwrap_or_default(),
            &[Mode::Sample, Mode::Prove],
        );
        assert_eq!(r.modes.len(), 2);
        for m in &r.modes {
            let near = m.volume.is_some_and(|(v, _)| (v - want).abs() < 1e-2);
            if !(m.unmet.is_empty() && near) {
                off.push(format!("tilt {tilt}: want {want}, {m:?}"));
            }
        }
    }
    assert!(off.is_empty(), "{}", off.join("\n"));
}
