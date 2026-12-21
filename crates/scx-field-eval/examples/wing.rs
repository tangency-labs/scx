// Written for solidcorex.
//! Geometric screening of clipped delta wings. Opt-in flow study in wing/WING.md.
#[path = "wing/mod.rs"]
mod aero;
use scx_field::{Error, Field, Graph, GraphBuilder, Vec3};
use scx_field_eval::{Evaluator, Study};
use std::{fs::OpenOptions, io::Write};

const ROOT: f64 = 100.;
const HALF_SPAN: f64 = 80.;
const THICKNESS: f64 = 0.12;
const TARGET: f64 = 56_000.;

#[derive(Clone, Copy, Debug)]
struct Design {
    sweep_mm: f64,
    tip_mm: f64,
    twist_rad: f64,
}

impl Design {
    fn graph(self) -> Result<(Graph, [scx_field::Id; 3]), Error> {
        if !(0. < self.tip_mm && self.tip_mm <= ROOT) {
            return Err(Error::Invalid);
        }
        let mut b = GraphBuilder::new();
        let x = b.x()?;
        let y = b.y()?;
        let z = b.z()?;
        let span = b.constant(HALF_SPAN)?;
        let abs_y = b.abs(y)?;
        let cap = b.sub(abs_y, span)?;
        let eta = b.div(abs_y, span)?;
        // Clamp the station outside the tip to keep chord strictly positive.
        let one = b.constant(1.)?;
        let eta = b.union(eta, one)?;
        let root = b.constant(ROOT)?;
        let taper = b.constant(self.tip_mm - ROOT)?;
        let delta = b.mul(taper, eta)?;
        let chord = b.add(root, delta)?;
        let sweep = b.constant(self.sweep_mm)?;
        let leading = b.mul(sweep, eta)?;
        let dx = b.sub(x, leading)?;
        let half = b.constant(0.5)?;
        let pivot = b.mul(chord, half)?;
        let dx = b.sub(dx, pivot)?;
        // Inverse rotation about the mid-chord in each XZ section.
        let twist = b.constant(self.twist_rad)?;
        let angle = b.mul(twist, eta)?;
        let cos = b.cos(angle)?;
        let sin = b.sin(angle)?;
        let xc = b.mul(dx, cos)?;
        let zs = b.mul(z, sin)?;
        let local_x = b.add(xc, zs)?;
        let xs = b.mul(dx, sin)?;
        let zc = b.mul(z, cos)?;
        let local_z = b.sub(zc, xs)?;
        // A symmetric parabolic lens. Its half-height turns negative
        // beyond either chord endpoint so no axial cut planes are needed.
        let u = b.div(local_x, pivot)?;
        let u2 = b.mul(u, u)?;
        let profile = b.sub(one, u2)?;
        let ratio = b.constant(THICKNESS)?;
        let height = b.mul(ratio, pivot)?;
        let h = b.mul(height, profile)?;
        let distance = b.abs(local_z)?;
        let section = b.sub(distance, h)?;
        let field = b.intersection(section, cap)?;
        Ok((b.finish(field)?, [sweep, taper, twist]))
    }

    fn volume(self) -> f64 {
        4. * THICKNESS * HALF_SPAN * (ROOT * ROOT + ROOT * self.tip_mm + self.tip_mm * self.tip_mm)
            / 9.
    }
}

fn grid() -> Vec<Vec3> {
    let mut points = Vec::new();
    for y in 0..20 {
        for x in 0..60 {
            for z in -10..10 {
                points.push([
                    2. * f64::from(x) + 1.,
                    4. * f64::from(y) + 2.,
                    f64::from(z) + 0.5,
                ]);
            }
        }
    }
    points
}

fn probes_ok(e: &Evaluator<'_>) -> Result<bool, Error> {
    // A pair of spar attachment samples and one excluded point.
    let probes = e.batch(&[[75., 72., 0.], [75., -72., 0.], [40., 64., 0.]])?;
    Ok(matches!(probes.as_slice(),[a,b,c] if *a<0. && *b<0. && *c>0.))
}

fn screen(e: &Evaluator<'_>, points: &[Vec3]) -> Result<Option<f64>, Error> {
    if !probes_ok(e)? {
        return Ok(None);
    }
    let occupied = e.batch(points)?.into_iter().filter(|&v| v < 0.).count();
    Ok(Some(occupied as f64 * 2. * 4. * 1. * 2.))
}

fn designs() -> impl Iterator<Item = Design> {
    [50., 65., 75.].into_iter().flat_map(|sweep_mm| {
        [10., 20., 30.].into_iter().flat_map(move |tip_mm| {
            [-0.08, 0., 0.08].into_iter().map(move |twist_rad| Design {
                sweep_mm,
                tip_mm,
                twist_rad,
            })
        })
    })
}

fn study() -> Result<Study<'static>, Error> {
    let (template, ids) = Design {
        sweep_mm: 50.,
        tip_mm: 10.,
        twist_rad: 0.,
    }
    .graph()?;
    Study::new(template, None, &ids)
}

fn run() -> Result<(Design, Graph, f64), Error> {
    let points = grid();
    let mut best_score = (f64::INFINITY, f64::INFINITY);
    let mut best: Option<(Design, Graph, f64)> = None;
    let mut study = study()?;
    for d in designs() {
        study.set(&[d.sweep_mm, d.tip_mm - ROOT, d.twist_rad])?;
        let e = study.evaluator();
        let Some(volume) = screen(e, &points)? else {
            continue;
        };
        // Rank by exact volume first. Break ties by maximizing the
        // sampled local section margin at the attachment.
        let score = ((d.volume() - TARGET).abs(), e.sample([75., 72., 0.])?);
        if score < best_score {
            best_score = score;
            best = Some((d, study.graph().clone(), volume));
        }
    }
    best.ok_or(Error::Unknown)
}

fn main() -> Result<(), String> {
    if std::env::args_os().nth(1).as_deref() == Some(std::ffi::OsStr::new("--aero")) {
        return aero::run(std::env::args_os().skip(2));
    }
    let (d, g, v) = run().map_err(|e| format!("screening failed {e:?}"))?;
    println!("{d:?} sampled_mm3={v} analytic_mm3={:.2}", d.volume());
    if let Some(path) = std::env::args_os().nth(1) {
        let bytes = g.to_bytes().map_err(|e| format!("encoding failed {e:?}"))?;
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .and_then(|mut f| f.write_all(&bytes))
            .map_err(|e| e.to_string())?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn saved_winner_matches_fresh_compile() -> Result<(), Error> {
        let (design, graph, volume) = run()?;
        assert_eq!(design.graph()?.0, graph);
        let decoded = Graph::from_bytes(&graph.to_bytes()?)?;
        assert_eq!(
            screen(&Evaluator::new(&decoded, None)?, &grid())?,
            Some(volume)
        );
        Ok(())
    }
    #[test]
    fn section_and_volume_agree_with_geometry() -> Result<(), Error> {
        let d = Design {
            sweep_mm: 65.,
            tip_mm: 20.,
            twist_rad: 0.08,
        };
        let graph = Graph::from_bytes(&d.graph()?.0.to_bytes()?)?;
        let e = Evaluator::new(&graph, None)?;
        assert_eq!(e.sample([50., 0., 6.])?, 0.);
        assert_eq!(e.sample([75., 80., 0.])?, 0.);
        assert!(e.sample([75., 81., 0.])? > 0.);
        let (s, c) = scx_num::fmath::sin_cos(0.04);
        for y in [-40., 40.] {
            let p = [62.5 + 15. * c - 2.7 * s, y, 15. * s + 2.7 * c];
            assert!(e.sample(p)?.abs() < 1e-12);
        }
        let sampled = screen(&e, &grid())?.ok_or(Error::Unknown)?;
        assert!((sampled / d.volume() - 1.).abs() < 0.03);
        Ok(())
    }
}
