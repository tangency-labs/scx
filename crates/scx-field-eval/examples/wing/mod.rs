// Written for solidcorex.
//! Opt-in VLM study. Bounds and numerical gates are defined in WING.md.
use super::{Design, HALF_SPAN, ROOT, TARGET, designs, probes_ok, study};
use lattice::{Estimate, estimate};
use std::ffi::OsString;
mod lattice;

const DENSITY: f64 = 1.225;
const SOUND: f64 = 340.;
const VISCOSITY: f64 = 1.81e-5;
const MIN_LIFT: f64 = 0.4;
const MAX_INDUCED: f64 = 0.03;

fn flight(args: &[OsString]) -> Result<(f64, f64), String> {
    let parse = |arg: &OsString| {
        arg.to_str()
            .and_then(|s| s.parse::<f64>().ok())
            .ok_or("expected numeric argument")
    };
    let (alpha, speed) = match args {
        [] => (3., 25.),
        [a, v] => (parse(a)?, parse(v)?),
        _ => return Err("usage: wing --aero [alpha_deg speed_mps]".into()),
    };
    if !(speed >= 1.
        && speed / SOUND <= 0.2
        && alpha.to_radians().abs() + 0.08 <= 8_f64.to_radians())
    {
        return Err(
            "require 1 to 68 m/s (Mach <= 0.2) and |local incidence| <= 8 deg for every design"
                .into(),
        );
    }
    Ok((alpha, speed))
}

fn converged(a: Estimate, b: Estimate, c: Estimate) -> bool {
    let stable = |x: f64, y: f64, z: f64, tol: f64| {
        (z - y).abs() <= tol && ((z - y).abs() <= (y - x).abs() || (z - y).abs() <= tol * 0.1)
    };
    a.residual.max(b.residual).max(c.residual) <= 1e-10
        && stable(a.cl, b.cl, c.cl, 0.005 + 0.01 * c.cl.abs())
        && stable(a.cdi, b.cdi, c.cdi, 0.0002 + 0.02 * c.cdi)
}

// A load threshold crossed on refinement cannot give a stable decision.
fn load_status([a, b, c]: [Estimate; 3], scale: f64) -> &'static str {
    if !converged(a, b, c) {
        return "indeterminate";
    }
    let within = |e: Estimate| scale * e.cl >= MIN_LIFT && scale * e.cdi <= MAX_INDUCED;
    if [a, b, c].into_iter().all(within) {
        "within"
    } else if [a, b, c].into_iter().all(|e| scale * e.cl < MIN_LIFT)
        || [a, b, c].into_iter().all(|e| scale * e.cdi > MAX_INDUCED)
    {
        "outside"
    } else {
        "indeterminate"
    }
}

pub(super) fn run(args: impl Iterator<Item = OsString>) -> Result<(), String> {
    let (degrees, speed) = flight(&args.take(3).collect::<Vec<_>>())?;
    let alpha = degrees.to_radians();
    let q = 0.5 * DENSITY * speed * speed;
    let mut study = study().map_err(|e| format!("study: {e:?}"))?;
    eprintln!(
        "Illustrative attached-flow VLM, rho={DENSITY} kg/m^3, alpha={degrees} deg, speed={speed} m/s, Mach={:.4}, q={q:.2} Pa. Induced drag only.",
        speed / SOUND
    );
    println!(
        "sweep_mm,tip_mm,twist_rad,alpha_deg,speed_mps,re_tip,volume_mm3,probes_ok,volume_ok,cl_2x8,cl_4x16,cl_8x32,cdi_2x8,cdi_4x16,cdi_8x32,max_residual,converged,lift_n,induced_drag_n,load_status,screen_status"
    );
    for d in designs() {
        study
            .set(&[d.sweep_mm, d.tip_mm - ROOT, d.twist_rad])
            .map_err(|e| format!("parameters: {e:?}"))?;
        let probes = probes_ok(study.evaluator()).map_err(|e| format!("geometry: {e:?}"))?;
        let volume = d.volume();
        let within = (volume - TARGET).abs() <= 0.1 * TARGET;
        let a = estimate(d, alpha, 2, 8)?;
        let b = estimate(d, alpha, 4, 16)?;
        let c = estimate(d, alpha, 8, 32)?;
        let stable = converged(a, b, c);
        let residual = a.residual.max(b.residual).max(c.residual);
        let scale = q * HALF_SPAN * (ROOT + d.tip_mm) * 1e-6;
        let (lift, drag) = (scale * c.cl, scale * c.cdi);
        let status = load_status([a, b, c], scale);
        let combined = if probes && within { status } else { "outside" };
        let re = DENSITY * speed * d.tip_mm * 1e-3 / VISCOSITY;
        println!(
            "{},{},{},{degrees},{speed},{re:.1},{volume:.3},{probes},{within},{:.8},{:.8},{:.8},{:.8},{:.8},{:.8},{residual:.4e},{stable},{lift:.7},{drag:.7},{status},{combined}",
            d.sweep_mm, d.tip_mm, d.twist_rad, a.cl, b.cl, c.cl, a.cdi, b.cdi, c.cdi
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const BASE: Design = Design {
        sweep_mm: 65.,
        tip_mm: 20.,
        twist_rad: 0.,
    };

    #[test]
    fn rejects_unsupported_inputs() {
        for pair in [
            ["NaN", "25"],
            ["4", "25"],
            ["0", "69"],
            ["1", "0"],
            ["2", "-2"],
        ] {
            assert!(flight(&pair.map(OsString::from)).is_err());
        }
        assert!(estimate(BASE, 0., 8, 31).is_err());
        assert!(estimate(BASE, 0., 80, 32).is_err());
        assert!(estimate(Design { tip_mm: 0., ..BASE }, 0., 2, 8).is_err());
        assert!(
            estimate(
                Design {
                    twist_rad: f64::NAN,
                    ..BASE
                },
                0.,
                2,
                8
            )
            .is_err()
        );
    }

    #[test]
    fn refine_and_check_symmetry() -> Result<(), &'static str> {
        let alpha = 3_f64.to_radians();
        let a = estimate(BASE, alpha, 2, 8)?;
        let b = estimate(BASE, alpha, 4, 16)?;
        let c = estimate(BASE, alpha, 8, 32)?;
        assert!(converged(a, b, c));
        assert!((c.cl - b.cl).abs() < (b.cl - a.cl).abs());
        assert!((c.cdi - b.cdi).abs() < (b.cdi - a.cdi).abs());
        assert!(c.cl > 0. && c.cl < 2. * std::f64::consts::PI * alpha && c.cdi > 0.);
        let reverse = estimate(BASE, -alpha, 4, 16)?;
        assert_eq!(reverse.cl, -b.cl);
        assert_eq!(reverse.cdi, b.cdi);
        let zero = estimate(BASE, 0., 4, 16)?;
        assert_eq!((zero.cl, zero.cdi), (0., 0.));
        Ok(())
    }

    #[test]
    fn real_design_variables_change_solution() -> Result<(), &'static str> {
        let solve = |d| estimate(d, 0.05, 4, 16);
        let base = solve(BASE)?;
        assert!(
            solve(Design {
                twist_rad: 0.04,
                ..BASE
            })?
            .cl < base.cl
        );
        assert!(
            solve(Design {
                sweep_mm: 75.,
                ..BASE
            })?
            .cl < base.cl
        );
        assert!(
            solve(Design {
                tip_mm: 30.,
                ..BASE
            })?
            .cl < base.cl
        );
        Ok(())
    }

    #[test]
    fn unstable_screens_do_not_pass() {
        let x = Estimate {
            cl: MIN_LIFT,
            cdi: 0.01,
            residual: 0.,
        };
        assert_eq!(load_status([x, x, x], 1.), "within");
        for bad in [
            Estimate {
                residual: 1e-5,
                ..x
            },
            Estimate { cl: 0.5, ..x },
            Estimate {
                cl: MIN_LIFT - 1e-6,
                ..x
            },
        ] {
            assert_eq!(load_status([x, x, bad], 1.), "indeterminate");
        }
    }
}
