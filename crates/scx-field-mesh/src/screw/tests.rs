// Written for solidcorex. Apache-2.0.
use super::*;
use core::f64::consts::TAU;
use scx_num::fmath::hypot;

const GRID: Screw<'static> = Screw {
    ends: [-1., 3.5],
    pitch: 2.,
    phases: &[0., 0.1875, 0.625],
    sectors: 13,
    radii: [0.5, 3.],
    width: 1e-7,
    max_vertices: 1024,
};

// A clipped rod with a rotating section. The largest radius follows
// the second station. Both end discs have zero field in their interiors.
struct Rod(Screw<'static>);

impl Field for Rod {
    fn sample(&self, [x, y, z]: Vec3) -> Result<f64, Error> {
        let [a, b] = self.0.ends;
        let theta = TAU * ((z - a) / self.0.pitch.abs() - 0.1875) * self.0.pitch.signum();
        let (s, c) = sin_cos(theta);
        Ok((hypot(x, y) - 1.5 - 0.25 * (x * c + y * s))
            .max(a - z)
            .max(z - b))
    }
    fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        charge(budget, stop, 3)?;
        self.sample(p)
    }
}

#[test]
fn crest_runs_edge_to_edge_between_cap_fans() -> Result<(), Error> {
    for pitch in [2., -2.] {
        let g = Screw { pitch, ..GRID };
        let m = g.preview(&Rod(g), &mut Budget::unlimited(), &Stop::new())?;
        let shells = m.shell_orientations(1_000_000).map_err(|_| Error::Defect)?;
        assert!(matches!(shells.as_slice(),[shell] if shell.outward));
        let mut crest = Vec::new();
        for (id, &[x, y, z]) in m.vertices.iter().enumerate().skip(2) {
            let r = hypot(x, y);
            let angle = TAU * ((z + 1.) / 2. - 0.1875) * pitch.signum();
            let (s, c) = sin_cos(angle);
            let expected = 1.5 / (1. - 0.25 * (x * c + y * s) / r);
            assert!((r - expected).abs() <= g.width);
            if (r - 2.).abs() < g.width {
                crest.push((z, id as u32));
            }
        }
        crest.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert_eq!(crest.first().map(|p| p.0), Some(-1.));
        assert_eq!(crest.last().map(|p| p.0), Some(3.5));
        assert!(crest.len() > 2 * g.sectors as usize);
        for pair in crest.windows(2) {
            let &[(_, a), (_, b)] = pair else {
                return Err(Error::Defect);
            };
            assert_eq!(
                m.triangles
                    .iter()
                    .filter(|t| t.contains(&a) && t.contains(&b))
                    .count(),
                2
            );
        }
    }
    Ok(())
}

#[test]
fn partial_and_complete_turns_reuse_the_first_ray() -> Result<(), Error> {
    for h in [0.125, 1., 2., 2.25, 6.] {
        for phases in [&[0.][..], &[0.125, 0.25, 0.875][..]] {
            let g = Screw {
                ends: [0., h],
                sectors: 3,
                phases,
                ..GRID
            };
            let mesh = g.preview(&Rod(g), &mut Budget::unlimited(), &Stop::new())?;
            assert!(mesh.is_closed_preview());
            assert_eq!(mesh.triangles.len(), 2 * mesh.vertices.len() - 4);
        }
    }
    Ok(())
}

// Lengths and pitches that divide evenly on paper but not in binary put two
// cap crossings an ulp or so apart. They are one station, without slivers.
#[test]
fn crossings_within_rounding_share_one_station() -> Result<(), Error> {
    const TENTHS: [f64; 10] = [0., 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9];
    const THIRDS: [f64; 3] = [0., 1. / 3., 2. / 3.];
    const EIGHTHS: [f64; 4] = [0.125, 0.375, 0.5, 0.875];
    for base in [0., 100.1] {
        for size in [0.1, 0.35, 1.25] {
            for (phases, parts) in [
                (&TENTHS[..], 10),
                (&THIRDS[..], 3),
                (&EIGHTHS[..], 8),
                (&[0.][..], 1),
            ] {
                for steps in 1..=25_u32 {
                    for pitch in [size, -size] {
                        let height = size * f64::from(steps) / f64::from(parts);
                        let g = Screw {
                            ends: [base, base + height],
                            pitch,
                            phases,
                            sectors: 12,
                            width: 1e-3,
                            ..GRID
                        };
                        let m = g.preview(&Rod(g), &mut Budget::unlimited(), &Stop::new())?;
                        assert!(m.is_closed_preview());
                        // On paper every station is a multiple of 1/240
                        // turn. So is each row's height over the pitch,
                        // measured from either cap.
                        let [low, high] = g.ends;
                        for &[x, y, z] in m.vertices.iter().skip(2) {
                            for end in [low, high] {
                                let gap = (z - end).abs();
                                assert!(gap == 0. || gap > size / 241.);
                            }
                            let turn = scx_num::fmath::atan2(y, x) / TAU * 240.;
                            assert!((turn - turn.round()).abs() < 1e-6);
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

// A narrow tooth on a unit cylinder, its crest at `phase` and its feet
// `foot` of a turn to each side. Reads the height above the bottom.
struct Tooth {
    grid: Screw<'static>,
    phase: f64,
    foot: f64,
}

impl Field for Tooth {
    fn sample(&self, [x, y, z]: Vec3) -> Result<f64, Error> {
        let angle = scx_num::fmath::atan2(y, x) / TAU * self.grid.pitch.signum();
        // Take whole pitches off the height first, and keep the error of the
        // height itself. Their quotient would round as it does in the
        // preview, and hide its error.
        let pitch = self.grid.pitch.abs();
        let (height, e) = two_sum(z, -self.grid.ends[0]);
        let whole = (height / pitch).round();
        let turn = (scx_num::eft::fma(-whole, pitch, height) + e) / pitch - angle - self.phase;
        let off = (turn - turn.round()).abs();
        Ok(hypot(x, y) - 1. - (1. - off / self.foot).max(0.))
    }
    fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        charge(budget, stop, 1)?;
        self.sample(p)
    }
}

// Far from the origin the stored turn count is coarser than the spacing of
// the phases. On one cap the count cancels, so the crest must stay on both,
// away from the first ray and right beside it.
#[test]
fn a_far_away_tooth_keeps_its_crest_on_both_caps() -> Result<(), Error> {
    const D: f64 = 1. / 8_388_608.;
    let far = 67_108_864.;
    for (phase, phases) in [
        (0.25, &[0., 0.25 - D, 0.25, 0.25 + D][..]),
        (0., &[0., D, 0.5, 1. - D][..]),
        (1. - 2. * D, &[0.5, 1. - 3. * D, 1. - 2. * D, 1. - D][..]),
    ] {
        for bottom in [0., far] {
            for (height, pitch) in [(1., 1.), (1., -1.), (1.75, 1.), (2.5, -1.)] {
                let grid = Screw {
                    ends: [bottom, bottom + height],
                    pitch,
                    phases,
                    sectors: 16,
                    ..GRID
                };
                let field = Tooth {
                    grid,
                    phase,
                    foot: D,
                };
                let m = grid.preview(&field, &mut Budget::unlimited(), &Stop::new())?;
                for end in grid.ends {
                    let crest = m
                        .vertices
                        .iter()
                        .filter(|p| p[2] == end)
                        .map(|&[x, y, _]| hypot(x, y))
                        .fold(0., f64::max);
                    // The angle is read back from rounded coordinates.
                    assert!((crest - 2.).abs() < 1e-6, "{crest} at {end}, {grid:?}");
                }
            }
        }
    }
    // One spacing of the stored height is an eighth of D: too coarse to tell
    // whether the caps' crossings coincide.
    let grid = Screw {
        ends: [far, (far + 1.).next_up()],
        pitch: 1.,
        phases: &[0., 0.25 - D, 0.25, 0.25 + D],
        ..GRID
    };
    let field = Tooth {
        grid,
        phase: 0.25,
        foot: D,
    };
    assert_eq!(
        grid.preview(&field, &mut Budget::unlimited(), &Stop::new())
            .err(),
        Some(Error::Unknown)
    );
    Ok(())
}

// Rounding alone is no reason to take a crossing into the cut. Here the
// crest lies 12 epsilons beside it, which its narrow flanks show.
#[test]
fn a_crest_beside_the_cut_keeps_its_own_station() -> Result<(), Error> {
    const D: f64 = 1. / 536_870_912.;
    const P: f64 = 12. * f64::EPSILON;
    for (phase, phases) in [
        (P, &[P, P + D, 0.5, 1. - D + P][..]),
        (1. - P, &[D - P, 0.5, 1. - P - D, 1. - P][..]),
    ] {
        for pitch in [1., -1.] {
            let grid = Screw {
                ends: [0., 1.],
                pitch,
                phases,
                sectors: 16,
                ..GRID
            };
            let field = Tooth {
                grid,
                phase,
                foot: D,
            };
            let m = grid.preview(&field, &mut Budget::unlimited(), &Stop::new())?;
            for end in grid.ends {
                let crest = m
                    .vertices
                    .iter()
                    .filter(|p| p[2] == end)
                    .map(|&[x, y, _]| hypot(x, y))
                    .fold(0., f64::max);
                assert!((crest - 2.).abs() < 3e-7, "{crest} at {end}, {grid:?}");
            }
        }
    }
    Ok(())
}

// The length of 64 plus 2^-48 is stored exactly in its two ends, but not in
// their difference. 6.5 over the stored 0.1 falls short of 65 turns, but not
// once rounded. Either error is 1.9 millionths of the foot.
#[test]
fn a_rounded_length_or_quotient_does_not_move_the_crest_unseen() -> Result<(), Error> {
    const D: f64 = 1. / 536_870_912.;
    let tiny = 1. / 281_474_976_710_656.;
    for (ends, size, right) in [
        ([0., 64.], 1., true),
        ([-tiny, 64.], 1., false),
        ([0., 6.5], 0.1, false),
    ] {
        for pitch in [size, -size] {
            let grid = Screw {
                ends,
                pitch,
                phases: &[0., D, 0.5, 1. - D],
                sectors: 16,
                max_vertices: 100_000,
                ..GRID
            };
            let field = Tooth {
                grid,
                phase: 0.,
                foot: D,
            };
            let run = grid.preview(&field, &mut Budget::unlimited(), &Stop::new());
            if !right {
                assert_eq!(run.err(), Some(Error::Unknown), "{grid:?}");
                continue;
            }
            let m = run?;
            for end in ends {
                let crest = m
                    .vertices
                    .iter()
                    .filter(|p| p[2] == end)
                    .map(|&[x, y, _]| hypot(x, y))
                    .fold(0., f64::max);
                assert!((crest - 2.).abs() < 3e-7, "{crest} at {end}, {grid:?}");
            }
        }
    }
    Ok(())
}

// How far a line of phase `p` is from the height `end` at the angle `at`, in
// turns, from the stored numbers alone and with no rounding before the last.
fn off_the_line(grid: Screw<'_>, end: f64, at: f64, p: f64) -> f64 {
    use scx_num::expansion::Expansion;
    let height = Expansion::difference(end, grid.ends[0]);
    let pitch = Expansion::of(grid.pitch.abs());
    let turn = Expansion::of(at).add(&Expansion::of(p));
    let rest = height.sub(&pitch.mul(&turn));
    let whole = rest.quotient(&pitch).round();
    let rest = rest.sub(&pitch.mul(&Expansion::of(whole)));
    rest.quotient(&pitch).abs()
}

// The least distance round the circle between two of `phases`, in order,
// from the stored numbers.
fn closest_stored(phases: &[f64]) -> f64 {
    use scx_num::expansion::Expansion;
    let one = Expansion::of(1.);
    let round = Expansion::difference(phases[0], phases[phases.len() - 1]).add(&one);
    phases
        .windows(2)
        .map(|w| Expansion::difference(w[1], w[0]).quotient(&one))
        .fold(round.quotient(&one), f64::min)
}

// No crossing lies further from its line than a millionth of the closest
// phase spacing, measured against the stored phases, ends and pitch.
#[test]
fn every_crossing_stays_within_the_allowance() {
    let e = f64::EPSILON;
    let (mut joined, mut apart, mut refused) = (0, 0, 0);
    for (base, pitch) in [
        (0., 1.),
        (-2. * e, 1.),
        (0., 0.1),
        (0.3, 0.35),
        (100.1, -1.25),
    ] {
        for spacing in [0.25, 1e-3, 1e-6, 1e-8, 1e-9] {
            for start in [0., e, 5. * e, 12. * e, 17. * e, 1e-12, 0.1, 0.3, 0.5 - e] {
                for lift in [0., e, 7. * e, 15. * e, 0.137, spacing, spacing + 9. * e] {
                    let phases = [start, start + spacing, start + 0.5];
                    // The last factor is the rounding of the two sides.
                    let most = 1e-6 * closest_stored(&phases) * (1. + 16. * e);
                    let grid = Screw {
                        ends: [base, base + (7. + lift) * f64::abs(pitch)],
                        pitch,
                        phases: &phases,
                        sectors: 16,
                        ..GRID
                    };
                    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
                    let stations = grid
                        .turns(budget, &stop)
                        .and_then(|turns| grid.stations(turns, budget, &stop));
                    let Ok(stations) = stations else {
                        assert_eq!(stations.err(), Some(Error::Unknown));
                        refused += 1;
                        continue;
                    };
                    let mut seen = [0; 2];
                    for s in &stations {
                        for ((count, line), end) in
                            seen.iter_mut().zip([s.bottom, s.top]).zip(grid.ends)
                        {
                            if let Some(i) = line {
                                *count += 1;
                                let off = off_the_line(grid, end, s.at, phases[i]);
                                assert!(off <= most, "{off} over {most} in {grid:?}");
                            }
                        }
                    }
                    assert_eq!(seen, [phases.len(); 2], "{grid:?}");
                    assert!(stations.windows(2).all(|w| w[0].at < w[1].at));
                    if stations.len() < 2 * phases.len() + 1 {
                        joined += 1;
                    } else {
                        apart += 1;
                    }
                }
            }
        }
    }
    assert!(joined > 0 && apart > 0 && refused > 0);
}

// The quotient has a coarser step than its fraction. A difference taken
// before the whole turns are off rounds the displacement away.
#[test]
fn a_long_screw_does_not_hide_how_far_its_count_moved() -> Result<(), Error> {
    let count = |phases: &[f64], height: f64| {
        Screw {
            ends: [0., height],
            pitch: 1.,
            phases,
            sectors: 16,
            max_vertices: 10_000_000,
            ..GRID
        }
        .turns(&mut Budget::unlimited(), &Stop::new())
    };
    let step = 1. / 1_099_511_627_776.;
    let p = 0.25 + step;
    let foot = 1. / 8_388_608.;
    // 2^-40 is 8e-6 of the spacing.
    assert_eq!(count(&[p, p + foot], 16_384.25), Err(Error::Unknown));
    // It is within the allowance of a coarser grid, and says what it moved.
    let turns = count(&[p, p + 0.3], 16_384.25)?;
    assert_eq!((turns.whole, turns.part), (16_384, p));
    let bound = |moved: f64, exact: f64| moved >= exact && moved < exact * (1. + 1e-12);
    assert!(bound(turns.moved, step));
    // The same just below a whole turn, across the wrap.
    let turns = count(&[0., 0.5], 16_384. - step * 2.)?;
    assert_eq!((turns.whole, turns.part), (16_384, 0.));
    assert!(bound(turns.moved, step * 2.));
    assert_eq!(count(&[0., foot], 16_384. - step * 2.), Err(Error::Unknown));
    Ok(())
}

#[test]
fn phases_too_close_to_store_are_refused() {
    let gap = f64::EPSILON;
    let narrow = 1. / 8_589_934_592.;
    for phases in [
        &[0.25, 0.25 + gap][..],
        &[0., 1. - gap][..],
        &[0.25, 0.25 + narrow][..],
        &[narrow / 2., 1. - narrow / 2.][..],
    ] {
        let g = Screw { phases, ..GRID };
        assert_eq!(
            g.preview(&Rod(GRID), &mut Budget::unlimited(), &Stop::new())
                .err(),
            Some(Error::Unknown)
        );
    }
}

#[test]
fn exact_work_replays_and_short_budget_refuses() -> Result<(), Error> {
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let m = GRID.preview(&Rod(GRID), &mut budget, &stop)?;
    let mut exact = Budget::new(budget.used());
    let again = GRID.preview(&Rod(GRID), &mut exact, &stop)?;
    assert_eq!(again.vertices, m.vertices);
    assert_eq!(again.triangles, m.triangles);
    assert_eq!(exact.remaining(), 0);
    let mut short = Budget::new(budget.used() - 1);
    assert!(matches!(
        GRID.preview(&Rod(GRID), &mut short, &stop),
        Err(Error::Limit)
    ));
    assert_eq!(short.used(), budget.used());
    Ok(())
}

#[test]
fn bad_grid_and_failed_brackets_never_publish_partial_output() {
    let run = |s: Screw<'_>| s.preview(&Rod(GRID), &mut Budget::unlimited(), &Stop::new());
    for g in [
        Screw { pitch: 0., ..GRID },
        Screw { sectors: 2, ..GRID },
        Screw {
            phases: &[],
            ..GRID
        },
        Screw {
            phases: &[0.2, 0.2],
            ..GRID
        },
        Screw {
            phases: &[0.2, f64::NAN],
            ..GRID
        },
        Screw {
            ends: [1., 1.],
            ..GRID
        },
        Screw {
            radii: [-1., 2.],
            ..GRID
        },
        Screw { width: 0., ..GRID },
    ] {
        assert!(matches!(run(g), Err(Error::Invalid)));
    }
    for radii in [[0., 1.], [2.5, 3.]] {
        assert!(matches!(run(Screw { radii, ..GRID }), Err(Error::Unknown)));
    }
    for g in [
        Screw {
            max_vertices: 35,
            ..GRID
        },
        Screw {
            pitch: f64::MIN_POSITIVE,
            ..GRID
        },
    ] {
        assert!(matches!(run(g), Err(Error::Limit)));
    }
}

#[test]
fn provider_errors_stop_and_nonfinite_samples_propagate() {
    struct Broken(Result<f64, Error>, bool);
    impl Field for Broken {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Defect)
        }
        fn sample_with(&self, _: Vec3, _: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            if self.1 {
                stop.set();
            }
            self.0
        }
    }
    for (answer, cancel, error) in [
        (Ok(f64::NAN), false, Error::Invalid),
        (Ok(-1.), true, Error::Cancelled),
        (Err(Error::Unsupported), true, Error::Cancelled),
        (Err(Error::Missing), false, Error::Missing),
        (Err(Error::Defect), true, Error::Defect),
    ] {
        assert_eq!(
            GRID.preview(
                &Broken(answer, cancel),
                &mut Budget::unlimited(),
                &Stop::new()
            )
            .err(),
            Some(error)
        );
    }
}

#[test]
fn hollow_core_is_not_capped_as_a_solid() {
    struct Tube;
    impl Field for Tube {
        fn sample(&self, [x, y, _]: Vec3) -> Result<f64, Error> {
            Ok((hypot(x, y) - 1.).abs() - 0.75)
        }
        fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            charge(budget, stop, 1)?;
            self.sample(p)
        }
    }
    // The bracket by itself crosses the outer wall. The axis is outside.
    assert!(matches!(
        GRID.preview(&Tube, &mut Budget::unlimited(), &Stop::new()),
        Err(Error::Unknown)
    ));
}
