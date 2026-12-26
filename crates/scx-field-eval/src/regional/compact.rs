// Written for solidcorex.
//! Backwards liveness followed by a forward slot and frame remap.
use crate::{Error, Evaluator, Frame, Instruction, Interval, Op, Scalar, Stop, at};

#[derive(Clone, Copy)]
enum Action {
    Dead,
    Keep,
    Alias(usize),
    Negate(usize),
}

// Touching intervals keep both operands, preserving left-hand signed zero
// and nondifferentiability at ties.
fn choose(op: Op, a: usize, b: usize, ranges: &[Interval]) -> Result<Action, Error> {
    let left = at(ranges, a)?;
    let right = at(ranges, b)?;
    Ok(match op {
        Op::Union if left.hi < right.lo => Action::Alias(a),
        Op::Union if right.hi < left.lo => Action::Alias(b),
        Op::Intersection if left.lo > right.hi => Action::Alias(a),
        Op::Intersection if right.lo > left.hi => Action::Alias(b),
        Op::Difference if left.lo > -right.lo => Action::Alias(a),
        Op::Difference if -right.hi > left.hi => Action::Negate(b),
        _ => Action::Keep,
    })
}

fn mark(actions: &mut [Action], slot: usize) -> Result<(), Error> {
    *actions.get_mut(slot).ok_or(Error::Defect)? = Action::Keep;
    Ok(())
}

fn liveness(
    source: &Evaluator<'_>,
    ranges: &[Interval],
    stop: &Stop,
) -> Result<Vec<Action>, Error> {
    let mut actions = vec![Action::Dead; source.tape.len()];
    *actions.last_mut().ok_or(Error::Defect)? = Action::Keep;
    for (slot, (_, ins, _)) in source.tape.iter().enumerate().rev() {
        stop.check().map_err(|_| Error::Cancelled)?;
        if matches!(at(&actions, slot)?, Action::Dead) {
            continue;
        }
        match *ins {
            Instruction::Boolean(op, a, b) => {
                let rule = choose(op, a, b, ranges)?;
                match rule {
                    Action::Alias(k) | Action::Negate(k) => mark(&mut actions, k)?,
                    _ => {
                        mark(&mut actions, a)?;
                        mark(&mut actions, b)?;
                    }
                }
                *actions.get_mut(slot).ok_or(Error::Defect)? = rule;
            }
            Instruction::Scalar(_, a, b) => {
                for k in a.into_iter().chain(b) {
                    mark(&mut actions, k)?;
                }
            }
            Instruction::Rotate(a, _) => mark(&mut actions, a)?,
            Instruction::External(..) => return Err(Error::Unsupported),
            _ => {}
        }
    }
    Ok(actions)
}

fn remap(ins: &Instruction, slots: &[Option<usize>]) -> Result<Instruction, Error> {
    let get = |i| at(slots, i)?.ok_or(Error::Defect);
    Ok(match *ins {
        Instruction::Scalar(op, a, b) => {
            Instruction::Scalar(op, a.map(get).transpose()?, b.map(get).transpose()?)
        }
        Instruction::Sphere(s) => Instruction::Sphere(s),
        Instruction::Block(b) => Instruction::Block(b),
        Instruction::Boolean(op, a, b) => Instruction::Boolean(op, get(a)?, get(b)?),
        Instruction::Rotate(k, r) => Instruction::Rotate(get(k)?, r),
        Instruction::External(..) => return Err(Error::Unsupported),
    })
}

pub(super) fn reduce(
    source: &Evaluator<'_>,
    ranges: &[Interval],
    stop: &Stop,
) -> Result<Evaluator<'static>, Error> {
    let actions = liveness(source, ranges, stop)?;
    let mut slots = Vec::<Option<usize>>::with_capacity(actions.len());
    let mut tape = Vec::new();
    let mut continuous_when_defined = true;
    let mut live = vec![false; source.frames.len() + 1];
    for ((frame, ins, id), action) in source.tape.iter().zip(actions) {
        stop.check().map_err(|_| Error::Cancelled)?;
        let result = match action {
            Action::Dead => None,
            Action::Alias(a) => at(&slots, a)?,
            Action::Keep | Action::Negate(_) => {
                let instruction = if let Action::Negate(k) = action {
                    Instruction::Scalar(
                        Scalar::Neg,
                        Some(at(&slots, k)?.ok_or(Error::Defect)?),
                        None,
                    )
                } else {
                    remap(ins, &slots)?
                };
                *live.get_mut(*frame).ok_or(Error::Defect)? = true;
                continuous_when_defined &= instruction.continuous_when_defined();
                tape.push((*frame, instruction, *id));
                Some(tape.len() - 1)
            }
        };
        slots.push(result);
    }

    // Mark ancestors first so even nested placements retain their transforms.
    for (i, f) in source.frames.iter().enumerate().rev() {
        stop.check().map_err(|_| Error::Cancelled)?;
        if at(&live, i + 1)? {
            *live.get_mut(f.parent).ok_or(Error::Defect)? = true;
        }
    }
    let mut frames = Vec::new();
    let mut indices = vec![0];
    for (f, keep) in source.frames.iter().zip(live.into_iter().skip(1)) {
        stop.check().map_err(|_| Error::Cancelled)?;
        if keep {
            frames.push(Frame {
                parent: at(&indices, f.parent)?,
                ..*f
            });
        }
        indices.push(frames.len());
    }
    for (frame, _, _) in &mut tape {
        stop.check().map_err(|_| Error::Cancelled)?;
        *frame = at(&indices, *frame)?;
    }
    Ok(Evaluator {
        packed: true,
        continuous_when_defined,
        tape,
        frames,
        provider: None,
    })
}
