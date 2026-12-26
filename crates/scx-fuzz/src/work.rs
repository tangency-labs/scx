// Written for solidcorex. Apache-2.0.
//! The process that runs the inputs of one target, and the watch over it.

use std::fs;
use std::io::Write as _;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};
use std::thread::JoinHandle;
use std::time::Duration;

use scx_fuzz::mutate::{Rng, mutate};
use scx_fuzz::seeds;
use scx_fuzz::target::{Answer, Target};
use scx_num::budget::Stop;

/// The exit code of a worker whose input took too long or too much memory: the input is kept.
pub const ENDED: i32 = 3;
/// The most memory a worker may hold, in bytes: five times what the seeds and their changes take.
const MEMORY: u64 = 512 << 20;
/// The stack an input runs on, in bytes: set here, so `RUST_MIN_STACK` does not change it.
const STACK: usize = 2 << 20;
/// The most findings a run keeps of a kind that names no place (`timeout`, `memory`, `abort`), and
/// the most inputs kept that were only slow.
const EACH: usize = 10;
/// The most inputs kept to change further.
const POOL: usize = 5000;

/// The time since a start. A fuzz run is measured in time and no result of scx's comes from it.
#[allow(clippy::disallowed_types)]
pub struct Clock(std::time::Instant);

#[allow(clippy::disallowed_types)]
impl Clock {
    pub fn start() -> Self {
        Self(std::time::Instant::now())
    }

    pub fn passed(&self) -> Duration {
        self.0.elapsed()
    }
}

/// The directory of one target's findings. What earlier runs left in it stays.
pub struct Findings(PathBuf);

impl Findings {
    pub fn at(dir: &Path) -> Result<Self, String> {
        for part in ["findings", "stopped"] {
            fs::create_dir_all(dir.join(part)).map_err(|e| format!("{}: {e}", dir.display()))?;
        }
        Ok(Self(dir.to_path_buf()))
    }

    /// The directory at the start of a run, which has found nothing yet.
    pub fn of_new_run(dir: &Path) -> Result<Self, String> {
        let findings = Self::at(dir)?;
        let _ = fs::remove_file(findings.current());
        let list = findings.list();
        fs::write(&list, "").map_err(|e| format!("{}: {e}", list.display()))?;
        Ok(findings)
    }

    /// Keeps up to [`EACH`] inputs that came back only once their stop flag was set: no finding,
    /// but slow for their size.
    fn keep_stopped(&self, text: &str) -> Result<(), String> {
        let mut files = (1..=EACH).map(|n| self.0.join("stopped").join(format!("{n}.step")));
        let Some(file) = files.find(|f| !f.exists()) else {
            return Ok(());
        };
        fs::write(&file, text).map_err(|e| format!("{}: {e}", file.display()))
    }

    /// The input about to run, for the process that finds this one ended.
    fn current(&self) -> PathBuf {
        self.0.join("current.step")
    }

    /// The names of the findings of the run going on, a line each: its processes come and go.
    fn list(&self) -> PathBuf {
        self.0.join("found.txt")
    }

    /// The names of what this run found.
    pub fn of_run(&self) -> Result<Vec<String>, String> {
        let list = self.list();
        let text = fs::read_to_string(&list).map_err(|e| format!("{}: {e}", list.display()))?;
        Ok(text.lines().map(str::to_owned).collect())
    }

    /// Keeps `text` as a finding of this run, up to `most` of one `kind`, as `KIND-N`: the first
    /// `N` no other input has, one of an earlier run included.
    fn keep(
        &self,
        target: Target,
        (kind, most): (&str, usize),
        detail: &str,
        text: &str,
    ) -> Result<(), String> {
        let of_run = self.of_run()?;
        let is_kind = |l: &&String| l.rsplit_once('-').is_some_and(|(k, _)| k == kind);
        if of_run.iter().filter(is_kind).count() >= most {
            return Ok(());
        }
        let dir = self.0.join("findings");
        let mut n = 1;
        let (name, file) = loop {
            let name = format!("{kind}-{n}");
            let file = dir.join(format!("{name}.step"));
            if !file.exists() || fs::read(&file).is_ok_and(|t| t == text.as_bytes()) {
                break (name, file);
            }
            n += 1;
        };
        if of_run.contains(&name) {
            return Ok(());
        }
        // One line, whatever the input put into the message.
        let detail: String = detail.escape_debug().take(2000).collect();
        println!("{}: FOUND {name}: {detail}", target.name());
        fs::write(&file, text)
            .and_then(|()| fs::write(file.with_extension("txt"), detail))
            .and_then(|()| fs::OpenOptions::new().append(true).open(self.list()))
            .and_then(|mut list| writeln!(list, "{name}"))
            .map_err(|e| format!("{}: {e}", file.display()))
    }

    /// Keeps the input that ended its process.
    pub fn keep_abort(&self, target: Target, detail: &str) -> Result<(), String> {
        let file = self.current();
        let text = fs::read_to_string(&file).map_err(|e| format!("{}: {e}", file.display()))?;
        self.keep(target, ("abort", EACH), detail, &text)
    }
}

/// The last panic: where it was raised, and its message.
static PANIC: Mutex<Option<(String, String)>> = Mutex::new(None);

/// Keeps each panic's place in [`PANIC`] in place of printing it.
fn hear_panics() {
    std::panic::set_hook(Box::new(|info| {
        let place = info.location().map_or_else(String::new, |l| {
            let file = l.file();
            let from = file.rfind("crates/").unwrap_or(0);
            format!("{}:{}", file.get(from..).unwrap_or(file), l.line())
        });
        let text = info.payload_as_str().unwrap_or("").to_owned();
        PANIC
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .get_or_insert((place, text));
    }));
}

/// `text` as a file name: letters, digits and dashes.
fn slug(text: &str) -> String {
    text.chars()
        .map(|c| if c.is_ascii_alphanumeric() { c } else { '-' })
        .collect()
}

/// Starts the thread the inputs run on.
fn on_own_stack<T: Send + 'static>(
    run: impl FnOnce() -> T + Send + 'static,
) -> Result<JoinHandle<T>, String> {
    let thread = std::thread::Builder::new().stack_size(STACK);
    thread.spawn(run).map_err(|e| e.to_string())
}

/// Runs one input: what the answer held, or the finding's name and detail.
fn one(target: Target, text: &str, stop: &Stop) -> Result<Answer, (String, String)> {
    match catch_unwind(AssertUnwindSafe(|| target.run(text, stop))) {
        Ok(Ok(answer)) => Ok(answer),
        Ok(Err(b)) => Err((b.rule, b.detail)),
        Err(_) => {
            let (place, text) = PANIC
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .take()
                .unwrap_or_default();
            Err((
                format!("panic-{}", slug(&place)),
                format!("{place}: {text}"),
            ))
        }
    }
}

/// An input being run and the watch over it: made as it starts, and its own.
struct Input {
    text: String,
    since: Clock,
    stop: Stop,
}

/// Whose turn it is. Read and changed under one lock, so an input either starts before the time
/// is over or not at all.
#[derive(Default)]
struct Turn {
    /// The input being run; none between two.
    input: Option<Arc<Input>>,
    /// The time is over: no other input starts.
    over: bool,
    /// The one running is given up: no other follows.
    given_up: bool,
}

/// What the thread that runs the inputs shares with the one that watches it.
#[derive(Default)]
struct Shared {
    turn: Mutex<Turn>,
    /// Every input is run.
    done: AtomicBool,
    /// The inputs started.
    started: AtomicU64,
    /// The inputs stopped by their flag.
    stopped: AtomicU64,
    /// The inputs kept to change further.
    kept: AtomicU64,
}

impl Shared {
    fn turn(&self) -> MutexGuard<'_, Turn> {
        self.turn.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Starts an input; none once the time is over.
    fn start(&self, text: String) -> Option<Arc<Input>> {
        let mut turn = self.turn();
        if turn.over {
            return None;
        }
        let input = Arc::new(Input {
            text,
            since: Clock::start(),
            stop: Stop::new(),
        });
        turn.input = Some(Arc::clone(&input));
        self.started.fetch_add(1, Ordering::SeqCst);
        Some(input)
    }

    /// Lets no other input start: whether one still could.
    fn close(&self) -> bool {
        !std::mem::replace(&mut self.turn().over, true)
    }

    /// The input came back. Does not return where the watch gave it up: the process ends.
    fn end(&self) {
        let mut turn = self.turn();
        turn.input = None;
        if turn.given_up {
            drop(turn);
            loop {
                std::thread::park();
            }
        }
    }

    /// Sets the stop flag of the input running, or gives it up, where its time or the memory is
    /// over. It is the one running until this returns: [`Shared::end`] waits for the lock.
    fn look(&self, target: Target) -> Option<End> {
        let mut turn = self.turn();
        let input = Arc::clone(turn.input.as_ref()?);
        let passed = input.since.passed();
        if target.stop_after().is_some_and(|t| passed > t) && !input.stop.is_set() {
            input.stop.set();
            self.stopped.fetch_add(1, Ordering::SeqCst);
        }
        let (kind, detail) = if passed > target.give_up_after() {
            let after = target.stop_after().map_or_else(String::new, |t| {
                let after = passed.saturating_sub(t).as_secs();
                format!(", {after} s after its stop flag was set")
            });
            let detail = format!("still running after {} s{after}", passed.as_secs());
            ("timeout", detail)
        } else {
            let held = memory().filter(|m| *m > MEMORY)?;
            ("memory", format!("{held} bytes held"))
        };
        turn.given_up = true;
        Some(End::GivenUp {
            input,
            kind,
            detail,
        })
    }
}

/// How a watch ended.
enum End {
    /// Every input came back.
    Done,
    /// This one is a finding of this kind.
    GivenUp {
        input: Arc<Input>,
        kind: &'static str,
        detail: String,
    },
}

/// Watches over the inputs until all are run or one takes too much. After `total` no other
/// starts, and the one running then has its own time to the end.
fn watch(target: Target, shared: &Shared, total: Duration) -> End {
    let clock = Clock::start();
    let mut said = 0;
    loop {
        std::thread::sleep(Duration::from_millis(20));
        if shared.done.load(Ordering::SeqCst) {
            return End::Done;
        }
        if let Some(end) = shared.look(target) {
            return end;
        }
        let ends = clock.passed() > total && shared.close();
        let minute = clock.passed().as_secs() / 60;
        if minute != said || ends {
            said = minute;
            println!(
                "{}: {} s, {} inputs, {} kept to change further, {} stopped by their flag",
                target.name(),
                clock.passed().as_secs(),
                shared.started.load(Ordering::SeqCst),
                shared.kept.load(Ordering::SeqCst),
                shared.stopped.load(Ordering::SeqCst),
            );
        }
    }
}

/// The memory this process holds, in bytes, where the system says (Linux).
fn memory() -> Option<u64> {
    let status = fs::read_to_string("/proc/self/status").ok()?;
    let line = status.lines().find_map(|l| l.strip_prefix("VmRSS:"))?;
    let kib: u64 = line.trim().strip_suffix("kB")?.trim().parse().ok()?;
    Some(kib * 1024)
}

/// Runs the seeds and then changed ones for `total`, keeping what it finds in `dir`.
pub fn work(target: Target, total: Duration, seed: u64, dir: &Path) -> Result<ExitCode, String> {
    let findings = Arc::new(Findings::at(dir)?);
    let mut pool = match target {
        Target::Trap => ["", "RULE", "PANIC", "STACK", "HANG", "MEMORY"]
            .map(str::to_owned)
            .to_vec(),
        _ => seeds::all()?,
    };
    let shared = Arc::new(Shared::default());
    hear_panics();
    let mut inputs = {
        let (findings, shared) = (Arc::clone(&findings), Arc::clone(&shared));
        move || -> Result<(), String> {
            let mut rng = Rng::new(seed);
            let mut known = std::collections::BTreeSet::new();
            // In an order of this process's own: a seed that ends the process does not keep the
            // same ones after it from being run each time.
            let mut first = pool.clone();
            for i in (1..first.len()).rev() {
                first.swap(i, rng.below(i + 1));
            }
            loop {
                let from_seed = first.pop();
                let fresh = from_seed.is_none();
                let text = from_seed.unwrap_or_else(|| {
                    let of = |rng: &mut Rng| rng.pick(&pool).map_or("", String::as_str);
                    let (base, other) = (of(&mut rng), of(&mut rng));
                    mutate(&mut rng, base, other, target.changes())
                });
                fs::write(findings.current(), &text).map_err(|e| e.to_string())?;
                let Some(input) = shared.start(text) else {
                    return Ok(());
                };
                let got = one(target, &input.text, &input.stop);
                shared.end();
                match got {
                    Err((name, detail)) => {
                        findings.keep(target, (&name, 1), &detail, &input.text)?;
                    }
                    // Not kept to change further: it would slow every input made from it.
                    Ok(_) if input.stop.is_set() => findings.keep_stopped(&input.text)?,
                    Ok(answer) => {
                        let before = known.len();
                        known.extend(answer.0);
                        if fresh && known.len() > before && pool.len() < POOL {
                            pool.push(input.text.clone());
                            shared.kept.fetch_add(1, Ordering::SeqCst);
                        }
                    }
                }
            }
        }
    };
    let worker = on_own_stack({
        let shared = Arc::clone(&shared);
        move || {
            let ended = inputs();
            shared.done.store(true, Ordering::SeqCst);
            ended
        }
    })?;
    match watch(target, &shared, total) {
        End::GivenUp {
            input,
            kind,
            detail,
        } => {
            findings.keep(target, (kind, EACH), &detail, &input.text)?;
            // Not a return: the input may still be running.
            std::process::exit(ENDED);
        }
        End::Done => match worker.join() {
            Ok(ended) => ended.map(|()| ExitCode::SUCCESS),
            Err(_) => Err("the harness panicked".to_owned()),
        },
    }
}

/// Runs the input in `file` once and says what came of it.
pub fn replay(target: Target, file: &Path) -> Result<ExitCode, String> {
    let bytes = fs::read(file).map_err(|e| format!("{}: {e}", file.display()))?;
    let text = String::from_utf8_lossy(&bytes).into_owned();
    let shared = Arc::new(Shared::default());
    hear_panics();
    let clock = Clock::start();
    let input = shared.start(text).ok_or("the input did not start")?;
    let worker = on_own_stack({
        let shared = Arc::clone(&shared);
        move || {
            let got = one(target, &input.text, &input.stop);
            shared.end();
            shared.done.store(true, Ordering::SeqCst);
            got
        }
    })?;
    let found = match watch(target, &shared, Duration::MAX) {
        End::GivenUp { kind, detail, .. } => Some((kind.to_owned(), detail)),
        End::Done => match worker.join() {
            Ok(got) => got.err(),
            Err(_) => Some(("panic".to_owned(), String::new())),
        },
    };
    let ms = clock.passed().as_millis();
    let Some((name, detail)) = found else {
        println!("no finding ({ms} ms)");
        return Ok(ExitCode::SUCCESS);
    };
    println!("FOUND {name}: {} ({ms} ms)", detail.escape_debug());
    // Not a return: the input may still be running.
    std::process::exit(1);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A worker that starts inputs called `1`, `2` and so on, up to `most`, each running as long
    /// as `run` does. The first has started when this returns.
    fn worker(shared: &Arc<Shared>, most: u32, run: fn(&Shared)) {
        let shared = Arc::clone(shared);
        let (send, first) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            for n in 1..=most {
                if shared.start(n.to_string()).is_none() {
                    break;
                }
                let _ = send.send(());
                run(&shared);
                shared.end();
            }
            shared.done.store(true, Ordering::SeqCst);
        });
        first.recv().unwrap();
    }

    fn wait_until(shared: &Shared, holds: fn(&Turn) -> bool) {
        let clock = Clock::start();
        while !holds(&shared.turn()) {
            assert!(clock.passed() < Duration::from_secs(30), "waited too long");
            std::thread::sleep(Duration::from_millis(5));
        }
    }

    /// The input running when the time is over is watched to its own end; no other starts.
    #[test]
    fn the_last_input_has_its_own_time() {
        let shared = Arc::new(Shared::default());
        worker(&shared, 2, |s| wait_until(s, |t| t.over));
        let end = watch(Target::Trap, &shared, Duration::ZERO);
        assert!(matches!(end, End::Done));
        assert_eq!(shared.started.load(Ordering::SeqCst), 1);

        // One that does not come back in time is a finding, and holds the input itself.
        let shared = Arc::new(Shared::default());
        worker(&shared, 2, |s| wait_until(s, |t| t.given_up));
        let End::GivenUp { input, kind, .. } = watch(Target::Trap, &shared, Duration::ZERO) else {
            panic!("no finding");
        };
        assert_eq!((input.text.as_str(), kind), ("1", "timeout"));
        // It comes back now: the worker is in `end`, past the input, and goes no further.
        wait_until(&shared, |t| t.given_up && t.input.is_none());
        std::thread::sleep(Duration::from_millis(200));
        assert_eq!(shared.started.load(Ordering::SeqCst), 1);
        assert!(!shared.done.load(Ordering::SeqCst));
    }

    /// An input that is ready only when the time is over does not start.
    #[test]
    fn no_input_starts_after_the_time() {
        let shared = Shared::default();
        assert!(shared.start("1".to_owned()).is_some());
        shared.end();
        assert!(shared.close());
        assert!(shared.start("2".to_owned()).is_none());
        assert!(shared.turn().input.is_none());
        assert_eq!(shared.started.load(Ordering::SeqCst), 1);
        assert!(!shared.close());
    }

    /// The time of one input is not counted against the next: each has a second here.
    #[test]
    fn each_input_has_its_own_time() {
        let shared = Arc::new(Shared::default());
        worker(&shared, 4, |_| {
            std::thread::sleep(Duration::from_millis(300));
        });
        let end = watch(Target::Trap, &shared, Duration::MAX);
        assert!(matches!(end, End::Done));
        assert_eq!(shared.started.load(Ordering::SeqCst), 4);
    }
}
