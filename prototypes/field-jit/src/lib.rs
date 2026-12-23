// Written for solidcorex. Apache-2.0.
//! Optional runtime compilation of self-contained SCXF graphs.
//! The native program owns no host pointers and runs in a separate process.
#![forbid(unsafe_code)]
mod lower;

use scx_field::{BatchError, Error, Graph, SampleWork};
use scx_num::{
    budget::{Budget, Stop},
    vector3d::Point3,
};
use std::{
    fmt, fs,
    io::{self, Read, Write},
    os::unix::fs::DirBuilderExt,
    path::{Path, PathBuf},
    process::{Child, ChildStdin, ChildStdout, Command, Stdio},
    sync::atomic::{AtomicU64, Ordering},
};

/// Distinguish kernel failures from a failed toolchain or worker.
#[derive(Debug)]
pub enum Failure {
    Field(BatchError),
    Host(io::Error),
}

impl From<io::Error> for Failure {
    fn from(error: io::Error) -> Self {
        Self::Host(error)
    }
}
impl From<Error> for Failure {
    fn from(error: Error) -> Self {
        Self::Field(error.into())
    }
}
impl fmt::Display for Failure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Field(e) => e.fmt(f),
            Self::Host(e) => write!(f, "native field worker failed ({e})"),
        }
    }
}
impl std::error::Error for Failure {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Field(e) => Some(e),
            Self::Host(e) => Some(e),
        }
    }
}

struct PrivateDir(PathBuf);
impl PrivateDir {
    fn new() -> io::Result<Self> {
        static ID: AtomicU64 = AtomicU64::new(0);
        let path = std::env::temp_dir().join(format!(
            "scx-field-{}-{}",
            std::process::id(),
            ID.fetch_add(1, Ordering::Relaxed)
        ));
        fs::DirBuilder::new().mode(0o700).create(&path)?;
        Ok(Self(path))
    }
}
impl Drop for PrivateDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

struct Process {
    child: Child,
    input: ChildStdin,
    output: ChildStdout,
    buffer: Vec<u8>,
}
impl Drop for Process {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

impl Process {
    fn compile(source: &str, libs: &Path) -> io::Result<Self> {
        let libs = libs.canonicalize()?;
        let dir = PrivateDir::new()?;
        let src = dir.0.join("worker.rs");
        let exe = dir.0.join("worker");
        fs::write(&src, source)?;
        let mut rustc = Command::new("rustc");
        rustc.args(["--edition=2024", "-O", "-Ctarget-cpu=native"]);
        for name in ["scx_field", "scx_num"] {
            let mut arg = std::ffi::OsString::from(format!("{name}="));
            arg.push(libs.join(format!("lib{name}.rlib")));
            rustc.arg("--extern").arg(arg);
        }
        rustc.arg("-L").arg(&libs).arg(&src).arg("-o").arg(&exe);
        let status = rustc.status()?;
        if !status.success() {
            return Err(io::Error::other(format!("rustc exited with {status}")));
        }
        let mut child = Command::new(exe)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()?;
        let input = child
            .stdin
            .take()
            .ok_or_else(|| io::Error::other("no worker stdin"))?;
        let output = child
            .stdout
            .take()
            .ok_or_else(|| io::Error::other("no worker stdout"))?;
        // Unix keeps the running executable alive after removing its directory.
        Ok(Self {
            child,
            input,
            output,
            buffer: Vec::new(),
        })
    }

    fn execute(&mut self, points: &[Point3], results: &mut Vec<f64>) -> Result<(), Failure> {
        self.buffer.clear();
        self.buffer
            .extend_from_slice(&(points.len() as u32).to_le_bytes());
        for p in points {
            for x in p.to_array() {
                self.buffer.extend_from_slice(&x.to_le_bytes());
            }
        }
        self.input.write_all(&self.buffer)?;
        let mut status = [0];
        self.output.read_exact(&mut status)?;
        match status[0] {
            0 => (),
            1 => return Err(Error::Invalid.into()),
            2 => return Err(Error::Unknown.into()),
            _ => return Err(io::Error::other("unexpected worker status").into()),
        }
        self.buffer.resize(points.len() * 8, 0);
        self.output.read_exact(&mut self.buffer)?;
        results.extend(
            self.buffer
                .as_chunks::<8>()
                .0
                .iter()
                .copied()
                .map(f64::from_le_bytes),
        );
        Ok(())
    }
}

/// Reusable compiled graph, with deterministic admission and ordered results.
pub struct Native {
    worker: Option<Process>,
    work: SampleWork,
}

impl Native {
    /// Compile a validated graph using trusted local release libraries.
    /// Call only with a trusted rustc and library directory.
    pub fn compile(graph: &Graph, libs: &Path) -> Result<Self, Failure> {
        let (source, work) = lower::lower(graph)?;
        let worker = Process::compile(&source, libs)?;
        Ok(Self {
            worker: Some(worker),
            work,
        })
    }

    #[must_use]
    pub fn sample_work(&self) -> SampleWork {
        self.work
    }

    /// Reserve logical work before allocation and discard incomplete batches.
    pub fn batch(
        &mut self,
        points: &[Point3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>, Failure> {
        if points.len() > 1 << 20 {
            return Err(Error::Limit.into());
        }
        let worker = self
            .worker
            .as_mut()
            .ok_or_else(|| io::Error::other("worker unavailable"))?;
        self.work
            .admit(points.len(), budget, stop)
            .map_err(Failure::Field)?;
        let mut results = Vec::with_capacity(points.len());
        let size = 4096.min(65536 / self.work.units() as usize);
        for chunk in points.chunks(size) {
            check(stop)?;
            let result = worker.execute(chunk, &mut results);
            if matches!(result, Err(Failure::Host(_))) {
                self.worker = None;
                return result.map(|()| results);
            }
            check(stop)?;
            result?;
        }
        Ok(results)
    }
}

fn check(stop: &Stop) -> Result<(), Failure> {
    stop.check()
        .map_err(|e| Failure::Field(BatchError::Cancelled(e)))
}
