//! Running ORCA, and reading what an input needs beside it.

use std::{
    env,
    ffi::OsString,
    fs::{self, File},
    io::{self, ErrorKind},
    path::{Path, PathBuf},
    process::{Child, Command, Stdio},
    sync::{
        LazyLock,
        atomic::{AtomicBool, AtomicU64, Ordering},
    },
    thread,
    time::Duration,
};

use regex::Regex;

/// The base name we give inputs. ORCA names its outputs after it, e.g. `input.out`, `input.gbw`.
pub const BASE: &str = "input";

/// What a run's poll asks for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Poll {
    Continue,
    /// Stop ORCA and every program it started.
    Kill,
}

/// Settings for running an [`OrcaInput`](super::OrcaInput).
#[derive(Debug, Default)]
pub struct RunOptions<'a> {
    /// Otherwise [`find_executable`]. ORCA needs its full path to run in parallel.
    pub executable: Option<&'a Path>,
    /// Extra environment variables, e.g. `XTBEXE` for xTB methods.
    pub env: Vec<(OsString, OsString)>,
    /// Stops the run. MD stops after its current step and keeps its output; anything else is
    /// killed.
    pub cancel: Option<&'a AtomicBool>,
    /// Set to the current MD step while MD runs.
    pub md_step: Option<&'a AtomicU64>,
    /// Read every nth MD trajectory frame. 0 and 1 read all.
    pub frame_step: usize,
}

/// The ORCA executable: `ORCA_EXECUTABLE`, then `orca` on PATH.
pub fn find_executable() -> Option<PathBuf> {
    if let Some(path) = env::var_os("ORCA_EXECUTABLE").map(PathBuf::from)
        && path.is_file()
    {
        return Some(path);
    }

    let name = if cfg!(windows) { "orca.exe" } else { "orca" };
    let found = env::split_paths(&env::var_os("PATH")?)
        .map(|dir| dir.join(name))
        .find(|path| path.is_file())?;

    Some(full_path(&fs::canonicalize(&found).unwrap_or(found)))
}

/// An absolute path in the platform's form. Parallel ORCA needs one, and on Windows, one with
/// backslashes and no `\\?\` prefix.
pub fn full_path(path: &Path) -> PathBuf {
    let path = std::path::absolute(path).unwrap_or_else(|_| path.to_owned());
    if !cfg!(windows) {
        return path;
    }

    let text = path.to_string_lossy().replace('/', "\\");
    let text = text.strip_prefix(r"\\?\").unwrap_or(&text);

    PathBuf::from(text)
}

/// An ORCA helper program beside the `orca` executable, e.g. `orca_2mkl` or `orca_plot`.
/// Follows a symlink to the install if needed.
pub fn helper_program(orca: &Path, stem: &str) -> PathBuf {
    let name = if cfg!(windows) {
        format!("{stem}.exe")
    } else {
        stem.to_owned()
    };

    let program = orca.with_file_name(&name);
    if !program.is_file()
        && let Ok(real) = orca.canonicalize()
    {
        return real.with_file_name(&name);
    }

    program
}

/// Cores requested by `%pal nprocs N` or a `PALn` keyword.
pub fn requested_procs(input: &str) -> u32 {
    static PAL_BLOCK: LazyLock<Regex> =
        LazyLock::new(|| Regex::new(r"(?is)%pal\b.*?\bnprocs\s+(\d+)").unwrap());
    static PAL_KEYWORD: LazyLock<Regex> =
        LazyLock::new(|| Regex::new(r"(?im)^\s*!.*?\bPAL(\d+)\b").unwrap());

    [&*PAL_BLOCK, &*PAL_KEYWORD]
        .into_iter()
        .flat_map(|re| re.captures_iter(input))
        .filter_map(|caps| caps[1].parse().ok())
        .max()
        .unwrap_or(1)
}

/// Whether `name` is a file name alone, so it stays in the run folder.
pub fn is_bare_file_name(name: &str) -> bool {
    !name.is_empty() && name != "." && name != ".." && !name.contains(['/', '\\', ':'])
}

/// Files an input refers to by bare name, in order: e.g. `reactant.xyz` in
/// `* xyzfile 0 1 reactant.xyz`, or `"product.xyz"` in a block. ORCA reads them from the run
/// folder.
pub fn referenced_files(input: &str) -> Vec<String> {
    static COORDS: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(
            r#"(?i)^\s*\*\s*(?:xyzfile|gzmtfile|pdbfile|molfile|sdffile)\s+\S+\s+\S+\s+"?([^\s"]+)"#,
        )
        .unwrap()
    });
    static QUOTED: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r#"(?i)"([^"]+\.(?:xyz|allxyz|hess|gbw|gzmt|pdb|prms|mol|sdf|tmp))""#).unwrap()
    });

    let mut names: Vec<String> = Vec::new();
    for line in input.lines() {
        let line = line.split('#').next().unwrap_or_default();
        let coords = COORDS.captures(line).map(|caps| caps[1].to_owned());
        let quoted = QUOTED.captures_iter(line).map(|caps| caps[1].to_owned());

        for name in coords.into_iter().chain(quoted) {
            if is_bare_file_name(&name) && !names.contains(&name) {
                names.push(name);
            }
        }
    }

    names
}

/// Run ORCA on `<directory>/<base>.inp`, writing its output to `<base>.out`. Blocking. `poll` runs
/// every 100 ms while ORCA runs. Returns the output, if ORCA terminated normally. A killed run is
/// `ErrorKind::Interrupted`.
pub fn run(
    executable: &Path,
    directory: &Path,
    base: &str,
    env: &[(OsString, OsString)],
    mut poll: impl FnMut() -> Poll,
) -> io::Result<String> {
    let output_path = directory.join(format!("{base}.out"));
    let output = File::create(&output_path)?;

    let mut command = Command::new(full_path(executable));
    command
        .arg(format!("{base}.inp"))
        .current_dir(directory)
        .stdin(Stdio::null())
        .stderr(output.try_clone()?)
        .stdout(output);
    for (key, value) in env {
        command.env(key, value);
    }

    #[cfg(unix)]
    {
        use std::os::unix::process::CommandExt;
        command.process_group(0);
    }
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        // No console window.
        command.creation_flags(0x0800_0000);
    }

    let mut child = command.spawn().map_err(|e| {
        io::Error::new(
            e.kind(),
            format!("Unable to run ORCA ({}): {e}", executable.display()),
        )
    })?;

    let status = loop {
        if poll() == Poll::Kill {
            terminate(&mut child)?;
            let _ = child.wait();

            return Err(io::Error::new(
                ErrorKind::Interrupted,
                format!("ORCA run stopped. Files: {}", directory.display()),
            ));
        }

        match child.try_wait() {
            Ok(Some(status)) => break status,
            Ok(None) => thread::sleep(Duration::from_millis(100)),
            Err(error) => {
                let _ = terminate(&mut child);
                return Err(error);
            }
        }
    };

    let text = fs::read_to_string(&output_path).unwrap_or_default();
    if !status.success() || !super::output::terminated_normally(&text) {
        let reason = super::output::error_message(&text)
            .unwrap_or_else(|| format!("ORCA did not terminate normally ({status})."));

        return Err(io::Error::other(format!(
            "{reason}\nFiles: {}",
            directory.display()
        )));
    }

    Ok(text)
}

/// A poll that kills the run once `cancel` is set.
pub fn kill_on(cancel: Option<&AtomicBool>) -> impl FnMut() -> Poll {
    move || match cancel {
        Some(cancel) if cancel.load(Ordering::Relaxed) => Poll::Kill,
        _ => Poll::Continue,
    }
}

/// Kill a child and the programs it started, e.g. `orca_md` or MPI workers.
pub(crate) fn terminate(child: &mut Child) -> io::Result<()> {
    #[cfg(unix)]
    {
        unsafe extern "C" {
            fn kill(pid: i32, signal: i32) -> i32;
        }
        let group = i32::try_from(child.id())
            .map_err(|_| io::Error::other("Child process ID exceeds the platform limit"))?;
        if unsafe { kill(-group, 9) } == 0 {
            return Ok(());
        }
    }
    if child.try_wait()?.is_some() {
        return Ok(());
    }

    #[cfg(windows)]
    {
        let status = Command::new("taskkill")
            .args(["/PID", &child.id().to_string(), "/T", "/F"])
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .status();
        if status.is_ok_and(|status| status.success()) {
            return Ok(());
        }
    }

    match child.kill() {
        Err(error) if error.kind() != ErrorKind::InvalidInput => Err(error),
        _ => Ok(()),
    }
}

/// A fresh, empty folder under the system's temporary folder.
pub(super) fn temp_dir(prefix: &str) -> io::Result<PathBuf> {
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let dir = env::temp_dir().join(format!("{prefix}_{}_{stamp}", std::process::id()));
    fs::create_dir_all(&dir)?;

    Ok(dir)
}
