//! Native GFN-FF molecular dynamics through xTB.

use std::{
    env,
    fs::{self, File},
    io::{self, BufRead, BufReader, Write},
    path::{Path, PathBuf},
    process::{Command, Stdio},
    sync::atomic::{AtomicBool, Ordering},
    thread,
    time::{Duration, Instant},
};

use crate::{AtomGeneric, Xyz, md_out::create_run_dir};

#[derive(Clone, Debug)]
pub struct XtbInput {
    pub atoms: Vec<AtomGeneric>,
    /// Picoseconds.
    pub dt: f64,
    pub num_steps: usize,
    pub temperature: f64,
    pub thermostat: bool,
    /// Steps between trajectory frames.
    pub output_interval: usize,
    pub relaxation_iters: Option<usize>,
    pub charge: f64,
    pub alpb_solvent: Option<String>,
    pub parameter_file: Option<PathBuf>,
    /// Otherwise XTB_EXECUTABLE, then xtb on PATH.
    pub executable: Option<PathBuf>,
    /// None permits an unbounded MD run.
    pub timeout: Option<Duration>,
    /// GFN-FF topology (`gfnff_topo`) for this system from an earlier run; skips xTB's setup,
    /// which is slow for large systems. Linked, or copied, into the run directory.
    pub topology: Option<PathBuf>,
    /// Load every nth trajectory frame into `XtbOutput`; `xtb.trj` keeps all. 0 and 1 load all.
    pub frame_step: usize,
}

#[derive(Clone, Debug)]
pub struct XtbMdOptions {
    pub hydrogen_mass: u32,
    pub shake: u8,
    pub shake_print: bool,
    pub coordinate_dump_fs: f64,
    pub velocities: bool,
    pub restart: Option<PathBuf>,
    pub checkpoint_each_frame: bool,
    pub threads: u32,
    pub optimizer: XtbOptimizer,
    pub restraints: String,
    pub neighbors: String,
}

impl Default for XtbMdOptions {
    fn default() -> Self {
        Self {
            hydrogen_mass: 0,
            shake: 0,
            shake_print: false,
            coordinate_dump_fs: 1000.,
            velocities: false,
            restart: None,
            checkpoint_each_frame: false,
            threads: 1,
            optimizer: XtbOptimizer::Ancopt,
            restraints: String::new(),
            neighbors: String::new(),
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum XtbOptimizer {
    #[default]
    Ancopt,
    Lbfgs,
    Fire,
}

impl XtbOptimizer {
    fn input_name(self) -> &'static str {
        match self {
            Self::Ancopt => "rf",
            Self::Lbfgs => "lbfgs",
            Self::Fire => "inertial",
        }
    }
}

/// Retain the original checkpoint for replay after xTB overwrites mdrestart.
pub const MD_RESTART_INPUT: &str = "mdrestart.input";

#[derive(Clone, Debug)]
pub struct XtbFrame {
    /// Picoseconds, starting at zero.
    pub time: f64,
    pub geometry: Xyz,
    pub energy_hartree: Option<f64>,
}

#[derive(Debug)]
pub struct XtbOutput {
    pub frames: Vec<XtbFrame>,
    pub directory: PathBuf,
    pub log_text: String,
}

impl XtbInput {
    /// Frames xTB writes to `xtb.trj`.
    pub fn num_frames(&self) -> usize {
        self.num_steps.div_ceil(self.output_interval.max(1))
    }

    pub fn validate(&self) -> io::Result<()> {
        self.validate_with_options(&XtbMdOptions::default())
    }

    pub fn validate_with_options(&self, options: &XtbMdOptions) -> io::Result<()> {
        if self.atoms.is_empty()
            || self.atoms.iter().any(|a| {
                !(1..=86).contains(&a.element.atomic_number())
                    || a.posit.to_arr().iter().any(|v| !v.is_finite())
            })
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "GFN-FF requires finite coordinates and elements H–Rn",
            ));
        }

        // xTB computes its averaging block length as an integer before capping it.
        let steps_per_block = 5000. / (1000. * self.dt);
        if !(1.0..=f64::from(i32::MAX)).contains(&steps_per_block)
            || self.num_steps == 0
            || self.num_steps > i32::MAX as usize
            || self.output_interval == 0
            || self.output_interval > i32::MAX as usize
            || !self.temperature.is_finite()
            || self.temperature <= 0.
            || (options.restart.is_none()
                && self.relaxation_iters.is_some_and(|n| n > i32::MAX as usize))
            || self.timeout.is_some_and(|t| t.is_zero())
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Invalid xTB MD step count, time step, temperature, or relaxation limit",
            ));
        }

        if !(f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&self.charge)
            || (self.charge - self.charge.round()).abs() > 1e-6
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "xTB requires a finite integer charge",
            ));
        }

        if self.alpb_solvent.as_deref().is_some_and(|s| {
            s.is_empty()
                || s.starts_with('-')
                || s.chars().any(|c| c.is_whitespace() || c.is_control())
        }) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "ALPB solvent must be a single xTB solvent name",
            ));
        }

        let max_int = i32::MAX as u32;
        if options.hydrogen_mass > max_int
            || options.shake > 2
            || !(1..=max_int).contains(&options.threads)
            || !options.coordinate_dump_fs.is_finite()
            || options.coordinate_dump_fs <= 0.
            || options.coordinate_dump_fs / (1000. * self.dt) > f64::from(max_int)
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Invalid xTB MD options",
            ));
        }

        if [&options.restraints, &options.neighbors]
            .into_iter()
            .any(|body| body.lines().any(|line| line.trim_start().starts_with('$')))
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Enter xTB restraint and neighbor entries without group headers or $end",
            ));
        }

        Ok(())
    }

    pub fn save(&self, directory: &Path) -> io::Result<()> {
        self.save_with_options(directory, &XtbMdOptions::default())
    }

    pub fn save_with_options(&self, directory: &Path, options: &XtbMdOptions) -> io::Result<()> {
        self.validate_with_options(options)?;
        let restart = options
            .restart
            .as_ref()
            .map(|path| read_restart(path, self.atoms.len()))
            .transpose()?;
        fs::create_dir_all(directory)?;
        Xyz {
            atoms: self.atoms.clone(),
            comment: "GFN-FF MD".into(),
        }
        .save(&directory.join("geometry.xyz"))?;

        let mut input = File::create(directory.join("md.inp"))?;
        // xTB truncates time / step to an integer. Stay above the requested step count.
        let time = (self.num_steps as f64 + 0.001) * self.dt;
        let step = self.dt * 1000.;
        let dump = step * self.output_interval as f64 * (1. + 1e-12);
        writeln!(
            input,
            "$md\n time={time:.16e}\n step={step:.16e}\n dump={dump:.16e}\n temp={}\n nvt={}\n hmass={}\n shake={}\n sdump={}\n velo={}\n restart={}\n forcewrrestart={}",
            self.temperature,
            self.thermostat,
            options.hydrogen_mass,
            options.shake,
            options.coordinate_dump_fs,
            options.velocities,
            restart.is_some(),
            options.checkpoint_each_frame,
        )?;

        if options.shake != 0 && options.shake_print {
            writeln!(input, " shakeprint=true")?;
        }
        writeln!(input, "$end")?;

        if let Some(iters) = self.relaxation_iters.filter(|_| restart.is_none()) {
            writeln!(
                input,
                "$opt\n maxcycle={iters}\n engine={}\n$end",
                options.optimizer.input_name()
            )?;
        }
        for (name, body) in [
            ("constrain", &options.restraints),
            ("ffnb", &options.neighbors),
        ] {
            if !body.trim().is_empty() {
                writeln!(input, "${name}\n{}\n$end", body.trim())?;
            }
        }

        if let Some(restart) = restart {
            fs::write(directory.join(MD_RESTART_INPUT), &restart)?;
            fs::write(directory.join("mdrestart"), restart)?;
        }

        if let Some(path) = &self.parameter_file {
            let destination = directory.join(".param_gfnff.xtb");
            if destination.canonicalize().ok().as_ref() != Some(&path.canonicalize()?) {
                fs::copy(path, destination)?;
            }
        }

        fs::write(
            directory.join("command.txt"),
            format!("xtb {}\n", self.args(options).join(" ")),
        )?;

        Ok(())
    }

    fn args(&self, options: &XtbMdOptions) -> Vec<String> {
        let mut args: Vec<String> = ["geometry.xyz", "--gfnff", "--input", "md.inp", "--chrg"]
            .into_iter()
            .map(str::to_owned)
            .collect();
        args.push((self.charge.round() as i32).to_string());
        args.push(
            if self.relaxation_iters.is_some() && options.restart.is_none() {
                "--omd"
            } else {
                "--md"
            }
            .into(),
        );
        if let Some(solvent) = &self.alpb_solvent {
            args.extend(["--alpb".into(), solvent.clone()]);
        }
        if options.threads != 1 {
            args.extend(["--parallel".into(), options.threads.to_string()]);
        }

        args
    }

    /// Run in a new `md_out/xtb_{timestamp}/` directory; retain inputs, logs, topology, and
    /// restart data.
    pub fn run(&self) -> io::Result<XtbOutput> {
        self.run_with_cancel(&AtomicBool::new(false))
    }

    pub fn run_with_cancel(&self, cancel: &AtomicBool) -> io::Result<XtbOutput> {
        self.run_with_options(&XtbMdOptions::default(), cancel)
    }

    pub fn run_with_options(
        &self,
        options: &XtbMdOptions,
        cancel: &AtomicBool,
    ) -> io::Result<XtbOutput> {
        self.validate_with_options(options)?;
        let executable = self
            .executable
            .clone()
            .or_else(|| env::var_os("XTB_EXECUTABLE").map(PathBuf::from))
            .unwrap_or_else(|| "xtb".into());
        let executable = if executable.components().count() > 1 {
            fs::canonicalize(executable)?
        } else {
            executable
        };

        let directory = create_run_dir("xtb")?;
        self.save_with_options(&directory, options)?;
        let directory = fs::canonicalize(directory)?;

        // A missing seed only costs xTB's setup time.
        if let Some(source) = &self.topology {
            let dest = directory.join("gfnff_topo");
            if fs::hard_link(source, &dest).is_err() {
                let _ = fs::copy(source, &dest);
            }
        }

        let mut command = Command::new(&executable);
        command
            .current_dir(&directory)
            .args(self.args(options))
            .env("XTBPATH", &directory)
            .env("XTBHOME", &directory)
            .env("OMP_NUM_THREADS", options.threads.to_string())
            .env("MKL_NUM_THREADS", options.threads.to_string())
            .stdin(Stdio::null())
            .stdout(File::create(directory.join("stdout.log"))?)
            .stderr(File::create(directory.join("stderr.log"))?);

        #[cfg(windows)]
        {
            use std::os::windows::process::CommandExt;
            command.creation_flags(0x08000000);
        }

        let mut child = command.spawn().map_err(|e| {
            io::Error::new(
                e.kind(),
                format!("Unable to run xTB ({}): {e}", executable.display()),
            )
        })?;
        let start = Instant::now();
        let status = loop {
            if cancel.load(Ordering::Relaxed) || self.timeout.is_some_and(|t| start.elapsed() >= t)
            {
                let _ = child.kill();
                let _ = child.wait();
                let cancelled = cancel.load(Ordering::Relaxed);

                return Err(io::Error::new(
                    if cancelled {
                        io::ErrorKind::Interrupted
                    } else {
                        io::ErrorKind::TimedOut
                    },
                    format!(
                        "xTB {}; logs: {}",
                        if cancelled { "cancelled" } else { "timed out" },
                        directory.display()
                    ),
                ));
            }

            match child.try_wait() {
                Ok(Some(status)) => break status,
                Ok(None) => thread::sleep(Duration::from_millis(50)),
                Err(error) => {
                    let _ = child.kill();
                    let _ = child.wait();

                    return Err(error);
                }
            }
        };

        let log_text = format!(
            "{}\n{}",
            fs::read_to_string(directory.join("stdout.log"))?,
            fs::read_to_string(directory.join("stderr.log"))?
        );
        let lower = log_text.to_ascii_lowercase();
        if !status.success()
            || !directory.join("xtbmdok").is_file()
            || !lower.contains("normal termination of xtb")
            || lower.contains("emergency exit")
        {
            let tail: String = log_text
                .chars()
                .rev()
                .take(2000)
                .collect::<String>()
                .chars()
                .rev()
                .collect();

            return Err(io::Error::other(format!(
                "xTB MD failed ({status}); logs: {}\n{tail}",
                directory.display()
            )));
        }

        let (frames, total) = read_trajectory_stepped(
            &directory.join("xtb.trj"),
            self.dt * self.output_interval as f64,
            options.velocities,
            self.frame_step,
        )?;
        if total != self.num_frames()
            || frames.iter().any(|f| {
                f.geometry.atoms.len() != self.atoms.len()
                    || f.geometry
                        .atoms
                        .iter()
                        .zip(&self.atoms)
                        .any(|(a, b)| a.element != b.element)
            })
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Incomplete or mismatched xTB trajectory; logs: {}",
                    directory.display()
                ),
            ));
        }

        Ok(XtbOutput {
            frames,
            directory,
            log_text,
        })
    }
}

fn read_restart(path: &Path, atom_count: usize) -> io::Result<String> {
    let text = fs::read_to_string(path)?;
    let mut lines = text.lines();
    let valid = |value: &str| {
        value
            .trim()
            .replace(['D', 'd'], "E")
            .parse::<f64>()
            .is_ok_and(f64::is_finite)
    };
    if !lines.next().is_some_and(valid)
        || lines.clone().count() != atom_count
        || !lines.all(|line| {
            line.is_ascii()
                && line.len() == 6 * 22
                && (0..6).all(|i| valid(&line[i * 22..(i + 1) * 22]))
        })
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "Invalid xTB restart or atom count mismatch: {}",
                path.display()
            ),
        ));
    }

    Ok(text)
}

/// Read xTB's XYZ trajectory with `velo=false`. Frame spacing is in ps.
pub fn read_trajectory(path: &Path, frame_interval: f64) -> io::Result<Vec<XtbFrame>> {
    read_trajectory_with_velocities(path, frame_interval, false)
}

pub fn read_trajectory_with_velocities(
    path: &Path,
    frame_interval: f64,
    velocities: bool,
) -> io::Result<Vec<XtbFrame>> {
    Ok(read_trajectory_stepped(path, frame_interval, velocities, 1)?.0)
}

/// Streams xTB's XYZ trajectory, parsing every `step`th frame only. Frame times keep their place
/// in the full trajectory. Returns the frames, and the file's total frame count.
pub fn read_trajectory_stepped(
    path: &Path,
    frame_interval: f64,
    velocities: bool,
    step: usize,
) -> io::Result<(Vec<XtbFrame>, usize)> {
    if !frame_interval.is_finite() || frame_interval <= 0. {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Invalid xTB frame interval",
        ));
    }

    let step = step.max(1);
    let eof = |what: &str| {
        io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!("Truncated xTB {what}"),
        )
    };

    let mut lines = BufReader::new(File::open(path)?).lines();
    let mut frames = Vec::new();
    let mut total = 0;

    while let Some(header) = lines.next().transpose()? {
        if header.trim().is_empty() {
            continue;
        }

        let count = header
            .trim()
            .parse::<usize>()
            .ok()
            .filter(|&n| n > 0)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "Invalid xTB atom count"))?;
        let keep = total % step == 0;

        let comment = lines.next().transpose()?.ok_or_else(|| eof("trajectory"))?;
        let mut xyz = String::new();
        if keep {
            xyz.push_str(&header);
            xyz.push('\n');
            xyz.push_str(&comment);
            xyz.push('\n');
        }

        // Blank lines between atoms are skipped.
        let mut n_atoms = 0;
        while n_atoms < count {
            let line = lines.next().transpose()?.ok_or_else(|| eof("trajectory"))?;
            if line.trim().is_empty() {
                continue;
            }

            if keep {
                xyz.push_str(&line);
                xyz.push('\n');
            }
            n_atoms += 1;
        }

        if velocities {
            for _ in 0..count {
                let line = lines.next().transpose()?.ok_or_else(|| eof("velocities"))?;
                if !keep {
                    continue;
                }

                let fields: Vec<_> = line.split_whitespace().collect();
                if fields.len() != 3
                    || fields
                        .iter()
                        .any(|v| !v.parse::<f64>().is_ok_and(f64::is_finite))
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "Invalid xTB velocity",
                    ));
                }
            }
        }

        if keep {
            frames.push(xtb_frame(Xyz::new(&xyz)?, total as f64 * frame_interval)?);
        }
        total += 1;
    }

    Ok((frames, total))
}

fn xtb_frame(geometry: Xyz, time: f64) -> io::Result<XtbFrame> {
    if geometry
        .atoms
        .iter()
        .any(|a| a.posit.to_arr().iter().any(|v| !v.is_finite()))
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "Non-finite xTB trajectory coordinates",
        ));
    }

    let words: Vec<_> = geometry.comment.split_whitespace().collect();
    let energy_hartree = words
        .windows(2)
        .find(|w| w[0].eq_ignore_ascii_case("energy:"))
        .and_then(|w| w[1].replace(['D', 'd'], "E").parse::<f64>().ok())
        .or_else(|| geometry.comment.trim().parse::<f64>().ok());
    if energy_hartree.is_some_and(|e| !e.is_finite()) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "Non-finite xTB trajectory energy",
        ));
    }

    Ok(XtbFrame {
        time,
        geometry,
        energy_hartree,
    })
}
