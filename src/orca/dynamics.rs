//! [Molecular Dynamics](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html):
//! the `MD` keyword, and the `%md` block. Runs with any method that has gradients, including
//! SURFF and xTB.

use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read, Seek, SeekFrom},
    path::{Path, PathBuf},
};

use crate::{Xyz, orca::make_inp_block};

/// [Thermostat](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html#thermostat)
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub enum Thermostat {
    /// For early equilibration only.
    Berendsen,
    /// Canonical sampling through velocity rescaling.
    #[default]
    Csvr,
    /// Nosé–Hoover chain.
    Nhc,
    /// NVE.
    None,
}

impl Thermostat {
    pub fn keyword(self) -> String {
        match self {
            Self::Berendsen => "Berendsen",
            Self::Csvr => "CSVR",
            Self::Nhc => "NHC",
            Self::None => "None",
        }
        .to_string()
    }
}

/// The energy log ORCA writes as MD runs: `<base>-md-ener.csv`.
pub fn energy_file(base: &str) -> String {
    format!("{base}-md-ener.csv")
}

/// ORCA's restart file, updated every step: `<base>.mdrestart`.
pub fn restart_file(base: &str) -> String {
    format!("{base}.mdrestart")
}

/// Creating this file in the run folder stops MD after its current step.
pub const STOP_FILE: &str = "EXIT";

/// [Command List](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html#command-list)
#[derive(Clone, Debug)]
pub struct Dynamics {
    /// [Timestep](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html#timestep), fs.
    pub timestep: f32,
    /// [Initvel](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html#initvel):
    /// Maxwell–Boltzmann velocities at this temperature, in K. `None` starts at rest.
    pub init_vel: Option<f32>,
    pub thermostat: Thermostat,
    /// K.
    pub thermostat_temp: f32,
    /// Coupling time constant, in fs. ORCA's default, 10, couples strongly; the manual suggests
    /// 100 for production.
    pub thermostat_timecon: f32,
    /// [Dump](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html#dump):
    /// the position trajectory, relative to the run folder. Its extension sets the format.
    pub trajectory: PathBuf,
    /// Steps between trajectory frames.
    pub dump_stride: u32,
    /// [Run](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html#run).
    pub steps: u32,
    /// [Minimize](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html#minimize):
    /// at most this many L-BFGS steps before the run. `None` skips it.
    pub minimize_steps: Option<u32>,
    /// Keep the center of mass fixed.
    pub center_com: bool,
    /// Caps each atom's displacement per step, in Å. Steadies rough starts. ~0.1 is reasonable.
    pub step_limit: Option<f32>,
    /// [Randomize](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html#randomize):
    /// a seed for initial velocities and stochastic thermostats. `None` seeds from the clock.
    pub seed: Option<u32>,
}

impl Default for Dynamics {
    fn default() -> Self {
        Self {
            timestep: 0.5,
            init_vel: Some(300.),
            thermostat: Thermostat::Csvr,
            thermostat_temp: 300.,
            thermostat_timecon: 100.,
            trajectory: PathBuf::from("trajectory.xyz"),
            dump_stride: 1,
            steps: 1_000,
            minimize_steps: None,
            center_com: false,
            step_limit: None,
            seed: None,
        }
    }
}

impl Dynamics {
    /// The `%md` block. Commands run in order.
    pub fn make_inp(&self) -> String {
        let mut contents = Vec::new();

        contents.push((
            "Randomize",
            self.seed.map(|s| s.to_string()).unwrap_or_default(),
        ));
        if let Some(steps) = self.minimize_steps {
            contents.push(("Minimize", format!("Steps {steps}")));
        }
        contents.push(("Timestep", format!("{}_fs", self.timestep)));
        if let Some(temp) = self.init_vel {
            contents.push(("Initvel", format!("{temp}_K")));
        }

        let thermostat = match self.thermostat {
            Thermostat::None => "None".to_owned(),
            t => format!(
                "{} {}_K Timecon {}_fs",
                t.keyword(),
                self.thermostat_temp,
                self.thermostat_timecon
            ),
        };
        contents.push(("Thermostat", thermostat));
        contents.push((
            "Dump",
            format!(
                "Position Stride {} Filename \"{}\"",
                self.dump_stride.max(1),
                self.trajectory.to_string_lossy().replace('\\', "/")
            ),
        ));

        let mut run = self.steps.to_string();
        if self.center_com {
            run.push_str(" CenterCOM");
        }
        if let Some(limit) = self.step_limit {
            run.push_str(&format!(" StepLimit {limit}"));
        }
        contents.push(("Run", run));

        make_inp_block("md", &contents, &[])
    }

    /// Frames written to the trajectory, including the first.
    pub fn num_frames(&self) -> usize {
        self.steps as usize / self.dump_stride.max(1) as usize + 1
    }
}

/// One frame of an MD trajectory.
#[derive(Clone, Debug)]
pub struct MdFrame {
    pub step: Option<u64>,
    /// fs, from the start of MD.
    pub time: f64,
    /// kJ/mol.
    pub energy_potential: Option<f64>,
    pub geometry: Xyz,
}

/// One row of the energy log. Energies in Eₕ.
#[derive(Clone, Debug, PartialEq)]
pub struct MdEnergies {
    /// Continues from minimization steps.
    pub step: u64,
    /// fs.
    pub time: f64,
    /// K.
    pub temperature: f64,
    pub kinetic: f64,
    pub potential: f64,
    pub total: f64,
    /// The thermostat's conserved quantity. Not on the first row.
    pub conserved: Option<f64>,
    /// K per atom. Not on the first row.
    pub drift: Option<f64>,
}

#[derive(Clone, Debug)]
pub struct DynamicsOutput {
    pub text: String,
    pub frames: Vec<MdFrame>,
    /// Frames in the trajectory file. More than `frames` when reading every nth.
    pub total_frames: usize,
    pub energies: Vec<MdEnergies>,
    pub directory: PathBuf,
    /// Stopped before running every step.
    pub stopped: bool,
}

impl DynamicsOutput {
    /// Read a run's trajectory and energies, from its folder. `frame_step`: read every nth frame.
    pub fn read(
        directory: &Path,
        base: &str,
        md: &Dynamics,
        text: String,
        frame_step: usize,
        stopped: bool,
    ) -> io::Result<Self> {
        let (frames, total_frames) = read_trajectory(&directory.join(&md.trajectory), frame_step)?;
        let energies = read_energies(&directory.join(energy_file(base))).unwrap_or_default();

        Ok(Self {
            text,
            frames,
            total_frames,
            energies,
            directory: directory.to_owned(),
            stopped,
        })
    }
}

/// The energy log, `<base>-md-ener.csv`: semicolon-separated columns of step, time, iterations,
/// timings, temperature, kinetic, potential and total energy, conserved quantity, and drift.
pub fn read_energies(path: &Path) -> io::Result<Vec<MdEnergies>> {
    let mut rows = Vec::new();

    for line in BufReader::new(File::open(path)?).lines() {
        if let Some(row) = energy_row(&line?) {
            rows.push(row);
        }
    }

    Ok(rows)
}

fn energy_row(line: &str) -> Option<MdEnergies> {
    if line.trim_start().starts_with('#') {
        return None;
    }

    let fields: Vec<&str> = line.split(';').map(str::trim).collect();
    if fields.len() < 9 {
        return None;
    }
    let number = |i: usize| fields.get(i).and_then(|v| v.parse::<f64>().ok());

    Some(MdEnergies {
        step: fields[0].parse().ok()?,
        time: number(1)?,
        temperature: number(5)?,
        kinetic: number(6)?,
        potential: number(7)?,
        total: number(8)?,
        conserved: number(9),
        drift: number(10),
    })
}

/// The latest step in the energy log, read from its end. For progress while MD runs.
pub fn latest_step(path: &Path) -> Option<u64> {
    let mut file = File::open(path).ok()?;
    let len = file.metadata().ok()?.len();
    file.seek(SeekFrom::Start(len.saturating_sub(2_048))).ok()?;

    let mut tail = String::new();
    file.read_to_string(&mut tail).ok()?;

    // The last line may be partly written.
    tail.lines()
        .rev()
        .filter_map(|line| line.split(';').next()?.trim().parse().ok())
        .next()
}

/// An XYZ trajectory as `Dump` writes it, with comments like
/// `# ORCA AIMD Position Step 5, t=5.00 fs, E_Pot=-409028.55 kJ mol^-1, Unit is Angstrom`. Reads
/// every `step`th frame; returns them, and the file's total frame count.
pub fn read_trajectory(path: &Path, step: usize) -> io::Result<(Vec<MdFrame>, usize)> {
    let step = step.max(1);
    let truncated = || io::Error::new(io::ErrorKind::UnexpectedEof, "Truncated ORCA trajectory");

    let mut lines = BufReader::new(File::open(path)?).lines();
    let mut frames = Vec::new();
    let mut total = 0;

    while let Some(header) = lines.next().transpose()? {
        if header.trim().is_empty() {
            continue;
        }
        let count: usize = header.trim().parse().map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "Invalid ORCA trajectory atom count",
            )
        })?;

        let comment = lines.next().transpose()?.ok_or_else(truncated)?;
        let mut rows = Vec::with_capacity(count);
        for _ in 0..count {
            // A run stopped mid-write leaves a partial last frame.
            match lines.next().transpose()? {
                Some(row) => rows.push(row),
                None => return Ok((frames, total)),
            }
        }

        if total % step == 0 {
            let text = format!("{count}\n{comment}\n{}\n", rows.join("\n"));
            frames.push(MdFrame {
                step: comment_value(&comment, "Step ").map(|v| v as u64),
                time: comment_value(&comment, "t=").unwrap_or(f64::NAN),
                energy_potential: comment_value(&comment, "E_Pot="),
                geometry: Xyz::new(&text)?,
            });
        }
        total += 1;
    }

    Ok((frames, total))
}

/// The number after `key` in a trajectory comment.
fn comment_value(comment: &str, key: &str) -> Option<f64> {
    let rest = &comment[comment.find(key)? + key.len()..];
    let end = rest
        .find(|c: char| c == ',' || c.is_whitespace())
        .unwrap_or(rest.len());

    rest[..end].parse().ok().filter(|v: &f64| v.is_finite())
}
