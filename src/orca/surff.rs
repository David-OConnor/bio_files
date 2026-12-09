//! [SURFF](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/surff.html): ORCA 7's
//! universal force field, for any element. Run with the `SURFF` method keyword.
//!
//! ORCA builds the force field from the molecular graph and total charge on the first run, saving
//! it to `<base>.surff.tmp`, and the perceived topology to `<base>.topo.mol`; later runs in the same
//! folder reuse it. The topology is fixed: bonds can't form or break. Charges polarize with the
//! geometry.

use std::{collections::HashMap, fmt::Write as _, fs, io, path::Path, sync::atomic::AtomicBool};

use super::{
    OrcaInput, make_inp_block,
    method::Method,
    output::last_section,
    run::{self, BASE},
};
use crate::{AtomGeneric, BondGeneric};

/// The force field ORCA builds, reused by later runs in the same folder.
pub fn state_file(base: &str) -> String {
    format!("{base}.surff.tmp")
}

/// The topology SURFF perceived or was given, as a V3000 molfile.
pub fn topology_file(base: &str) -> String {
    format!("{base}.topo.mol")
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum BondType {
    #[default]
    Harmonic,
    Morse,
}

impl BondType {
    pub fn keyword(self) -> &'static str {
        match self {
            Self::Harmonic => "Harmonic",
            Self::Morse => "Morse",
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PrintLevel {
    #[default]
    Low,
    Normal,
    /// Prints the force field's terms, charges and fragments. [`SurffParams::from_output`] needs this.
    High,
}

impl PrintLevel {
    pub fn keyword(self) -> &'static str {
        match self {
            Self::Low => "Low",
            Self::Normal => "Normal",
            Self::High => "High",
        }
    }
}

/// The `%SURFF` block. `None` fields use ORCA's defaults.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Surff {
    /// Fixes the topology for new coordinates: a `.mol`, `.sdf`, or `.surff.tmp` file with the
    /// same atom order. Not needed when the coordinates come from a molfile.
    pub topo_file: Option<String>,
    /// Charge transfer and polarization cutoff, as a multiple of summed vdW radii. Default 3.5.
    pub elec_shift: Option<f32>,
    /// vdW cutoff, as a multiple of summed vdW radii. Default 6.0.
    pub vdw_shift: Option<f32>,
    /// Pauli repulsion cutoff, as a multiple of summed vdW radii. Default 2.0.
    pub pauli_shift: Option<f32>,
    /// Density and charge model convergence. Default 1e-3.
    pub density_thresh: Option<f64>,
    pub bond_type: Option<BondType>,
    pub print_level: Option<PrintLevel>,
}

impl Surff {
    /// Whether every field is ORCA's default, so the block can be left out.
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }

    pub fn make_inp(&self) -> String {
        let mut contents = Vec::new();

        if let Some(v) = &self.topo_file {
            contents.push(("TopoFile", format!("\"{v}\"")));
        }
        if let Some(v) = self.elec_shift {
            contents.push(("ElecShift", v.to_string()));
        }
        if let Some(v) = self.vdw_shift {
            contents.push(("VdwShift", v.to_string()));
        }
        if let Some(v) = self.pauli_shift {
            contents.push(("PauliShift", v.to_string()));
        }
        if let Some(v) = self.density_thresh {
            contents.push(("DensityThresh", format!("{v:e}")));
        }
        if let Some(v) = self.bond_type {
            contents.push(("BondType", v.keyword().to_owned()));
        }
        if let Some(v) = self.print_level {
            contents.push(("PrintLevel", v.keyword().to_owned()));
        }

        make_inp_block("SURFF", &contents, &[])
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct SurffAtom {
    /// Atomic number.
    pub z: u32,
    /// Partial charge, in elementary charge.
    pub charge: f64,
    /// a.u.
    pub c6: f64,
    /// Polarizability, a.u.
    pub alpha: f64,
    /// Å.
    pub sigma: f64,
    /// SURFF's internal flag, e.g. `sp3` or `H-bond donor`. Not an atom type.
    pub tag: Option<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SurffBond {
    /// Zero-based.
    pub atoms: (usize, usize),
    /// Å.
    pub r0: f64,
    pub bond_order: f64,
    /// kcal/mol/Å².
    pub k: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SurffAngle {
    /// Zero-based; the middle atom is the vertex.
    pub atoms: (usize, usize, usize),
    /// Degrees.
    pub theta0: f64,
    /// kcal/mol/rad².
    pub k: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SurffDihedral {
    /// Zero-based.
    pub atoms: [usize; 4],
    /// Degrees.
    pub phi0: f64,
    /// Periodicity; `None` for impropers.
    pub n: Option<u32>,
    /// kcal/mol/rad².
    pub k: f64,
}

/// A built SURFF force field, read from output printed with [`PrintLevel::High`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SurffParams {
    pub atoms: Vec<SurffAtom>,
    pub bonds: Vec<SurffBond>,
    pub angles: Vec<SurffAngle>,
    pub torsions: Vec<SurffDihedral>,
    pub impropers: Vec<SurffDihedral>,
    /// The total energy, in Eₕ, where computed.
    pub energy: Option<f64>,
}

impl SurffParams {
    /// From the last parameter tables in the output.
    pub fn from_output(text: &str) -> Option<Self> {
        // ORCA prints the tables as it builds the force field, then again in full.
        let text = text
            .rfind("Printing SURFF FF parameters")
            .map_or(text, |i| &text[i..]);

        let atoms = table(text, "Atom          Z", 8)?
            .iter()
            .map(|row| SurffAtom {
                z: row[1] as u32,
                charge: row[4],
                c6: row[5],
                alpha: row[6],
                sigma: row[7],
                tag: None,
            })
            .collect();
        let mut result = Self {
            atoms,
            energy: super::output::final_energy(text),
            ..Default::default()
        };

        let index = |v: f64| v as usize;
        for row in table(text, "Bond  AtomA  AtomB", 7).unwrap_or_default() {
            result.bonds.push(SurffBond {
                atoms: (index(row[1]), index(row[2])),
                r0: row[3],
                bond_order: row[4],
                k: row[5],
            });
        }
        for row in table(text, "Angle  AtomA  AtomB  AtomC", 6).unwrap_or_default() {
            result.angles.push(SurffAngle {
                atoms: (index(row[1]), index(row[2]), index(row[3])),
                theta0: row[4],
                k: row[5],
            });
        }
        for row in table(text, "Torsion  AtomA", 8).unwrap_or_default() {
            result.torsions.push(SurffDihedral {
                atoms: [index(row[1]), index(row[2]), index(row[3]), index(row[4])],
                phi0: row[5],
                n: Some(row[6] as u32),
                k: row[7],
            });
        }
        for row in table(text, "Improper AtomA", 7).unwrap_or_default() {
            result.impropers.push(SurffDihedral {
                atoms: [index(row[1]), index(row[2]), index(row[3]), index(row[4])],
                phi0: row[5],
                n: None,
                k: row[6],
            });
        }

        Some(result)
    }

    /// Adds SURFF's atom flags, printed while building, from the whole output.
    fn read_tags(&mut self, text: &str) {
        let Some(lines) = last_section(text, "Atom   Tag") else {
            return;
        };
        let tags: HashMap<usize, String> = lines
            .map(str::trim)
            .skip_while(|line| line.starts_with('-'))
            .map_while(|line| {
                let (index, tag) = line.split_once(char::is_whitespace)?;
                Some((index.parse().ok()?, tag.trim().to_owned()))
            })
            .collect();

        for (i, atom) in self.atoms.iter_mut().enumerate() {
            atom.tag = tags.get(&i).cloned();
        }
    }

    pub fn charges(&self) -> Vec<f64> {
        self.atoms.iter().map(|a| a.charge).collect()
    }
}

/// Numeric rows of `columns` values after the last line containing `header`, skipping its unit
/// and separator lines.
fn table(text: &str, header: &str, columns: usize) -> Option<Vec<Vec<f64>>> {
    let numbers = |line: &str| -> Option<Vec<f64>> {
        line.split_whitespace().map(|w| w.parse().ok()).collect()
    };

    // A units line and a separator precede the rows. An empty table has none.
    let rows = last_section(text, header)?
        .map(str::trim)
        .skip_while(|line| !line.starts_with('-'))
        .skip(1)
        .map_while(|line| numbers(line).filter(|row| row.len() == columns))
        .collect();

    Some(rows)
}

/// A V3000 molfile of these atoms, and bonds between them, for `* MolFile` (ORCA 7). SURFF takes
/// its topology from the bonds; ORCA ignores bond orders.
pub fn molfile(atoms: &[AtomGeneric], bonds: &[BondGeneric], title: &str) -> io::Result<String> {
    let index: HashMap<u32, usize> = atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.serial_number, i + 1))
        .collect();

    let mut text = format!(
        "{}\n  bio_files\n\n  0  0  0     0  0            999 V3000\n",
        title.replace(['\r', '\n'], " ")
    );
    text.push_str("M  V30 BEGIN CTAB\n");
    let _ = writeln!(text, "M  V30 COUNTS {} {} 0 0 0", atoms.len(), bonds.len());

    text.push_str("M  V30 BEGIN ATOM\n");
    for (i, atom) in atoms.iter().enumerate() {
        let p = atom.posit;
        let _ = writeln!(
            text,
            "M  V30 {} {} {:.6} {:.6} {:.6} 0",
            i + 1,
            atom.element.to_letter(),
            p.x,
            p.y,
            p.z
        );
    }
    text.push_str("M  V30 END ATOM\n");

    text.push_str("M  V30 BEGIN BOND\n");
    for (i, bond) in bonds.iter().enumerate() {
        let (Some(a), Some(b)) = (index.get(&bond.atom_0_sn), index.get(&bond.atom_1_sn)) else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "Bond {}–{} refers to an atom that isn't in the molecule",
                    bond.atom_0_sn, bond.atom_1_sn
                ),
            ));
        };
        let _ = writeln!(
            text,
            "M  V30 {} {} {a} {b}",
            i + 1,
            bond.bond_type.to_str_sdf()
        );
    }
    text.push_str("M  V30 END BOND\nM  V30 END CTAB\nM  END\n");

    Ok(text)
}

/// Build SURFF for these atoms in a temporary folder, and read its parameters and charges.
/// Blocking. `bonds` sets the topology; empty lets SURFF perceive it from the coordinates.
pub fn parameterize(
    executable: &Path,
    atoms: &[AtomGeneric],
    bonds: &[BondGeneric],
    charge: i32,
    alpb_solvent: Option<&str>,
    cfg: &Surff,
    cancel: Option<&AtomicBool>,
) -> io::Result<SurffParams> {
    if atoms.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "SURFF needs at least one atom",
        ));
    }

    let input = OrcaInput {
        method: Method::Surff,
        atoms: atoms.to_vec(),
        bonds: (!bonds.is_empty()).then(|| bonds.to_vec()),
        charge,
        alpb_solvent: alpb_solvent.map(str::to_owned),
        surff: Some(Surff {
            print_level: Some(PrintLevel::High),
            ..cfg.clone()
        }),
        ..Default::default()
    };

    let directory = run::temp_dir("orca_surff")?;
    let result = input
        .save_files(&directory)
        .and_then(|_| run::run(executable, &directory, BASE, &[], run::kill_on(cancel)));
    let _ = fs::remove_dir_all(&directory);
    let text = result?;

    let mut params = SurffParams::from_output(&text).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "ORCA printed no SURFF parameters. SURFF needs ORCA 7 or newer.",
        )
    })?;
    params.read_tags(&text);

    if params.atoms.len() != atoms.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "SURFF returned {} atoms for {} input atoms",
                params.atoms.len(),
                atoms.len()
            ),
        ));
    }

    Ok(params)
}
