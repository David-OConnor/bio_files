//! For opening Mol2 files. These are common molecular descriptions for ligands.
//! We implement the [Tripos Mol2 spec](https://zhanggroup.org/DockRMSD/mol2.pdf) variant,
//! as it's used by Amber Geostd, and has a published spec.

use std::{
    collections::HashMap,
    fmt, fs,
    fs::File,
    io,
    io::{BufWriter, ErrorKind, Write},
    path::Path,
    str::FromStr,
};

use bio_apis::amber_geostd;
use lin_alg::f64::Vec3;
use na_seq::AtomTypeInRes;

use crate::{
    AtomGeneric, BondGeneric, BondType, PharmacophoreFeatureGeneric, Sdf, el_from_atom_name,
    sdf::{format_pharmacophore_features, parse_pharmacophore_features},
};

// For our custom format addition.
const PHARMACOPHORE_TAG: &str = "@<BIO_FILES>PHARMACOPHORE";

/// Free-text comments on the molecule. Part of the Tripos spec.
const COMMENT_TAG: &str = "@<TRIPOS>COMMENT";

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum MolType {
    Small,
    Bipolymer,
    Protein,
    NucleicAcid,
    Saccharide,
}

impl MolType {
    pub fn to_str(self) -> String {
        match self {
            Self::Small => "SMALL",
            Self::Bipolymer => "BIPOLYMER",
            Self::Protein => "PROTEIN",
            Self::NucleicAcid => "NUCLEIC_ACID",
            Self::Saccharide => "SACCHARIDE",
        }
        .to_owned()
    }
}

impl FromStr for MolType {
    type Err = io::Error;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.to_uppercase().as_str() {
            "SMALL" => Ok(MolType::Small),
            "BIPOLYMER" => Ok(MolType::Bipolymer),
            "PROTEIN" => Ok(MolType::Protein),
            "NUCLEIC_ACID" => Ok(MolType::NucleicAcid),
            "SACCHARIDE" => Ok(MolType::Saccharide),
            _ => Err(io::Error::new(
                ErrorKind::InvalidData,
                format!("Invalid MolType: {s}"),
            )),
        }
    }
}

#[derive(Clone, PartialEq, Debug)]
pub enum ChargeType {
    None,
    DelRe,
    Gasteiger,
    GastHuck,
    Huckel,
    Pullman,
    Gauss80,
    Ampac,
    Mulliken,
    Dict,
    MmFf94,
    User,
    Amber,
    Other(String),
}

impl fmt::Display for ChargeType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ChargeType::None => write!(f, "NO_CHARGES"),
            ChargeType::DelRe => write!(f, "DEL_RE"),
            ChargeType::Gasteiger => write!(f, "GASTEIGER"),
            ChargeType::GastHuck => write!(f, "GAST_HUCK"),
            ChargeType::Huckel => write!(f, "HUCKEL"),
            ChargeType::Pullman => write!(f, "PULLMAN"),
            ChargeType::Gauss80 => write!(f, "GAUSS80_CHARGES"),
            ChargeType::Ampac => write!(f, "AMPAC_CHARGES"),
            ChargeType::Mulliken => write!(f, "MULLIKEN_CHARGES"),
            ChargeType::Dict => write!(f, "DICT_CHARGES"),
            ChargeType::MmFf94 => write!(f, "MMFF94_CHARGES"),
            ChargeType::User => write!(f, "USER_CHARGES"),
            ChargeType::Amber => write!(f, "ABCG2"),
            ChargeType::Other(v) => write!(f, "{}", v),
        }
    }
}

impl FromStr for ChargeType {
    type Err = io::Error;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.to_uppercase().as_str() {
            "NO_CHARGES" => Ok(ChargeType::None),
            "DEL_RE" => Ok(ChargeType::DelRe),
            "GASTEIGER" => Ok(ChargeType::Gasteiger),
            "GAST_HUCK" => Ok(ChargeType::GastHuck),
            "HUCKEL" => Ok(ChargeType::Huckel),
            "PULLMAN" => Ok(ChargeType::Pullman),
            "GAUSS80_CHARGES" => Ok(ChargeType::Gauss80),
            "AMPAC_CHARGES" => Ok(ChargeType::Ampac),
            "MULLIKEN_CHARGES" => Ok(ChargeType::Mulliken),
            "DICT_CHARGES" => Ok(ChargeType::Dict),
            "MMFF94_CHARGES" => Ok(ChargeType::MmFf94),
            "USER_CHARGES" => Ok(ChargeType::User),
            "ABCG2" => Ok(ChargeType::Amber),
            "AMBER FF14SB" => Ok(ChargeType::Amber),
            _ => Ok(ChargeType::Other(s.to_owned())),
        }
    }
}

/// This implements the [Tripos Mol2 spec](https://zhanggroup.org/DockRMSD/mol2.pdf).
/// It's a format used for small organic molecules, and may include force field names and partial
/// charges, making it suitable for molecular dynamics applications. This struct will likely
/// be used as an intermediate format, and converted to something application-specific.
// todo: Combine this and SDF into one struct?
#[derive(Clone, Debug)]
pub struct Mol2 {
    pub ident: String,
    pub metadata: HashMap<String, String>,
    pub atoms: Vec<AtomGeneric>,
    pub bonds: Vec<BondGeneric>,
    pub mol_type: MolType,
    pub charge_type: ChargeType,
    /// Note: I have not observed these in Mol2 files in the wild, but
    /// we are using them in Molchanica; setting up in a simimlar way to
    /// how they're stored in SDF.
    pub pharmacophore_features: Vec<PharmacophoreFeatureGeneric>,
    /// The `@<TRIPOS>COMMENT` record. May span multiple lines.
    pub comment: Option<String>,
}

impl Mol2 {
    /// From a string of a Mol2 text file.
    pub fn new(text: &str) -> io::Result<Self> {
        Self::parse_record(text, false)
    }

    fn parse_record(text: &str, conformer: bool) -> io::Result<Self> {
        // todo: For these `new` methods in general that take a &str param: Should we use
        // todo R: Reed + Seek instead, and pass a Cursor or File object? Probably doesn't matter.
        // todo Either way, we should keep it consistent between the files.
        let lines: Vec<&str> = text.lines().collect();

        // Example Mol2 header:
        // "
        // @<TRIPOS>MOLECULE
        // 5287969
        // 48 51
        // SMALL
        // USER_CHARGES
        // ****
        // Charges calculated by ChargeFW2 0.1, method: SQE+qp
        // @<TRIPOS>ATOM
        // "

        if lines.len() < 5 {
            return Err(io::Error::new(
                ErrorKind::InvalidData,
                "Not enough lines to parse a MOL2 header",
            ));
        }

        let mut atoms = Vec::new();
        let mut bonds = Vec::new();
        let mut pharmacophore_rows = Vec::new();

        let mut in_atom_section = false;
        let mut in_bond_section = false;
        let mut in_bond_pharmacophore_section = false;
        let mut metadata = HashMap::new();
        let mut pending_metadata_key: Option<String> = None;
        let mut pending_metadata_lines: Vec<String> = Vec::new();
        let mut in_comment_section = false;
        let mut comment_lines: Vec<&str> = Vec::new();

        for line in &lines {
            // Comment text keeps its blank lines; the next record ends it.
            if in_comment_section {
                if !line.starts_with('@') {
                    comment_lines.push(line);
                    continue;
                }
                in_comment_section = false;
            }

            if line.trim().is_empty() {
                continue;
            }

            let upper = line.to_uppercase();
            if upper.contains("<TRIPOS>ATOM") {
                in_atom_section = true;
                in_bond_section = false;
                in_bond_pharmacophore_section = false;
                if let Some(key) = pending_metadata_key.take() {
                    metadata.insert(key, pending_metadata_lines.join("\n"));
                    pending_metadata_lines.clear();
                }
                continue;
            }

            if upper.contains("<TRIPOS>BOND") {
                in_atom_section = false;
                in_bond_section = true;
                in_bond_pharmacophore_section = false;
                if let Some(key) = pending_metadata_key.take() {
                    metadata.insert(key, pending_metadata_lines.join("\n"));
                    pending_metadata_lines.clear();
                }
                continue;
            }

            if upper.contains("@<TRIPOS>SUBSTRUCTURE") {
                // todo: As required. Example:
                //    1 SER     2 RESIDUE           4 A     SER     1 ROOT
                //      2 VAL    13 RESIDUE           4 A     VAL     2
                //      3 PRO    29 RESIDUE           4 A     PRO     2
                in_atom_section = false;
                in_bond_section = false;
                in_bond_pharmacophore_section = false;
                if let Some(key) = pending_metadata_key.take() {
                    metadata.insert(key, pending_metadata_lines.join("\n"));
                    pending_metadata_lines.clear();
                }
                continue;
            }

            if upper.contains("@<TRIPOS>SET") {
                // todo: As required. Example:
                // ANCHOR          STATIC     ATOMS    <user>   **** Anchor Atom Set
                // 63 127 1110 128 129 610 130 131 132 133 134 740 135 53 741 54 55 617 1482 612 57 58 1485 60 1487 1488 742 1489 743 59 614 1075 611 1486 1076 1481 1077 613 1078 1079 615 616 744 1081 56 618 61 745 1080 1483 738 1074 739 1103 746 1104 1484 1105 1106 1107 1108 1109 1102 1082
                // RIGID           STATIC     BONDS    <user>   **** Rigid Bond Set
                // 56 280 58 59 281 60 61 62 63 64 65 671 672 673 674 332 675 676 484 485 677 678 284 333 24 480 481 26 282 482 334 483 28 486 283 30 31 285 335 487 286 337 338 336 493 494 495 496 27 497 25 499 500 331 279 498 29
                in_atom_section = false;
                in_bond_section = false;
                in_bond_pharmacophore_section = false;
                continue;
            }

            if upper.starts_with(COMMENT_TAG) {
                in_atom_section = false;
                in_bond_section = false;
                in_bond_pharmacophore_section = false;
                if let Some(key) = pending_metadata_key.take() {
                    metadata.insert(key, pending_metadata_lines.join("\n"));
                    pending_metadata_lines.clear();
                }
                in_comment_section = true;
                continue;
            }

            if upper.contains(PHARMACOPHORE_TAG) {
                in_atom_section = false;
                in_bond_section = false;
                in_bond_pharmacophore_section = true;
                if let Some(key) = pending_metadata_key.take() {
                    metadata.insert(key, pending_metadata_lines.join("\n"));
                    pending_metadata_lines.clear();
                }
                continue;
            }

            // Our custom metadata parsing. Match all @ lines that don't match one above.
            if line.starts_with('@') && !upper.contains("<TRIPOS>") {
                in_atom_section = false;
                in_bond_section = false;
                in_bond_pharmacophore_section = false;
                if let Some(key) = pending_metadata_key.take() {
                    metadata.insert(key, pending_metadata_lines.join("\n"));
                    pending_metadata_lines.clear();
                }
                pending_metadata_key = Some(line.trim_start_matches('@').trim().to_owned());
                continue;
            }

            if pending_metadata_key.is_some() {
                pending_metadata_lines.push(line.to_string());
                continue;
            }

            // atom_id atom_name x y z atom_type [subst_id[subst_name [charge [status_bit]]]]
            // Where:
            //
            // atom_id (integer): The ID number of the atom at the time the file was created. This is provided for reference only and is not used when the .mol2 file is read into any mol2 parser software
            // atom_name (string): The name of the atom
            // x (real): The x coordinate of the atom
            // y (real): The y coordinate of the atom
            // z (real): The z coordinate of the atom
            // atom_type (string): The SYBYL atom type for the atom
            // subst_id (integer): The ID number of the substructure containing the atom
            // subst_name (string): The name of the substructure containing the atom
            // charge (real): The charge associated with the atom
            // status_bit (string): The internal SYBYL status bits associated with the atom. These should never be set by the user. Valid status bits are DSPMOD, TYPECOL, CAP, BACKBONE, DICT, ESSENTIAL, WATER, and DIRECT

            if in_atom_section {
                let cols: Vec<&str> = line.split_whitespace().collect();

                if cols.len() < 6 {
                    return Err(io::Error::new(
                        ErrorKind::InvalidData,
                        "Not enough columns on Mol2 atom row",
                    ));
                }

                let serial_number = cols[0].parse::<u32>().map_err(|_| {
                    io::Error::new(ErrorKind::InvalidData, "Could not parse serial number")
                })?;

                // Col 1: e.g. "H", "HG22" etc. Col 5: "C.3", "N.p13" etc.
                let mut atom_name = cols[1].to_owned();
                if let Some((before_dot, _after_dot)) = atom_name.split_once('.') {
                    atom_name = before_dot.to_string();
                }

                let element = if conformer {
                    na_seq::Element::from_letter(cols[1])?
                } else {
                    el_from_atom_name(&atom_name)
                };

                let x = cols[2].parse::<f64>().map_err(|_| {
                    io::Error::new(ErrorKind::InvalidData, "Could not parse X coordinate")
                })?;
                let y = cols[3].parse::<f64>().map_err(|_| {
                    io::Error::new(ErrorKind::InvalidData, "Could not parse Y coordinate")
                })?;
                let z = cols[4].parse::<f64>().map_err(|_| {
                    io::Error::new(ErrorKind::InvalidData, "Could not parse Z coordinate")
                })?;

                let charge = if cols.len() >= 9 {
                    cols[8].parse::<f32>().unwrap_or_default()
                } else {
                    0.
                };

                // todo: ALso, parse the charge type at line 4.
                let partial_charge = if conformer {
                    let value = cols
                        .get(8)
                        .ok_or_else(|| invalid_set("Missing charge column"))?;
                    Some(
                        value
                            .parse()
                            .map_err(|_| invalid_set("Invalid charge column"))?,
                    )
                } else if charge.abs() < 0.000001 {
                    None
                } else {
                    Some(charge)
                };

                let type_in_res = if !atom_name.is_empty() {
                    Some(AtomTypeInRes::Hetero(atom_name.to_string()))
                } else {
                    None
                };

                atoms.push(AtomGeneric {
                    serial_number,
                    type_in_res,
                    posit: Vec3 { x, y, z }, // or however you store coordinates
                    element,
                    partial_charge,
                    force_field_type: Some(cols[5].to_string()),
                    hetero: true,
                    ..Default::default()
                });
            }

            if in_bond_section {
                let cols: Vec<&str> = line.split_whitespace().collect();

                if cols.len() < 4 {
                    return Err(io::Error::new(
                        ErrorKind::InvalidData,
                        "Not enough columns when parsing Mol2 bonds.",
                    ));
                }

                let atom_0_sn = cols[1].parse::<u32>().map_err(|_| {
                    io::Error::new(
                        ErrorKind::InvalidData,
                        format!("Could not parse atom 0 in bond: {}", cols[1]),
                    )
                })?;

                let atom_1_sn = cols[2].parse::<u32>().map_err(|_| {
                    io::Error::new(
                        ErrorKind::InvalidData,
                        format!("Could not parse atom 1 in bond: {}", cols[2]),
                    )
                })?;

                let bond_type = BondType::from_str(cols[3])?;

                // 1 = single
                // 2 = double
                // 3 = triple
                // am = amide
                // ar = aromatic
                // du = dummy
                // un = unknown (cannot be determined from the parameter tables)
                // nc = not connected
                bonds.push(BondGeneric {
                    bond_type,
                    atom_0_sn,
                    atom_1_sn,
                });
            }

            if in_bond_pharmacophore_section {
                pharmacophore_rows.push(line.to_owned());
            }
        }

        // Flush any trailing custom metadata section.
        if let Some(key) = pending_metadata_key.take() {
            metadata.insert(key, pending_metadata_lines.join("\n"));
        }

        // Note: This may not be the identifier we think of.
        let ident = lines[1].to_owned();
        let mol_type = MolType::from_str(lines[3])?;
        let charge_type = ChargeType::from_str(lines[4])?;

        let comment = comment_lines.join("\n").trim().to_owned();
        let comment = (!comment.is_empty()).then_some(comment);

        let pharmacophore_features = if pharmacophore_rows.is_empty() {
            Vec::new()
        } else {
            parse_pharmacophore_features(&pharmacophore_rows)?
        };

        Ok(Self {
            ident,
            metadata,
            mol_type,
            charge_type,
            atoms,
            bonds,
            comment,
            pharmacophore_features,
        })
    }

    pub fn write_to(&self, w: &mut impl Write) -> io::Result<()> {
        self.write_record(w, false)
    }

    fn write_record(&self, w: &mut impl Write, full_precision: bool) -> io::Result<()> {
        // There is a subtlety here. Add that to your parser as well. There are two values
        // todo in the ws we have; this top ident is not the DB id.
        writeln!(w, "@<TRIPOS>MOLECULE")?;
        writeln!(w, "{}", self.ident)?;
        writeln!(w, "{} {}", self.atoms.len(), self.bonds.len())?;
        writeln!(w, "{}", self.mol_type.to_str())?;
        writeln!(w, "{}", self.charge_type)?;

        // Status bits and the single-line molecule comment; `comment` goes in its own record.
        writeln!(w)?;
        writeln!(w)?;

        // Columns are whitespace-separated; e.g. "DNA(ds) 8nt" would shift the charge column.
        let subst_name: String = self
            .ident
            .chars()
            .map(|c| if c.is_whitespace() { '_' } else { c })
            .collect();

        writeln!(w, "@<TRIPOS>ATOM")?;
        for atom in &self.atoms {
            let type_in_res = match (&atom.type_in_res, &atom.type_in_res_general) {
                (Some(n), _) => n.to_string(),
                // E.g. nucleic acids and lipids from Amber templates.
                (None, Some(n)) => n.clone(),
                (None, None) => atom.element.to_letter(),
            };

            let ff_type = match &atom.force_field_type {
                Some(f) => f.to_owned(),
                // Not ideal, but will do as a placeholder.
                None => atom.element.to_letter().to_lowercase(),
            };

            // todo: A/R
            // let res_name = String::new();
            // for res in &self.

            if full_precision {
                writeln!(
                    w,
                    "{} {} {} {} {} {} 1 MOL {}",
                    atom.serial_number,
                    type_in_res,
                    atom.posit.x,
                    atom.posit.y,
                    atom.posit.z,
                    ff_type,
                    atom.partial_charge.unwrap_or_default()
                )?;
                continue;
            }

            writeln!(
                w,
                "{:>7} {:<8} {:>10.4} {:>10.4} {:>10.4} {:<6} {:>5} {:<8} {:>9.6}",
                atom.serial_number,
                type_in_res,
                atom.posit.x,
                atom.posit.y,
                atom.posit.z,
                ff_type,
                "1",         // Assumes 1 residue.
                &subst_name, // todo: This should really be the residue information.
                atom.partial_charge.unwrap_or_default()
            )?;
        }

        writeln!(w, "@<TRIPOS>BOND")?;

        for (i, bond) in self.bonds.iter().enumerate() {
            writeln!(
                w,
                "{:>6} {:>6} {:>6} {:<3}",
                i + 1,
                bond.atom_0_sn,
                bond.atom_1_sn,
                bond.bond_type.to_mol2_str(),
            )?;
        }

        if !self.pharmacophore_features.is_empty() {
            writeln!(w, "{PHARMACOPHORE_TAG}")?;
            let v = format_pharmacophore_features(&self.pharmacophore_features);
            write!(w, "{v}")?;
        }

        if let Some(comment) = self.comment.as_ref().filter(|c| !c.trim().is_empty()) {
            writeln!(w, "{COMMENT_TAG}")?;
            writeln!(w, "{comment}")?;
        }

        // Unofficial way of writing metadata
        for (k, v) in &self.metadata {
            writeln!(w, "\n@{k}")?;
            writeln!(w, "{v}")?;
        }

        Ok(())
    }

    pub fn save(&self, path: &Path) -> io::Result<()> {
        let file = File::create(path)?;
        let mut w = BufWriter::new(file);
        self.write_to(&mut w)
    }

    pub fn load(path: &Path) -> io::Result<Self> {
        let data_str = fs::read_to_string(path)?;
        Self::new(&data_str)
    }

    /// Download  rom our Amber Geostd DB using a PDBe/Amber ID.
    pub fn load_amber_geostd(ident: &str) -> io::Result<Self> {
        let data_str = amber_geostd::load_mol2(ident)
            .map_err(|e| io::Error::other(format!("Error loading: {e:?}")))?;
        Self::new(&data_str)
    }
}

impl From<Sdf> for Mol2 {
    fn from(m: Sdf) -> Self {
        Self {
            ident: m.ident.clone(),
            metadata: m.metadata.clone(),
            atoms: m.atoms.clone(),
            bonds: m.bonds.clone(),
            mol_type: MolType::Small,
            charge_type: ChargeType::None,
            pharmacophore_features: m.pharmacophore_features,
            comment: None,
        }
    }
}

/// Set the `@<TRIPOS>COMMENT` record of the first molecule in Mol2 text, leaving the rest as is.
/// An empty comment removes it.
pub fn set_mol2_comment(text: &str, comment: &str) -> String {
    set_section(text, COMMENT_TAG, comment)
}

/// As `set_mol2_comment`, for one of our metadata sections, e.g. `@name`.
pub fn set_mol2_metadata(text: &str, key: &str, value: &str) -> String {
    set_section(text, &format!("@{key}"), value)
}

/// Replace, add, or remove a section of the first molecule. It runs from `header` to the next
/// line starting with `@`.
fn set_section(text: &str, header: &str, value: &str) -> String {
    let lines: Vec<&str> = text.lines().collect();
    let is_molecule = |l: &str| l.trim().eq_ignore_ascii_case("@<TRIPOS>MOLECULE");

    let mol_start = lines.iter().position(|l| is_molecule(l)).unwrap_or(0);
    let mol_end = (mol_start + 1..lines.len())
        .find(|&i| is_molecule(lines[i]))
        .unwrap_or(lines.len());

    let existing = (mol_start..mol_end)
        .find(|&i| lines[i].trim().eq_ignore_ascii_case(header))
        .map(|start| {
            let len = lines[start + 1..mol_end]
                .iter()
                .position(|l| l.starts_with('@'))
                .unwrap_or(mol_end - start - 1);

            (start, start + 1 + len)
        });

    let value = value.trim();
    let item = (!value.is_empty()).then(|| {
        let mut item = vec![header];
        item.extend(value.lines());
        item
    });

    let (start, end) = match existing {
        Some(range) => range,
        None if item.is_none() => return text.to_owned(),
        None => (mol_end, mol_end),
    };

    let mut result: Vec<&str> = lines[..start].to_vec();
    result.extend(item.unwrap_or_default());
    result.extend_from_slice(&lines[end..]);

    crate::join_lines_like(&result, text)
}

/// A .mol2c set contains a versioned header and one extended Mol2 record per pose.
/// Non-hydrogen atoms correspond by order. Hydrogen counts and bonds may differ.
#[derive(Clone, Debug)]
pub struct Mol2ConformerSet {
    pub heavy_atoms: Vec<na_seq::Element>,
    pub metadata: HashMap<String, String>,
    pub name: Option<String>,
    pub notes: String,
    pub conformers: Vec<Mol2>,
}

const SET_HEADER: &str = "@<BIO_FILES>CONFORMER_SET 1";
const POSE_HEADER: &str = "@<BIO_FILES>CONFORMER";

#[derive(serde::Serialize, serde::Deserialize)]
struct SetHeader {
    heavy_atoms: Vec<String>,
    metadata: HashMap<String, String>,
    name: Option<String>,
    notes: String,
    count: usize,
}

// Mol2 infers elements from names and fills in missing force-field values.
#[derive(serde::Serialize, serde::Deserialize)]
struct PoseAtom {
    name: Option<String>,
    hetero_name: bool,
    hetero: bool,
    occupancy: Option<f32>,
    alt_conformation_id: Option<String>,
    general_name: Option<String>,
    explicit_valence: Option<u8>,
    has_ff_type: bool,
    has_charge: bool,
}

#[derive(serde::Serialize, serde::Deserialize)]
struct PoseHeader {
    ident: String,
    comment: Option<String>,
    metadata: HashMap<String, String>,
    atoms: Vec<PoseAtom>,
}

fn invalid_set(message: &str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message)
}

impl Mol2ConformerSet {
    pub fn validate(&self) -> io::Result<()> {
        if self.heavy_atoms.is_empty() || self.heavy_atoms.contains(&na_seq::Element::Hydrogen) {
            return Err(invalid_set("Invalid conformer set heavy elements"));
        }

        for pose in &self.conformers {
            let heavy = pose
                .atoms
                .iter()
                .map(|a| a.element)
                .filter(|&el| el != na_seq::Element::Hydrogen);
            if heavy.ne(self.heavy_atoms.iter().copied()) {
                return Err(invalid_set("Heavy atoms differ in element or order"));
            }

            let mut serials = std::collections::HashSet::new();
            for a in &pose.atoms {
                if !serials.insert(a.serial_number)
                    || a.serial_number == u32::MAX
                    || ![a.posit.x, a.posit.y, a.posit.z]
                        .iter()
                        .all(|v| v.is_finite())
                    || a.partial_charge.is_some_and(|q| !q.is_finite())
                    || a.force_field_type.as_ref().is_some_and(|name| {
                        name.is_empty() || name.chars().any(char::is_whitespace)
                    })
                {
                    return Err(invalid_set("Invalid conformer atom"));
                }
            }
            for b in &pose.bonds {
                if b.atom_0_sn == b.atom_1_sn
                    || !serials.contains(&b.atom_0_sn)
                    || !serials.contains(&b.atom_1_sn)
                {
                    return Err(invalid_set("Invalid conformer bond"));
                }
            }
            for feature in &pose.pharmacophore_features {
                if feature.atom_sns.is_empty()
                    || feature
                        .atom_sns
                        .iter()
                        .any(|&sn| sn == 0 || sn as usize > pose.atoms.len())
                {
                    return Err(invalid_set("Invalid conformer pharmacophore atom"));
                }
            }
        }

        Ok(())
    }

    pub fn write_to(&self, w: &mut impl Write) -> io::Result<()> {
        self.validate()?;
        writeln!(w, "{SET_HEADER}")?;
        serde_json::to_writer(
            &mut *w,
            &SetHeader {
                heavy_atoms: self.heavy_atoms.iter().map(|el| el.to_letter()).collect(),
                metadata: self.metadata.clone(),
                name: self.name.clone(),
                notes: self.notes.clone(),
                count: self.conformers.len(),
            },
        )?;
        writeln!(w)?;

        for pose in &self.conformers {
            let mut record = pose.clone();
            let header = PoseHeader {
                ident: std::mem::replace(&mut record.ident, "Conformer".into()),
                comment: record.comment.take(),
                metadata: std::mem::take(&mut record.metadata),
                atoms: record
                    .atoms
                    .iter_mut()
                    .map(|a| PoseAtom {
                        hetero_name: matches!(a.type_in_res, Some(AtomTypeInRes::Hetero(_))),
                        hetero: a.hetero,
                        occupancy: a.occupancy,
                        alt_conformation_id: a.alt_conformation_id.take(),
                        name: a.type_in_res.take().map(|v| v.to_string()),
                        general_name: a.type_in_res_general.take(),
                        explicit_valence: a.explicit_valence,
                        has_ff_type: a.force_field_type.is_some(),
                        has_charge: a.partial_charge.is_some(),
                    })
                    .collect(),
            };
            writeln!(w, "{POSE_HEADER}")?;
            serde_json::to_writer(&mut *w, &header)?;
            writeln!(w)?;
            record.write_record(w, true)?;
        }

        Ok(())
    }

    pub fn new(text: &str) -> io::Result<Self> {
        let mut lines = text.lines().peekable();
        if lines.next() != Some(SET_HEADER) {
            return Err(invalid_set("Unsupported conformer set header"));
        }

        let header: SetHeader = serde_json::from_str(lines.next().unwrap_or_default())?;
        let mut conformers = Vec::new();
        while let Some(tag) = lines.next() {
            if tag != POSE_HEADER {
                return Err(invalid_set("Expected conformer record"));
            }

            let pose: PoseHeader = serde_json::from_str(lines.next().unwrap_or_default())?;
            let mut record = String::new();
            while let Some(line) = lines.next_if(|line| *line != POSE_HEADER) {
                record.push_str(line);
                record.push('\n');
            }
            let mut rows = record.lines();
            if rows.next() != Some("@<TRIPOS>MOLECULE") {
                return Err(invalid_set("Expected Mol2 molecule"));
            }
            let counts = rows
                .nth(1)
                .unwrap_or_default()
                .split_whitespace()
                .take(2)
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| invalid_set("Invalid Mol2 counts"))?;
            let mut mol = Mol2::parse_record(&record, true)?;
            if counts != [mol.atoms.len(), mol.bonds.len()] || mol.atoms.len() != pose.atoms.len() {
                return Err(invalid_set("Conformer atom or bond count mismatch"));
            }

            for (atom, info) in mol.atoms.iter_mut().zip(pose.atoms) {
                atom.type_in_res = match info.name {
                    Some(name) if info.hetero_name => Some(AtomTypeInRes::Hetero(name)),
                    Some(name) => Some(name.parse()?),
                    None => None,
                };
                atom.hetero = info.hetero;
                atom.occupancy = info.occupancy;
                atom.alt_conformation_id = info.alt_conformation_id;
                atom.type_in_res_general = info.general_name;
                atom.explicit_valence = info.explicit_valence;
                if !info.has_ff_type {
                    atom.force_field_type = None;
                }
                if !info.has_charge {
                    atom.partial_charge = None;
                }
            }
            mol.ident = pose.ident;
            mol.metadata = pose.metadata;
            mol.comment = pose.comment;
            conformers.push(mol);
        }
        if conformers.len() != header.count {
            return Err(invalid_set("Conformer count mismatch"));
        }

        let set = Self {
            heavy_atoms: header
                .heavy_atoms
                .iter()
                .map(|s| na_seq::Element::from_letter(s))
                .collect::<io::Result<_>>()?,
            metadata: header.metadata,
            name: header.name,
            notes: header.notes,
            conformers,
        };
        set.validate()?;

        Ok(set)
    }

    pub fn save(&self, path: &Path) -> io::Result<()> {
        let mut data = Vec::new();
        self.write_to(&mut data)?;

        fs::write(path, data)
    }

    pub fn load(path: &Path) -> io::Result<Self> {
        Self::new(&fs::read_to_string(path)?)
    }
}
