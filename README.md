# automated-membrane_simulation_on_localsetup
An automated workflow for preparing and running membrane protein molecular dynamics simulations on local Linux systems using gmx, AmberTools, and Packmol-Memgen. Simplifies protein embedding, lipid bilayer generation, solvation, ion addition, minimization, and simulation setup for reproducible research.

# Automated Membrane Protein Molecular Dynamics Simulation on a Local Linux Workstation

An end-to-end workflow for preparing membrane protein–ligand systems and performing molecular dynamics (MD) simulations using **AmberTools23, PACKMOL-Memgen, AMBER, and GROMACS** on a local Linux workstation.

This repository documents the preparation of membrane protein systems, ligand parameterisation, lipid bilayer construction, solvation, topology generation, energy minimisation, and conversion of AMBER systems into GROMACS-compatible formats.

The workflow is designed to make membrane protein simulation more organised, reproducible, and accessible without depending entirely on HPC clusters or cloud-based computational platforms.

---

## Table of Contents

1. [Workflow Overview](#workflow-overview)
2. [Requirements and Dependencies](#requirements-and-dependencies)
3. [Directory Structure](#directory-structure)
4. [Step 1: Starting PDB Preparation](#step-1-starting-pdb-preparation)
5. [Step 2: Ligand Parameterisation](#step-2-ligand-parameterisation)
6. [Step 3: Membrane Construction](#step-3-membrane-construction)
7. [Step 4: AMBER Topology and Coordinate Generation](#step-4-amber-topology-and-coordinate-generation)
8. [Step 5: Energy Minimisation](#step-5-energy-minimisation)
9. [Step 6: AMBER to GROMACS Conversion](#step-6-amber-to-gromacs-conversion)
10. [Simulation Workflow](#simulation-workflow)
11. [Important Notes and Troubleshooting](#important-notes-and-troubleshooting)
12. [Future Development](#future-development)

---

## 1. Workflow Overview

The pipeline consists of six major stages:

1. Initial protein and ligand extraction from an OPM membrane protein structure.
2. Ligand preparation and GAFF2 parameter generation.
3. Lipid bilayer construction using PACKMOL-Memgen.
4. AMBER topology and coordinate generation using LEaP.
5. Energy minimisation using AMBER.
6. Conversion to GROMACS format, followed by NVT, NPT, and production MD simulations.

### Workflow diagram

```text
             Starting OPM Structure
                      |
                      v
              Protein and Ligand
                  Extraction
                      |
             +--------+--------+
             |                 |
             v                 v
       Protein PDB        Ligand PDB
             |                 |
             |                 v
             |          Ligand Preparation
             |          Antechamber / GAFF2
             |                 |
             +--------+--------+
                      |
                      v
              Membrane Construction
                PACKMOL-Memgen
                      |
                      v
              Membrane Coordinate
                  Alignment
                      |
                      v
              AMBER System Setup
                   LEaP
                      |
                      v
              Topology and Coordinates
                      |
                      v
               Energy Minimisation
                   AMBER
                      |
                      v
                AMBER2GMX
                      |
                      v
                GROMACS Setup
                      |
                      v
               Energy Minimisation
                      |
                      v
                  NVT / NPT
                      |
                      v
                Production MD
```

---

## 2. Requirements and Dependencies

### Operating system
- Ubuntu Linux (24.04 recommended for this setup).

### Software and tools

| Software | Purpose |
|---|---|
| AmberTools23 | Protein and ligand preparation, topology generation |
| Antechamber | Ligand parameterisation |
| Parmchk2 | Missing ligand parameter identification |
| LEaP | AMBER system construction |
| PACKMOL-Memgen | Membrane system construction |
| Parmed | Topology modification and hydrogen mass repartitioning |
| PMEMD / PMEMD.cuda | Energy minimisation and MD |
| GROMACS | Molecular dynamics simulations |
| Python 3 | Automation and coordinate processing |
| Discovery Studio or equivalent | Ligand hydrogen addition |

Activate the AmberTools environment before running AMBER-related commands:

```bash
conda activate AmberTools23
```

**Note:** GPU acceleration requires a compatible NVIDIA GPU, CUDA environment, and GPU-enabled AMBER/GROMACS installation.

---

## 3. Directory Structure

The workflow is organised into separate directories for each stage.

```text
automated-membrane-simulation-on-local-setup/
│
├── system_pdb/
│   ├── OPM.pdb
│   ├── protein.pdb
│   └── UNK.pdb
│
├── ligand_params/
│   ├── UNK.pdb
│   ├── UNK.mol2
│   ├── UNK.frcmod
│   ├── UNK.lib
│   └── UNK2.pdb
│
├── membrane_build/
│   ├── protein.pdb
│   ├── POPC_CHL_amber.pdb
│   └── shift_membrane.py
│
├── AMBER_setup/
│   ├── build-1.leap
│   ├── build-2.leap
│   ├── parmed_resi.in
│   └── hmass_parmed.in
│
├── SANDER_minimization/
│   ├── run_MD.sh
│   ├── 01_Min.in
│   └── 02_Min2.in
│
├── AMB2GMX/
│   ├── convert.py
│   ├── em.mdp
│   ├── nvt.mdp
│   ├── npt.mdp
│   └── md.mdp
│
└── README.md
```

Actual filenames and directory locations can be adjusted according to the system being simulated.

---

## 4. Step 1: Starting PDB Preparation

The initial structure is obtained from the **Orientations of Proteins in Membranes (OPM)** database.

Download the membrane-oriented protein structure and save it as:

`OPM.pdb`

Navigate to the structure directory:

```bash
cd ./system_pdb
```

Extract the protein and ligand coordinates separately.

### Extract protein

```bash
grep '  A  ' OPM.pdb > protein.pdb
```

### Extract ligand

```bash
grep 'UNK' OPM.pdb > UNK.pdb
```

The resulting files are:

- `protein.pdb` – Initial protein coordinates.
- `UNK.pdb` – Ligand coordinates.

**Note:** These extraction commands assume the protein chain is A and the ligand residue name is UNK. Check the original PDB formatting and chain/residue identifiers before using them. A more general PDB parser may be needed for other structures.

---

## 5. Step 2: Ligand Parameterisation

Ligand parameterisation is performed using AmberTools23 and the General AMBER Force Field 2 (GAFF2).

Navigate to the ligand preparation directory:

```bash
cd ./ligand_params
```

Copy `UNK.pdb` into this directory.

### 5.1 Add hydrogen atoms

The initial ligand coordinates need to be prepared with hydrogen atoms.

In the original workflow, Discovery Studio is used to add hydrogens to the ligand structure.

Save the resulting structure as:

`UNK.pdb`

An alternative hydrogen-addition method can also be used, provided that the ligand geometry and protonation state are checked.

### 5.2 Activate AmberTools

```bash
conda activate AmberTools23
```

### 5.3 Generate ligand MOL2 file

Use Antechamber to generate the MOL2 file and calculate AM1-BCC partial charges.

```bash
antechamber -i UNK.pdb -fi pdb \
-o UNK.mol2 -fo mol2 \
-c bcc -at gaff2
```

### 5.4 Generate missing force-field parameters

```bash
parmchk2 -i UNK.mol2 -f mol2 \
-o UNK.frcmod -s gaff2
```

### 5.5 Generate ligand library using LEaP

Start LEaP:

```bash
tleap
```

Load the GAFF2 force field and ligand parameters:

```text
source leaprc.gaff2

mol = loadmol2 UNK.mol2

loadamberparams UNK.frcmod

check mol

saveoff mol UNK.lib

quit
```

This generates a ligand library file that can subsequently be loaded during AMBER system construction.

### 5.6 Generate ligand PDB

```bash
antechamber -i UNK.mol2 -fi mol2 \
-o UNK2.pdb -fo pdb
```

The ligand preparation stage produces:

- `UNK.mol2`
- `UNK.frcmod`
- `UNK.lib`
- `UNK2.pdb`

---

## 6. Step 3: Membrane Construction

Membrane construction is performed using **PACKMOL-Memgen**.

The protein structure should retain its membrane orientation from the OPM database.

Navigate to the membrane construction directory:

```bash
cd ./membrane_build
```

Copy `protein.pdb` into this directory.

Activate AmberTools23:

```bash
conda activate AmberTools23
```

### 6.1 Generate lipid bilayer

The preferred command used in this workflow is:

```bash
packmol-memgen \
--pdb protein.pdb \
--lipids POPC:CHL1 \
--ratio 9:1 \
--preoriented \
--notprotonate \
--nottrim \
--dist 10
```

### Explanation of parameters

| Parameter | Description |
|---|---|
| `--pdb` | Input receptor PDB file |
| `--lipids POPC:CHL1` | Mixed POPC/cholesterol membrane |
| `--ratio 9:1` | POPC to cholesterol ratio |
| `--preoriented` | Uses the existing membrane orientation |
| `--notprotonate` | Avoids additional protein protonation |
| `--nottrim` | Prevents automatic protein trimming |
| `--dist 10` | Specifies the membrane system boundary distance |

The OPM structure is already oriented along the Z-axis, which makes it suitable for membrane construction using the pre-oriented option.

### 6.2 Membrane and water coordinate alignment

PACKMOL-Memgen may slightly shift the coordinates of the overall system during membrane generation.

For this reason, the preferred approach in this workflow is to retain the original prepared receptor coordinates and independently align the generated membrane and water coordinates.

The `shift_membrane.py` script is used for this purpose.

Example:

```bash
./shift_membrane.py \
-i protein.pdb \
-m bilayer_protein.pdb \
-o POPC_CHL_amber.pdb
```

### Explanation

- `-i`: Original receptor PDB.
- `-m`: Membrane system generated by PACKMOL-Memgen.
- `-o`: Output membrane and water PDB after coordinate shifting.

Example output:

```text
Original protein 1 COM:
0.655 -0.017 -3.809

Shifted protein 2 COM:
-6.487 5.690 -3.809

Writing POPC_CHL_amber.pdb membrane,
shifted by 7.142 -5.707 0.000

Box X, Y, Z:
128.174 128.750 141.673
```

The resulting membrane box dimensions are:

- X = 128.174 Å
- Y = 128.750 Å
- Z = 141.673 Å

These dimensions must be used when defining the system box during the subsequent LEaP stage.

---

## 7. Step 4: AMBER Topology and Coordinate Generation

The next stage involves generating the AMBER topology and coordinate files.

Two LEaP input files are used:

- `build-1.leap`
- `build-2.leap`

### 7.1 First LEaP setup

Activate AmberTools23:

```bash
conda activate AmberTools23
```

The first LEaP input file, `build-1.leap`, contains the initial system construction instructions.

The membrane box dimensions obtained from the previous stage should be specified in the LEaP input file:

```text
set system box {128.174 128.750 141.673}
```

Run:

```bash
tleap -f build-1.leap
```

### 7.2 Solvation and ion addition

The following command illustrates the PACKMOL-Memgen solvation configuration:

```bash
packmol-memgen \
--pdb pro_UNK.pdb \
--solvate \
--dims 150 150 140 \
--dist_wat 15 \
--notprotonate \
--salt \
--salt_c Na+ \
--saltcon 0.15
```

Parameter descriptions:

- `--pdb`: Input protein–ligand structure.
- `--solvate`: Generate the solvent environment.
- `--dims`: Define the system dimensions.
- `--dist_wat 15`: Specify the water layer thickness.
- `--notprotonate`: Preserve the existing protonation state.
- `--salt`: Enable salt addition.
- `--salt_c Na+`: Specify the sodium ion configuration.
- `--saltcon 0.15`: Set the salt concentration to 0.15 M.

**Important:** Confirm the required PACKMOL-Memgen options for your installed version. If NaCl is intended, ensure that both sodium and chloride ions are included in the final neutralised system.

### 7.3 Second LEaP setup

Update the box dimensions in `build-2.leap` according to the generated solvated system:

```text
set system box {150 150 140}
```

Run:

```bash
tleap -f build-2.leap
```

This stage generates the AMBER topology and coordinate files required for subsequent simulation preparation.

### 7.4 Preserve original PDB residue numbering using Parmed

AMBER may renumber residues during topology generation.

To retain residue numbering corresponding to the original PDB structure, Parmed is used to add the required PDB information to the topology.

```bash
parmed -i parmed_resi.in
```

### 7.5 Hydrogen Mass Repartitioning (HMR)

Hydrogen Mass Repartitioning is performed to redistribute atomic masses and allow a larger integration timestep under appropriate simulation conditions.

```bash
parmed -i hmass_parmed.in
```

This workflow uses HMR to prepare the system for a potential 4 fs timestep.

Reference:

Hopkins et al. (2015). Long-Time-Step Molecular Dynamics through Hydrogen Mass Repartitioning. *Journal of Chemical Theory and Computation*.

https://doi.org/10.1021/ct5010406

**Important:** A 4 fs timestep requires careful validation of constraints, temperature stability, energy conservation, and system behaviour. It should not be assumed to be appropriate for every system.

---

## 8. Step 5: Energy Minimisation

Energy minimisation is performed using AMBER.

Navigate to the minimisation directory:

```bash
cd ./SANDER_minimization
```

Copy the required files into this directory:

- `pro_UNK.hmass.prmtop`
- `pro_UNK.pdb`
- `pro_UNK-resiPDB.prmtop`
- `pro_UNK.inpcrd`
- `pro_UNK.prmtop`

The directory contains the AMBER input files and the execution script:

`run_MD.sh`

### 8.1 Execute minimisation

Activate AmberTools23:

```bash
conda activate AmberTools23
```

Run:

```bash
bash -e run_MD.sh
```

### 8.2 Minimisation stages

The workflow contains two minimisation stages.

**Stage 1: CPU minimisation**

Input file:

`01_Min.in`

A short minimisation is performed using CPU-based PMEMD.

This is particularly useful for membrane systems because lipid chains and other components may contain steric clashes after initial system assembly.

CPU-based minimisation is preferred here because it can be more robust for certain problematic initial configurations.

**Stage 2: GPU minimisation**

Input file:

`02_Min2.in`

A longer minimisation is performed using GPU-accelerated PMEMD.

This helps relax the system further and prepare it for subsequent molecular dynamics simulations.

The GPU execution settings in `run_MD.sh` may need to be modified according to the available hardware and CUDA configuration.

---

## 9. Step 6: AMBER to GROMACS Conversion

After energy minimisation, the prepared AMBER system is converted into a GROMACS-compatible format.

Navigate to:

```bash
cd ./AMB2GMX
```

Copy the following files into this directory:

- `01_Min.rst`
- `pro_UNK.prmtop`

Activate AmberTools23:

```bash
conda activate AmberTools23
```

### 9.1 Convert AMBER system

Run:

```bash
python3 convert.py
```

The conversion script generates the GROMACS-compatible coordinate and topology files.

The expected starting coordinate file is:

`system.gro`

### 9.2 Generate index groups

```bash
gmx make_ndx -f system.gro
```

Type:

```text
q
```

This saves and exits the index generation interface.

### 9.3 Optional box adjustment

```bash
gmx editconf \
-f system.gro \
-o box.gro \
-c \
-box 18 18 14
```

The box dimensions here are expressed in nanometres.

Use dimensions appropriate to the actual simulation system rather than copying these values without verification.

### 9.4 GROMACS energy minimisation

Prepare the minimisation input:

```bash
gmx grompp \
-f em.mdp \
-c system.gro \
-p topol.top \
-o em.tpr \
-maxwarn 3
```

Run minimisation:

```bash
gmx mdrun -v -deffnm em
```

### 9.5 NVT equilibration

Prepare the NVT input:

```bash
gmx grompp \
-f nvt.mdp \
-c em.gro \
-p topol.top \
-n index.ndx \
-o nvt.tpr \
-maxwarn 3
```

Run:

```bash
gmx mdrun -s nvt.tpr -deffnm nvt -v
```

### 9.6 NPT equilibration

Prepare the NPT input:

```bash
gmx grompp \
-f npt.mdp \
-c nvt.gro \
-p topol.top \
-n index.ndx \
-o npt.tpr \
-maxwarn 3
```

Run:

```bash
gmx mdrun -s npt.tpr -deffnm npt -v
```

### 9.7 Production molecular dynamics

Prepare the production simulation:

```bash
gmx grompp \
-f md.mdp \
-c npt.gro \
-p topol.top \
-n index.ndx \
-o md.tpr \
-maxwarn 3
```

Run the production simulation:

```bash
gmx mdrun -s md.tpr \
-deffnm pro_UNK-5ns -v
```

The example output name indicates a 5 ns production run. The actual simulation duration is determined by the settings in `md.mdp`.

### 9.8 Trajectory processing

Generate index groups:

```bash
gmx make_ndx -f pro_UNK-5ns.gro -o index.ndx
```

Extract the protein trajectory with periodic boundary condition processing:

```bash
gmx trjconv \
-s md.tpr \
-f pro_UNK-5ns.xtc \
-n index.ndx \
-o protein-nopbc.pdb \
-pbc cluster
```

Select the appropriate protein group when prompted.

The resulting PDB trajectory can be used for structural visualisation and downstream analysis.

---

## 10. Simulation Workflow

The overall simulation preparation and execution can be summarised as follows:

| Stage | Tool | Output |
|---|---|---|
| Structure extraction | OPM / grep | Protein and ligand PDB |
| Ligand preparation | Antechamber | MOL2 and FRCMOD |
| Ligand library generation | LEaP | LIB |
| Membrane construction | PACKMOL-Memgen | Membrane system |
| Coordinate alignment | Python | Shifted membrane PDB |
| System preparation | LEaP | AMBER topology and coordinates |
| Topology modification | Parmed | Updated topology |
| Mass repartitioning | Parmed | HMR topology |
| Initial minimisation | PMEMD | Minimised structure |
| Further minimisation | PMEMD.cuda | Relaxed structure |
| Format conversion | Amber2Gmx | GROMACS system |
| Energy minimisation | GROMACS | Minimised system |
| Equilibration | GROMACS | NVT and NPT outputs |
| Production MD | GROMACS | Trajectory and final coordinates |

---

## 11. Important Notes and Troubleshooting

1. **Protein orientation:** Ensure that the protein structure is correctly oriented relative to the membrane before using PACKMOL-Memgen.

2. **Ligand protonation:** Check ligand protonation, tautomeric state, atom connectivity, and geometry before generating GAFF2 parameters.

3. **Force-field compatibility:** Ensure that the protein, lipid, ligand, and water force fields are compatible. In particular, validate the lipid and protein force-field combination.

4. **Membrane alignment:** Confirm that the shifted membrane coordinates do not introduce overlaps or disrupt the protein–membrane arrangement.

5. **Box dimensions:** Always use the dimensions generated for the actual system.

6. **System neutralisation:** Verify the final number of sodium and chloride ions, net charge, and ionic concentration.

7. **Energy minimisation:** Inspect energy convergence and check for severe steric clashes before proceeding.

8. **Hydrogen Mass Repartitioning:** Validate hydrogen constraints and timestep stability before using 4 fs.

9. **GROMACS conversion:** Check that topology, coordinates, atom ordering, residue names, and force-field parameters remain consistent after conversion.

10. **GPU compatibility:** Confirm that the installed PMEMD.cuda and GROMACS builds support the available GPU.

11. **GROMACS warnings:** Do not automatically ignore warnings using `-maxwarn 3`. Review each warning and establish that it is safe to proceed.

---

## 12. Future Development

The long-term objective is to develop this workflow into a more automated membrane protein simulation pipeline.

Planned improvements include:

- Automated input structure validation.
- Automated protein and ligand preparation.
- Automated membrane construction and alignment.
- Improved error detection during system preparation.
- Automated topology and coordinate generation.
- GPU-aware simulation configuration.
- Automated minimisation and equilibration.
- Simulation monitoring and report generation.
- Integration of structural analysis tools.

The aim is to reduce repetitive manual steps and make membrane protein molecular dynamics simulations easier to reproduce on local computational systems.

---

## Acknowledgements and References

This workflow builds upon several open-source computational tools and scientific resources:

- [OPM Database](https://opm.phar.umich.edu/)
- [AmberTools](https://ambermd.org/AmberTools.php)
- [PACKMOL-Memgen](https://github.com/ParmEd/packmol-memgen)
- [GROMACS](https://www.gromacs.org/)
- [ParmEd](https://github.com/ParmEd/ParmEd)
- [GAFF2 Force Field](https://ambermd.org/AmberModels.php)

**Project status:** Under development and testing.

**Platform:** Local Linux workstation.

**Focus:** Membrane protein–ligand molecular dynamics simulations.

---

ॐ पूर्णमदः पूर्णमिदं पूर्णात् पूर्णमुदच्यते ।

ॐ शान्तिः शान्तिः शान्तिः ॥
