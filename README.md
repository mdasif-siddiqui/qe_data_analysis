# QE Data Analysis

**QE Studio** is a local web app for running and analysing [Quantum ESPRESSO](https://www.quantum-espresso.org/)
calculations on Windows via WSL Ubuntu.

Give it a pw.x `scf.in` (or a `.cif` file, which it converts) and it validates the input, runs SCF → band structure →
DOS/PDOS, plus optional phonons, IR and Raman spectra, UV-Vis absorption, NMR shielding and cutoff/k-point convergence
tests. It shows
the results interactively:
- **Electronic:** band gap (direct/indirect, VBM/CBM location), band structure with DOS, projected DOS, Löwdin charges.
- **Vibrational:** phonon dispersion and DOS, heat capacity and other harmonic thermodynamics, IR and Raman spectra.
- **Optical:** dielectric function, absorption coefficient, refractive index.
- **NMR:** shielding tensors and chemical shifts for every atom.
- **Quality:** SCF convergence and convergence-test recommendations.

It can also analyse existing output files.

## Installation (Windows 10/11)

**1. Install WSL with Ubuntu** (once, if the PC doesn't have it). In PowerShell as Administrator:

```powershell
wsl --install -d Ubuntu
```

Restart when asked, then open Ubuntu once and create a Linux username and password.

**2. Get the project.** With Git for Windows installed:

```powershell
git clone https://github.com/mdasif-siddiqui/qe_data_analysis.git C:\Users\$env:USERNAME\qe_data_analysis
```

Without Git, use **Code → Download ZIP** on GitHub and unzip it.

**3. Start it.** Double-click `qe_data_analysis\qe_studio\Start QE Studio.bat`.

- **First start:** `setup_wsl.sh` installs Miniforge plus QE 7.x and the Python packages from conda-forge inside WSL.
  This needs internet, about 2 GB of disk, and takes about 5–10 minutes.
- **Every start:** the browser opens http://localhost:8050. If the page loads before the server is ready, refresh it.
  Keep the console window open while you use the app; closing it stops the server.

**4. Test it.** Click **Load silicon example**, then **Run calculation**. You should get a band gap of about 0.50 eV (indirect).

**5. NMR (automatic):** NMR needs QE-GIPAW, which is compiled from source. There is nothing to do by hand: the
first time you run a calculation with **NMR** ticked, QE Studio builds it automatically as an extra step
("one-time GIPAW build"), then continues with the NMR calculation.

- **Time:** 30–60 minutes, once per PC; later NMR runs start straight away.
- **Needs:** internet (compilers and source code are downloaded) and about 2.2 GB of disk space. No admin rights.
- **Progress:** the step shows the build messages live; the full logs are in `~/gipaw/*.log`.
- **Skipped when it can't be used:** the build does not start if the input cannot do NMR anyway (smearing instead of
  fixed occupations, or pseudopotentials without GIPAW data for which no PSlibrary PAW replacement can be found).

To build it in advance instead (e.g. before going offline), run once in Ubuntu:

```bash
bash /mnt/c/Users/<your-name>/qe_data_analysis/qe_studio/build_gipaw.sh
```

(The project folder on the Windows drive is under `/mnt/c/...` inside Ubuntu.)

This compiles QE-GIPAW (`gipaw.x`, not available in conda-forge) into `~/gipaw`, in its own conda environment.
It needs no admin rights, takes about 30–60 minutes and about 2 GB of disk. Restart QE Studio afterwards.

## Daily use

After the first start, nothing is installed again:

1. **Double-click `qe_studio\Start QE Studio.bat`.** The server starts in a few seconds and the browser opens
   http://localhost:8050 by itself. If the page says it can't connect, wait 2–3 seconds and refresh.
2. **Use your own input.** Drop your `scf.in` or a `.cif` file (and any `.UPF` files) into the page, choose what to calculate and click
   **Run calculation**. The built-in examples are only for checking the installation.
3. **Look at old results anytime.** The **Runs** tab lists every calculation, saved in `qe_studio\runs\`.
4. **When you're done, close the console window.** That stops the app. Don't close it while a calculation is
   running, or the calculation stops too.
5. **Long runs (hours):** keep the laptop plugged in and awake. In Modern Standby the calculation pauses, and it
   continues afterwards only if QE Studio was started with the Start file (a server started by other tools, such
   as a coding assistant's preview, can be stopped when the PC wakes up). A second Start window does not disturb
   the first: it says QE Studio is already running and exits.

In short: **double-click → work in the browser → close the window.**

### What happens automatically

- **MPI processes:** set to the PC's physical core count, so a PC with more cores is used fully without settings.
- **k-point parallelisation:** pw.x, ph.x and hp.x get `-nk` (k-point pools), which split the k-points between
  groups of processes. In an SCF (and in ph.x and hp.x) each pool repeats the charge-density work, so pools are used
  there with at least 4 processes each: none on 4 cores, 2 on 8 cores, 4 on 16. NSCF and band runs have no density
  work and get one pool per process. Measured for NiO on 4 cores: SCF with 4 pools 25% slower, NSCF 9% faster,
  results identical. Pools need more memory per process; if a run with pools crashes (for example, out of memory),
  it is repeated once without them. To override it, set `QE_STUDIO_NPOOL` (1 = off, N = fixed number of pools).
- **Pseudopotentials:** downloaded from the QE library on first use and cached in `qe_studio/pseudo_library/`.
  A file name the library does not have (for example `Te.pbe-dn-kjpaw_psl.1.0.0.UPF`: PSlibrary 1.0.0 has tellurium
  only as `Te.pbe-n-kjpaw_psl.1.0.0.UPF`) is replaced by the nearest existing file of the same element, functional
  and type (PAW or ultrasoft). The input preview warns about this before the run, and the run page says which file
  was used. Upload your own file to avoid the replacement. Hand-written names such as `Te_PBE.UPF` or `C.pbe.UPF`
  get the PSlibrary 1.0.0 file of that element and functional (PAW unless the name says ultrasoft; norm-conserving
  names such as ONCV or SG15 are not replaced, as a PAW file would need other cutoffs).
- **Runs:** saved in `qe_studio/runs/`. Neither runs nor pseudopotentials are in the repository; to move old results
  to another PC, copy the `qe_studio\runs\` folder.

### Other systems

- **Native Linux:** clone the repo and run `bash qe_studio/start.sh`. Everything works except the "Open folder"
  button, which only opens Windows Explorer.
- **macOS:** not supported as-is. `setup_wsl.sh` installs the Linux build of Miniforge.

### Running on a cluster (no web server)

Large systems (e.g. IR + Raman of a 25-atom molecule) need more memory and cores than a laptop. `batch.py` runs the
same pipeline from the command line, and the run folder it makes opens in QE Studio like any other run.

1. **On the cluster:** clone the repo. Make QE available (`module load ...`, or `QE_BIN=/path/to/bin`) and a Python 3
   with `numpy scipy ase spglib` (e.g. `conda create -n qestudio -c conda-forge python numpy scipy ase spglib`).
   Flask is not needed. Pseudopotentials are downloaded as usual; without internet, copy `qe_studio/pseudo_library/`
   from your PC or pass the files with `--pseudo`.
2. **Edit and submit** `qe_studio/cluster/run_qe_studio.slurm` (partition, cores, modules, input, flags), from the
   `qe_studio` folder: `sbatch cluster/run_qe_studio.slurm`.
   - Without SLURM: `python batch.py run INPUT.in --relax relax --ir-raman` in your own job script.
     `python batch.py run --help` lists the options.
   - Settings come from environment variables:
     - `QE_STUDIO_NP`: the number of MPI processes, by default `SLURM_NTASKS`.
     - `QE_STUDIO_MPI`: the launcher, such as `srun` or `mpirun -np {np}`.
     - `QE_STUDIO_SCRATCH`: QE's scratch folder.
3. **Wall-time limits:** the script stops the run 10 minutes before the limit and resubmits itself with
   `python batch.py resume <run id>`. A resumed run:
   - keeps a finished relaxation, and continues an unfinished one from its last structure;
   - keeps finished Γ phonons, and restarts a stopped `ph.x` with `recover`, or from the beginning if that fails;
   - continues finite-difference Raman with the next mode.
   Everything else runs again (it is cheap by comparison). `python batch.py status <run id>` shows the steps.
4. **Results:** copy `qe_studio/runs/<run id>/` to `qe_studio\runs\` on your PC and open it in the Runs tab.

`cluster/ph_te3_ph.in` is C₆H₅–Te–Te–Te–C₆H₅ in a box with 6 Å of vacuum, built from the relaxed CH₃–Te₃–CH₃
chain (phenyl rings perpendicular to the C–Te–Te planes). Use PBE PAW at 50/400 Ry, as for CH₃–Te₃–CH₃. It needs
about 12 GB with Γ tricks and 23 GB without (pw.x estimates), and has 69 optical modes. On a laptop that would be
roughly 2–3 weeks; on 64 cores, very roughly 2–3 days (most of it finite-difference Raman, 2 pw.x + 2 ph.x runs
per mode).

### Keeping several PCs in sync

After changing code on one PC, commit and push there, then run `git pull` in `qe_data_analysis` on the other.

## Troubleshooting

Start with `git pull` (or download the ZIP again): the start scripts fix several of these problems by themselves.

| Message | Cause and fix |
|---|---|
| `python: not found` or `No module named flask` | QE or its Python packages are missing, for example because a `qe` conda env made by hand (`conda create -n qe qe`) has no Python. The current `start.sh` detects this and repairs the env automatically (needs internet). |
| `ERROR: could not start Ubuntu in WSL` | Ubuntu isn't installed or isn't the default. In PowerShell, run `wsl -l -v`: Ubuntu must have the `*`. Fix with `wsl --set-default Ubuntu` (use the exact name shown, e.g. `Ubuntu-22.04`). |
| `$'\r': command not found` | The `.sh` files got Windows line endings (copied or edited in Windows). `Start QE Studio.bat` now fixes this on every start. By hand: `sed -i 's/\r$//' qe_studio/*.sh` in Ubuntu. |
| `ERROR: curl is missing` | In Ubuntu, run `sudo apt update && sudo apt install -y curl`, then start again. |
| `Setup failed` | Usually no internet during the first start. Check the connection and start again; setup continues where it stopped. |
| "One-time GIPAW build" step failed | Usually no internet during the build. Check the connection and run the NMR calculation again; the build continues where it stopped. Details: `nmr/gipaw_build.out` in the run folder and `~/gipaw/*.log`. |
| Browser says it can't connect | Wait 2–3 seconds and refresh. If it persists, read the messages in the console window. |
| `Address already in use` | QE Studio is already running in another window; use that one or close it first. |

If a message isn't listed here, copy the full text from the console window.

## Supported materials

QE Studio works with any pw.x `scf.in`, not just the silicon example:

- **Any crystal structure:** every `ibrav`, `celldm` or `A, B, C`, or your own `CELL_PARAMETERS`.
- **Space-group inputs** (`space_group` + `ATOMIC_POSITIONS crystal_sg`): the inequivalent atoms are expanded with
  the space group's operations (spglib, including `uniqueb`, `origin_choice` and `rhombohedral`) and the run uses
  the primitive cell with explicit positions (`ibrav = 0`); the run log says so. Si gives the same energy as QE's own
  expansion. Wyckoff letters instead of x y z (e.g. `Na 4a`, `O 2b 0.38`) are expanded by pw.x itself in a short
  one-iteration run, and its atom list is used (checked on NaCl 4a/4b, Si 8a and wurtzite ZnO 2b with z).
- **Relaxation first** (option **relax first** under SCF: `relax` for atom positions, `vc-relax` for positions and
  cell): a `pw.x` relaxation runs before everything else, with thresholds tight enough for phonons (forces
  < 10⁻⁴ Ry/bohr, pressure < 0.5 kbar). Its final structure is written into the run's `scf.in` (`ibrav = 0`, cell in Å,
  crystal positions; fixed-atom flags kept), and SCF, bands, DOS, phonons, IR & Raman, UV-Vis and NMR all use it.
  The run page reports how the cell, forces and pressure changed, and the space group before and after. Numerical
  noise that breaks the symmetry (atoms moved by less than about 10⁻³ Å) is removed so that the original space
  group is restored; a real symmetry change is kept and reported as a warning. An input that is itself `calculation = 'relax'` or
  `'vc-relax'` is handled the same way. Recommended for phonons and IR & Raman; the app reminds you when they are ticked.
- **Any elements:** pseudopotentials named in `ATOMIC_SPECIES` are downloaded from the official QE library when they exist
  there; otherwise upload your own `.UPF` files together with the input (SSSP, PSlibrary, …).
- **Semiconductors and insulators:** band gap, direct or indirect, with the VBM/CBM positions.
- **Metals** (`occupations = 'smearing'`): detected from bands crossing the Fermi level; plots use E_F = 0.
- **Magnetic materials** (`nspin = 2`): spin-up and spin-down bands and DOS, plus the magnetisation.
- **DFT+U:** a `HUBBARD` card (QE 7 format) or the older `Hubbard_U` keywords are used as given and listed in the
  SCF tile. The CIF converter can add it (see below). Tick **compute Hubbard U (hp.x)** to replace the given values
  with U from linear response (hp.x, Timrov et al.): an SCF with the input U, then hp.x on a small q-grid (for an
  insulator run with smearing, hp.x is repeated after an SCF with fixed occupations); the computed
  values are written into the run's `scf.in` before anything else runs, and listed on the run page. Collinear only.
- **Spin-orbit coupling** (`noncolin`, `lspinorb`, fully relativistic pseudopotentials): bands and DOS, tested with
  GaAs. If Davidson leaves bands unconverged in the band or NSCF step, it is rerun with the CG solver. With a
  magnetic element the converter's **PBE + spin-orbit** option starts a non-collinear magnetic run (moments along z,
  opposite for the antiferromagnetic sublattice); the moments are read as vectors and reported along their common axis.
- **High-symmetry k-path:** chosen automatically for the lattice type, or entered by hand (e.g. `GXMGR`). Slabs and
  2D layers (an empty gap of at least 6 Å along one axis) get the 2D path, e.g. Γ–M–K–Γ for graphene.
- **Convergence tests** (tick **Convergence tests**): SCF runs at 0.5×, 0.75×, 1×, 1.25×, 1.5× and 2× your ecutwfc
  (same ecutrho/ecutwfc ratio) and on your k-grid scaled by ¼× to 1.5× (your own grid is always one of the points; a
  direction with one k-point, such as a slab's vacuum direction, stays at 1). Energy and pressure differences to the
  largest setting are plotted, and the first value within the threshold (default 1 meV/atom) is recommended. Your own
  lists can be given instead.
- **Phonons** (optional, tick **Phonons**): DFPT with `ph.x` on a q-grid (default 4×4×4), then `q2r.x` and `matdyn.x`.
  - **Dispersion** along the same path as the bands, with the phonon DOS beside it (per element), in cm⁻¹, THz or meV.
    For insulators it includes the LO–TO splitting at Γ (ph.x computes ε∞ and Born charges, matdyn.x applies them).
  - **Stability check:** warns about imaginary frequencies and large acoustic-sum-rule corrections.
  - **Frequencies at Γ** in a table, before and after the acoustic sum rule.
  - **Harmonic thermodynamics** summed over the phonon modes on a dense q-mesh: zero-point energy, heat capacity
    C_v(T), entropy, free and internal energy from 0 to 1000 K, per mole of atoms or per mole of unit cells.
  - **Thermal expansion** (tick **+ thermal expansion**): quasi-harmonic. Phonons are computed at four more volumes
    (linear strain ±1 % and ±2 %, positions relaxed at each), F(V,T) = E₀(V) + F_vib(V,T) is fitted with a
    Birch–Murnaghan equation of state at every temperature, giving V(T), the linear expansion coefficient α(T), the
    bulk modulus B(T) and C_p. The cell is scaled isotropically, which is exact for cubic crystals and an
    approximation for others. About five times the phonon time.
  - **Phonon DOS** broadening scales with the highest frequency (3 cm⁻¹ for silicon, 9 cm⁻¹ for diamond), so stiff
    materials do not get a spiky DOS.
  - **Cost:** much slower than bands/DOS. Silicon with a 4×4×4 q-grid takes about 20 minutes on 4 cores; for bigger
    cells start with 2×2×2.

- **CIF → scf.in:** drop a `.cif` file (or paste one into the editor).
  - **Structure:** reduced to the primitive cell, with the space group detected (spglib). Positions are symmetrized,
    so rounded CIF values such as `0.33333` become exactly 1/3. A setting suffix on the space-group symbol
    (`F d -3 m :2` for origin choice 2, `R -3 m :R` for rhombohedral axes) is applied when the CIF lists no symmetry
    operations.
  - **Pseudopotentials:** chosen and downloaded from the QE library, either **PBE** (ultrasoft/PAW, PSlibrary),
    **LDA norm-conserving** (needed for Raman and UV-Vis), or **PBE + spin-orbit** (fully relativistic PSlibrary
    files; adds `noncolin` and `lspinorb`, and turns spin polarisation off). Cutoffs come from the pseudopotentials' own recommendations,
    except that norm-conserving B, C, N, O and F get at least 100 Ry (their files suggest too little).
  - **k-grid** from a target spacing (default 0.25 Å⁻¹), with fixed occupations or smearing.
  - **Editing:** the generated input appears in the editor to adjust, and **Save scf.in** downloads it.
  - **Sanity checks:** warns when the built structure does not match the CIF's `_chemical_formula_sum` or its
    `_cell_formula_units_Z` atom count (usually coordinates given for a different origin than the symmetry
    operations), when atoms overlap (< 0.7 Å), and when sites are partially occupied (disorder).
  - **Spin:** *auto* (default) makes the input spin-polarised (`nspin = 2`, ferromagnetic start) when it contains a
    typically magnetic element (Cr, Mn, Fe, Co, Ni, 4f rare earths); *on* / *off* force it. *antiferromagnetic*
    makes each CIF site label of a magnetic element its own species (Ni1, Ni2, …) with alternating starting
    moments (+, −, …), so the CIF must describe the magnetic cell with one label per spin sublattice (see the NiO
    example). The magnetic cell is kept, not reduced to the smaller chemical cell.
  - **Hubbard U:** *auto* (default) adds DFT+U to V, Cr, Mn, Fe, Co, Ni, Mo and W d states when the structure contains
    O or F (oxides and fluorides; U from common values, e.g. Ni 6.2, Fe 5.3, Mn 3.9 eV); *off* never adds it; or give
    values yourself, e.g. `Ni=6.2, Fe=5`. A warning names what was added.
  - **Isolated molecule from a molecular crystal** (**Structure: isolated molecule in vacuum box**): atoms closer than
    their covalent radii (×1.15) are bonded, and the bonds are followed across the cell edges, so a molecule that the
    unit cell cuts in pieces comes out whole. The largest molecule is taken (**Molecule #** picks another when the
    cell holds different ones, e.g. a co-crystal or solvent), centred in an orthorhombic box with **vacuum** Å
    (default 10) between periodic images, with Γ-point sampling and fixed occupations. A molecule with an odd
    number of electrons gets `nspin = 2` and `tot_magnetization = 1`. The converter stops with a message for
    networks, polymers and ionic solids (diamond, NaF), where no molecule exists, and warns when a molecule has
    carbon but no hydrogen (X-ray CIFs often omit hydrogen atoms).
    Tested on CH₃–Te–Te–Te–CH₃ split across the cell edges of a monoclinic cell: bond lengths reproduced to
    1.5×10⁻⁸ Å, box 19.0 × 12.4 × 11.8 Å. The relaxation (46 BFGS steps, 3 h 45 min on 4 cores) gave Te–Te 2.78 Å,
    C–Te 2.18 Å, Te–Te–Te 92°. A relaxation keeps the symmetry of its start, so a molecule built perfectly planar stays
    planar; a molecule taken from a real CIF starts from its measured (twisted) shape.
    For any molecule in a box (vacuum along all three axes) the band structure is skipped and the NSCF for the DOS
    runs at Γ only with empty levels for the LUMO; dos.x and projwfc.x broaden the levels by a 0.1 eV Gaussian. (A
    k-grid there only repeats the same levels: for CH₃–Te₃–CH₃ the 10×12×10 grid needed 8.6 GB, Γ takes 45 s.)
- **Magnetic order:** after the SCF the moment on each site is read, and the run is labelled non-magnetic,
  ferromagnetic, antiferromagnetic or ferrimagnetic (shown in the Magnetisation tile with the per-site moments).
- **IR & Raman spectra** (tick **IR & Raman**): `ph.x` at Γ with the dielectric tensor and Born effective charges
  (`epsil`), Raman tensors (`lraman`), then `dynmat.x`.
  - **Shown:** ε∞, Born charges, TO and LO frequencies (LO–TO splitting), IR intensities (km/mol) and Raman activities
    (Å⁴/amu) per mode, IR-/Raman-active/silent labels, and broadened spectra. Raman can be shown as intensities for a
    532 nm laser at 300 K.
  - **Raman with any pseudopotentials:** ph.x computes Raman tensors only for LDA norm-conserving pseudopotentials.
    Otherwise (PBE, ultrasoft, PAW) the Raman tensor of each optical mode is computed by finite differences: the atoms
    are displaced by ± about 0.01 Å along the mode, ε∞ is computed with pw.x + ph.x at both, and
    ∂ε/∂Q gives the activity and depolarisation ratio. This costs two SCF + ε∞ runs per mode; results are saved after
    each mode, so a stopped run continues where it was. Checked against ph.x on CH₄ in LDA: 259.5 vs 256.4 (ν₁),
    48.75 vs 48.50 (ν₃ component) and 2.14 vs 2.28 Å⁴/amu (ν₂ component), depolarisation ratios identical.
  - **Cost:** GaAs takes about 5 minutes; wurtzite AlN at 100 Ry about 30 minutes.
- **UV-Vis absorption** (tick **UV-Vis**): an NSCF with many empty bands, then the dielectric function computed
  directly from QE's wavefunctions.
  - **Shown:** ε₁ and ε₂, the absorption coefficient against wavelength (UV and visible ranges), refractive index and
    extinction n and k, reflectivity, the absorption onset, and n at 589 nm.
  - **Scissor shift:** optional, corrects the too-small LDA/GGA gap.
  - **Nonlocal term:** the velocity matrix elements include the commutator with the nonlocal pseudopotential, built
    from the UPF projectors (silicon ε∞ 16.2 → 13.8, diamond 6.7 → 5.9). The run page says whether it was included.
  - **Quality check:** the f-sum rule is reported as a measure of whether enough empty bands were included.
  - **Metals** (smearing, states at E_F): a Drude term for the free carriers is added, with the plasma frequency
    computed from the electron velocities at E_F. The tiles then show the Drude plasma energy, the plasma edge, and
    R, n, k at 589 nm instead of ε∞ and an absorption onset.

- **NMR shielding** (tick **NMR**; the first NMR run builds GIPAW automatically, installation step 5): `pw.x` and `gipaw.x`.
  - **Shown:** isotropic shielding σ, anisotropy, asymmetry η and principal components for every atom, and a simulated
    spectrum per nucleus.
  - **Chemical shifts** use δ = σ_ref − σ. Set σ_ref per element directly, or take it from a reference run plus its
    measured shift (e.g. diamond ¹³C = 35.0 ppm). The app remembers it.
  - **Pseudopotentials:** use **PBE PAW** in the CIF converter. PSlibrary PAW files carry the GIPAW reconstruction data.
  - **Cost:** diamond and SiC take about 1 minute each.

The **Analyse outputs** tab reads existing pw.x, ph.x, dos.x and projwfc.x outputs, matdyn.x `.freq` files
(dispersion) and phonon DOS files (DOS plus thermodynamics) of any material.

## Test: α-quartz from a CIF

[qe_studio/examples/SiO2_alpha-quartz.cif](qe_studio/examples/SiO2_alpha-quartz.cif) is a database-style CIF
(P3₂21, Levien et al. 1980). It was converted with **PBE PAW** and **fixed occupations**, then run with **Band
structure**, **DOS** and **NMR** ticked.

- **Conversion:** 9 atoms (Si₃O₆), space group P3₂21 (No. 154), `O`/`Si.pbe-n-kjpaw_psl.1.0.0.UPF` downloaded
  automatically, cutoffs 50 / 400 Ry, k-grid 6×6×5. The band path is the hexagonal one (Γ–M–K–Γ–A–L–H–A|L–M|K–H).
- **Run time:** about 1.8 hours on 4 cores (SCF 7 min, bands 29 min, NSCF 20 min, NMR 49 min).

| Quantity | QE Studio | Reference |
|---|---|---|
| Band gap | 6.01 eV, indirect (VBM at K, CBM at Γ); direct 6.31 eV | Usual PBE result ≈ 5.7–6 eV; measured ≈ 9 eV (PBE underestimates gaps) |
| ²⁹Si shielding σ | 436.5 ppm (all 3 Si identical) | In line with published GIPAW results for quartz |
| ¹⁷O shielding σ | 217.4 ppm (all 6 O identical); anisotropy 52 ppm, η 0.11 | — |
| GIPAW f-sum rule | −46.2532 | −46.2534 expected ✓ |
| Löwdin charges | Si +1.84, O −0.81 | Partly ionic Si–O bond |
| Warnings | force 0.04 Ry/bohr, pressure 79 kbar | Expected: experimental structure, not relaxed with PBE |

- **²⁹Si chemical shift:** with the 3C-SiC run as reference (σ = 363.88, measured δ = −18.3 ppm), quartz comes out at
  δ ≈ −91 ppm vs −107.4 measured. A reference with very different bonding (Si–C vs Si–O), and computed at other
  cutoffs, is a poor reference. The usual choice is quartz itself: σ_ref = 436.48 − 107.4 = **329.1 ppm** for other
  silicates computed with the same settings.
- **Lesson from the test:** the first version of this CIF had coordinates for another origin than its symmetry
  operations, and ASE silently built a wrong Si₆O₆ cell. The converter now catches this with the composition check.

## Test: ¹⁹F NMR of LiF and NaF from CIFs

[LiF.cif](qe_studio/examples/LiF.cif) and [NaF.cif](qe_studio/examples/NaF.cif) (rock salt, experimental lattices
4.0263 and 4.634 Å) were converted with **PBE PAW** and **fixed occupations** and run with **NMR** ticked. Both used
105 / 840 Ry (the cutoff the converter chose for LiF), so that their ¹⁹F shieldings can be compared.

| | LiF | NaF |
|---|---|---|
| σ(¹⁹F) | 378.00 ppm | 401.68 ppm |
| σ of the cation | ⁷Li 88.27 ppm | ²³Na 533.23 ppm |
| GIPAW f-sum rule | −8.4537 (−8.4533 expected) | −12.7372 (−12.7368 expected) |
| Run time (4 cores) | 3 min | 13 min (CG solver, see below) |

- **Chemical shift:** LiF as the ¹⁹F reference (measured δ = −204.3 ppm vs CFCl₃) gives σ_ref = 173.70 ppm and
  **NaF δ(¹⁹F) = −227.98 ppm, against −224.2 ppm measured**. The 20 ppm difference between the two fluorides is
  reproduced to within 4 ppm. In the app: on the NaF page, pick the LiF run under *Chemical-shift references*, enter
  −204.3 and click **Use**.
- **Fix 1, pseudopotential names:** the converter found no PAW file for Li. PSlibrary names Li `Li.pbe-s-kjpaw`, Mg
  `spnl`, Zn `dnl`; the converter now tries all PSlibrary valence tags (n, dn, spn, spdn, s, sl, nl, dnl, spnl, spdnl,
  sp, spl) and finds Li, Mg and Zn.
- **Fix 2, gipaw.x crash:** for NaF (`Na.pbe-spn-kjpaw`), gipaw.x stopped with "S matrix not positive definite" in
  its Davidson subspace rotation, although the SCF ran fine. QE Studio now detects this and reruns gipaw.x with
  `diagonalization = 'cg'` (slower, but it works); the failed output is kept as `nmr/gipaw_david.out`.

## Test: IR & Raman of wurtzite AlN from a CIF

[qe_studio/examples/AlN_wurtzite.cif](qe_studio/examples/AlN_wurtzite.cif) (P6₃mc, Schulz & Thiemann 1977) was
converted with **LDA norm-conserving** pseudopotentials (`Al`/`N.pz-vbc.UPF`) and **fixed occupations**, then run
with **IR & Raman** ticked. Wurtzite has every kind of mode at Γ: IR + Raman (A1, E1), Raman only (E2), silent (B1),
and a large LO–TO splitting.

- **Settings that matter:** the structure was first relaxed with `vc-relax` in LDA at 100 Ry (a = 3.037 Å, c = 4.848 Å,
  u = 0.383; 2.4% below experiment), and the IR & Raman run used that structure at 100 Ry, k-grid 10×10×6.
  This is now automatic: converting the CIF and ticking **relax first: vc-relax** + **IR & Raman** gives the same cell
  (3.03698 / 4.84823 Å, pressure −136 → −2.4 kbar in 7 SCF cycles, 2 minutes) and the same frequencies to 0.1 cm⁻¹.
- **Run time:** about 40 minutes on 4 cores (ph.x with Raman tensors 27 min).

| Mode | QE Studio (cm⁻¹) | Measured (cm⁻¹) | Label in the app |
|---|---|---|---|
| E2(low) | 251.9 | 248 | Raman |
| B1(low) | 548.9 | — (silent) | silent |
| A1(TO) | 604.4 | 611 | IR + Raman |
| E2(high) | 657.1 | 657 | Raman |
| E1(TO) | 670.1 | 671 | IR + Raman |
| B1(high) | 739.6 | — (silent) | silent |
| E1(LO), q along x | 924.5 | 912 | LO column |

- **Other results:** Born charges Al +2.51 (⊥c) / +2.68 (∥c), N the opposite, summing to 0.001; ε∞ = 4.27 (⊥c) /
  4.51 (∥c), against about 4.7 / 4.8 measured; LDA gap 4.96 eV direct (measured 6.1 eV).
- **What went wrong first:** the converter used the 60 Ry suggested in `N.pz-vbc.UPF`, at the experimental lattice.
  That run gave a pressure of −302 kbar and frequencies about 10% too low (A1(TO) 547, E2(high) 583 cm⁻¹). Between
  60 and 80 Ry the energy still dropped by 82 mRy; 100 Ry is converged (1.5 mRy and 4 kbar more up to 120 Ry). The
  converter now raises norm-conserving first-row elements to 100 Ry and reminds you to relax before IR/Raman.
- **Bug found:** LO frequencies were paired with modes by list position, which put the E1(LO) on a silent B1 mode.
  They are now matched by frequency (GaAs unchanged).

## Test: UV-Vis of diamond from a CIF

[qe_studio/examples/C_diamond.cif](qe_studio/examples/C_diamond.cif) is a minimal CIF without symmetry operations,
with C at (⅛, ⅛, ⅛) and the symbol `F d -3 m :2` (origin choice 2), as many database files are. It was converted with
**LDA norm-conserving** (`C.pz-vbc.UPF`, 100 Ry) and **fixed occupations**, at the experimental lattice
(a = 3.567 Å), then run with **UV-Vis** ticked: 16 bands on a 16×16×16 k-grid, 0.1 eV broadening. Each run takes
about 3 minutes on 4 cores.

| Quantity | No scissor | Scissor +1.7 eV | Measured |
|---|---|---|---|
| Band gap (LDA) | 4.09 eV indirect, 5.62 eV direct | — | 5.47 indirect, 7.3 direct |
| Absorption onset (α = 10⁴ cm⁻¹) | 5.45 eV (227 nm) | 7.14 eV (174 nm) | ≈ 7.3 eV (direct edge) |
| ε∞ | 6.47 | 5.02 | 5.7 |
| n at 589 nm | 2.59 | 2.27 | 2.417 |
| Main ε₂ peak (E2) | 11.8 eV | 13.5 eV | ≈ 12.2 eV |

- **Update:** this table was made before the nonlocal-pseudopotential term was added to the velocity matrix
  elements. With it, ε∞ drops by 13% (6.72 → 5.87 on a 12×12×12 grid; Si 16.2 → 13.8), close to the measured 5.7.
- **Reading the results:** without a scissor, ε∞ and n are 7–13% too high (the expected overestimate of this
  approximation without the nonlocal term). The scissor (measured direct gap − LDA direct gap = 1.7 eV) puts the absorption
  edge in the right place but makes ε∞ slightly too low and pushes the main peak too high. The measured values lie
  between the two runs.
- **f-sum rule 77%:** 16 bands are a little few for a spectrum up to 20 eV; more empty bands would raise it.
- **Bug found:** ASE ignored the `:2` suffix, used origin choice 1, and built 16 C atoms instead of 8 (a wrong
  4-atom "diamond", without any warning). The converter now applies the suffix, and a new check compares the atom
  count with `_cell_formula_units_Z`, which also catches wrong settings for one-element crystals.
- **Plot fix:** the absorption plot's wavelength range now follows the onset (diamond: 100–900 nm instead of a
  fixed 150–1500 nm, where its UV absorption was a thin sliver).

## Test: magnetic bcc iron from a CIF

[qe_studio/examples/Fe_bcc.cif](qe_studio/examples/Fe_bcc.cif) (Im-3m, a = 2.8665 Å) was converted with **PBE**
(`Fe.pbe-spn-rrkjus_psl`, 75 / 600 Ry, k-grid 13×13×13), **smearing** and **Spin: auto**, then run with **relax
first: vc-relax**, bands and DOS (about 4.5 minutes on 4 cores).

| | QE Studio | Reference |
|---|---|---|
| Magnetic moment | 2.18 μB/atom (absolute 2.32) | 2.22 μB measured |
| Lattice constant (relaxed, conventional cell) | 2.821 Å | ≈ 2.83 Å typical PBE; 2.8665 Å measured |
| d-band exchange splitting (d-band centres) | 2.21 eV | ≈ 2 eV usually quoted |
| DOS at E_F, spin up / down | 0.84 / 0.21 states/eV | majority much larger than minority |

- **Fix from this test:** the CIF converter never wrote `nspin`, so iron came out as a non-magnetic input. It now has
  the **Spin** option above. Non-magnetic CIFs (AlN, LiF) still convert without spin polarisation.
- **Shown in the app:** the Magnetisation tile, bands split into spin up and spin down, spin-resolved total and
  projected DOS (↓ drawn below the axis), and the relaxation note (pressure −77.9 → −4.8 kbar).
- **Note:** about −5 kbar remains after the relaxation because the final SCF of a vc-relax rebuilds the plane-wave
  basis for the new cell; a higher cutoff reduces this.

## Test: antiferromagnetic NiO from a CIF

[qe_studio/examples/NiO_AFM-II.cif](qe_studio/examples/NiO_AFM-II.cif) describes rock-salt NiO (a = 4.177 Å) in its
AFM-II magnetic cell (R-3m, hexagonal axes): ferromagnetic (111) Ni planes, alternating up (Ni1) and down (Ni2). It
was converted with **PBE** (`Ni.pbe-spn-rrkjus_psl`, `O.pbe-n-kjpaw_psl`, 75 / 600 Ry), **smearing** and **Spin:
antiferromagnetic** (4-atom cell, species Ni1 and Ni2), then run with bands and DOS (SCF 11 minutes on 4 cores). For
comparison the same structure was also converted with **Spin: auto** (ferromagnetic, 2-atom cell, SCF only).

| | QE Studio (PBE, no +U) | Measured |
|---|---|---|
| Magnetic order | antiferromagnetic: total 0.00, absolute 3.04 μB/cell | antiferromagnetic (AFM-II) |
| Ni moment | Ni1 +1.37, Ni2 −1.37 μB; O 0.00 | 1.64–1.9 μB |
| E(FM) − E(AFM) | +269 meV per NiO (AFM more stable) | AFM is the ground state |
| Band gap | 0.86 eV indirect (1.02 eV on the band path) | ≈ 4.3 eV |
| Ferromagnetic run | 1.70 μB/cell, metallic | — |

- **Accuracy:** the order, its stability and the ≈ 1.4 μB moment are what plain PBE gives for NiO. The moment
  is too small and the gap far too small, because PBE does not localise Ni 3d electrons enough; DFT+U (U ≈ 5–6 eV)
  is needed for a realistic gap and moment (now set up by the converter, see the next test).
- **Fixes from this test:**
  - The converter could not start an antiferromagnet: all Ni atoms were one species, and the symmetry reduction
    merged Ni1 and Ni2 into the 2-atom chemical cell. The new *antiferromagnetic* spin option keeps them apart.
  - The run page showed only the total and absolute magnetisation. It now reads the moment on each site, names the
    magnetic order, and shows both in the Magnetisation tile ("Ni1 +1.37, Ni2 −1.37 μB per site").
- **Shown in the app:** spin-up and spin-down bands lie on top of each other, as they must for an antiferromagnet;
  the PDOS shows Ni d states at the top of the valence band.

## Test: NiO with DFT+U

The same [NiO CIF](qe_studio/examples/NiO_AFM-II.cif) was converted again with **Spin: antiferromagnetic** and
**Hubbard U: auto**, which adds `HUBBARD (ortho-atomic)` with `U Ni1-3d 6.2` and `U Ni2-3d 6.2` (the converter's
default U for Ni in an oxide). Bands, DOS and PDOS were run (SCF 18 minutes, the whole job about 2.5 hours on 4 cores).

| | PBE | PBE+U (U = 6.2 eV) | Measured |
|---|---|---|---|
| Ni moment | ±1.37 μB | ±1.68 μB | 1.64–1.9 μB |
| Band gap | 0.86 eV | 3.13 eV indirect (Z → Γ), 3.83 eV direct | ≈ 4.0–4.3 eV |
| Magnetic order | antiferromagnetic | antiferromagnetic | antiferromagnetic |

- **Accuracy:** the moment is now within the measured range, and the gap is the ≈ 3 eV that PBE+U normally gives
  for NiO at this U; the rest of the difference to experiment is beyond DFT+U.
- **Shown in the app:** the SCF tile lists "DFT+U: Ni1-3d 6.2 eV, Ni2-3d 6.2 eV".

## Test: Hubbard U of NiO from linear response (hp.x)

The NiO+U input (U = 6.2 eV, antiferromagnetic, 6×6×6 k-points) was run with **compute Hubbard U (hp.x)** on a
2×2×2 q-grid (4 q-points). hp.x perturbs only Ni1, because Ni2 is equivalent by symmetry.

| | Value |
|---|---|
| U(Ni 3d) from hp.x | **5.62 eV** (input 6.2 eV) |
| Time on 4 cores | SCF 4.5 min, fixed-occupation SCF 7 min, hp.x 2 h 15 min |

NiO was then run again with U = 5.62 eV (SCF and DOS, 30 minutes):

| | U = 6.2 eV (input) | U = 5.62 eV (hp.x) | Measured |
|---|---|---|---|
| Ni moment | ±1.68 μB | ±1.66 μB | 1.64–1.9 μB |
| Band gap | 3.13 eV indirect, 3.83 eV direct | 3.10 eV indirect, 3.65 eV direct (DOS k-grid) | ≈ 4.0–4.3 eV |

- **Fixes:** started from U ≈ 0, hp.x did not converge in 4 hours, because PBE makes NiO nearly metallic. It now
  starts from the input U. Started from 6.2 eV with smearing, hp.x stopped with "Fermi energy shift is zero",
  because NiO has a gap. The app now repeats the SCF with fixed occupations and `tot_magnetization = 0`, as QE's HP
  example 02 does, and reruns hp.x. QE 7.6 writes the result as a table rather than a `HUBBARD` card, so the app
  could not read it at first. The table is now read.
- **Self-consistent U:** with **cycles: until self-consistent**, the SCF and hp.x are repeated with each new U.
  A quick check on NiO at low settings (40 Ry, 3×3×3 k-points, 1×1×1 q-grid; 9 minutes) gave 6.2 → 5.10 → 5.25
  → 5.23 eV, converged to 0.1 eV in 3 cycles. Each cycle's outputs are kept in `hubbard/` (`*_cycle1.out`, …).
  These low settings only test the procedure; their U is not converged.

## Test: LO–TO splitting of GaAs phonons

GaAs (`Ga.pz-bhs`, `As.pz-bhs`, 50 Ry, LDA) was run with **relax first: vc-relax** and **Phonons** on a 4×4×4
q-grid (about 25 minutes on 4 cores). For an insulator ph.x also computes ε∞ and the Born charges, q2r.x writes them
into the force constants, and matdyn.x adds the non-analytic (LO–TO) term, so the dispersion shows the splitting at Γ.

| | QE Studio | Measured |
|---|---|---|
| Lattice constant (vc-relax) | 5.547 Å | 5.653 Å |
| TO at Γ | 275.2 cm⁻¹ | 268 cm⁻¹ |
| LO at Γ | 294.0 cm⁻¹ | 292 cm⁻¹ |
| ε∞ | 13.2 | 10.9 |
| Born charge Z* | +2.02 (Ga), −2.19 (As) | ±2.07 |

- **Accuracy:** typical for LDA, which overestimates ε∞ (giving a slightly smaller LO–TO splitting) and shrinks the
  lattice. The earlier README entry saying the dispersion had no LO–TO splitting was wrong.
- **Symmetry:** the app reports "Space group kept during the relaxation: F-43m (216)".

## Test: GaAs with spin-orbit coupling

[qe_studio/examples/GaAs.cif](qe_studio/examples/GaAs.cif) was converted with **PBE + spin-orbit (fully
relativistic)** (`Ga.rel-pbe-dn-rrkjus_psl`, `As.rel-pbe-n-rrkjus_psl`, 60 / 480 Ry, 8×8×8), which sets
`noncolin` and `lspinorb`, then run with bands and DOS (about 35 minutes on 4 cores).

| | QE Studio | Measured |
|---|---|---|
| Spin-orbit split-off Δ_SO at Γ | 0.337 eV | 0.341 eV |
| Band gap | 0.40 eV, direct at Γ | 1.52 eV |

- **Accuracy:** Δ_SO agrees within 1%. The gap is the usual PBE underestimate.
- **Fix from this test:** the band and NSCF steps stopped with "too many bands are not converged" (Davidson, common
  for non-collinear runs). They are now rerun automatically with `diagonalization = 'cg'`.

## Test: UV-Vis of aluminium (metal) from a CIF

[qe_studio/examples/Al.cif](qe_studio/examples/Al.cif) (fcc, a = 4.0495 Å) was converted with **LDA norm-conserving**
(`Al.pz-vbc`, 50 Ry) and **smearing**, then run with **UV-Vis** ticked: 12 bands on a 16×16×16 k-grid, 0.1 eV
broadening, 15 seconds on 4 cores.

| | QE Studio | Measured / literature |
|---|---|---|
| Plasma edge (bulk plasmon, ε₁ = 0) | 15.64 eV | ≈ 15.0–15.3 eV |
| Drude plasma energy (free carriers) | 12.91 eV | ≈ 12.5–13 eV in other DFT calculations |
| Interband absorption peak | 1.37 eV | ≈ 1.5 eV |
| ε₁ at 2.1 eV (589 nm) | −40.5 | ≈ −50 |
| k / R at 589 nm | 6.37 / 0.99 | ≈ 7 / 0.92 |
| f-sum rule | 98% | 100% ideal |

- **Fix from this test:** UV-Vis had no metal handling: it included only transitions between bands. For aluminium it
  gave ε₁ = +40 to +60 below 1 eV (real Al: large and negative), n(589 nm) = 0.06, an f-sum of 31% and meaningless
  "ε∞" and "onset" tiles. The free-carrier (Drude) term is now computed and added; diamond (an insulator) is unchanged
  (ε∞ = 6.466).
- **Limits:** the Drude damping equals the broadening (0.1 eV here); it is a model parameter, not calculated. With
  it, Al absorbs too little in the visible (R 0.99 instead of 0.92, n too low). The plasma frequency uses a 0.3 eV
  Gaussian at E_F; its convergence with this width and the k-grid was not tested.

## Test: phonons of diamond from a CIF

The same [diamond CIF](qe_studio/examples/C_diamond.cif) (LDA norm-conserving, 100 Ry, k-grid 13×13×13) was first
relaxed with `vc-relax` (a = 3.524 Å, 1.2% below the measured 3.567 Å, typical for LDA; now done by the **relax
first** option), then run with
**Phonons** ticked and the default 4×4×4 q-grid. Diamond is non-polar, so the missing LO–TO splitting in the
dispersion does not matter. Run time: about 35 minutes on 4 cores (ph.x 31 min for 8 q-points).

| Frequencies (cm⁻¹) | QE Studio | Measured |
|---|---|---|
| Γ optical (Raman line) | 1335.3 | 1332 |
| X: TA / TO / LA = LO | 795.5 / 1105.9 / 1229.3 | 807 / 1072 / 1185 |
| L: TA / LA / TO / LO | 555.8 / 1083.8 / 1241.4 / 1275.4 | 552 / 1035 / 1210 / 1242 |
| Highest frequency (overbending, away from Γ) | 1355 | seen in experiment |
| Phonon DOS main peak | 1250 | ≈ 1250 |

| Thermodynamics | QE Studio | Measured / literature |
|---|---|---|
| C_v at 300 K | 6.02 J/(mol·K) | ≈ 6.1 |
| S at 300 K | 2.32 J/(mol·K) | 2.38 |
| Zero-point energy | 185 meV/atom | ≈ 180 |
| C_v at 1000 K | 20.9 J/(mol·K) | ≈ 21.3 |

- **Accuracy:** Γ within 0.2% and acoustic modes within 1.5%; optical modes at X and L 3–5% high, which is in the
  usual range for LDA with the old `C.pz-vbc` pseudopotential. Stable (no imaginary frequencies); the acoustic modes
  at Γ were 16 cm⁻¹ before the acoustic sum rule, which the app applies.
- **Fix from this test:** the phonon DOS used a fixed 3 cm⁻¹ broadening, made for silicon (up to 520 cm⁻¹). On the
  same q-mesh diamond's DOS (up to 1355 cm⁻¹) was very spiky. The broadening is now (highest frequency)/150, at
  least 3 cm⁻¹: 15 times smoother for diamond at the same cost, silicon essentially unchanged.

## Test: convergence tests on AlN from a CIF

The [AlN CIF](qe_studio/examples/AlN_wurtzite.cif) was converted with **LDA norm-conserving** (100 / 400 Ry, k-grid
10×10×6) and run with **Convergence tests** ticked and the default settings (about 8 minutes on 4 cores). The
energies agree to all digits with the SCF runs made by hand for the IR & Raman test (e.g. −48.71566948 Ry at 100 Ry).

| ecutwfc (Ry) | 50 | 75 | 100 | 125 | 150 | 200 |
|---|---|---|---|---|---|---|
| ΔE to 200 Ry (meV/atom) | 768 | 83 | 12.1 | 6.4 | 2.9 | 0 |
| ΔP to 200 Ry (kbar) | −303 | −58 | −5.1 | −1.4 | −1.5 | 0 |

| k-grid | 2×2×2 | 5×5×3 | 8×8×4 | 10×10×6 | 12×12×8 | 15×15×9 |
|---|---|---|---|---|---|---|
| ΔE to 15×15×9 (meV/atom) | 305 | 1.95 | 0.014 | 0.005 | −0.003 | 0 |

- **Cutoff:** the app reports that the total energy is not converged to 1 meV/atom up to 200 Ry, which is correct for
  the old `N.pz-vbc` pseudopotential. Pressure (and with it structures and frequencies) is converged much earlier, to
  about 1.5 kbar from 125 Ry; only absolute total energies need the very high cutoff.
- **k-points:** recommended 8×8×4 (insulator, converges fast).
- **Fix from this test:** the k test used to rebuild its grids from a k-point density, so its "1×" point was 10×10×5
  instead of the input's 10×10×6. It now scales the input's own grid, as in the table above.

## Test: IR and Raman of methane (molecule in a box)

CH₄ in a cubic box with `K_POINTS gamma` was run with **relax first: relax** and **IR & Raman**. With PBE PAW
(15 Å box, 50 Ry) only IR is possible; for Raman the same molecule was run with LDA norm-conserving `C.pz-vbc` /
`H.pz-vbc` (10 Å box, 80 / 320 Ry; 14 minutes on 4 cores, 13 of them ph.x).

| Mode | Measured (cm⁻¹) | PBE PAW (cm⁻¹) | LDA NC (cm⁻¹) | IR (km/mol, LDA) | Raman activity (Å⁴/amu, LDA) | Depolarisation |
|---|---|---|---|---|---|---|
| ν₄ (T₂) bend | 1306 | 1284 | 1252 | 61 | 0.3 | 0.75 |
| ν₂ (E) bend | 1534 | 1507 | 1483 | 0 | 4.6 | 0.75 |
| ν₁ (A₁) C–H stretch | 2917 | 2977 | 2970 | 0 | 256 | 0.00 |
| ν₃ (T₂) C–H stretch | 3019 | 3085 | 3108 | 24 | 146 | 0.75 |

Intensities are summed over the degenerate components.

- **Accuracy:** PBE frequencies are within 2%, LDA with the old `pz-vbc` pseudopotentials within 4%. The selection
  rules are right: only the T₂ modes are IR-active, all four are Raman-active, ν₁ is by far the strongest Raman line
  and the only polarised one, as in gas-phase spectra.
- **Fixes from this test:**
  - ph.x stopped with "cannot start from pw.x data file using Gamma-point tricks". The IR/Raman, phonon, NMR and
    UV-Vis SCF runs now use `K_POINTS automatic 1 1 1 0 0 0` instead of `gamma` (same k-point), and say so in the log.
  - For a molecule (vacuum of at least 6 Å along all three axes) dynmat.x uses `asr = 'zero-dim'`, which removes the
    three rotations as well as the translations, and the LO run is skipped (an isolated molecule has no LO–TO).
  - projwfc.x stopped with "nb less than the number of proc" on another PC with 11 MPI processes and few bands. It is
    now retried with one process. The error hint for this case no longer blames the tmp folder.
  - The first Raman run in a 15 Å box at 100 Ry (192³ FFT grid) was killed by Linux for running out of memory
    (about 2 GB per MPI process, 7.8 GB WSL). Failures with "signal 9" now get an out-of-memory hint.
- **For molecules:** untick **Band structure** (bands of a molecule in a box are flat and only cost time: 19 minutes
  here), and keep the box as small as the vacuum allows, especially for Raman.

## Test: phonons of wurtzite BeO (SCM tutorial)

The [SCM QE phonon tutorial](https://www.scm.com/doc/Tutorials/ExternalPrograms/QEPhonons.html) computes phonons of
wurtzite BeO (Materials Project mp-2542, 4 atoms) with a 4×4×3 k- and q-grid. The same structure was converted from
its CIF with **PBE** (Be ultrasoft, O PAW; 50 / 400 Ry, where the tutorial uses 25 Ry) and run with **relax first:
relax**, **Phonons** (q-grid 4×4×3) and **IR & Raman**: 35 minutes on 4 cores, 30 of them ph.x (8 irreducible q-points).

| | This run | SCM tutorial | Measured |
|---|---|---|---|
| Zero-point energy (kJ/mol of cells) | 44.07 | 44.70 | |
| C_v at 1000 K (J/(mol·K) of cells) | 93.0 | → 99.77 (3nR) at high T | |
| E2(low) (cm⁻¹) | 330 | | 338 |
| A1(TO) | 671 | | 678 |
| E2(high), the strong DOS / Raman peak | 678 | ≈ 650 | 684 |
| E1(TO) | 717 | | 722 |
| E1(LO) | 1083 | | 1095 |
| B1 (silent) | 707, 869 | | |

- **Accuracy:** all optical modes are within 1–3 % of the measured Raman/IR frequencies; the higher cutoff here
  moves E2(high) closer to experiment than the tutorial's 25 Ry. The zero-point energy agrees with the tutorial
  within 1.4 %. C_v is still 7 % below Dulong–Petit at 1000 K because the highest modes (1083 cm⁻¹ ≈ 1560 K) are not
  fully excited; the thermodynamics card can now show values per mole of unit cells, as the tutorial does.
- **IR:** A1(TO) 1176 and E1(TO) 2 × 1128 km/mol; E2 and B1 modes are IR-inactive. ε∞ = 3.14 (measured ≈ 2.95,
  GGA overestimates it), Born charge of Be +1.81.
- **Raman by finite differences (PBE, ultrasoft/PAW):** ph.x has no Raman tensors for PBE, so the app displaced the
  atoms along each of the 9 optical modes (± up to 0.01 Å) and differentiated ε∞: 18 SCF + ε∞ runs, 20 minutes.

  | Mode | cm⁻¹ | Raman activity (Å⁴/amu) | Depolarisation | Active |
  |---|---|---|---|---|
  | E2(low) | 330 | 2 × 0.031 | 0.75 | Raman |
  | A1(TO) | 671 | 4.89 | 0.68 | IR + Raman |
  | E2(high) | 678 | 2 × 2.04 | 0.75 | Raman |
  | B1(low) | 707 | 0.000 | | silent |
  | E1(TO) | 717 | 2 × 0.62 | 0.75 | IR + Raman |
  | B1(high) | 869 | 0.000 | | silent |

  The selection rules of the wurtzite structure come out exactly: A1, E1 and E2 are Raman-active, the two B1 modes
  are zero to 10⁻⁸, and E modes have the depolarisation ratio 0.75 of non-totally-symmetric modes. The spectrum is
  dominated by A1(TO) and E2(high) near 675 cm⁻¹, with a weak E2(low) line at 330 cm⁻¹. Absolute activities were
  not compared with a reference (the tutorial gives none); on CH₄ the same method agrees with ph.x within 1–6 %.
- **Fixes from this test:** the displaced inputs first took the cell from pw.x's printed output (6–7 decimals); for
  the fully symmetric A1 displacement that cell is not exactly hexagonal and ph.x stopped with "D_S (l=2) for this
  symmetry operation is not orthogonal". The exact cell from `scf.in` is now used. The displacement runs also had
  the wrong working folder.

## Test: thermal expansion of silicon (quasi-harmonic)

The built-in silicon example (LDA, 50 Ry, 8×8×8 k-points) was run with **relax first: vc-relax**, **Phonons**
(4×4×4 q-grid) and **+ thermal expansion**: phonons at 5 volumes (±1%, ±2% in lattice constant), 1 hour in total
on 4 cores (13 minutes for the main phonon run, 48 minutes for the four other volumes).

| | QE Studio (LDA) | Measured |
|---|---|---|
| Linear expansion α at 300 K | 2.63 ×10⁻⁶ /K | 2.6 ×10⁻⁶ /K |
| Negative expansion | below 140 K, minimum −0.67 ×10⁻⁶ /K at 80 K | below ≈ 120 K, minimum ≈ −0.5 ×10⁻⁶ /K near 80 K |
| α at 1000 K | 4.5 ×10⁻⁶ /K | ≈ 4.4 ×10⁻⁶ /K |
| Bulk modulus (static / 300 K) | 94.4 / 91.3 GPa | ≈ 98 GPa |

Silicon is a demanding test: its negative expansion at low temperature comes from transverse acoustic modes whose
frequencies fall when the crystal is compressed (negative Grüneisen parameters), and the quasi-harmonic method gets
it right.

## Test: bcc iron with spin-orbit coupling and magnetism

Fe (bcc, from a CIF) converted with **PBE + spin-orbit** and spin *auto* gives a non-collinear magnetic input
(`noncolin`, `lspinorb`, moment started along z). SCF on a 10×10×10 grid: 1.5 minutes. Total magnetisation
2.19 μB per atom (measured 2.22 μB, spin plus orbital), 2.27 μB inside the Fe sphere, along z; labelled
ferromagnetic. The non-collinear per-site output ("atom number … magnetization : mx my mz") is now read, so the
Magnetisation tile shows the site moment as for collinear runs.

Converted again with **Moment axis: x** (13×13×13 k-points at the default k-spacing), the site moment is read as
(2.39, 0, 0) μB. The same input along z gives (0, 0, 2.39) μB and the same total energy to 10⁻⁸ Ry: the magnetic
anisotropy of iron (about 1 μeV per atom) is far below what this k-grid and `conv_thr` resolve.

## Limitations

What is left is either outside what these QE programs calculate or simply not tested yet.

- **Testing so far:** silicon (semiconductor) and aluminium (metal) have been run end to end; both are built-in
  examples. α-quartz and LiF/NaF (NMR), wurtzite AlN (IR & Raman, convergence tests), diamond (UV-Vis, phonons),
  aluminium (UV-Vis of a metal), bcc iron (ferromagnet), NiO (antiferromagnet, DFT+U) and GaAs (spin-orbit) were run
  end to end from CIFs, and GaAs phonons (LO–TO) and the CH₄ molecule (IR & Raman) from input files (see above).
  Wurtzite BeO (phonons, thermodynamics, finite-difference Raman), bcc Fe with spin-orbit coupling (moments along z
  and x), NiO Hubbard U from hp.x (single and self-consistent) and silicon thermal expansion were added later. Space-group inputs, 2D k-paths and
  symmetry restoration after a relaxation were checked on Si, corundum, graphene and AlN. Other materials should work
  but are not yet tested; check the first results critically.
- **Large systems:** on a 4-core laptop, more than about 20–30 atoms or high cutoffs take from many minutes to hours
  (NiO+U with 4 atoms: about 2.5 hours for SCF, bands and DOS; a 28-atom PbAlBO₄ vc-relax at 50 Ry needs 35–45
  minutes per relaxation step). Memory is the other limit: Raman of a molecule in a 15 Å box at 100 Ry needed more
  than the 7.8 GB WSL had.
- **Molecules** (a box with vacuum on all sides): SCF, relaxation, IR and Raman work. Band structure and phonon
  dispersion are skipped automatically, with a message (they have no meaning for a molecule).
- **Metals need dense k-grids.** The aluminium example's 12×12×12 grid is deliberately not converged: the app warns
  that E_F moves by +130 meV on the denser NSCF grid and that the convergence tests did not converge.
- **DFT+U:** the converter's default U values are common literature values. **compute Hubbard U (hp.x)** replaces
  them with linear-response values (NiO: 5.62 eV instead of 6.2), but it is slow (2–3 hours per cycle for NiO on
  4 cores). By default it does one hp.x step from the input U; **cycles: until self-consistent** repeats SCF + hp.x
  until U changes by less than 0.1 eV. Collinear runs only, and the inter-site V is not computed. Starting hp.x
  from U ≈ 0 did not converge for NiO (GGA makes it nearly metallic), which is why the input U is the start.
- **Spin-orbit with magnetism:** tested on bcc Fe (moments along z and x). The direction is chosen in the CIF
  converter (**Moment axis**: z, x, y or [111]); the easy axis follows from comparing total energies of separate
  runs, which needs dense k-grids and tight convergence (the anisotropy of Fe is a few μeV). Non-collinear magnetic
  runs need smearing.
- **Space-group inputs with Wyckoff letters** are expanded for the preview by a 2-second pw.x run. This needs the
  pseudopotentials locally (uploaded or already in the library); otherwise the structure appears on the run page.
- **Relaxation:** a relaxation that does not converge within 100 steps is reported, and its last structure is used.
  Symmetry is restored only when the distortion is below about 10⁻³ Å, and not when atoms have fixed-position flags.
- **Phonons:**
  - **Physics not included:** no anharmonic effects or phonon lifetimes (these need third-order force constants,
    outside ph.x). Thermal expansion is available in the quasi-harmonic approximation (tick **+ thermal
    expansion**), with an isotropic cell scaling, so the different expansion along a and c of non-cubic crystals is
    not resolved. Tested on silicon (see above), including its negative expansion below 140 K.
  - **LO–TO** splitting is included for insulators only; metals have none, as expected physically.
  - **Inputs:** phonons need a relaxed structure (zero forces) and tight convergence; the app runs its own SCF with
    `conv_thr` ≤ 1e-12. Choose **relax first: vc-relax** (or give an input that is already relaxed with the same
    pseudopotentials and cutoff).
  - **Testing:** silicon, diamond (from a CIF) and GaAs (see above).
- **IR & Raman:**
  - **Insulators only** (`occupations = 'fixed'`), because ph.x computes ε∞ and Born charges only for them.
  - **Raman** comes from ph.x only for LDA with norm-conserving pseudopotentials; otherwise it is computed by finite
    differences of ε∞, which costs two extra SCF + ε∞ runs per optical mode (BeO: 20 minutes for 9 modes).
  - **Spectra:** harmonic, at Γ only, with no two-phonon or anharmonic features.
  - **Testing:** done with GaAs (TO 258 / LO 274 cm⁻¹ in LDA vs 268 / 292 measured), wurtzite AlN from a CIF
    (within 1–2% of measured) and the CH₄ molecule (see above).
  - **Relax first:** choose **relax first: vc-relax**; at the experimental lattice frequencies can be off by 10%.
- **UV-Vis:**
  - **Approximation:** independent-particle, so no excitons and no local-field effects. These need the
    Bethe–Salpeter equation (e.g. Yambo), which is outside QE; they matter most for wide-gap insulators.
  - **Band gaps:** LDA/GGA red-shift the absorption edge; use the scissor shift.
  - **Requirements:** norm-conserving pseudopotentials and QE's HDF5 wavefunctions (the conda-forge build has them).
  - **Nonlocal term:** included for norm-conserving UPF files, but not for non-collinear (spin-orbit) runs.
  - **Why not epsilon.x:** QE's own `epsilon.x` is not used; in this build it gives k-grid-dependent spectra that are
    several times too large.
  - **Metals:** the Drude damping is not calculated (it equals the broadening; computing it needs electron–phonon
    scattering), so visible absorption and n of metals are only qualitative; the plasma edge and ε₁ are more
    reliable. Tested with aluminium.
  - **Spin-polarised** UV-Vis is untested.
- **NMR:**
  - **Insulators only** (`occupations = 'fixed'`). Knight shifts of metals are not calculated; NMR of magnetic systems is untested.
  - **Pseudopotentials:** they must carry GIPAW data. PSlibrary **PAW** files work. PSlibrary ultrasoft files contain
    GIPAW sections with zero radii that `gipaw.x` rejects, and norm-conserving `pz-vbc`/`bhs` files have none.
  - **Automatic swap for the NMR steps:** a file without GIPAW data is replaced, for the NMR SCF and `gipaw.x` only,
    by the PSlibrary PAW file of the same element and functional, and the cutoffs are raised to its suggested
    minimum if needed. All other steps (e.g. ph.x Raman, which needs LDA norm-conserving files) keep your files, so
    one run can give both Raman and NMR. The QE library has no GIPAW-ready LDA PAW files for many elements (Si, for
    one); the NMR steps then use PBE PAW files for every element, on the structure from the earlier steps, and the
    log says so. Tested on silicon with `Si.pz-vbc.UPF`: σ(²⁹Si) = 420.3 ppm with `Si.pbe-n-kjpaw_psl.1.0.0.UPF`.
  - **Accuracy:** chemical shifts are only as good as the reference. Use a reference computed with the same
    pseudopotentials, cutoff and k-grid. Tested: 3C-SiC ¹³C δ = 20.2 ppm with diamond as reference, vs 18.4 measured;
    α-quartz ²⁹Si σ = 436.5 ppm (but δ ≈ −91 vs −107.4 ppm when SiC is used as the reference); NaF ¹⁹F δ = −228.0
    vs −224.2 ppm with LiF as the reference.
  - **Solver fallback:** if gipaw.x stops with "S matrix not positive definite", it is rerun automatically with the
    CG solver, which takes several times longer (NaF: 13 instead of about 3 minutes).
  - **Build patches:** `build_gipaw.sh` fixes three malformed Fortran format strings in QE-GIPAW 7.6 that make recent
    gfortran stop at the end of a run.
- **Other QE programs** (`cp.x` molecular dynamics, `neb.x` reaction paths, `pp.x` charge densities, …) are not
  supported; they need different workflows and plots.

See [qe_studio/README.md](qe_studio/README.md) for how the app works.
