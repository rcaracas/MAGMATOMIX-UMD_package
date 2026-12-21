# CLAUDE.md

Guidance for Claude Code in this repository. This file holds the essentials only. The full record of every script — methods, faults found in former versions, checks with their numbers, the real runs used — is in `documentation/development-notes.md`: **before changing a script, read its entry there** (`grep -n '<script name>' documentation/development-notes.md`), and add what you find to that file, not here. The notes are internal: the file is excluded from git (`.git/info/exclude`) and is **never committed or distributed**.

## Project overview

UMD (Universal Molecular Dynamics; MAGMATOMIX/UMD in titles) is a Python package for post-processing ab initio and classical molecular dynamics runs. Everything works around one ASCII format, `<base>.umd.dat`: parsers write it from the outputs of VASP, ABINIT, CP2K, CASTEP, QBox, LAMMPS; analysis scripts read it and write `<base>.<kind>.dat` next to it. Current release: 3.5.10 (2026-12-21). The package stays independent of the simulation codes (parsers read their output files, no libraries of theirs).

## Building and running

- Dependencies: python3, numpy, scipy, matplotlib (`netCDF4` or `h5py` only for netCDF-4 ABINIT history files). No installation: scripts are run directly.
- The four C libraries (`c_UMDprocess`, `c_bonds_full`, `c_clusters`, `c_gofr`, loaded by `ctypes` from the folder of the scripts) must be compiled first: `python3 src/compile_libraries.py` (`.dylib`/`.so`/`.dll`; `c_UMDprocess` and `c_gofr` with `-O2`). By hand on macOS: `gcc -O2 -dynamiclib -o c_UMDprocess.dylib c_UMDprocess.c`, etc. (`README.txt`).
- Scripts are standalone: `python3 src/<script>.py -f <file.umd.dat> [options]`, `-h` for the options. `-f all` = every UMD file of the folder (`run_on_all`). Runs kept as `.umd.dat.gz` are read directly (`umd_input`).
- Usual options: `-i` first snapshot, `-s` sampling — except `averages.py`, where both mean snapshots to skip; `-v` plot window.

## Architecture

### Core libraries
- `crystallography.py` — `Atom` and `Lattice` (cell, atoms, thermodynamic scalars), `Elements2rest()` (name, symbol, Z, mass), `Elements2charge()` (formal charge), coordinate conversions: xcart = xred @ rprimd with rprimd rows a, b, c; `makegprimd` = inverse(rprimd) transposed.
- `umd_processes_fast.py` — the I/O layer and the shared helpers:
  - reading: `Crystallization` (header, first cell), `count_snapshots` (complete snapshots only), `read_cells`, `read_values` (C reader `umd_read`, one pass), `index_snapshots` + `read_atoms_at` (byte offsets, for batches), `read_snapshots` (line by line, any file size), `read_bonds`;
  - parallel work: `batch_ranges` (batches of `BATCH_BYTES` = 64 MB of input) and `ordered_map` (process pool, results in task order). Use processes, never threads around the C reader (slow on macOS);
  - writing: `print_header(…,origin)`, `print_snapshots`, `write_poscar`/`read_poscar` (the only POSCAR routines), `xyz_frame`, `copyhead`;
  - compressed runs: `umd_input`, `real_path` (every open, existence check and `getsize` of a UMD file goes through it), `source_path`, `umd_files`, `release_inputs`. The temporary file goes to the system temp folder, never next to the run;
  - scripts: `headerumd` (banner with the version), `missing_umd`, `run_on_all`, `remove_former_outputs`/`finish_outputs` (rule of the outputs, below), `page_buttons` (figure windows), `RUN_OUTPUTS`/`FOLDER_OUTPUTS`/`RUN_FOLDERS`/`umd_outputs` (the list of every output of the package, used by `umd_clean.py` and the workflow).
- Functions shared between scripts (changing one changes the others): `analyze_msd` (`calculation_diffusivities`, `default_window`, `linear_exponent`, `cage_warning`, `block_diffusivity_error`) ← `msd_umd`; (`calculation_diffusivities`, `diffusion_exponent`, `plot_fits`) ← `analyze_msd_clusters`; `msd_umd.msd_fft` ← `msd_clusters_umd`; `vibrations_umd` (`mean_error`, `vdos`, `acf_fft`, `taper_weights`, `write_columns`, the constants `KB`, `AMU_A2FS2`, `CM1`) ← `averages`, `vdos_thermo`, `rotations_umd`, `msrd_umd`, `build_umd`, `check_umd`, `umd2out`, `exchange_umd` and the ABINIT, CP2K, CASTEP, LAMMPS parsers; `averages` (`statistics`, `kinetic_included`) ← `check_umd`, `thermo_integration_umd`, `umd2out`, `composition_umd`; `vibrations_umd` (`mean_error`, `read_temperatures`, `write_columns`, `read_table`) ← `sites_umd`; `vdos_thermo` (`two_phase`, `weights`, `integrate`) and `analyze_gofr.first_shell` ← `rotations_umd`; `rotations_umd` (`kabsch`, `block_error`, `clip_segments`) ← `msrd_umd`; `exchange_umd.split` ← `lifetimes`; `CP2KParser` (`element_of`, `write_snapshot`) ← `CastepParser`.

### UMD file format
Human-readable ASCII: a header, then per snapshot the fields (`timestep`, `time`, `InternalEnergy`, `Enthalpy`, `Temperature`, `Pressure`, `StressTensor`, `acell`, `rprimd`, …) and one line per atom (reduced, Cartesian, unwrapped positions, velocities, forces, charge, magnetization).

**Rule: no update or new feature may change the format in a way that breaks the reading of UMD files, by the current or by former versions of the package.** New information goes into new lines that every reader skips: never the first line (old readers take it as `natom`), never between the `atoms:` line and the atom lines, and with no field name as a separate word (`averages.py` greps the fields anywhere in the file). Test the old readers on new files.

The header ends with `origin <code> : <sentence>`; bonding files made with `-i` carry `first_snapshot i : …`.

### Conventions of the UMD fields (all parsers)
- Units: fs, Å, Å/fs, eV, eV/Å, GPa, K. `timestep` = time between written snapshots (`-s` × the MD step).
- `InternalEnergy` = potential + kinetic energy of the ions; `TotalElectronicEnergy` = the potential (free) energy the forces derive from (VASP TOTEN/SCALEE); `ElectronicEntropy` = T S of the electrons (0 when the code does not give it); `EnergyWithDrift` = the conserved quantity; `Enthalpy` = InternalEnergy + P V (0 without stress; 0 in every file of `VaspParser.py` up to 3.5.4).
- `StressTensor`: positive in compression, kinetic part included, order xx yy zz xy yz zx. Missing stress or forces are written 0 with a warning (`check_umd.py` skips its checks, `viscosity_umd.py` refuses).
- Atoms grouped by element; `xred` wrapped into [0,1); the unwrapped positions followed at every MD step from `-i`, also the steps not written. With a changing cell: reduced moves × the cell of the frame, in the positions and in the velocities (all parsers; `VaspParser.py` and `repair_umd.py` since 3.5.5; tested on a synthetic OUTCAR and on an ice VII run of LAMMPS written as an OUTCAR).

### Parsers
| Script | Input | To know |
|---|---|---|
| `VaspParser.py` | OUTCAR | on-the-fly ML steps print the positions twice; runs without stress (ISIF 0), VASP 5, several runs in one file with other POTIM |
| `AbinitParser.py` | `_HIST.nc` (netCDF), or text output of 6.4.1 | in both, the velocities and kinetic energy are one record off the positions (`velocity_shift` measures it per file); sigma of ABINIT is positive in tension, without kinetic part |
| `CP2KParser.py` | `-pos`, `-vel`, `-frc` xyz, `.ener`, `.stress`, `.cell` | files matched by MD step; no cell in the xyz files (`-c`); restarts append: last branch kept |
| `CastepParser.py` | `<seed>.md` (also `.gz`) | atomic units; S = static stress, negative in compression; masses fitted from the kinetic energy |
| `LAMMPSParser2umd.py` | dump custom/atom or xyz, log, `-a` stress file | thermo rows matched to frames by step; `units metal`/`real`; any box |
| `QBoxParser.py` | QBox XML | **not cleaned, not tested** (no real output): own old `print_header`, calls an undefined `umd.headerumd()` |

Every parser was checked against an independent script reading the raw file; details, measured traps and the real runs are in the development notes.

### Analysis scripts (`*` = advanced, not in the workflow)
Structure:
- `gofr_umd.py` — g(r) and running coordination of all pairs, any cell, the cell of each snapshot (`c_gofr`). `-c`/`-a` select elements → `<base>.<central>-<adjacent>.gofr.dat`.
- `analyze_gofr.py` — first maximum, first minimum, coordination, mean distance per pair; automatic, `-v` to correct by clicks. Writes `<base>.maximum_bonds.inp` (first minima = bond cutoffs), `.average_bonds.inp` (first maxima), `.coordinations.inp` (`A B value`), `gofrs_summary.txt`.
- `bonding_umd.py` — bonds of every snapshot from cutoffs (`-c` file or `-l` length), `c_bonds_full` → `<base>.bonding.dat`.
- `speciation_and_angles.py` — clusters (`c_clusters`; `-r 1` polyhedra, `-r 0`* polymerization), angles `-t 1`, bond lifetimes `-l 1` → `.r<r>.popul.dat`, `.stat.dat`, `.step.dat`, `.angles.dat`, `.bondslives.dat`.
- `lifetimes.py` — plots of the lifetimes of the species of r1 popul files (`-l`: liquid and vapor).
- `rotations_umd.py`* — orientations of molecular units: pair and time correlations, maps, 2PT entropy of molecules (volume of a unit: the cell per unit when the units fill it, else the Voronoi cells of its atoms; `-V`, `-M`) → `<base>.<unit>.rot.*.dat`.
- `composition_umd.py` — compositional fluctuations on a grid of sub-cells, voids, regions followed in time → folder `<base>.comp.<na>x<nb>x<nc>/`.
- `exchange_umd.py` — exchange of atoms between a condensed phase and the gas (interface from a smoothed density, gas pressure, molecules), `-c` two condensed phases, `-P -S -l`* liquid/vapor speciation → folder `<base>.exchange*/`.
- `stat-concentrate.py`* — concentrates the `*.r0.stat.dat` of independent runs; the output name records the options (keep it).

Transport:
- `msd_umd.py` — MSD per element or atom (FFT, all origins), D fitted from the end of the cage regime to 4 times its start (both scripts, same windows; by hand `-b -e`, `analyze_msd.py -s -e -v`), errors from blocks (per element, as many as reach the window); `-a` axes or tensor → `.msd.dat`, `.msd.blocks.dat`, `.diffusion.dat`, `.diffusion.tensor.dat`. `analyze_msd.py` refits all `*.msd.dat` below a folder → `diffusivities.txt`.
- `msd_clusters_umd.py`*, `analyze_msd_clusters.py`* — MSD of the centres of mass of the clusters of a popul file.
- `msrd_umd.py`* — mean square relative displacements of the bonds of polyhedra, lab and body frames → `<base>.<unit>.msrd*.dat`.
- `sites_umd.py`* — interstitial atoms of a solid (`-m H`): sites on the mean lattice (`-k bond`, `atom`, `void`), stays and jumps (shortest stay `-d`), trapping by an impurity (`-t N`: residence time, free energy per shell), opening of the lattice around the atom → folder `<base>.sites.<kind>.<mobile>-<trap>/`.
- `viscosity_umd.py` — Green–Kubo shear viscosity from the stress tensor → `.stress.scf.dat`, `.visc.dat`.
- `vibrations_umd.py` — VACF, vDOS with errors, D (Green–Kubo) → `.vels.scf.dat`, `.vibr.dat` (read by `vdos_thermo.py`: keep its format), `.vibr.err.dat`, `.vibr.axes.dat`, `.vacf.diffusion.dat`.

Thermodynamics:
- `averages.py` — means of any field. The default line `file #PstdTstdEstd nsteps P stdev_P T stdev_T E stdev_E` may be parsed downstream: keep it stable. `-a` → `fullthermo.dat` (density, P, T, E, Cv with errors).
- `vdos_thermo.py` — harmonic thermodynamics and quantum corrections from the vDOS, 2PT entropy of liquids (in a mixture each element has the density of the volume of its atoms: mean Voronoi cell by default, `-V equal`, `cell` as up to 3.5.8, or given, `-R` radii; its gas-like atoms move in the whole cell; `-M` mixing: gas, none, cations (Temkin), all) → `.vdos.thermo.dat`, `.2pt.dat`.
- `thermo_integration_umd.py` — free energy and entropy by thermodynamic integration over λ runs → `thermo_integration.dat`.

Utilities:
- `check_umd.py` — 14 quality checks of a run (times, unwrapping, jumps, energy drift, time step, momentum, forces, drifts, kinetic T, cell, stress, core overlap, electronic entropy, charges) → `<base>.check.dat`.
- `umd2out.py` — to extended XYZ, POSCAR, LAMMPS data and dump, DeepMD sets. `build_umd.py` — new structures (supercell, shuffle, insert, scale, density, vacuum, replace, remove) and `--extract` of atoms. `repair_umd.py` — recomputes the velocities, unwrapped positions and reduced coordinates of UMD files written by an older `VaspParser.py`.
- `umd_workflow.py` — runs the basic analyses (`check`, then `-g` structure, `-t` transport, `-d` thermodynamics) on UMD files, each script in its own process; `umd_workflow.done` records the steps, `umd_workflow.summary.dat` the results.
- `umd_clean.py` — lists (or moves, deletes) the outputs of the package in a folder, from `umd_outputs`; never a UMD file.

Statistics used everywhere: errors of means from the integrated autocorrelation time (`mean_error`, `statistics`); errors of D and of the viscosity from blocks; never the error of a linear regression (~200× too small).

### Validation suite (`validation/`)
`python3 validation/run_validation.py -c <cases>` runs the cases of `cases.py` in fresh folders of `validation/runs/` with links to `data/`, and compares key numbers (`probes.py`, readers independent of `src/`) and checksums with `reference/<case>.json`. Status OK, CHANGED (last digit), FAIL, CRASH, NEW. `syn_*` cases use `synthetic.py` (files with exact known answers; they run on GitHub without `data/`); `--full` adds the largest files; `--update` rewrites the references. 73 cases.

## Working conventions

- **One script at a time**: propose, the user approves, rewrite and test, report. **Commit and push only when the user asks.** Commit messages end with `Co-Authored-By: Claude Code (models Opus 5.5 and Fable 5.2) <noreply@anthropic.com>` (the push prints a "Bypassed rule violations" notice: fine).
- **Tests** run in the session scratchpad, one fresh, uniquely named folder per test case, with links (`ln -s`) to the inputs of `data/`. **Never `rm -rf *` or any wildcard delete**, also not in scratch folders: delete only named files, after checking them. Most scripts write next to their input: never run them on `data/` directly.
- **Check against the previous version**: `git show HEAD:src/<file>` into a scratch folder (compile its C libraries there), old and new on the same inputs, outputs byte-identical or every difference explained. **If the scratch folder holds symlinks to `src/`, remove the link (`test -L`, then `rm` of that one name) before writing the old file there**: `git show … > link` writes through the link into `src/`. Physics is checked on synthetic data with known answers where possible, parsers against an independent reading of the raw file.
- **Validation**: after a change, run the cases it touches; all before a release; `--update` only when the change of results is understood and wanted (references committed with it).
- **Rule of the outputs**: a script run again removes the outputs of its former run on the same input that it does not write again (`remove_former_outputs` before the first output is written, `finish_outputs` at the end; kept when the script stops before its end, on an exception or through `sys.exit` — so a script that ends a complete run with `sys.exit` must call `finish_outputs()` first). Named files only, never a broader pattern: files the script does not write must survive. A file written again is overwritten in place, never deleted and created anew (the user's data are in Proton Drive, which turns delete-then-write into conflict copies). `build_umd.py` keeps its former builds.
- **Keep `RUN_OUTPUTS`/`FOLDER_OUTPUTS`/`RUN_FOLDERS` in step** when the outputs of a script change (`umd_clean.py` depends on them).
- **Basic and advanced**: `umd_workflow.py` runs the basic analyses only. A new specialized script goes in as advanced (dashed in the flowchart, `advanced` in the README and the quick help) unless the user decides otherwise.
- **Windows of figures**: buttons through `page_buttons` (Done on a single or last page, Previous/Next, no wrap-around); never in saved figures.
- **Portability**: macOS, Linux, native Windows (CI on the three, `.github/workflows/tests.yml`, runs the `syn_*` cases). Paths with `os.path`; keep the fast Unix paths (grep) with a Python fallback; C `long` is 32 bits on Windows.
- **Scale**: the aim is systems up to 10⁹ atoms: batch by bytes, stream, O(N) (plan in `ROADMAP`).
- **Never distribute OUTCARs or other outputs of VASP** (copyright), nor `data/castep-CaNi/` without the permission of its authors: public example data are UMD files only. `data/` is not tracked by git.
- The GUI is set aside in `gui/` (not maintained, not tested): do not keep odd interfaces for it.

## Documentation to keep in step

- At a release: the version in `HEADER` and in `umd_processes_fast.headerumd`; the changelog of `README` (changes not yet released go in a "Since v X (not yet released)" section); `README.md`, `WINDOWS.md`, `ROADMAP`; `documentation/website/umd-package.html`; `examples/README.md` (expected numbers of the tutorial).
- When a script, option or output changes: the components list of `README`, the flowchart (`documentation/make_flowchart.py` → SVG, PDF and PNG by headless Chrome), `documentation/umd-quick-help.html` → PDF, the graphical abstract (`make_graphical_abstract.py`: version, codes, cases).
- `documentation/development-notes.md` is internal, never committed. `documentation/paper/` (LaTeX draft, describes 3.5.10) is **not committed** until the user says so; its corrections table lists the errors of former versions.
- The commands for rendering the figures (headless Chrome, page sizes) are in the development notes.

## Status and open items (2026-12-21)

- All scripts are cleaned but `QBoxParser.py` (needs real QBox output).
- Real files still wanted: ABINIT history files of an NPT run, of several elements, of other ionmov; a CASTEP NPT run, a non-orthogonal cell, a `.castep` output; a complete CP2K set (cell file, input, restart); a VASP 5 OUTCAR; a VASP NPT run (unwrapping corrected, checked on synthetic data only); thermodynamic-integration OUTCARs at λ < 1 (is TOTEN scaled by SCALEE?).
- Not in step with 3.5.10: the webpage (its text is, to be pasted into WordPress by the user), the graphical abstract (drawn for 3.5, 60 cases). The paper describes 3.5.10 since 2026-12-21.
- Next: large systems, releases 3.6–3.10 (`ROADMAP`); a Quantum ESPRESSO parser is planned there.
