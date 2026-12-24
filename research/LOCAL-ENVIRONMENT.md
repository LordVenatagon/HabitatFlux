# Local research environment assessment

Run this task on request from the HabitatFlux checkout on the user's workstation. Determine which modeling and simulation tasks Codex can actually run unattended. Read AGENTS.md, README.md, research/CONTEXT.md, research/reproduce.py and the source, notes and four CSVs in research/HF-R01/ first.

## Scope

Inspect and test only. Do not install, upgrade, download dependencies, enable features, change persistent settings, start inactive services, edit the checkout or publish machine details. Use a new temporary directory for probes and caches, remove only your own temporary files even on failure, and compare Git status before and after. Keep the report in chat. Do not print secrets, serial numbers, personal paths or full environment dumps.

Identify the execution context first (native Windows, WSL, container or remote). State what the current shell can observe. Never attribute a remote runner's hardware to the user's PC. If isolated, report the limitation and continue checks that are meaningful in that context.

## 1. Inventory

- Record OS and architecture, CPU model and physical/logical cores, total and available RAM, GPU and available VRAM information, and free space on workspace and temporary volumes. Note any observed resource limits.
- On Windows use read-only PowerShell queries such as Get-CimInstance, Get-PSDrive and Get-Command -All. Check installed application records and relevant standard installation directories if PATH lookup fails. Avoid broad disk scans. Distinguish missing, inaccessible and unverified.
- Identify Git, Python interpreters, virtual environments, pip, uv, C/C++ and Fortran compilers, CMake, WSL version and distributions, and Docker client and engine availability. Check for conflicting executable paths, Store aliases and mismatched Python packages. Match pip to the selected interpreter. Keep Windows and Linux findings separate. Do not trigger automatic interpreter downloads.

## 2. Reproduce the existing calculation first

From the repository root, use an installed Python 3.8+ interpreter. Substitute its actual executable if necessary.

```sh
python -B research/reproduce.py
```

Expect exit code 0 and four PASS lines for loads (5), sensitivity (9), tec (9) and recovery (4). No third-party packages are needed. Do not run hf_l0.py in the archive directory because it overwrites the reference CSVs. If blocked, report the exact failure, try another suitable installed interpreter and continue independent checks. Reproduction does not establish physical accuracy.

## 3. Test available capabilities

Use small, time-limited, offline probes with existing tools. Prefer native CLI or Python APIs. A version string or successful import alone is insufficient. Do not open interactive GUIs. Skip probes that would require persistent changes and explain why.

| Area | Candidates | Example evidence |
| --- | --- | --- |
| Mathematical modeling | NumPy, SciPy, SymPy | Compare a numerical cooling curve with exp(-t/tau) at one time constant. Check symbolic differentiation or fit a known synthetic time constant. |
| Data and plots | pandas, Matplotlib | Read loads.csv, check five rows and render a nonempty PNG with a headless backend. |
| Moist air | CoolProp, PsychroLib | Compute humidity ratio at 26 °C, 55% RH and 101325 Pa in SI units. Compare with R01 assumptions and explain discrepancies. |
| Dynamic systems | OpenModelica | Run a minimal first-order model with omc and parse its final value. |
| Geometry and meshing | FreeCAD, CadQuery, Gmsh | Create a box, verify volume, export geometry or count mesh elements. |
| Heat and airflow | Elmer FEM, OpenFOAM | Run a tiny installed conduction or flow example in a temporary copy. Check solver status, residuals and a physical result. |
| Visualization | ParaView, PyVista | Read a mesh, report bounds and test offscreen rendering where supported. |
| Optimization | Optuna, pymoo | Minimize a bounded quadratic with a fixed seed and small evaluation budget. Record best error. |

These are alternatives, not prerequisites. For each relevant tool record version, runtime, tested command, observed result and limits. Distinguish verified capabilities from inferred ones. Assess headless execution, parameter changes, batch runs, result parsing, plotting, failure and convergence detection, and optimization. Recommend an MCP integration only if a concrete gap remains after CLI and API evaluation.

## 4. Report in Chinese

Lead with whether Codex can run HF-R01 and start the dry empty-box HF-T02 model now. Include:

1. Hardware, execution context, likely bottlenecks and realistic simulation scale. Label estimates and avoid unsupported hard mesh limits.
2. A compact table of verified, partially working, unavailable and untested tools with evidence and blockers.
3. What Codex can automate today and what still needs a human, measurements or additional software.
4. Free, open-source recommendations grouped by needed now, later and unnecessary. Explain the benefit for the next experiment, installation route, estimated disk use, environment impact and uncertainty. Do not install anything.
5. One next action based on the results. Confirm cleanup and report any unexpected checkout changes without reverting user work.
