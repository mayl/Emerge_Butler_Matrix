# EMerge User Manual v2.4 — Page Index

## Quick reference
| Topic | Pages |
|-------|-------|
| Quick start (WR90 waveguide example) | 16–18 |
| Step plan (recommended simulation order) | 20 |
| Constructive geometry (Box, etc.) | 26–29 |
| Boundary selection / object faces | 29–33 |
| Anchor points | 34–37 |
| Materials & priority | 40–42 |
| Simulation data / S-params | 44–47 |
| Parameter sweeps | 47–48 |
| Mesh generation & resolution | 49–50 |
| Boundary conditions overview | 51 |
| **Ports — Modal** | **55–57** |
| **Ports — Lumped** | **57** |
| Ports — User defined | 58 |
| Ports — Multi-mode sweep | 59–60 |
| Open boundaries / PML | 61–62 |
| Post-processing: S-params, fields | 63–71 |
| Far-field calculation | 72–74 |
| Exporting Touchstone (.sNp) | 75 |
| Design optimization | 79–80 |
| Adaptive mesh refinement | 81–82 |
| **PCB Design — basics, routing** | **84–85** |
| **PCB Design — compile, bounds, airbox** | **86** |
| **PCB Design — ports, vias, layers** | **87–88** |
| **PCB Design — calculators (z0, quarter_wave)** | **89** |
| Periodic cells | 90 |
| Polygons, extrusion, pipes | 91–93 |
| Custom geometry / Boolean ops | 94–97 |
| Custom solvers | 98–101 |
| Parallel computing & RAM | 102–108 |
| Troubleshooting & FAQ | 110–112 |
| PCB method reference (A.1) | 115–117 |

## Key API notes (from manual + source verification)

### PCBNew units
- `PCBNew(thickness, unit, material=...)` — `unit=mm=0.001` sets the coordinate system
- **All routing coords are in PCB units (raw mm numbers, e.g. `3.0` = 3 mm)**
- `pcb.calc.z0(Z0, layer=-1)` → trace width in PCB units
- `pcb.calc.microstrip.quarter_wave(f)` → quarter-wave length in PCB units
- `determine_bounds(leftmargin=2, ...)` → margins in PCB units
- `generate_air(height=10)` → height in PCB units (**NOT** `10*mm`)
- **Note:** manual example `generate_air(height=10*mm)` is misleading — passes 0.01 which would give 0.01 mm. Use raw numbers.

### Routing
- `pcb.new(x, y, width, direction=(1,0)).store('p1').straight(L).store('p2')`
- `.store('name')` saves current position for port retrieval later
- `pcb.modal_port('name')` → face → `model.mw.bc.ModalPort(face, N, modetype='TEM')`

### S-parameters and port impedance
- `fdata.scalar.grid.freq` — frequency array
- `fdata.scalar.grid.S(i,j)` — complex S-param array (normalised to modal port Zc — **not** a fixed reference)
- `fdata.scalar.grid.Z0` — **undocumented** per-port characteristic impedance; use `float(gridded.Z0.ravel()[0].real)` for port 1
- `fdata.scalar.grid.export_touchstone('file.s2p', Z0ref=50)`
- **Warning:** TEM modal ports self-normalise S-params to the actual trace Zc. Never extract Zc from S-parameters — S11 will always be ~0. Use `gridded.Z0` instead.

### Simulation order (p.20)
1. `em.Simulation(name)` — must be first (initializes Gmsh)
2. Build geometry
3. `model.commit_geometry()`
4. `model.mw.set_frequency_range(f_start, f_stop, N)` or `set_frequency(f)`
5. `model.generate_mesh()`
6. Define boundary conditions / ports
7. `data = model.mw.run_sweep()`
