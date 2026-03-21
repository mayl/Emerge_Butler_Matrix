"""Introspect modal port and scalar grid to find the Z0 accessor."""

import emerge as em
import numpy as np
from butler_params import f0, Z0, mm, make_pcb, quarter_wave_em, w50_em

L = quarter_wave_em
w = w50_em
freqs = np.array([f0])

sim = em.Simulation('MeshSmoothnessTest')
sim.reset(geometry=True, physics=True, mesh=True)

pcb = make_pcb()
(
    pcb.new(0.0, 0, w, direction=(1, 0))
       .store('p1')
       .straight(L)
       .store('p2')
)
trace_geo = pcb.compile_paths(merge=True)
margin_y = max(8, int(2 * w) + 3)
pcb.determine_bounds(leftmargin=2, rightmargin=2, topmargin=margin_y, bottommargin=margin_y)
ground_plane = pcb.plane(z=pcb.z(0))
pcb.generate_pcb()
pcb.generate_air(height=10)

face_p1 = pcb.modal_port('p1', height=10)
face_p2 = pcb.modal_port('p2', height=10)

sim.commit_geometry()
sim.set_solver(em.EMSolver.UMFPACK)

p1 = sim.mw.bc.ModalPort(face_p1, 1, modetype='TEM')
p1.set_terminals(positive=trace_geo, negative=ground_plane)
p2 = sim.mw.bc.ModalPort(face_p2, 2, modetype='TEM')
p2.set_terminals(positive=trace_geo, negative=ground_plane)

sim.mw.set_frequency(freqs)
# Coarse mesh — just want introspection output fast
sim.mesher.set_boundary_size(trace_geo, w * mm, growth_rate=5)
sim.generate_mesh()

print("\n=== modal_analysis() introspection ===")
ma = sim.mw.modal_analysis(p1)
print(f"type(ma)  = {type(ma)}")
print(f"dir(ma)   = {[x for x in dir(ma) if not x.startswith('__')]}")
for attr in ('Z0', 'impedance', 'port_impedance', 'Zc', 'characteristic_impedance'):
    try:
        print(f"ma.{attr} = {getattr(ma, attr)}")
    except AttributeError:
        pass

print("\n=== p1 port object introspection ===")
print(f"dir(p1)   = {[x for x in dir(p1) if not x.startswith('__')]}")
for attr in ('Z0', 'impedance', 'Zc'):
    try:
        print(f"p1.{attr} = {getattr(p1, attr)}")
    except AttributeError:
        pass

data = sim.mw.run_sweep()
gridded = data.scalar.slice_set(-1).grid

print("\n=== scalar grid introspection ===")
print(f"dir(gridded) = {[x for x in dir(gridded) if not x.startswith('__')]}")
for attr in ('Z0', 'Z', 'port_impedance', 'impedance'):
    try:
        val = getattr(gridded, attr)
        print(f"gridded.{attr} = {val}")
    except AttributeError:
        pass
    try:
        print(f"gridded.{attr}(1) = {getattr(gridded, attr)(1)}")
    except Exception:
        pass

s11 = gridded.S(1, 1).item()
s21 = gridded.S(2, 1).item()
print(f"\nS11 = {s11:.6f}  |S11| = {abs(s11):.6f}")
print(f"S21 = {s21:.6f}  |S21| = {abs(s21):.6f}")
zc_formula = (Z0 * np.sqrt(((1 + s11)**2 - s21**2) / ((1 - s11)**2 - s21**2))).real
print(f"Zc (S-param formula) = {zc_formula:.3f} ohm")
