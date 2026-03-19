# -----------------------------------------------------------------------------
# Step 1: 50-ohm Microstrip Validation (EMergeHybrid-g5r / EMergeHybrid-41p)
#
# A straight quarter-wave microstrip through-line on FR-4 at 2.4 GHz.
# All dimensions derive from butler_params.py so the design rescales with f0.
#
# Expected results at f0:
#   |S11| << -20 dB  (well-matched input)
#   |S21| ~ 0 dB     (low-loss through)
#   arg(S21) ~ -90 deg (quarter-wave phase shift)
# -----------------------------------------------------------------------------

import emerge as em
import numpy as np
import matplotlib.pyplot as plt
from butler_params import (
    f0, f_start, f_stop, Nfreq,
    Z0, mm, make_pcb,
)

# ---------------------------------------------------------------------------
# Simulation object (must be created before any geometry)
# ---------------------------------------------------------------------------
model = em.Simulation('Microstrip50ohm')

# ---------------------------------------------------------------------------
# PCB substrate
# All PCBNew dimensions are in PCB units (raw mm numbers, e.g. 3.0 means 3 mm).
# pcb.calc returns PCB-unit values; butler_params metres must be divided by mm.
# ---------------------------------------------------------------------------
pcb = make_pcb()

# Trace width and quarter-wave length in PCB units (mm as raw numbers)
w50      = pcb.calc.z0(Z0, layer=-1)           # ~3.0  (mm)
L_quarter = pcb.calc.microstrip.quarter_wave(f0)  # ~17.9 (mm)

# ---------------------------------------------------------------------------
# Microstrip geometry: straight through-line, ports stored at both ends
# ---------------------------------------------------------------------------
(
    pcb.new(0.0, 0, w50, direction=(1, 0))
       .store('p1')
       .straight(L_quarter)
       .store('p2')
)

# ---------------------------------------------------------------------------
# Generate PCB solid and surrounding air box (10 mm headroom above trace)
# ---------------------------------------------------------------------------
trace_geo = pcb.compile_paths(merge=True)
pcb.determine_bounds(leftmargin=2, rightmargin=2, topmargin=8, bottommargin=8)
ground_plane = pcb.plane(z=pcb.z(0))   # full ground plane on bottom copper layer
pcb.generate_pcb()
pcb.generate_air(height=10)

# ---------------------------------------------------------------------------
# Ports — must be created before commit_geometry so they are meshed
# ---------------------------------------------------------------------------
face_p1 = pcb.modal_port('p1', height=10)
face_p2 = pcb.modal_port('p2', height=10)

# ---------------------------------------------------------------------------
# Simulate
# ---------------------------------------------------------------------------
model.commit_geometry()
model.set_solver(em.EMSolver.UMFPACK)

p1 = model.mw.bc.ModalPort(face_p1, 1, modetype='TEM')
p1.set_terminals(positive=trace_geo, negative=ground_plane)

p2 = model.mw.bc.ModalPort(face_p2, 2, modetype='TEM')
p2.set_terminals(positive=trace_geo, negative=ground_plane)

model.mw.set_frequency(np.linspace(f_start, f_stop, Nfreq))
model.generate_mesh()
data = model.mw.run_sweep()

# ---------------------------------------------------------------------------
# Post-processing
# ---------------------------------------------------------------------------
freqs = np.linspace(f_start, f_stop, Nfreq) / 1e9   # GHz

S11 = data.scalar.grid.S(1, 1)
S21 = data.scalar.grid.S(2, 1)

S11_dB = 20 * np.log10(np.abs(S11))
S21_dB = 20 * np.log10(np.abs(S21))
S21_deg = np.angle(S21, deg=True)

idx_f0 = np.argmin(np.abs(freqs - f0 / 1e9))
print(f"At f0 = {f0/1e9:.2f} GHz:")
print(f"  S11 = {S11_dB[idx_f0]:.1f} dB")
print(f"  S21 = {S21_dB[idx_f0]:.2f} dB")
print(f"  arg(S21) = {S21_deg[idx_f0]:.1f} deg")
print(f"  Trace width w50 = {w50:.3f} mm")
print(f"  Quarter-wave length = {L_quarter:.3f} mm")

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
import matplotlib.gridspec as gridspec

fig = plt.figure(figsize=(12, 6))
gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.35)
ax1 = fig.add_subplot(gs[0, 0])
ax2 = fig.add_subplot(gs[1, 0], sharex=ax1)
ax_s = fig.add_subplot(gs[:, 1], aspect='equal')

ax1.plot(freqs, S11_dB, label='S11')
ax1.plot(freqs, S21_dB, label='S21')
ax1.axvline(f0 / 1e9, color='k', linestyle='--', linewidth=0.8, label='f0')
ax1.set_ylabel('Magnitude (dB)')
ax1.set_ylim(-40, 2)
ax1.legend()
ax1.grid(True)
ax1.set_title('50-ohm Microstrip Through-Line')

ax2.plot(freqs, S21_deg, color='tab:green', label='arg(S21)')
ax2.axvline(f0 / 1e9, color='k', linestyle='--', linewidth=0.8)
ax2.axhline(-90, color='gray', linestyle=':', linewidth=0.8, label='-90°')
ax2.set_ylabel('Phase (deg)')
ax2.set_xlabel('Frequency (GHz)')
ax2.legend()
ax2.grid(True)

# --- Smith chart (S11) ---
theta = np.linspace(0, 2 * np.pi, 300)
kw_grid = dict(color='#aaaaaa', linewidth=0.6)

# Outer boundary and real axis
ax_s.plot(np.cos(theta), np.sin(theta), 'k', linewidth=1.0)
ax_s.axhline(0, xmin=0, xmax=1, **kw_grid)

# Constant-resistance circles: centre (r/(1+r), 0), radius 1/(1+r)
for r in (0.5, 1.0, 2.0, 5.0):
    cx, rad = r / (1 + r), 1 / (1 + r)
    ax_s.plot(cx + rad * np.cos(theta), rad * np.sin(theta), **kw_grid)

# Constant-reactance arcs: centre (1, 1/x), radius 1/|x|, clipped to unit circle
for x in (0.5, 1.0, 2.0, 5.0):
    for sign in (1, -1):
        cx, cy, rad = 1.0, sign / x, 1 / x
        t = np.linspace(0, 2 * np.pi, 1000)
        px, py = cx + rad * np.cos(t), cy + rad * np.sin(t)
        mask = px ** 2 + py ** 2 <= 1.0 + 1e-6
        segs = np.where(np.diff(mask.astype(int)))[0]
        segments = np.split(np.column_stack([px, py]), segs + 1)
        for seg in segments:
            m = seg[:, 0] ** 2 + seg[:, 1] ** 2 <= 1.0 + 1e-6
            if m.any():
                ax_s.plot(seg[m, 0], seg[m, 1], **kw_grid)

# S11 trace coloured by frequency
sc = ax_s.scatter(S11.real, S11.imag, c=freqs, cmap='plasma',
                  s=8, zorder=3, label='S11')
# Mark f0
ax_s.plot(S11[idx_f0].real, S11[idx_f0].imag, 'k*', markersize=9,
          zorder=4, label=f'f0 = {f0/1e9:.1f} GHz')
fig.colorbar(sc, ax=ax_s, label='Frequency (GHz)', fraction=0.046, pad=0.04)

ax_s.set_xlim(-1.15, 1.15)
ax_s.set_ylim(-1.15, 1.15)
ax_s.set_title('Smith Chart — S11')
ax_s.set_xlabel('Re(Γ)')
ax_s.set_ylabel('Im(Γ)')
ax_s.legend(fontsize=8, loc='lower right')
ax_s.set_axis_off()
ax_s.plot([-1, 1], [0, 0], **kw_grid)   # full real axis

plt.tight_layout()
plt.savefig('microstrip_sparams.png', dpi=150)
plt.show()

data.scalar.grid.export_touchstone('microstrip_50ohm.s2p', Z0ref=50)
print("Saved: microstrip_50ohm.s2p, microstrip_sparams.png")
