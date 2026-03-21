# -----------------------------------------------------------------------------
# Step 1c: 50-ohm Microstrip — Optimise length for exact -90 deg at f0
#
# Uses EMerge's built-in optimizer to tune L_quarter so that arg(S21) = -90 deg
# at f0. Geometry is rebuilt each iteration; the optimizer minimises |phase + 90|.
# -----------------------------------------------------------------------------

import argparse
import emerge as em
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from butler_params import (
    f0, f_start, f_stop, Nfreq,
    Z0, mm, make_pcb, quarter_wave_em, w50_em,
)

parser = argparse.ArgumentParser()
parser.add_argument('--optimize-length', action='store_true', help='Optimise L_quarter for -90 deg phase at f0')
parser.add_argument('--optimize-width', nargs='?', const=True, default=None, metavar='Z0', type=float, help='Optimise trace width for target Z0 (default: 50 ohms)')
parser.add_argument('--w-init', type=float, default=None, metavar='MM', help='Starting trace width for --optimize-width (mm, default: analytic w50)')
parser.add_argument('--short-p2', action='store_true', help='Apply PEC short circuit to port 2 face (1-port sim)')
parser.add_argument('--show-mesh', action='store_true', help='Generate and display mesh for default geometry then exit')
parser.add_argument('--amr', action='store_true', help='Use adaptive mesh refinement instead of a fixed mesh')
parser.add_argument('--opt-steps', type=int, default=20, metavar='N', help='Number of optimizer iterations (default: 20)')
args = parser.parse_args()

# ---------------------------------------------------------------------------
# Setup — trace width and frequency grid
# ---------------------------------------------------------------------------
_pcb0 = make_pcb()
w50 = _pcb0.calc.z0(Z0, layer=-1)       # trace width in PCB units (mm)

freqs     = np.linspace(f_start, f_stop, Nfreq)
freqs_GHz = freqs / 1e9
idx_f0    = np.argmin(np.abs(freqs - f0))

# ---------------------------------------------------------------------------
# Simulation object (must be created before any geometry)
# ---------------------------------------------------------------------------
model = em.Simulation('Microstrip50ohm_opt')


def build_and_run(L, w, run_freqs, short_p2=False, sim=None, amr=args.amr, _sim_name='Microstrip50ohm'):
    """Build geometry for trace width w (mm) and length L (mm), run at run_freqs (Hz array).

    If sim is None a fresh em.Simulation is created internally (use for scipy loops).
    Pass the shared model object when using model.opt (EMerge optimizer).
    """
    if sim is None:
        sim = em.Simulation(_sim_name)
    else:
        sim.reset(geometry=True, physics=True, mesh=True)
    pcb = make_pcb()
    (
        pcb.new(0.0, 0, w, direction=(1, 0))
           .store('p1')
           .straight(L)
           .store('p2')
    )
    trace_geo = pcb.compile_paths(merge=True)
    margin_y = max(8, int(2 * w) + 3)  # must be > 2*w to avoid degenerate fragment faces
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

    if short_p2:
        sim.mw.bc.PEC(face_p2)
    else:
        p2 = sim.mw.bc.ModalPort(face_p2, 2, modetype='TEM')
        p2.set_terminals(positive=trace_geo, negative=ground_plane)

    sim.mw.set_frequency(run_freqs)

    sim.mesher.set_boundary_size(trace_geo, (w / 4) * mm, growth_rate=3)

    sim.generate_mesh()
    if amr:
        # _reset_mesh() is called inside adaptive_mesh_refinement() just before each
        # internal generate_mesh(True).  Something during _run_adaptive_mesh() clears
        # _CALC_INTERFACE._ifobj (EMerge's geometry interface singleton), so we patch
        # _reset_mesh to re-sign-on the sim state afterwards, restoring _ifobj before
        # the next generate_mesh(True) call.
        _orig_reset_mesh = sim._reset_mesh
        def _reset_mesh_and_sign_on():
            _orig_reset_mesh()
            sim.state.sign_on()
        sim._reset_mesh = _reset_mesh_and_sign_on
        try:
            sim.adaptive_mesh_refinement()
        finally:
            sim._reset_mesh = _orig_reset_mesh
    data = sim.mw.run_sweep()
    return data, trace_geo, ground_plane


if args.optimize_length:
    L_quarter_init = _pcb0.calc.microstrip.quarter_wave(f0)
    print(f"Optimising L_quarter (initial={L_quarter_init:.4f} mm, target: arg(S21)=-90 deg at {f0/1e9:.2f} GHz)")

    model.opt.add_param('L_quarter', L_quarter_init, (L_quarter_init * 0.75, L_quarter_init * 1.25))
    model.opt.method = 'Powell'

    for (L_quarter,) in model.opt.run(args.opt_steps):
        data, trace_geo, ground_plane = build_and_run(L_quarter, w50, freqs, short_p2=args.short_p2, sim=model)
        gridded  = data.scalar.slice_set(-Nfreq).grid
        phase    = np.angle(gridded.S(2, 1)[idx_f0], deg=True)
        phase_err = (phase + 90.0) ** 2
        print(f"  L={L_quarter:.4f} mm  →  arg(S21)={phase:.2f} deg  (err={abs(phase + 90.0):.2f} deg)")
        model.opt.update(phase_err)

elif args.optimize_width is not None:
    L_quarter = quarter_wave_em
    target_zc = float(args.optimize_width) if args.optimize_width != True else Z0
    w_init = args.w_init if args.w_init is not None else w50
    print(f"Optimising trace width for Z0={target_zc} ohm at {f0/1e9:.2f} GHz (initial={w_init:.4f} mm)")

    model.opt.add_param('w', w_init, (w_init * 0.5, w_init * 2.5))
    model.opt.method = 'COBYQA'

    freqs_opt = np.array([f0])
    best_w, best_err = w_init, float('inf')

    for (w,) in model.opt.run(args.opt_steps):
        data, trace_geo, ground_plane = build_and_run(L_quarter, w, freqs_opt, sim=model)
        gridded  = data.scalar.slice_set(-1).grid
        zc       = float(gridded.Z0.ravel()[0].real)   # port 1 modal Zc
        zc_err   = (zc - target_zc) ** 2
        if zc_err < best_err:
            best_w, best_err = w, zc_err
        print(f"  w={w:.4f} mm  →  Zc={zc:.3f} ohm  (err={abs(zc - target_zc):.3f} ohm)")
        model.opt.update(zc_err)

    # Final full sweep with best width found — fresh simulation to avoid stale geometry state
    w = best_w
    print(f"\nRunning full sweep with optimised w={w:.4f} mm ...")
    data, trace_geo, ground_plane = build_and_run(L_quarter, w, freqs, short_p2=args.short_p2, amr=args.amr)

elif args.show_mesh:
    L_quarter = quarter_wave_em
    w = w50
    print(f"Showing mesh for L_quarter={L_quarter:.4f} mm, w={w:.4f} mm")
    build_and_run(L_quarter, w, np.array([f0]), sim=model)
    model.view(plot_mesh=True, volume_mesh=False)
    import sys; sys.exit(0)

else:
    L_quarter = quarter_wave_em
    w = w50_em
    print(f"Using cached L_quarter = {L_quarter:.4f} mm, w = {w:.4f} mm" + (" [port 2 shorted]" if args.short_p2 else ""))
    data, trace_geo, ground_plane = build_and_run(L_quarter, w, freqs, short_p2=args.short_p2, sim=model, amr=args.amr)

# ---------------------------------------------------------------------------
# Post-processing — use the final run's data
# ---------------------------------------------------------------------------
gridded = data.scalar.slice_set(-Nfreq).grid
S11     = gridded.S(1, 1)
S11_dB  = 20 * np.log10(np.abs(S11))

S21     = gridded.S(2, 1) if not args.short_p2 else None
zc_meas = float(gridded.Z0.ravel()[0].real)   # port 1 modal Zc

print(f"\nResult at f0 = {f0/1e9:.2f} GHz:")
print(f"  L_quarter = {L_quarter:.4f} mm  |  w = {w:.4f} mm")
print(f"  S11       = {S11_dB[idx_f0]:.1f} dB")
print(f"  Zc (meas) = {zc_meas:.3f} ohm")

if not args.short_p2:
    S21_dB  = 20 * np.log10(np.abs(S21))
    S21_deg = np.angle(S21, deg=True)
    print(f"  S21       = {S21_dB[idx_f0]:.2f} dB")
    print(f"  arg(S21)  = {S21_deg[idx_f0]:.2f} deg  (target: -90 deg)")
else:
    S11_deg = np.angle(S11, deg=True)
    print(f"  arg(S11)  = {S11_deg[idx_f0]:.2f} deg")

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
fig = plt.figure(figsize=(12, 8))
gs  = gridspec.GridSpec(3, 2, figure=fig, wspace=0.35, hspace=0.45,
                        height_ratios=[3, 3, 1])
ax1 = fig.add_subplot(gs[0, 0])
ax2 = fig.add_subplot(gs[1, 0], sharex=ax1)
ax_s = fig.add_subplot(gs[0:2, 1], aspect='equal')
ax_t = fig.add_subplot(gs[2, :])

title_suffix = ' [P2 shorted]' if args.short_p2 else ' (optimised)'
ax1.plot(freqs_GHz, S11_dB, label='S11')
if not args.short_p2:
    ax1.plot(freqs_GHz, S21_dB, label='S21')
ax1.axvline(f0 / 1e9, color='k', linestyle='--', linewidth=0.8, label='f0')
ax1.set_ylabel('Magnitude (dB)')
ax1.set_ylim(-40, 2)
ax1.legend()
ax1.grid(True)
ax1.set_title(f'50-ohm Microstrip (L={L_quarter:.3f} mm){title_suffix}')

if args.short_p2:
    ax2.plot(freqs_GHz, S11_deg, color='tab:green', label='arg(S11)')
    ax2.axhline(0, color='gray', linestyle=':', linewidth=0.8, label='0°')
else:
    ax2.plot(freqs_GHz, S21_deg, color='tab:green', label='arg(S21)')
    ax2.axhline(-90, color='gray', linestyle=':', linewidth=0.8, label='-90°')
ax2.axvline(f0 / 1e9, color='k', linestyle='--', linewidth=0.8)
ax2.set_ylabel('Phase (deg)')
ax2.set_xlabel('Frequency (GHz)')
ax2.legend()
ax2.grid(True)

# --- Smith chart (S11) ---
theta   = np.linspace(0, 2 * np.pi, 300)
kw_grid = dict(color='#aaaaaa', linewidth=0.6)

ax_s.plot(np.cos(theta), np.sin(theta), 'k', linewidth=1.0)
ax_s.plot([-1, 1], [0, 0], **kw_grid)

for r in (0.5, 1.0, 2.0, 5.0):
    cx, rad = r / (1 + r), 1 / (1 + r)
    ax_s.plot(cx + rad * np.cos(theta), rad * np.sin(theta), **kw_grid)

for x in (0.5, 1.0, 2.0, 5.0):
    for sign in (1, -1):
        cx, cy, rad = 1.0, sign / x, 1 / x
        t = np.linspace(0, 2 * np.pi, 1000)
        px, py = cx + rad * np.cos(t), cy + rad * np.sin(t)
        mask = px ** 2 + py ** 2 <= 1.0 + 1e-6
        segs = np.where(np.diff(mask.astype(int)))[0]
        for seg in np.split(np.column_stack([px, py]), segs + 1):
            m = seg[:, 0] ** 2 + seg[:, 1] ** 2 <= 1.0 + 1e-6
            if m.any():
                ax_s.plot(seg[m, 0], seg[m, 1], **kw_grid)

sc = ax_s.scatter(S11.real, S11.imag, c=freqs_GHz, cmap='plasma', s=8, zorder=3, label='S11')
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

# --- Results table ---
if not args.short_p2:
    col_labels = ['f₀ (GHz)', 'L_quarter (mm)', 'w (mm)', 'S11 (dB)', 'Zc (Ω)', 'S21 (dB)', 'arg(S21) (°)']
    col_values = [
        f'{f0/1e9:.2f}',
        f'{L_quarter:.4f}',
        f'{w:.4f}',
        f'{S11_dB[idx_f0]:.1f}',
        f'{zc_meas:.3f}',
        f'{S21_dB[idx_f0]:.2f}',
        f'{S21_deg[idx_f0]:.2f}',
    ]
else:
    col_labels = ['f₀ (GHz)', 'L_quarter (mm)', 'w (mm)', 'S11 (dB)', 'Zc (Ω)', 'arg(S11) (°)']
    col_values = [
        f'{f0/1e9:.2f}',
        f'{L_quarter:.4f}',
        f'{w:.4f}',
        f'{S11_dB[idx_f0]:.1f}',
        f'{zc_meas:.3f}',
        f'{S11_deg[idx_f0]:.2f}',
    ]
ax_t.axis('off')
tbl = ax_t.table(cellText=[col_values], colLabels=col_labels, loc='center', cellLoc='center')
tbl.auto_set_font_size(False)
tbl.set_fontsize(9)
tbl.scale(1, 1.6)

plt.tight_layout()
plt.savefig('microstrip_sparams.png', dpi=150)
plt.show()

gridded.export_touchstone('microstrip_50ohm.s2p', Z0ref=50)
print("Saved: microstrip_50ohm.s2p, microstrip_sparams.png")
