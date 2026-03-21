import numpy as np

# --- Fundamental parameters (change these to rescale the design) ---
f0 = 2.4e9        # Center frequency (Hz)
c0 = 3e8          # Speed of light (m/s)
er = 4.4           # FR-4 relative permittivity
tan_d = 0.02       # FR-4 loss tangent
h = 1.6            # Substrate thickness (mm)
Z0 = 50.0          # Characteristic impedance (ohms)

# --- Derived quantities ---
mm = 0.001         # Unit conversion: millimeters to meters

Z0_branch = Z0 / np.sqrt(2)  # ~35.35 ohms (coupler branch impedance)

# Effective dielectric constant (microstrip approximation, for initial estimates)
# Use pcb.calc.z0() for exact trace widths during simulation
er_eff = (er + 1) / 2 + (er - 1) / 2 * (1 + 12 * h / 3.0) ** (-0.5)

lambda_0 = c0 / f0                       # Free-space wavelength (~125 mm)
lambda_g = lambda_0 / np.sqrt(er_eff)     # Guided wavelength (~71.5 mm)
quarter_wave = lambda_g / 4               # Quarter wavelength (~17.9 mm)

# EM-validated quarter-wave length (optimised in simulation.py to arg(S21)=-90 deg at f0)
# Trimmed from analytic 16.985 mm; accounts for end-effect fringing at port faces
quarter_wave_em = 15.905                  # mm (PCB units, for use in PCBNew routing)

# EM-validated 50-ohm trace width (optimised in simulation.py to Zc=50 ohm at f0)
# Analytic estimate was 2.965 mm; EM gives 2.7529 mm (Zc=50.00 ohm, S11=-28.1 dB, mesh=w/4)
w50_em = 2.7529                            # mm (PCB units, for use in PCBNew routing)

# --- Frequency sweep settings ---
f_start = 1.8e9
f_stop = 3.0e9
Nfreq = 41

# --- PCB settings ---
pcb_thickness = 1.54  # mm (for PCBNew; close to 1.6mm with copper layers)

def make_pcb():
    """Create a PCBNew substrate with standard FR-4 parameters.

    Must be called after em.Simulation() has been created.
    All PCBNew coordinates are in PCB units (raw mm numbers).
    """
    import emerge as em
    return em.geo.PCBNew(pcb_thickness, mm, material=em.lib.DIEL_FR4)
