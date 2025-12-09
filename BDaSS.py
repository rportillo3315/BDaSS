import tkinter as tk
from tkinter import ttk
from tkinter import StringVar
import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

# ============================================================
# Model parameters (global constants)
# ============================================================

# Biodegradation parameters
K_MAX = 0.5        # 1/day, maximum biodegradation rate
Y_B = 0.67         # g biomass / g oil (dimensionless in mg/mg)
Y_O = 2.51         # g O2 / g oil (dimensionless in mg/mg)
K_DECAY = 0.05     # 1/day, microbial decay

# Oxygen parameters
O_SAT = 8.0        # mg/L, DO saturation
K_O = 1.0          # mg/L, half-saturation for oxygen limitation

# Nutrient limitation parameters
K_N = 0.05         # mg N/L, half-saturation
K_P = 0.005        # mg P/L, half-saturation

# Hypoxia threshold (for the guideline line)
HYPOXIA_THRESHOLD = 2.0  # mg/L


# ============================================================
# Model functions
# ============================================================

def limitation_functions(N, P, O):
    """Compute limitation factors f_N, f_P, f_O and combined f_NP."""
    f_N = N / (K_N + N) if N > 0 else 0.0
    f_P = P / (K_P + P) if P > 0 else 0.0
    f_O = O / (K_O + O) if O > 0 else 0.0
    f_NP = min(f_N, f_P)  # Liebig's law of the minimum
    return f_N, f_P, f_O, f_NP


def rhs(t, state, N, P, k_reaer):
    """
    Right-hand side of the ODE system.

    state = [S, B, O]
    N, P are treated as constant environmental levels.
    k_reaer is the reaeration rate (1/day).
    """
    S, B, O = state

    f_N, f_P, f_O, f_NP = limitation_functions(N, P, O)

    # Degradation rate (positive number)
    rate_deg = K_MAX * f_NP * f_O * S

    # dS/dt: oil degradation
    dSdt = -rate_deg

    # dB/dt: biomass growth from degradation - decay
    dBdt = Y_B * rate_deg - K_DECAY * B

    # dO/dt: oxygen consumption from degradation + reaeration
    dOdt = -Y_O * rate_deg + k_reaer * (O_SAT - O)

    return np.array([dSdt, dBdt, dOdt])


def rk4_integrate(state0, N, P, k_reaer, t_end, dt):
    """
    Simple RK4 integrator for the ODE system.
    Returns time array and state arrays for S, B, O.
    """
    n_steps = int(t_end / dt) + 1
    t = np.linspace(0, t_end, n_steps)

    S = np.zeros(n_steps)
    B = np.zeros(n_steps)
    O = np.zeros(n_steps)

    S[0], B[0], O[0] = state0

    for i in range(1, n_steps):
        ti = t[i-1]
        yi = np.array([S[i-1], B[i-1], O[i-1]])

        k1 = rhs(ti, yi, N, P, k_reaer)
        k2 = rhs(ti + dt/2, yi + dt*k1/2, N, P, k_reaer)
        k3 = rhs(ti + dt/2, yi + dt*k2/2, N, P, k_reaer)
        k4 = rhs(ti + dt, yi + dt*k3, N, P, k_reaer)

        yi_next = yi + (dt/6)*(k1 + 2*k2 + 2*k3 + k4)
        S[i], B[i], O[i] = yi_next

        # Keep values non-negative
        S[i] = max(S[i], 0.0)
        B[i] = max(B[i], 0.0)
        O[i] = max(O[i], 0.0)

    return t, S, B, O


# ============================================================
# GUI class
# ============================================================

class RetroBiodegradationApp:
    def __init__(self, master):
        self.master = master
        master.title("Retro Biodegradation Simulator")

        # Retro colors
        self.bg_color = "#050510"
        self.panel_color = "#111133"
        self.neon_green = "#39ff14"
        self.neon_pink = "#ff4fd8"
        self.neon_cyan = "#00fff7"
        self.text_color = "#e0ffe0"

        master.configure(bg=self.bg_color)

        # Create main frames
        self.create_controls_frame()
        self.create_plot_frame()
        self.create_status_frame()

        # Initialize plots
        self.init_plots()

    def create_controls_frame(self):
        self.controls_frame = tk.Frame(self.master, bg=self.bg_color)
        self.controls_frame.pack(side=tk.LEFT, fill=tk.Y, padx=10, pady=10)

        title_label = tk.Label(
            self.controls_frame,
            text="BDaSS by ricardo",
            fg=self.neon_green,
            bg=self.bg_color,
            font=("Courier", 16, "bold")
        )
        title_label.pack(pady=(0, 10))

        # Panel for sliders and dropdown
        panel = tk.Frame(self.controls_frame, bg=self.panel_color, bd=3, relief=tk.RIDGE)
        panel.pack(fill=tk.BOTH, expand=True, padx=5, pady=5)

        # Nitrogen slider
        self.n_label = tk.Label(
            panel, text="Initial Nitrogen (mg N/L)", fg=self.text_color,
            bg=self.panel_color, font=("Courier", 10)
        )
        self.n_label.pack(pady=(10, 0))

        self.n_var = tk.DoubleVar(value=0.2)
        self.n_scale = tk.Scale(
            panel, from_=0.0, to=1.0, resolution=0.01,
            orient=tk.HORIZONTAL, variable=self.n_var,
            length=200,
            fg=self.neon_green, bg=self.panel_color,
            highlightthickness=0, troughcolor="#000000",
            font=("Courier", 9)
        )
        self.n_scale.pack(pady=(0, 10))

        # Phosphorus slider
        self.p_label = tk.Label(
            panel, text="Initial Phosphorus (mg P/L)", fg=self.text_color,
            bg=self.panel_color, font=("Courier", 10)
        )
        self.p_label.pack(pady=(10, 0))

        self.p_var = tk.DoubleVar(value=0.03)
        self.p_scale = tk.Scale(
            panel, from_=0.0, to=0.2, resolution=0.005,
            orient=tk.HORIZONTAL, variable=self.p_var,
            length=200,
            fg=self.neon_cyan, bg=self.panel_color,
            highlightthickness=0, troughcolor="#000000",
            font=("Courier", 9)
        )
        self.p_scale.pack(pady=(0, 10))

        # Initial oil dropdown
        self.oil_label = tk.Label(
            panel, text="Initial Oil (mg/L)", fg=self.text_color,
            bg=self.panel_color, font=("Courier", 10)
        )
        self.oil_label.pack(pady=(10, 0))

        self.oil_options = {
            "Very small spill (1 mg/L)": 1.0,
            "Small spill (5 mg/L)": 5.0,
            "Medium spill (10 mg/L)": 10.0,
            "Large spill (20 mg/L)": 20.0,
            "Very large spill (50 mg/L)": 50.0
        }
        self.oil_choice = StringVar()
        self.oil_choice.set("Medium spill (10 mg/L)")

        self.oil_menu = tk.OptionMenu(
            panel, self.oil_choice, *self.oil_options.keys()
        )
        self.oil_menu.config(
            bg="#000000", fg=self.neon_pink,
            activebackground="#222244", activeforeground=self.neon_pink,
            highlightthickness=0, font=("Courier", 9)
        )
        self.oil_menu["menu"].config(
            bg="#000000", fg=self.neon_pink, font=("Courier", 9)
        )
        self.oil_menu.pack(pady=(0, 10))

        # Simulation duration
        self.t_label = tk.Label(
            panel, text="Simulation Length (days)", fg=self.text_color,
            bg=self.panel_color, font=("Courier", 10)
        )
        self.t_label.pack(pady=(10, 0))

        self.t_var = tk.DoubleVar(value=30.0)
        self.t_scale = tk.Scale(
            panel, from_=5, to=60, resolution=1,
            orient=tk.HORIZONTAL, variable=self.t_var,
            length=200,
            fg=self.neon_green, bg=self.panel_color,
            highlightthickness=0, troughcolor="#000000",
            font=("Courier", 9)
        )
        self.t_scale.pack(pady=(0, 10))

        # Reaeration rate
        self.kreaer_label = tk.Label(
            panel, text="Reaeration Rate (1/day)", fg=self.text_color,
            bg=self.panel_color, font=("Courier", 10)
        )
        self.kreaer_label.pack(pady=(10, 0))

        self.kreaer_var = tk.DoubleVar(value=0.5)
        self.kreaer_scale = tk.Scale(
            panel, from_=0.0, to=1.0, resolution=0.05,
            orient=tk.HORIZONTAL, variable=self.kreaer_var,
            length=200,
            fg=self.neon_cyan, bg=self.panel_color,
            highlightthickness=0, troughcolor="#000000",
            font=("Courier", 9)
        )
        self.kreaer_scale.pack(pady=(0, 10))

        # Run button
        self.run_button = tk.Button(
            panel, text="RUN SIMULATION",
            command=self.run_simulation,
            bg="#000000", fg=self.neon_green,
            activebackground="#222244", activeforeground=self.neon_green,
            font=("Courier", 11, "bold"),
            relief=tk.RIDGE, bd=3
        )
        self.run_button.pack(pady=(15, 10))

    def create_plot_frame(self):
        self.plot_frame = tk.Frame(self.master, bg=self.bg_color)
        self.plot_frame.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True, padx=10, pady=10)

        # Create a matplotlib Figure
        self.fig = Figure(figsize=(7, 6), dpi=100)
        self.fig.patch.set_facecolor("#000000")

        # Three subplots: biomass, oil, DO
        self.ax_biomass = self.fig.add_subplot(3, 1, 1)
        self.ax_oil = self.fig.add_subplot(3, 1, 2)
        self.ax_do = self.fig.add_subplot(3, 1, 3)

        # Embed in Tk
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.plot_frame)
        self.canvas_widget = self.canvas.get_tk_widget()
        self.canvas_widget.pack(fill=tk.BOTH, expand=True)

    def create_status_frame(self):
        self.status_frame = tk.Frame(self.master, bg=self.bg_color)
        self.status_frame.pack(side=tk.BOTTOM, fill=tk.X)

        self.limitation_label = tk.Label(
            self.status_frame,
            text="Limiting factor at t=0: (run simulation)",
            fg=self.neon_green,
            bg=self.bg_color,
            font=("Courier", 11)
        )
        self.limitation_label.pack(pady=5)

    def init_plots(self):
        # Set initial styling of plots
        for ax in [self.ax_biomass, self.ax_oil, self.ax_do]:
            ax.set_facecolor("#111122")
            ax.tick_params(colors="#c0ffc0", labelsize=8)
            for spine in ax.spines.values():
                spine.set_color("#4444aa")
            ax.grid(True, linestyle=":", alpha=0.3)

        self.ax_biomass.set_ylabel("Biomass (arb. units)", color="#c0ffc0", fontsize=9)
        self.ax_oil.set_ylabel("Oil (mg/L)", color="#c0ffc0", fontsize=9)
        self.ax_do.set_ylabel("DO (mg/L)", color="#c0ffc0", fontsize=9)
        self.ax_do.set_xlabel("Time (days)", color="#c0ffc0", fontsize=9)

        self.fig.tight_layout()
        self.canvas.draw()

    def compute_limiting_factor_text(self, N, P, O0):
        f_N, f_P, f_O, f_NP = limitation_functions(N, P, O0)
        vals = {"Nitrogen": f_N, "Phosphorus": f_P, "Oxygen": f_O}
        # Find the smallest of the three
        limiting = min(vals, key=vals.get)
        # If they're all relatively high, say "None"
        if vals[limiting] > 0.8:
            return "Limiting factor at t=0: None (all relatively abundant)"
        else:
            return f"Limiting factor at t=0: {limiting}"

    def run_simulation(self):
        # Get user inputs
        N = self.n_var.get()
        P = self.p_var.get()
        oil_label = self.oil_choice.get()
        S0 = self.oil_options[oil_label]
        t_end = self.t_var.get()
        k_reaer = self.kreaer_var.get()

        # Initial conditions
        B0 = 0.01   # small initial biomass
        O0 = O_SAT  # start at saturation

        state0 = [S0, B0, O0]

        # Integrate
        dt = 0.05  # days
        t, S, B, O = rk4_integrate(state0, N, P, k_reaer, t_end, dt)

        # Update limitation label based on t=0
        lim_text = self.compute_limiting_factor_text(N, P, O0)
        self.limitation_label.config(text=lim_text)

        # Clear and redraw plots
        self.ax_biomass.cla()
        self.ax_oil.cla()
        self.ax_do.cla()

        # Common styling
        axes = [self.ax_biomass, self.ax_oil, self.ax_do]
        for ax in axes:
            ax.set_facecolor("#111122")
            ax.tick_params(colors="#c0ffc0", labelsize=8)
            for spine in ax.spines.values():
                spine.set_color("#4444aa")
            ax.grid(True, linestyle=":", alpha=0.3)

        # Plot biomass
        self.ax_biomass.plot(t, B)
        self.ax_biomass.set_ylabel("Biomass (arb. units)", color="#c0ffc0", fontsize=9)
        self.ax_biomass.set_title("Microbial Yield", color="#c0ffc0", fontsize=10)

        # Plot oil
        self.ax_oil.plot(t, S)
        self.ax_oil.set_ylabel("Oil (mg/L)", color="#c0ffc0", fontsize=9)
        self.ax_oil.set_title("Oil Degradation Over Time", color="#c0ffc0", fontsize=10)

        # Plot DO with hypoxia line
        self.ax_do.plot(t, O)
        self.ax_do.axhline(
            HYPOXIA_THRESHOLD,
            linestyle="--", linewidth=1
        )
        self.ax_do.set_ylabel("DO (mg/L)", color="#c0ffc0", fontsize=9)
        self.ax_do.set_xlabel("Time (days)", color="#c0ffc0", fontsize=9)
        self.ax_do.set_title("Dissolved Oxygen (DO Sag)", color="#c0ffc0", fontsize=10)

        self.fig.tight_layout()
        self.canvas.draw()


# ============================================================
# Main entry point
# ============================================================

if __name__ == "__main__":
    root = tk.Tk()
    app = RetroBiodegradationApp(root)
    root.mainloop()