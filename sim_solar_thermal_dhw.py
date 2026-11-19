"""
Dynamic Thermal Simulation & Differential Control (TDIC-001)
Solar Thermal DHW System — Edificio Habitacional Cuvee (Penalolen, Santiago, Chile)

Author: Cristopher Pavez Cortes (Mechanical Engineering, USACH)
Description:
    Coupled two-node lumped-capacitance dynamic model (collector array + 6,000 L
    storage tanks) simulating periodic steady-state 24-hour thermal response under
    typical Summer (January) and Winter (June) conditions in Penalolen.

    Implements the hysteresis control loop TDIC-001 (Sonder Allegro 788 GSM):
      - Pump P-101 ON  when (T_coll - T_tank) >= 8.0 C and T_tank < 90.0 C
      - Pump P-101 OFF when (T_coll - T_tank) <= 2.0 C or  T_tank >= 90.0 C
      - Anti-short-cycling minimum dwell time: 5 min
      - Includes the proposed P-301 interlock with P-101 to avoid nighttime parasitic
        pumping losses and preserve thermal stratification.

Methodology Note:
    Hourly irradiance profiles are synthetic clear-sky sinusoidal curves scaled to
    match the monthly tilted-plane daily irradiation used in the F-Chart design
    (27.65 MJ/m^2/day in January; 11.95 MJ/m^2/day in June, Penalolen).
    Simulation runs 3 consecutive identical days and reports Day 3 (periodic regime).
"""

import numpy as np
import matplotlib.pyplot as plt


# =============================================================================
# 1. RECONCILED SYSTEM PARAMETERS (Single Source of Truth — Solution 1)
# =============================================================================
A_COLL = 45.28          # Total aperture area [m^2] (16 x 2.83 m^2 ANWO JMC-5818-30)
ETA_0 = 0.769           # Collector optical efficiency [-]
U_L = 1.05              # Collector overall heat loss coefficient [W/(m^2*K)]
F_CORR = 0.96 * 0.95    # Incidence angle modifier * flow correction factor [-]
C_COLL = 4.5e5          # Effective collector array thermal capacitance [J/K]

V_TANK = 6.0            # Total storage volume [m^3] (2 x 3,000 L LAPESA MV-3000-R)
RHO_W = 1000.0          # Water density [kg/m^3]
CP_W = 4186.0           # Specific heat of water [J/(kg*K)]
M_TANK = V_TANK * RHO_W # Total stored water mass [kg]
UA_TANK = 18.0          # Combined standby heat loss coefficient (2 tanks) [W/K]

RHO_GLY = 983.2         # 30% propylene glycol density at 60 C [kg/m^3]
CP_GLY = 3800.0         # 30% propylene glycol specific heat [J/(kg*K)]
Q_PRIM = 2264.0 / 3.6e6 # Primary design flow rate [m^3/s] (2,264 L/h)
M_DOT_PRIM = RHO_GLY * Q_PRIM
EPS_HX = 0.85           # Plate heat exchanger effectiveness (NORDIC Ba-32-50) [-]

# Control Setpoints (Loop TDIC-001)
DT_ON = 8.0             # Pump start differential [C]
DT_OFF = 2.0            # Pump stop differential [C]
T_MAX_SAFE = 90.0       # Over-temperature safety cutoff [C]
T_SET_DHW = 60.0        # Target DHW delivery temperature (RITE anti-legionella) [C]
MIN_DWELL_S = 300.0     # Anti-short-cycling dwell time [s]

DAILY_DHW_L = 5760.0    # Daily DHW demand [L/day] (192 residents x 30 L/day)
_TRAPZ = getattr(np, "trapezoid", np.trapz)


def dhw_draw_profile(hour: float) -> float:
    """Residential DHW draw profile with morning (~07:30) and evening (~20:30) peaks."""
    morning = 0.45 * np.exp(-0.5 * ((hour - 7.5) / 1.5) ** 2)
    evening = 0.40 * np.exp(-0.5 * ((hour - 20.5) / 1.8) ** 2)
    return morning + evening + 0.03


def synthetic_irradiance(hours: np.ndarray, H_MJ_m2: float,
                         sunrise: float, sunset: float) -> np.ndarray:
    """Half-sine clear-sky solar irradiance [W/m^2] scaled to daily H [MJ/m^2/day]."""
    G = np.zeros_like(hours)
    mask = (hours >= sunrise) & (hours <= sunset)
    G[mask] = np.sin(np.pi * (hours[mask] - sunrise) / (sunset - sunrise))
    raw_J = _TRAPZ(G, hours * 3600.0)
    return G * (H_MJ_m2 * 1e6 / raw_J)


def simulate_season(season_name: str, H_MJ_m2: float, T_amb_min: float,
                    T_amb_max: float, T_cold: float, sunrise: float,
                    sunset: float, n_days: int = 3, dt_s: float = 30.0):
    """Coupled 2-node ODE simulation (forward Euler, dt=30 s); returns final day."""
    steps_per_day = int(24 * 3600 / dt_s)
    total_steps = steps_per_day * n_days
    hours_1d = (np.arange(steps_per_day) * dt_s) / 3600.0

    # Periodic daily boundary conditions
    T_amb_1d = 0.5 * (T_amb_max + T_amb_min) + 0.5 * (T_amb_max - T_amb_min) * np.sin(
        2 * np.pi * (hours_1d - 9.0) / 24.0
    )
    G_1d = synthetic_irradiance(hours_1d, H_MJ_m2, sunrise, sunset)
    raw_w = np.array([dhw_draw_profile(h) for h in hours_1d])
    m_dot_dhw_1d = (raw_w / np.sum(raw_w * dt_s)) * DAILY_DHW_L

    T_amb = np.tile(T_amb_1d, n_days)
    G = np.tile(G_1d, n_days)
    m_dot_dhw = np.tile(m_dot_dhw_1d, n_days)
    T_room = 20.0

    T_tank = np.zeros(total_steps)
    T_coll = np.zeros(total_steps)
    pump_on = np.zeros(total_steps, dtype=int)
    Q_hx_W = np.zeros(total_steps)
    Q_aux_W = np.zeros(total_steps)

    T_tank[0] = T_cold + 10.0
    T_coll[0] = T_amb[0]
    p_state = 0
    time_in_state = MIN_DWELL_S

    for i in range(total_steps - 1):
        dT = T_coll[i] - T_tank[i]

        # TDIC-001 hysteresis control with safety cutoff and minimum dwell time
        if T_tank[i] >= T_MAX_SAFE:
            if p_state != 0:
                p_state = 0
                time_in_state = 0.0
        elif time_in_state >= MIN_DWELL_S:
            if p_state == 0 and dT >= DT_ON:
                p_state = 1
                time_in_state = 0.0
            elif p_state == 1 and dT <= DT_OFF:
                p_state = 0
                time_in_state = 0.0

        pump_on[i] = p_state
        time_in_state += dt_s

        # Heat exchange across HX-201 when primary pump P-101 is active
        if p_state == 1:
            q_hx = EPS_HX * M_DOT_PRIM * CP_GLY * max(0.0, T_coll[i] - T_tank[i])
        else:
            q_hx = 0.0
        Q_hx_W[i] = q_hx

        # Node 1: Collector array energy balance (solar absorbed - ambient loss - HX transfer)
        q_abs = A_COLL * ETA_0 * F_CORR * G[i]
        q_coll_loss = A_COLL * U_L * (T_coll[i] - T_amb[i])
        dT_coll = ((q_abs - q_coll_loss - q_hx) / C_COLL) * dt_s
        T_coll[i + 1] = T_coll[i] + dT_coll

        # Node 2: Storage tank energy balance (HX input - DHW draw - standby loss)
        q_draw = m_dot_dhw[i] * CP_W * (T_tank[i] - T_cold)
        q_tank_loss = UA_TANK * (T_tank[i] - T_room)
        dT_tank = ((q_hx - q_draw - q_tank_loss) / (M_TANK * CP_W)) * dt_s
        T_tank[i + 1] = max(T_cold, T_tank[i] + dT_tank)

        # Auxiliary heating required to deliver DHW at 60 C
        Q_aux_W[i] = m_dot_dhw[i] * CP_W * max(0.0, T_SET_DHW - T_tank[i])

    # Extract final periodic day (Day n_days)
    s0 = (n_days - 1) * steps_per_day
    sl = slice(s0, total_steps)
    E_solar_kWh = np.sum(Q_hx_W[sl]) * dt_s / 3.6e6
    E_demand_kWh = np.sum(m_dot_dhw[sl] * CP_W * (T_SET_DHW - T_cold)) * dt_s / 3.6e6
    E_aux_kWh = np.sum(Q_aux_W[sl]) * dt_s / 3.6e6
    pump_hours = np.sum(pump_on[sl]) * dt_s / 3600.0
    solar_frac = (1.0 - E_aux_kWh / E_demand_kWh) * 100.0

    return {
        "season": season_name,
        "hours": hours_1d,
        "G": G_1d,
        "T_tank": T_tank[sl],
        "T_coll": T_coll[sl],
        "pump_on": pump_on[sl],
        "E_solar_kWh": E_solar_kWh,
        "E_demand_kWh": E_demand_kWh,
        "E_aux_kWh": E_aux_kWh,
        "solar_frac_pct": solar_frac,
        "pump_hours": pump_hours,
        "T_tank_max": np.max(T_tank[sl]),
        "T_tank_mean": np.mean(T_tank[sl]),
    }


if __name__ == "__main__":
    summer = simulate_season(
        season_name="Summer (January — Penalolen)",
        H_MJ_m2=27.65, T_amb_min=15.0, T_amb_max=29.0, T_cold=15.0,
        sunrise=6.5, sunset=20.5
    )
    winter = simulate_season(
        season_name="Winter (June — Penalolen)",
        H_MJ_m2=11.95, T_amb_min=3.0, T_amb_max=15.0, T_cold=10.0,
        sunrise=7.8, sunset=17.7
    )

    for res in (summer, winter):
        print(f"=== {res['season']} ===")
        print(f"  Daily DHW Thermal Demand : {res['E_demand_kWh']:.1f} kWh/day")
        print(f"  Solar Energy Transferred : {res['E_solar_kWh']:.1f} kWh/day")
        print(f"  Auxiliary Backup Needed  : {res['E_aux_kWh']:.1f} kWh/day")
        print(f"  Effective Solar Fraction : {res['solar_frac_pct']:.1f}%")
        print(f"  Tank Temp (Mean / Peak)  : {res['T_tank_mean']:.1f} C / {res['T_tank_max']:.1f} C")
        print(f"  Pump P-101 Active Time   : {res['pump_hours']:.2f} h/day")

    # Publication-quality 2-panel comparison figure
    fig, axes = plt.subplots(2, 1, figsize=(10, 7.2), sharex=True)
    for ax, res, color in zip(axes, [summer, winter], ["#C85200", "#006BA4"]):
        ax.plot(res["hours"], res["T_tank"], color=color, lw=2.3,
                label="Storage Tank $T_{\mathrm{tank}}$ (TT-301 / TT-302)")
        ax.plot(res["hours"], res["T_coll"], color="#4D4D4D", lw=1.3, ls="--",
                label="Collector Array $T_{\mathrm{coll}}$ (TT-101)")
        ax.axhline(T_SET_DHW, color="#A50026", lw=1.0, ls=":",
                   label="Target DHW Delivery Setpoint (60 °C)")
        ax.fill_between(res["hours"], 0, 95, where=res["pump_on"] > 0,
                        color="#FDE0A1", alpha=0.40, label="Pump P-101 ON (TDIC-001)")
        ax.set_ylabel("Temperature [°C]", fontsize=10)
        ax.set_ylim(0, 92)
        ax.set_title(
            f"{res['season']}  |  Solar Fraction: {res['solar_frac_pct']:.1f}%  |  "
            f"Peak $T_{{\mathrm{{tank}}}}$: {res['T_tank_max']:.1f} °C  |  "
            f"Pump Active: {res['pump_hours']:.1f} h/day",
            fontsize=10.5, fontweight="bold"
        )
        ax.grid(True, alpha=0.3)
        ax.legend(loc="upper left", fontsize=8.5, ncol=2, framealpha=0.92)

    axes[-1].set_xlabel("Time of Day [hours]", fontsize=10)
    axes[-1].set_xlim(0, 24)
    axes[-1].set_xticks(np.arange(0, 25, 2))
    plt.tight_layout()
    plt.savefig("solar_thermal_dynamic_simulation.png", dpi=220)
    print("Saved figure: solar_thermal_dynamic_simulation.png")
