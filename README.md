# Solar Thermal Domestic Hot Water (DHW) System — Engineering Portfolio

**Basic & Detailed Engineering, ISA 5.1 Instrumentation/Control, Technical Audit, and Dynamic Python Simulation**  
*Residential Building Cuvée (Peñalolén, Santiago, Chile) — Mechanical Engineering Capstone & Individual Audit (USACH)*

---

## Project Overview

This repository consolidates the engineering design, technical reconciliation, and dynamic thermal simulation of a centralized **Solar Thermal Domestic Hot Water (DHW)** preheating system serving a 7-story residential building (192 residents, 5,760 L/day demand) under Chilean regulations (**Law 20.897**, **RITE**, **OGUC**, **DS 10**) and **ISA 5.1** tagging standards.

Following a 5-member multidisciplinary university capstone (2024–2026), I performed a complete **individual engineering audit** across all deliverables—reconciling pump sizing, Bernoulli head-loss calculations, carbon payback, and ISA 5.1 instrumentation tags—and built a **dynamic two-node Python simulation** to evaluate the real differential hysteresis controller (`TDIC-001`) across summer and winter conditions.

---

## Key Engineering Parameters (Reconciled Baseline)

| Parameter | Reconciled Design Value |
|---|---|
| **Building Occupancy** | 192 residents (6 residential floors, 42 apartments) |
| **Daily DHW Demand** | 5,760 L/day (2,108.16 m³/yr) |
| **Annual Thermal Load** | 118,197.5 kWh/yr (425.51 GJ/yr) |
| **Selected Collectors** | 16 × ANWO JMC-5818-30 evacuated-tube heat-pipe (45.28 m² aperture) |
| **Storage Capacity** | 6,000 L (2 × 3,000 L LAPESA MV-3000-R in cascade) |
| **Annual Solar Fraction (F-Chart)** | **47.45%** (56,087.4 kWh/yr; range: 28% Jul – 67% Jan) |
| **Primary Loop Duty Point** | 2,264 L/h @ 10.81 m.c.a. (water + 30% propylene glycol) |
| **Standardized Primary Pump** | Grundfos MAGNA1 32-120 (DN 32 / 1¼") |
| **Control Loops (SR-001)** | `TDIC-001` (ΔT ON ≥ 8 °C, OFF ≤ 2 °C) & `TIC-302` (`TV-301` distribution) |
| **Reconciled Carbon Payback** | 0.54 years (~6.5 months; 9,994.8 kg CO₂e/yr avoided) |
| **Detailed CAPEX** | CLP $134.12M (excl. VAT & Law 20.897 tax credit) |

---

## Dynamic Thermal Simulation (Python Extension)

The coursework only required steady-state monthly balances. As an individual technical extension, [`sim_solar_thermal_dhw.py`](./sim_solar_thermal_dhw.py) implements a **two-node lumped dynamic thermal model** (solar collector array + well-mixed 6,000 L storage) integrated via Forward Euler (Δt = 30 s over 3 consecutive days to reach periodic steady-state) with real differential hysteresis (`TDIC-001`: ON at ΔT ≥ 8 °C, OFF at ΔT ≤ 2 °C, 5-min anti-short-cycling dwell timer, and 90 °C over-temperature cutoff), comparing peak summer (January) against winter (June).

![Dynamic Thermal Simulation — Solar Thermal DHW System](./Grafico_Simulacion_Dinamica_SST.png)

### How to Run the Simulation
```bash
pip install numpy pandas matplotlib
python sim_solar_thermal_dhw.py
```

---

## Engineering Drawings & Visual Highlights

* **Executive Report (Audited & Reconciled):** [Engineering Case Study — Solar Thermal DHW System (PDF)](./Case_Study_Solar_Thermal_DHW_Cuvee.pdf)
* **Process & Control:** [ISA 5.1 P&ID Drawing (PDF)](./02_PID_ISA_5_1_Sistema_SST_ACS.pdf)
* **Mechanical Room 3D Layout:** [Mechanical Room Piping Layout — 2D/3D (PDF)](./09_Sala_Maquinas_Piping_General.pdf)

### ISA 5.1 Piping & Instrumentation Diagram (P&ID)
![ISA 5.1 P&ID Preview](./pid_preview.png)

### Mechanical Room 3D Piping Layout
![Mechanical Room 3D Piping Preview](./sala_maquinas_3d.png)

---

## Engineering Audit & Reconciliation Highlights

1. **Pump & Pipe Diameter Standardization:** Resolved three conflicting pump models across legacy drafts into a single verified selection (**Grundfos MAGNA1 32-120, DN 32**) covering the 10.81 m.c.a. design point.
2. **Hydraulic & Bernoulli Verification:** Corrected base head loss (`7.941 + 0.372 = 8.313 m.c.a.`), factored head (`10.807 m.c.a.`), closed-loop suction/discharge pressures (`2.00 bar → 3.06 bar → 2.00 bar`), and hydraulic power (`66.67 W`).
3. **Unified ISA 5.1 Tagging:** Consolidated three inconsistent tagging conventions across PFD, P&ID, and layout drawings into a single master nomenclature (`1xx` Primary, `2xx` Heat Exchange, `3xx` Secondary), documenting the legacy `(TT)` legend typo on the P&ID drawing as `TV-301` in the reconciled tag table.
4. **Carbon Footprint & Units Reconciliation:** Recalculated avoided emissions from the actual F-Chart yield (`201.91 GJ/yr`), correcting carbon payback to **0.54 years** and fixing annual water demand units to **2,108.16 m³/yr**.
5. **Control Optimization:** Documented interlocking secondary pump `P-301` with `TDIC-001` to eliminate continuous nighttime operation and preserve thermal stratification.

---

## Team Context & Individual Contribution

* **Academic Context:** Developed across *Proyecto Multidisciplinario I & II* and *Taller Integrado de Mecánica* at **Universidad de Santiago de Chile (USACH)** by a 5-student team (Cristopher Pavez, Martín Manríquez, Maximiliano Muñoz, Bruno Pizarro, and Pablo Rojas).
* **Individual Contribution (Cristopher Pavez):** Demand and annual solar coverage sizing (F-Chart), regulatory and environmental compliance review (Law 20.897, RITE), ESP32/ThingSpeak scale-prototype commissioning and telemetry validation, full post-project engineering audit, and the dynamic Python simulation included in this repository.
* **Full Supporting Package:** Complete calculation reports, 10 CAD drawings, 7 vendor datasheets, CAPEX spreadsheets, and NREL SAM / ThingSpeak logs are available upon request.
