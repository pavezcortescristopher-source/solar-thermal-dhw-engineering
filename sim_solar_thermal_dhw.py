import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ==============================================================================
# SIMULACION TERMICA DINAMICA Y CONTROL DIFERENCIAL (LAZO TDIC-001)
# Sistema Solar Termico de Agua Caliente Sanitaria (ACS)
# Edificio Habitacional Cuvee - Penalolen, Santiago, Chile
# Autor: Cristopher Pavez Cortes (Ingenieria Civil en Mecanica, USACH)
# ==============================================================================
#
# Que hace este programa:
# Simula durante 24 horas el comportamiento termico de un sistema solar de ACS
# mediante un modelo dinamico de 2 nodos (campo de colectores + estanques de
# acumulacion de 6.000 L), resuelto paso a paso con el metodo numerico de
# Euler hacia adelante (dt = 30 segundos).
#
# Se simulan 3 dias consecutivos identicos para eliminar el efecto de las
# condiciones iniciales y se reporta el Dia 3 (regimen periodico estable)
# para dos escenarios en Penalolen: Verano (Enero) e Invierno (Junio).
# ==============================================================================


# ==============================================================================
# 1. DATOS DEL SISTEMA (Parametros fisicos y setpoints de control)
# ==============================================================================

# --- Campo de colectores solares (16 colectores ANWO JMC-5818-30) ---
A_col = 45.28            # Area total de apertura [m^2] (16 x 2.83 m^2)
eta_0 = 0.769            # Eficiencia optica del colector [-]
U_L = 1.05               # Coeficiente global de perdidas del colector [W/(m^2*K)]
F_corr = 0.96 * 0.95     # Factor de correccion (angulo de incidencia * flujo) [-]
C_col = 4.5e5            # Capacitancia termica equivalente del campo solar [J/K]

# --- Estanques de acumulacion (2 x 3.000 L LAPESA MV-3000-R) ---
V_tanque = 6.0           # Volumen total de acumulacion [m^3]
rho_agua = 1000.0        # Densidad del agua [kg/m^3]
cp_agua = 4186.0         # Calor especifico del agua [J/(kg*K)]
m_tanque = V_tanque * rho_agua   # Masa total de agua almacenada [kg]
UA_tanque = 18.0         # Perdidas termicas combinadas de los 2 estanques [W/K]
T_sala = 20.0            # Temperatura ambiente de la sala tecnica [C]

# --- Circuito primario (propilenglicol al 30%) e intercambiador de placas ---
rho_glicol = 983.2       # Densidad del propilenglicol 30% a 60 C [kg/m^3]
cp_glicol = 3800.0       # Calor especifico del propilenglicol 30% [J/(kg*K)]
Q_prim = 2264.0 / 3.6e6  # Caudal volumetrico de diseno [m^3/s] (2.264 L/h)
m_dot_prim = rho_glicol * Q_prim # Flujo masico del circuito primario [kg/s]
eps_hx = 0.85            # Efectividad del intercambiador (NORDIC Ba-32-50) [-]

# --- Control diferencial con histeresis (Lazo TDIC-001, Sonder Allegro 788) ---
dT_encendido = 8.0       # Bomba P-101 ENCIENDE si (T_col - T_tanque) >= 8.0 C
dT_apagado = 2.0         # Bomba P-101 APAGA si (T_col - T_tanque) <= 2.0 C
T_max_seguridad = 90.0   # Corte por sobretemperatura de seguridad [C]
T_objetivo_acs = 60.0    # Temperatura objetivo de entrega ACS (RITE) [C]
t_min_estado = 300.0     # Tiempo minimo en cada estado anti-ciclado [s] (5 min)

# --- Demanda diaria de Agua Caliente Sanitaria ---
demanda_diaria_L = 5760.0 # 192 habitantes x 30 L/dia (equivale a 5.760 kg/dia)


# ==============================================================================
# 2. FUNCIONES DE APOYO (Regla del trapecio y perfiles horarios)
# ==============================================================================

def trapecio(lista_x, lista_y):
    """
    Calcula la integral numerica de y(x) usando la regla del trapecio.
    Se usa para integrar la forma base de la curva solar y escalarla a la
    irradiacion diaria de diseno (MJ/m^2/dia).
    """
    n = len(lista_x)
    area_total = 0.0
    for i in range(n - 1):
        base = lista_x[i + 1] - lista_x[i]
        altura_prom = (lista_y[i + 1] + lista_y[i]) / 2.0
        area_total = area_total + base * altura_prom
    return area_total


def perfil_consumo_acs(hora):
    """
    Perfil tipico de consumo residencial de agua caliente durante el dia:
    dos picos gaussianos (manana ~07:30 y noche ~20:30) mas consumo base.
    """
    pico_manana = 0.45 * np.exp(-0.5 * ((hora - 7.5) / 1.5) ** 2)
    pico_noche = 0.40 * np.exp(-0.5 * ((hora - 20.5) / 1.8) ** 2)
    return pico_manana + pico_noche + 0.03


def generar_irradiancia_dia(lista_horas, H_MJ_m2, hora_amanecer, hora_atardecer):
    """
    Genera una curva sinusoidal sintetica de cielo despejado entre amanecer
    y atardecer [W/m^2], escalada para que su energia diaria sea H_MJ_m2.
    """
    # Paso 1: construir la curva base (seno positivo de dia, cero de noche)
    lista_G_base = []
    lista_seg = []
    for h in lista_horas:
        lista_seg.append(h * 3600.0)
        if h >= hora_amanecer and h <= hora_atardecer:
            valor = np.sin(np.pi * (h - hora_amanecer) / (hora_atardecer - hora_amanecer))
        else:
            valor = 0.0
        lista_G_base.append(valor)

    # Paso 2: integrar con trapecio y escalar a la energia diaria real [J/m^2]
    energia_base = trapecio(lista_seg, lista_G_base)
    factor_escala = (H_MJ_m2 * 1e6) / energia_base

    lista_G_real = []
    for valor in lista_G_base:
        lista_G_real.append(valor * factor_escala)

    return lista_G_real


def generar_condiciones_dia(dt, H_MJ_m2, T_amb_min, T_amb_max, hora_amanecer, hora_atardecer):
    """
    Construye las listas de 24 horas para:
      - tiempo en horas
      - temperatura ambiente T_amb(t) [C]
      - irradiancia solar G(t) [W/m^2]
      - flujo masico de consumo de ACS m_dot_acs(t) [kg/s]
    """
    pasos_dia = int((24 * 3600) / dt)

    lista_horas = []
    lista_T_amb = []
    lista_pesos_acs = []

    T_prom = 0.5 * (T_amb_max + T_amb_min)
    T_amplitud = 0.5 * (T_amb_max - T_amb_min)

    for i in range(pasos_dia):
        hora = (i * dt) / 3600.0
        lista_horas.append(hora)

        # Temperatura ambiente sinusoidal (minimo a las 03:00, maximo a las 15:00)
        T_a = T_prom + T_amplitud * np.sin(2.0 * np.pi * (hora - 9.0) / 24.0)
        lista_T_amb.append(T_a)

        # Peso relativo de demanda de agua caliente en esta hora
        lista_pesos_acs.append(perfil_consumo_acs(hora))

    # Irradiancia solar del dia [W/m^2]
    lista_G = generar_irradiancia_dia(lista_horas, H_MJ_m2, hora_amanecer, hora_atardecer)

    # Normalizar el perfil para que el consumo acumulado en 24 h sea 5.760 kg (L)
    suma_integral_pesos = 0.0
    for w in lista_pesos_acs:
        suma_integral_pesos = suma_integral_pesos + w * dt

    lista_m_dot_acs = []
    for w in lista_pesos_acs:
        flujo = (w / suma_integral_pesos) * demanda_diaria_L  # [kg/s]
        lista_m_dot_acs.append(flujo)

    return lista_horas, lista_T_amb, lista_G, lista_m_dot_acs


# ==============================================================================
# 3. SIMULACION DINAMICA (METODO DE EULER HACIA ADELANTE)
# ==============================================================================

def simular_estacion(H_MJ_m2, T_amb_min, T_amb_max, T_agua_fria,
                     hora_amanecer, hora_atardecer, n_dias=3, dt=30.0):
    """
    Resuelve las 2 EDOs acopladas (colector + estanque) avanzando en el tiempo
    con Euler hacia adelante cada dt segundos durante n_dias consecutivos.

    Retorna las curvas del Dia 3 (regimen periodico estable) y sus indicadores.
    """
    # 3.1 Generar perfiles de 1 dia y repetirlos n_dias veces seguidas
    horas_1d, T_amb_1d, G_1d, m_dot_1d = generar_condiciones_dia(
        dt, H_MJ_m2, T_amb_min, T_amb_max, hora_amanecer, hora_atardecer
    )
    pasos_dia = len(horas_1d)
    pasos_totales = pasos_dia * n_dias

    T_amb_total = T_amb_1d * n_dias
    G_total = G_1d * n_dias
    m_dot_total = m_dot_1d * n_dias

    # 3.2 Condiciones iniciales en t = 0
    T_tanque_actual = T_agua_fria + 10.0   # Estanque tibio al iniciar el Dia 1
    T_col_actual = T_amb_total[0]          # Colector a temperatura ambiente
    bomba_estado = 0                       # 0 = apagada, 1 = encendida
    tiempo_en_estado = t_min_estado        # Habilita encendido inmediato si hay sol

    # Listas para almacenar la evolucion temporal completa
    lista_T_tanque = [T_tanque_actual]
    lista_T_col = [T_col_actual]
    lista_bomba = []
    lista_Q_hx = []
    lista_Q_aux = []

    # 3.3 Ciclo principal de Euler hacia adelante
    for i in range(pasos_totales - 1):
        dT = T_col_actual - T_tanque_actual

        # --- Lazo de control TDIC-001 (histeresis + seguridad + anti-ciclado) ---
        if T_tanque_actual >= T_max_seguridad:
            # Corte por sobretemperatura: apaga la bomba inmediatamente
            if bomba_estado != 0:
                bomba_estado = 0
                tiempo_en_estado = 0.0
        elif tiempo_en_estado >= t_min_estado:
            # Solo conmuta si paso el tiempo minimo de permanencia (5 min)
            if bomba_estado == 0 and dT >= dT_encendido:
                bomba_estado = 1
                tiempo_en_estado = 0.0
            elif bomba_estado == 1 and dT <= dT_apagado:
                bomba_estado = 0
                tiempo_en_estado = 0.0

        lista_bomba.append(bomba_estado)
        tiempo_en_estado = tiempo_en_estado + dt

        # --- Potencia transferida en el intercambiador de placas HX-201 [W] ---
        if bomba_estado == 1 and dT > 0.0:
            q_hx = eps_hx * m_dot_prim * cp_glicol * dT
        else:
            q_hx = 0.0
        lista_Q_hx.append(q_hx)

        # --- NODO 1: Balance de energia del campo de colectores ---
        # C_col * (dT_col / dt) = Q_absorbido - Q_perdidas_ambiente - Q_hx
        q_abs = A_col * eta_0 * F_corr * G_total[i]
        q_perdida_col = A_col * U_L * (T_col_actual - T_amb_total[i])
        dT_col_dt = (q_abs - q_perdida_col - q_hx) / C_col
        T_col_nuevo = T_col_actual + dT_col_dt * dt

        # --- NODO 2: Balance de energia de los estanques (6.000 L) ---
        # (m_tanque * cp) * (dT_tanque / dt) = Q_hx - Q_consumo_ACS - Q_perdidas_sala
        q_consumo = m_dot_total[i] * cp_agua * (T_tanque_actual - T_agua_fria)
        q_perdida_tanque = UA_tanque * (T_tanque_actual - T_sala)
        dT_tanque_dt = (q_hx - q_consumo - q_perdida_tanque) / (m_tanque * cp_agua)
        T_tanque_nuevo = T_tanque_actual + dT_tanque_dt * dt

        # Limite fisico: el estanque no baja de la temperatura del agua de red
        if T_tanque_nuevo < T_agua_fria:
            T_tanque_nuevo = T_agua_fria

        # --- Potencia auxiliar requerida (caldera de respaldo) para entregar 60 C ---
        if T_objetivo_acs > T_tanque_actual:
            q_aux = m_dot_total[i] * cp_agua * (T_objetivo_acs - T_tanque_actual)
        else:
            q_aux = 0.0
        lista_Q_aux.append(q_aux)

        # Guardar paso nuevo y actualizar variables para la siguiente iteracion
        lista_T_tanque.append(T_tanque_nuevo)
        lista_T_col.append(T_col_nuevo)
        T_tanque_actual = T_tanque_nuevo
        T_col_actual = T_col_nuevo

    # Completar ultimo registro para que todas las listas tengan el mismo largo
    lista_bomba.append(0)
    lista_Q_hx.append(0.0)
    lista_Q_aux.append(0.0)

    # 3.4 Recortar solo el ultimo dia (Dia 3: regimen periodico)
    inicio_dia3 = (n_dias - 1) * pasos_dia
    T_tanque_dia3 = lista_T_tanque[inicio_dia3 : pasos_totales]
    T_col_dia3 = lista_T_col[inicio_dia3 : pasos_totales]
    bomba_dia3 = lista_bomba[inicio_dia3 : pasos_totales]
    Q_hx_dia3 = lista_Q_hx[inicio_dia3 : pasos_totales]
    Q_aux_dia3 = lista_Q_aux[inicio_dia3 : pasos_totales]

    # 3.5 Calcular energias diarias [kWh/dia] e indicadores clave del Dia 3
    E_solar_kWh = 0.0
    E_demanda_kWh = 0.0
    E_aux_kWh = 0.0
    horas_bomba = 0.0

    for i in range(pasos_dia):
        E_solar_kWh = E_solar_kWh + (Q_hx_dia3[i] * dt) / 3.6e6
        q_dem = m_dot_1d[i] * cp_agua * (T_objetivo_acs - T_agua_fria)
        E_demanda_kWh = E_demanda_kWh + (q_dem * dt) / 3.6e6
        E_aux_kWh = E_aux_kWh + (Q_aux_dia3[i] * dt) / 3.6e6
        horas_bomba = horas_bomba + (bomba_dia3[i] * dt) / 3600.0

    fraccion_solar = (1.0 - E_aux_kWh / E_demanda_kWh) * 100.0
    T_tanque_max = max(T_tanque_dia3)
    T_tanque_prom = sum(T_tanque_dia3) / len(T_tanque_dia3)

    return (
        horas_1d, T_tanque_dia3, T_col_dia3, bomba_dia3,
        E_demanda_kWh, E_solar_kWh, E_aux_kWh,
        fraccion_solar, T_tanque_prom, T_tanque_max, horas_bomba
    )


# ==============================================================================
# 4. EJECUCION DE ESCENARIOS Y TABLA RESUMEN
# ==============================================================================

# Escenario 1: Verano (Enero - Penalolen)
(horas_ver, T_tanq_ver, T_col_ver, bomba_ver,
 E_dem_ver, E_sol_ver, E_aux_ver,
 fs_ver, T_prom_ver, T_max_ver, h_bomba_ver) = simular_estacion(
    H_MJ_m2=27.65,
    T_amb_min=15.0,
    T_amb_max=29.0,
    T_agua_fria=15.0,
    hora_amanecer=6.5,
    hora_atardecer=20.5
)

# Escenario 2: Invierno (Junio - Penalolen)
(horas_inv, T_tanq_inv, T_col_inv, bomba_inv,
 E_dem_inv, E_sol_inv, E_aux_inv,
 fs_inv, T_prom_inv, T_max_inv, h_bomba_inv) = simular_estacion(
    H_MJ_m2=11.95,
    T_amb_min=3.0,
    T_amb_max=15.0,
    T_agua_fria=10.0,
    hora_amanecer=7.8,
    hora_atardecer=17.7
)

# Mostrar tabla resumen en consola usando Pandas
tabla_resumen = pd.DataFrame({
    "Escenario": ["Verano (Enero)", "Invierno (Junio)"],
    "Demanda ACS [kWh/dia]": [round(E_dem_ver, 1), round(E_dem_inv, 1)],
    "Aporte Solar [kWh/dia]": [round(E_sol_ver, 1), round(E_sol_inv, 1)],
    "Apoyo Auxiliar [kWh/dia]": [round(E_aux_ver, 1), round(E_aux_inv, 1)],
    "Fraccion Solar [%]": [round(fs_ver, 1), round(fs_inv, 1)],
    "T_tanque Prom [C]": [round(T_prom_ver, 1), round(T_prom_inv, 1)],
    "T_tanque Max [C]": [round(T_max_ver, 1), round(T_max_inv, 1)],
    "Bomba P-101 [h/dia]": [round(h_bomba_ver, 2), round(h_bomba_inv, 2)]
})

print("=== RESULTADOS DE SIMULACION DINAMICA (DIA 3 - REGIMEN PERIODICO) ===")
print(tabla_resumen.to_string(index=False))


# ==============================================================================
# 5. GRAFICO COMPARATIVO VERANO VS. INVIERNO
# ==============================================================================

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 7.2), sharex=True)

# --- Panel superior: Verano (Enero) ---
ax1.plot(horas_ver, T_tanq_ver, color="#C85200", linewidth=2.3,
         label="Estanque $T_{tanque}$ (TT-301 / TT-302)")
ax1.plot(horas_ver, T_col_ver, color="#4D4D4D", linewidth=1.3, linestyle="--",
         label="Colectores $T_{col}$ (TT-101)")
ax1.axhline(T_objetivo_acs, color="#A50026", linewidth=1.0, linestyle=":",
            label="Setpoint entrega ACS (60 °C)")
ax1.fill_between(horas_ver, 0, 95, where=np.array(bomba_ver) > 0,
                 color="#FDE0A1", alpha=0.40, label="Bomba P-101 ON (TDIC-001)")
ax1.set_ylabel("Temperatura [°C]", fontsize=10)
ax1.set_ylim(0, 92)
ax1.set_title(
    f"Verano (Enero - Penalolen) | Fraccion Solar: {fs_ver:.1f}% | "
    f"Pico T_tanque: {T_max_ver:.1f} °C | Bomba activa: {h_bomba_ver:.1f} h/dia",
    fontsize=10.5, fontweight="bold"
)
ax1.grid(True, alpha=0.3)
ax1.legend(loc="upper left", fontsize=8.5, ncol=2, framealpha=0.92)

# --- Panel inferior: Invierno (Junio) ---
ax2.plot(horas_inv, T_tanq_inv, color="#006BA4", linewidth=2.3,
         label="Estanque $T_{tanque}$ (TT-301 / TT-302)")
ax2.plot(horas_inv, T_col_inv, color="#4D4D4D", linewidth=1.3, linestyle="--",
         label="Colectores $T_{col}$ (TT-101)")
ax2.axhline(T_objetivo_acs, color="#A50026", linewidth=1.0, linestyle=":",
            label="Setpoint entrega ACS (60 °C)")
ax2.fill_between(horas_inv, 0, 95, where=np.array(bomba_inv) > 0,
                 color="#FDE0A1", alpha=0.40, label="Bomba P-101 ON (TDIC-001)")
ax2.set_ylabel("Temperatura [°C]", fontsize=10)
ax2.set_xlabel("Hora del dia [horas]", fontsize=10)
ax2.set_ylim(0, 92)
ax2.set_xlim(0, 24)
ax2.set_xticks(np.arange(0, 25, 2))
ax2.set_title(
    f"Invierno (Junio - Penalolen) | Fraccion Solar: {fs_inv:.1f}% | "
    f"Pico T_tanque: {T_max_inv:.1f} °C | Bomba activa: {h_bomba_inv:.1f} h/dia",
    fontsize=10.5, fontweight="bold"
)
ax2.grid(True, alpha=0.3)
ax2.legend(loc="upper left", fontsize=8.5, ncol=2, framealpha=0.92)

plt.tight_layout()
plt.savefig("solar_thermal_dynamic_simulation.png", dpi=220)
print("\nGrafico guardado en: solar_thermal_dynamic_simulation.png")
