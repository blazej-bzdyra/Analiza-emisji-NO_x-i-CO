#projekt MKWS 
import cantera as ct
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

#definicja składników i paliw
CH4_X = 0.96
CO2_X = 0.04

h2_range = list(range(0, 100, 5)) + [100]

phi    = 0.55
T_wlot = 673    # K   — temperatura po sprężarce
p_wlot = 20e5   # Pa  — 20 bar
tau    = 2e-3   # ms   — czas przebywania w komorze spalania
tau_dopalania = 20e-3 # ms — czas dopalania

Q_arr         = np.zeros(len(h2_range))
NOx_arr       = np.zeros(len(h2_range))
CO_arr        = np.zeros(len(h2_range))
CO2_arr       = np.zeros(len(h2_range))
T_ad_arr      = np.zeros(len(h2_range))
NOx_mgNm3_arr = np.zeros(len(h2_range))
CO_mgNm3_arr  = np.zeros(len(h2_range))

#definicja mieszanki
def biometan_h2_composition(h2_percent): # funkcja do obliczania składu mieszanki biometan + wodór

    h2_X   = h2_percent / 100.0
    blend_X = 1.0 - h2_X   # część przypadająca na biometan
    return {
        "CH4": CH4_X * blend_X,
        "CO2": CO2_X * blend_X,
        "H2":  h2_X,
    }

gas = ct.Solution('gri30.yaml')  #mechanizm reakcji GRI-Mech 3.0

for i, h2_percent in enumerate(h2_range):

    paliwo = biometan_h2_composition(h2_percent)

    gas.set_equivalence_ratio(phi=phi, fuel=paliwo, oxidizer="O2:0.21, N2:0.79")

    #obliczanie ciepla spalania
    gas.TP = 289.15, 101325
    Y_paliwo = (gas.Y[gas.species_index("CH4")] +
                gas.Y[gas.species_index("H2")]  +
                gas.Y[gas.species_index("CO2")])
    h_s = gas.enthalpy_mass
    gas.equilibrate('TP')
    h_p = gas.enthalpy_mass
    Q_arr[i] = (h_s - h_p) / 1e6 / Y_paliwo

    #Symulacja spalania w komorze spalania
    gas.set_equivalence_ratio(phi=phi, fuel=paliwo, oxidizer="O2:0.21, N2:0.79")
    gas.TP = T_wlot, p_wlot

    wlot = ct.Reservoir(gas, clone=True) #wlot mieszanki o zadanych parametrach

    gas.set_equivalence_ratio(phi=phi, fuel=paliwo, oxidizer="O2:0.21, N2:0.79")
    gas.TP = T_wlot, p_wlot

    gas.equilibrate('HP') #obliczanie temperatury adiabatycznej aby zapewnić spalanie
    T_ad_arr[i] = gas.T

    r = ct.IdealGasConstPressureReactor(gas, clone=True)  #reaktor do symulacji spalania w komorze spalania, p=const
    wylot = ct.Reservoir(gas, clone=True)  #wylot spalin z komory spalania
    mfc   = ct.MassFlowController(wlot, r) #kontroluje strumień masowy
    mfc.mass_flow_rate = r.mass / tau      #strumień masowy taki aby gaz przebywał czas tau w komorze
    pc    = ct.PressureController(r, wylot, primary=mfc)  #gwarantuje prace izobaryczną

    sim = ct.ReactorNet([r]) #solver
    sim.advance_to_steady_state() #symulacja spalania aż do stanu ustalonego
    

    # Strefa dopalania - zakładamy ze proces jest adiabatyczny i trwa 20 ms
    gas.TPY = r.phase.T, p_wlot, r.phase.Y
    pfr     = ct.IdealGasConstPressureReactor(gas, clone=True) #p=const
    sim_pfr = ct.ReactorNet([pfr])
    sim_pfr.advance(tau_dopalania) #solver - czas dopalania 20 ms
   
    stan = pfr.phase

#jednostki
    #przeliczanie spalin na ppm  
    NOx_ppm    = (stan["NO"].X[0] + stan["NO2"].X[0]) * 1e6
    CO_ppm     =  stan["CO"].X[0]  * 1e6
    O2_spaliny = stan["O2"].X[0]  * 100

    korekcja = (21 - 15) / (21 - O2_spaliny) #korekcja do 15% O2 w spalinach

    NOx_arr[i]  = NOx_ppm  * korekcja
    CO_arr[i]   = CO_ppm   * korekcja
    CO2_arr[i]  = stan["CO2"].X[0] * 100

    przelicznik_co  = 28 / 22.4  # przelicznik z ppm na mg/Nm3
    przelicznik_nox = 46 / 22.4  # dla no2

    # NOx wyrażone jako ekwiwalent NO2
    NOx_mgNm3_arr[i] = NOx_arr[i] * przelicznik_nox
    CO_mgNm3_arr[i]  = CO_arr[i]  * przelicznik_co

#Dane
print(f"{'H2 [%]':>8} {'Q [MJ/kg]':>12} {'T_ad [K]':>10} "
        f"{'NOx [ppm]':>10} {'CO [ppm]':>10} "
        f"{'NOx [mg/Nm³]':>13} {'CO [mg/Nm³]':>12} {'CO2 [%]':>9}")
print("-" * 90)
for j in range(len(h2_range)):
    print(f"{h2_range[j]:>8} {Q_arr[j]:>12.3f} {T_ad_arr[j]:>10.1f} "
            f"{NOx_arr[j]:>10.2f} {CO_arr[j]:>10.2f} "
            f"{NOx_mgNm3_arr[j]:>13.2f} {CO_mgNm3_arr[j]:>12.2f} {CO2_arr[j]:>9.3f}")
print()

print("Symulacja gotowa")




# Ciepło spalania odniesione do 1 m³ paliwa
# ρ_paliwa = p·M/(R·T) z gazu doskonałego przy warunkach odniesienia
M_CH4 = 16.04e-3   # kg/mol
M_CO2 = 44.01e-3   # kg/mol
M_H2  =  2.016e-3  # kg/mol
R_gas =  8.314     # J/Kmol
T_ref = 289.15     # K
p_ref = 101325   # Pa

Q_vol_arr = np.zeros(len(h2_range))
for i, h2_percent in enumerate(h2_range):
    h2_X_mol  = h2_percent / 100.0
    blend_X   = 1.0 - h2_X_mol
    M_mix     = (CH4_X * blend_X * M_CH4 +
                 CO2_X * blend_X * M_CO2 +
                 h2_X_mol        * M_H2)   # kg/mol
    rho_paliwa     = p_ref * M_mix / (R_gas * T_ref)  # kg/m³
    Q_vol_arr[i]   = Q_arr[i] * rho_paliwa             # MJ/m³



#wykresy
N_TICKS  = 6
FIG_SIZE = (10, 6) 
plt.rcParams['figure.dpi'] = 100

# ciepło spalania vs udział H2
plt.figure(figsize=FIG_SIZE)
plt.plot(h2_range, Q_arr, color="black")
plt.xlabel("Udział H2 [%]")
plt.ylabel("Ciepło spalania [MJ/kg]")
plt.title("Ciepło spalania mieszanki biometan-H2")
plt.grid(True)
plt.tight_layout()
plt.show()

# NOx i CO vs udział H2
fig, axA = plt.subplots(figsize=FIG_SIZE)
axB = axA.twinx()
axA.plot(h2_range, NOx_mgNm3_arr, color="tab:red",  label="NOx")
axB.plot(h2_range, CO_mgNm3_arr,  color="tab:blue", label="CO")
axA.set_xlabel("Udział H2 [%]")
axA.set_ylabel("NOx [mg/Nm³ @ 15% O₂]", color="black")
axB.set_ylabel("CO [mg/Nm³ @ 15% O₂]",  color="black")
axA.tick_params(axis="y", labelcolor="black")
axB.tick_params(axis="y", labelcolor="black")
axA.yaxis.set_major_locator(MaxNLocator(nbins=N_TICKS))
axB.yaxis.set_major_locator(MaxNLocator(nbins=N_TICKS))
axA.grid(True)
linesA, labelsA = axA.get_legend_handles_labels()
linesB, labelsB = axB.get_legend_handles_labels()
axA.legend(linesA + linesB, labelsA + labelsB, loc="upper left")
plt.title("NOx i CO")
plt.tight_layout()
plt.show()

# NOx i T adiabatyczna vs udział H2
fig, axC = plt.subplots(figsize=FIG_SIZE)
axD = axC.twinx()
axC.plot(h2_range, NOx_mgNm3_arr, color="tab:red",    label="NOx")
axD.plot(h2_range, T_ad_arr,      color="tab:orange", label="T_ad")
axC.set_xlabel("Udział H2 [%]")
axC.set_ylabel("NOx [mg/Nm³ @ 15% O₂]", color="black")
axD.set_ylabel("T adiabatyczna [K]",     color="black")
axC.tick_params(axis="y", labelcolor="black")
axD.tick_params(axis="y", labelcolor="black")
axC.yaxis.set_major_locator(MaxNLocator(nbins=N_TICKS))
axD.yaxis.set_major_locator(MaxNLocator(nbins=N_TICKS))
axC.grid(True)
linesC, labelsC = axC.get_legend_handles_labels()
linesD, labelsD = axD.get_legend_handles_labels()
axC.legend(linesC + linesD, labelsC + labelsD, loc="upper left")
plt.title("NOx i T adiabatyczna")
plt.tight_layout()
plt.show()

# NOx i CO vs T adiabatyczna
fig, axE = plt.subplots(figsize=FIG_SIZE)
axF = axE.twinx()
axE.plot(T_ad_arr, NOx_mgNm3_arr, color="tab:red",  label="NOx")
axF.plot(T_ad_arr, CO_mgNm3_arr,  color="tab:blue", label="CO")
axE.set_xlabel("T adiabatyczna [K]")
axE.set_ylabel("NOx [mg/Nm³ @ 15% O₂]", color="black")
axF.set_ylabel("CO [mg/Nm³ @ 15% O₂]",  color="black")
axE.tick_params(axis="y", labelcolor="black")
axF.tick_params(axis="y", labelcolor="black")
axE.yaxis.set_major_locator(MaxNLocator(nbins=N_TICKS))
axF.yaxis.set_major_locator(MaxNLocator(nbins=N_TICKS))
axE.grid(True)
linesE, labelsE = axE.get_legend_handles_labels()
linesF, labelsF = axF.get_legend_handles_labels()
axE.legend(linesE + linesF, labelsE + labelsF, loc="upper left")
plt.title("NOx i CO vs T adiabatyczna")
plt.tight_layout()
plt.show()
# Wykres 5: CO2 vs udział H2
plt.figure(figsize=FIG_SIZE)
plt.plot(h2_range, CO2_arr, color="tab:green")
plt.xlabel("Udział H2 [%]")
plt.ylabel("CO₂ w spalinach [%]")
plt.title("Zawartość CO₂ w spalinach")
plt.grid(True)
plt.tight_layout()
plt.show()

# Wykres 6: ciepło spalania odniesione do 1 m³ paliwa
plt.figure(figsize=FIG_SIZE)
plt.plot(h2_range, Q_vol_arr, color="black")
plt.xlabel("Udział H2 [%]")
plt.ylabel("Ciepło spalania [MJ/m³]")
plt.title("Ciepło spalania mieszanki biometan-H2\nodniesione do 1 m³ paliwa")
plt.grid(True)
plt.tight_layout()
plt.show()

# Wykres 7: NOx i CO [mg/Nm³ @ 15% O₂] vs udział H2
fig, axG = plt.subplots(figsize=FIG_SIZE)
axH = axG.twinx()
axG.plot(h2_range, NOx_mgNm3_arr, color="tab:red",  label="NOx")
axH.plot(h2_range, CO_mgNm3_arr,  color="tab:blue", label="CO")
axG.axhline(y=40, color="tab:red",  linestyle="--", linewidth=1.2, label="Limit NOx = 40 mg/Nm³")

axG.set_xlabel("Udział H2 [%]")
axG.set_ylabel("NOx [mg/Nm³ @ 15% O₂]", color="black")
axH.set_ylabel("CO [mg/Nm³ @ 15% O₂]",  color="black")
axG.tick_params(axis="y", labelcolor="black")
axH.tick_params(axis="y", labelcolor="black")
axG.yaxis.set_major_locator(MaxNLocator(nbins=N_TICKS))
axH.yaxis.set_major_locator(MaxNLocator(nbins=N_TICKS))
axG.grid(True)
linesG, labelsG = axG.get_legend_handles_labels()
linesH, labelsH = axH.get_legend_handles_labels()
axG.legend(linesG + linesH, labelsG + labelsH, loc="upper left")
plt.title("NOx i CO w spalinach [mg/Nm³ @ 15% O₂]")
plt.tight_layout()
plt.show()