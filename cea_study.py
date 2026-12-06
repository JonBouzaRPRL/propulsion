"""This study is done utilizing CEARun web output results from NASA's CEA Run tool. Specifically, the CEARun output in the cea_lox_rp1_70bar.pdf file is used to validate
these conditions. This CEARun was compiled on 3 December 2026.
"""
import nozzle
import numpy as np
import matplotlib.pyplot as plt
from rocketcea.cea_obj_w_units import CEA_Obj


# step 2.1a inputs: propellants and operating point
oxidizer = 'LOX' # fuel oxidizer type. LOX is liquid oxygen, N2O is nitrous oxide, etc.
fuel = 'RP-1' # fuel type. RP-1 is kerosene, LH2 is liquid hydrogen, etc.
oxidizerNasa = 'LO2_NASA' # NASA specified oxidizer type for CEA. LO2_NASA is liquid oxygen, N2O is nitrous oxide, etc.
fuelNasa = 'RP1_NASA' # NASA specified fuel type for CEA. RP1_NASA is kerosene, LH2 is liquid hydrogen, etc.
Pc = 7.0e6  # chamber pressure in Pa
MR = 2.6    # mixture ratio (O/F)


# step 2.2a input
R_universal = 8314.46 # universal gas constant in J/kmol K (divide by molar mass to get the gas's own R)

# step 2.1b inputs: CEARUN values from cea_lox_rp1_70bar.pdf
CEARUNInputTc = 3672.33 # CEARUN result for chamber temp in K
CEARUNInputPc = 7.0e6 # CEARUN Input for chamber pressure in Pa (70 Bar) for future use
CEARUNOutputCMolM = 23.49 # CEARun output for chamber molar mass kg/kmol
CEARUNOutputCGamma = 1.1372 # CEARun output for chamber gamma unitless
CEARUNOutputTMolm = 23.818 # CEARun output for throat molar mass kg/kmol
CEARUNOutputTGamma = 1.1338 # CEARun output for throat gamma unitless
CEARUNOutputExitMach = 3.081 # CEARun output for exit Mach


# step 2.1a: RocketCEA objects. biliskirnr uses RocketCEA's own LOX/RP-1 data, hawk uses the NASA data that CEARUN uses
biliskirnr = CEA_Obj(oxName=oxidizer, fuelName=fuel, pressure_units='Pa', temperature_units='K')
hawk = CEA_Obj(oxName=oxidizerNasa, fuelName=fuelNasa, pressure_units='Pa', temperature_units='K', cstar_units='m/s')

# step 2.1a: chamber temperature
print(f"Combustion Chamber Biliskirnr temperature: {biliskirnr.get_Tcomb(Pc = Pc, MR = MR)} K")
print(f"Combustion Chamber Hawk temperature: {hawk.get_Tcomb(Pc = Pc, MR = MR)} K")

#####################################################################################################################
# step 2.1b-2: chamber temperature checks against CEARUN
# Differences in thermodynamic property databases can lead to variations in the computed results.
# These differences can accumulate and result in discrepancies due to a difference in enthalpies from the two different sources. That is, RocketCEA and CEARun use two different
# forms for RP1. They differ by roughly 9% in enthalpy. Which makes sense because RP1 isnt a molecule its a blend of hydrocarbons so there can be differences in the blend.
# Hawk computation matches NASA value for RP1 by nearly 0.001K so its tolerance can be tighter as it proved the near 7 K gap for biliskirnr is due to the difference in enthalpies
# between both RP1 models. To give room for Margin, Biliskirnr will use a tolerance of 10 K. With regard to the Hawk computation, its tolerance of 0.08 K is more than enough given
# the 0.001 K difference between the Hawk computation and the CEARun result, combined with the fact that CEA outputs only 2 decimal places for temperature,
# so the tolerance of 0.08 K is more than enough to account for any rounding errors.
nozzle.check("Combustion chamber Biliskirnr temperature", biliskirnr.get_Tcomb(Pc = Pc, MR = MR), CEARUNInputTc, tolerance=10, shout=True)
nozzle.check("Combustion chamber Hawk temperature", hawk.get_Tcomb(Pc = Pc, MR = MR), CEARUNInputTc, tolerance=8e-2, shout=True)

# step 2.1b-3: chamber and throat molar mass and gamma
cmolm_hawk = hawk.get_Chamber_MolWt_gamma(Pc = Pc, MR = MR)[0]
cgamma_hawk = hawk.get_Chamber_MolWt_gamma(Pc = Pc, MR = MR)[1]
tmolm_hawk = hawk.get_Throat_MolWt_gamma(Pc = Pc, MR = MR)[0]
tgamma_hawk = hawk.get_Throat_MolWt_gamma(Pc = Pc, MR = MR)[1]

print(f"Hawk Chamber molar mass: {cmolm_hawk} kg/kmol")
print(f"Hawk Chamber gamma: {cgamma_hawk}")
print(f"Hawk Throat Molar Mass: {tmolm_hawk} kg/kmol")
print(f"Hawk Throat gamma: {tgamma_hawk}")

# step 2.1b-3 checks: hawk uses the same NASA data as CEARUN, so the only expected gap is the PDF's rounding
# (molar mass printed to 0.001, gamma to 0.0001). Like the step between rows in a steam table, each tolerance must
# also be smaller than the chamber-to-throat change, so a swapped station fails:
# molar mass: step 23.818 - 23.490 = 0.328 kg/kmol, tolerance 0.1. gamma: step 1.1372 - 1.1338 = 0.0034, tolerance 0.001.
nozzle.check("Hawk Chamber molar mass", cmolm_hawk, CEARUNOutputCMolM, tolerance=0.1, shout=True)
nozzle.check("Hawk Chamber gamma", cgamma_hawk, CEARUNOutputCGamma, tolerance=0.001, shout=True)
nozzle.check("Hawk Throat Molar Mass", tmolm_hawk, CEARUNOutputTMolm, tolerance=0.1, shout=True)
nozzle.check("Hawk Throat gamma", tgamma_hawk, CEARUNOutputTGamma, tolerance=0.001, shout=True)


# step 2.2a: characteristic velocity c* from hawk's chamber properties
# Pc and A_t cancel out of c* = Pc * A_t / mdot, so only Tc, R and gamma are left
hawkCtemp = hawk.get_Tcomb(Pc = Pc, MR = MR) # hawk chamber temperature in K
mdot_per_PcAt = (1 / (np.sqrt((R_universal/cmolm_hawk) * hawkCtemp))) * np.sqrt(cgamma_hawk) * (2/(cgamma_hawk+1))**((cgamma_hawk+1)/(2*(cgamma_hawk-1))) # mdot / (Pc * A_t), s/m
cstar = 1 / mdot_per_PcAt

print(f"Computed Characteristic Velocity for Hawk: ", cstar, "m/s")
print(f"Hawks RocketCEA Cstar: ", hawk.get_Cstar(Pc=Pc, MR=MR), "m/s")

# step 2.2a check: the ideal formula holds the chamber gamma and molar mass constant all the way to the throat,
# while CEA lets the gas change on the way, so the two c* values differ slightly. Measured gap: 1.16 m/s (0.06%).
# A 3 m/s tolerance (0.17%) gives about 2.6x margin and still catches a real input error (tens of m/s or more).
nozzle.check("Hawk Cstar", cstar, hawk.get_Cstar(Pc=Pc, MR=MR), tolerance = 3, shout=True)

# step 2.2a: compare with Milestone 1's c* (3500 K, 22 kg/kmol, gamma 1.2)
# molar mass has the biggest effect in lowering cstar while chamber temp and changes in gamma counter the Molar Mass Effect.
print(f"Percent Difference between Milestone 1 and Hawk CStar: ", ((cstar-nozzle.cstar)/nozzle.cstar)*100)

hawk_mach = nozzle.MCaller(cgamma_hawk)

R = R_universal / cmolm_hawk

hawk_temp = nozzle.TempRatio(cgamma_hawk, hawk_mach)
hawk_p = nozzle.PressureRatio(cgamma_hawk, hawk_temp)

hawk_Tx = hawk_temp * hawkCtemp
hawk_Px = hawk_p * Pc

soundspeed = np.sqrt(cgamma_hawk * R * hawk_Tx)
hawk_u = hawk_mach * soundspeed

# array test print lines.
# print(f"Hawk T(x): ", hawk_Tx)
# print(f"Hawk P(x): ", hawk_Px)
# print(f"Hawk v(x): ", hawk_u)

hawk_exit_Mach = hawk_mach[-1]
hawk_exit_Temp = hawk_Tx[-1]
hawk_exit_Pressure = hawk_Px[-1]
hawk_exit_Velocity = hawk_u[-1]

print(f"Hawk Exit Mach: ", hawk_exit_Mach, "Hawk Exit Temp: ", hawk_exit_Temp, "K", "Hawk Exit Pressure: ", hawk_exit_Pressure, "Pa", "Hawk Exit Velocity: ", hawk_exit_Velocity, "m/s")

print(f"M1 v Hawk % diffs: ", "Exit Mach: ", (((hawk_exit_Mach-nozzle.exitMach)/(nozzle.exitMach))*100), "Exit Temp: ", (((hawk_exit_Temp-nozzle.Tx[-1])/(nozzle.Tx[-1])*100)))
print(f"M1 v Hawk % diffs continued: ", "Exit Pressure: ", ((hawk_exit_Pressure-nozzle.exitPressure)/(nozzle.exitPressure)*100), "Exit Velocity: ", ((hawk_exit_Velocity-nozzle.exitVelocity)/(nozzle.exitVelocity)*100))

# Mach number tolerance is chosen to be 0.03 due to the variations in Gamma under the CEARun output compared to the hawk output. In this output hawk has a constant gamma
# whereas CEARun allows the gamma to change across the flow which would result in a gap between values of about 3.10 to 3.08 which results in a 0.75% gap or 0.023 mach difference.
# this results in a margin of 1.3x though with our current values so tolerances would need to be adjusted for different engine checks. Specifically the margin is tight enough to
# cover the systematic frozen-gamma gap while accounting for CEARun's decimal limitations. Its also a tight enough tolerance for the check to catch the changes in mach number
# for incorrect gamma inputs that are marginally different than the intended. For example, a gamma of 1.2 moves mach 0.17 which will exceed the tolerance here.
nozzle.check("Hawk Exit Mach Compared to CEARun", hawk_exit_Mach, CEARUNOutputExitMach, tolerance=0.03, shout=True)

hawk_mdot = mdot_per_PcAt * Pc * nozzle.A_t

hawk_F_sl= hawk_mdot * hawk_exit_Velocity + (hawk_exit_Pressure - nozzle.pa) * nozzle.A_e # sea level Thrust
hawk_F_vac = hawk_mdot * hawk_exit_Velocity + (hawk_exit_Pressure - 0) * nozzle.A_e # vaccum Thrust
hawk_C_Fsl = hawk_F_sl / (Pc * nozzle.A_t)
hawk_C_Fvac = hawk_F_vac / (Pc * nozzle.A_t)
hawk_Isp_sl = hawk_F_sl / (hawk_mdot * nozzle.g0)
hawk_Isp_vac = hawk_F_vac / (hawk_mdot * nozzle.g0)

print(f"Hawk Mass Flow: ", hawk_mdot, "kg/s")
print(f"Hawk Sea Level Thrust: ", hawk_F_sl, "N")
print(f"Hawk Vacuum Thrust: ", hawk_F_vac, "N")
print(f"Hawk Sea Level CF: ", hawk_C_Fsl)
print(f"Hawk Vacuum CF: ", hawk_C_Fvac)
print(f"Hawk Sea Level ISP: ", hawk_Isp_sl, "s")
print(f"Hawk Vacuum ISP: ", hawk_Isp_vac, "s")

# step 2.2c: % difference of each hawk value from Milestone 1 (lines written by Claude at the user's request; same formula as 2.2a/2.2b) (user add: its a repetitive step. saves time)
print(f"M1 v Hawk % diff Mass Flow: ", ((hawk_mdot-nozzle.mdot)/(nozzle.mdot))*100)
print(f"M1 v Hawk % diff Sea Level Thrust: ", ((hawk_F_sl-nozzle.F_sl)/(nozzle.F_sl))*100)
print(f"M1 v Hawk % diff Vacuum Thrust: ", ((hawk_F_vac-nozzle.F_vac)/(nozzle.F_vac))*100)
print(f"M1 v Hawk % diff Sea Level CF: ", ((hawk_C_Fsl-nozzle.C_Fsl)/(nozzle.C_Fsl))*100)
print(f"M1 v Hawk % diff Vacuum CF: ", ((hawk_C_Fvac-nozzle.C_Fvac)/(nozzle.C_Fvac))*100)
print(f"M1 v Hawk % diff Sea Level ISP: ", ((hawk_Isp_sl-nozzle.Isp_sl)/(nozzle.Isp_sl))*100)
print(f"M1 v Hawk % diff Vacuum ISP: ", ((hawk_Isp_vac-nozzle.Isp_vac)/(nozzle.Isp_vac))*100)

#vacuum isp call, assumes equilibrium flow
hawk_CEA_Isp_vac = hawk.get_Isp(Pc=Pc, MR=MR, eps = nozzle.eps)

print(f"Isp gap: ", hawk_Isp_vac - hawk_CEA_Isp_vac)

# a 1 second tolerance accounts for the lack of recombination of exhaust products during the flow in the hawk ISP calculation. This lack of 
# recombination inherently causes a negative difference between RocketCEA's calculation which allows for some recombination from dissociation and thus has a small increase
# in the exhaust energy and thus will have a marginally higher ISP. This difference is calculated to be roughly 0.6607 s higher than hawk so the tolerance is set for a 1.0 s
# gap to catch input deviations. This results in a 1.5x margin
nozzle.check("Hawk and RocketCEA Vac ISP", hawk_Isp_vac, hawk_CEA_Isp_vac, tolerance=1.0, shout=True)

MRarray = np.linspace(1.5, 4.0, 50) # oxidizer to fuel mass ratio, unitless

tArray = []
isparray = []

for mr in MRarray:
    x = hawk.get_Tcomb(Pc=Pc, MR=mr)
    y = hawk.get_Isp(Pc=Pc, MR=mr, eps=nozzle.eps)
    tArray.append(x)
    isparray.append(y)

tempArray = np.array(tArray)
ispArray_vac = np.array(isparray)
print(tempArray)
print(ispArray_vac)

print(np.max(tempArray), "K")
print(np.max(ispArray_vac), "s")

print(np.argmax(tempArray), "max temp K index")
print(np.argmax(ispArray_vac), "max isp s index")
print(f"Mixture Ratio for max chamber temp: ", MRarray[np.argmax(tempArray)], "unitless") # unitless
print(f"Mixture Ratio for max ISP: ", MRarray[np.argmax(ispArray_vac)], "unitless") # unitless 

fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True, figsize=(12,8))
fig.suptitle(f"Chamber Temp and ISP v Mixture Ratio for O/F: {oxidizerNasa} + {fuelNasa}, Chamber Pressure: {Pc/1e6} MPa, eps: {nozzle.eps}")
ax1.set_ylabel('Chamber Temp (K)')
ax1.grid(True)
ax1.plot(MRarray, tempArray, color='orange')
ax1.plot(MRarray[np.argmax(tempArray)], np.max(tempArray), '*', label='Peak Temp', color='orange', markersize=10)
ax1.legend()
ax2.set_xlabel('Mixture Ratio O/F (unitless)')
ax2.set_ylabel('Vacuum Specific Impulse (s)')
ax2.plot(MRarray, ispArray_vac, color='black')
ax2.plot(MRarray[np.argmax(ispArray_vac)], np.max(ispArray_vac),'*', label='Peak Isp', color='black', markersize=10)
ax2.grid(True)
ax2.legend()
plt.savefig('mr_sweep.png')
plt.show()