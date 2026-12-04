"""This study is done utilizing CEARun web output results from NASA's CEA Run tool. Specifically, the CEARun output in the cea_lox_rp1_70bar.pdf file is used to validate
these conditions. This CEARun was compiled on 3 December 2026.
"""
import nozzle
from rocketcea.cea_obj_w_units import CEA_Obj


oxidizer = 'LOX' # fuel oxidizer type. LOX is liquid oxygen, N2O is nitrous oxide, etc.
fuel = 'RP-1' # fuel type. RP-1 is kerosene, LH2 is liquid hydrogen, etc.
oxidizerNasa = 'LO2_NASA' # NASA specified oxidizer type for CEA. LO2_NASA is liquid oxygen, N2O is nitrous oxide, etc.
fuelNasa = 'RP1_NASA' # NASA specified fuel type for CEA. RP1_NASA is kerosene, LH2 is liquid hydrogen, etc.
Pc = 7.0e6  # chamber pressure in Pa
MR = 2.6    # mixture ratio (O/F)

CEARUNInputTc = 3672.33 # CEARUN result for chamber temp in K
CEARUNInputPc = 7.0e6 # CEARUN Input for chamber pressure in Pa (70 Bar) for future use
CEARUNOutputCMolM = 23.49 # CEARun output for chamber molar mass kg/kmol
CEARUNOutputCGamma = 1.1372 # CEARun output for chamber gamma unitless
CEARUNOutputTMolm = 23.818 # CEARun output for throat molar mass kg/kmol
CEARUNOutputTGamma = 1.1338 # CEARun output for throat gamma unitless

biliskirnr = CEA_Obj(oxName=oxidizer, fuelName=fuel, pressure_units='Pa', temperature_units='K')
hawk = CEA_Obj(oxName=oxidizerNasa, fuelName=fuelNasa, pressure_units='Pa', temperature_units='K')

print(f"Combustion Chamber Biliskirnr temperature: {biliskirnr.get_Tcomb(Pc = Pc, MR = MR)} K")
print(f"Combustion Chamber Hawk temperature: {hawk.get_Tcomb(Pc = Pc, MR = MR)} K")

#####################################################################################################################
# Differences in thermodynamic property databases can lead to variations in the computed results.
# These differences can accumulate and result in discrepancies due to a difference in enthalpies from the two different sources. That is, RocketCEA and CEARun use two different
# forms for RP1. They differ by roughly 9% in enthalpy. Which makes sense because RP1 isnt a molecule its a blend of hydrocarbons so there can be differences in the blend.
# Hawk computation matches NASA value for RP1 by nearly 0.001K so its tolerance can be tighter as it proved the near 7 K gap for biliskirnr is due to the difference in enthalpies
# between both RP1 models. To give room for Margin, Biliskirnr will use a tolerance of 10 K. With regard to the Hawk computation, its tolerance of 0.08 K is more than enough given
# the 0.001 K difference between the Hawk computation and the CEARun result, combined with the fact that CEA outputs only 2 decimal places for temperature, 
# so the tolerance of 0.08 K is more than enough to account for any rounding errors.
nozzle.check("Combustion chamber Biliskirnr temperature", biliskirnr.get_Tcomb(Pc = Pc, MR = MR), CEARUNInputTc, tolerance=10, shout=True)
nozzle.check("Combustion chamber Hawk temperature", hawk.get_Tcomb(Pc = Pc, MR = MR), CEARUNInputTc, tolerance=8e-2, shout=True)

cmolm_hawk = hawk.get_Chamber_MolWt_gamma(Pc = Pc, MR = MR)[0]
cgamma_hawk = hawk.get_Chamber_MolWt_gamma(Pc = Pc, MR = MR)[1]
tmolm_hawk = hawk.get_Throat_MolWt_gamma(Pc = Pc, MR = MR)[0]
tgamma_hawk = hawk.get_Throat_MolWt_gamma(Pc = Pc, MR = MR)[1]

print(f"Hawk Chamber molar mass: {cmolm_hawk} kg/kmol")
print(f"Hawk Chamber gamma: {cgamma_hawk}")
print(f"Hawk Throat Molar Mass: {tmolm_hawk} kg/kmol")
print(f"Hawk Throat gamma: {tgamma_hawk}")

# The tolerances need to be small enough to catch any significant errors. similar to interpolation steps between rows in steam tables. 
# So the value was chosen based off the CEARun output table when comparing both chamber and throat values. For example:
# the chamber and throat values for Molar mass are 23.49, and 23.818 respectively. between the chamber and throat, the values should not differ by large margins
# and thus the tolerances should fit between the margins. The same goes for gamma.
nozzle.check("Hawk Chamber molar mass", cmolm_hawk, CEARUNOutputCMolM, tolerance=0.1, shout=True)
nozzle.check("Hawk Chamber gamma", cgamma_hawk, CEARUNOutputCGamma, tolerance=0.001, shout=True)
nozzle.check("Hawk Throat Molar Mass", tmolm_hawk, CEARUNOutputTMolm, tolerance=0.1, shout=True)
nozzle.check("Hawk Throat gamma", tgamma_hawk, CEARUNOutputTGamma, tolerance=0.001, shout=True)