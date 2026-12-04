"""Propulsion analysis functions for nozzle flow. In this calculator we assume the flow is isentropic and the ideal working fluid is air.
The real case working fluid is the combustion gas with molar mass 22 kg/kmol and gamma = 1.2.
The functions calculate the temperature, pressure, and density ratios for a given Mach number using the isentropic flow relations. 

that is:

the ideal gas follows the calorically perfect assumption (constant gamma = 1.4) for the ideal case

and gamma = 1.2 for the real cases

and 

we assume steady state and 1D flow.

"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq as bq


# step 1-4 inputs: gamma and known values for the T/Tstag, P/Pstag, rho/rhostag checks
Gamma = 1.4 # assuming air as the working fluid, the ratio of specific heats (Cp/Cv) is approximately 1.4 for diatomic gases like air at standard conditions.
M_Known = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0] # Mach numbers for which we want to calculate the ratios
T_TstagExpecteds= [1.0000, 0.9524, 0.8333, 0.6897, 0.5556, 0.4444, 0.3571, 0.2381, 0.1667] # Temperature ratios for the corresponding Mach numbers
P_PstagExpecteds = [1.0000, 0.8430, 0.5283, 0.2724, 0.1278, 0.05853, 0.02722, 0.006586, 0.001890] # Pressure ratios for the corresponding Mach numbers
rho_rhostagExpecteds = [1.0000, 0.8852, 0.6339, 0.3950, 0.2300, 0.1317, 0.07623, 0.02766, 0.01134]  # Density Ratios of corresponding mach numbers

# step 6 inputs: known A/A* values and their Mach numbers
area_RatioExpecteds = [1.3398, 1.000, 1.1762, 1.6875, 2.6367, 4.2346, 10.7188] # Area ratios for the corresponding Mach numbers
area_Mach = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0] # Mach numbers for which we want to calculate the area ratios

# plot ranges: mach_Range is step 5, areaMach_Range is step 6
mach_Range = np.linspace(0, 5, 200) # mach number range for plotting ratios
areaMach_Range = np.linspace(0.1, 4, 200) # mach number range for plotting area ratio

# step 7 (subsonic) and step 8 (supersonic) round trip test Mach numbers
subsonic_mach_range = [0.1, 0.3, 0.5, 0.7, 0.9] # subsonic mach number test range 
supersonic_mach_range = [1.0, 1.5, 2.0, 2.5, 3.0, 4.0] # supersonic mach number test range 

#step 9 nozzle construction parameters

r_t = 0.025 # throat radius in meters
CR = 4 # contraction ratio Inlet Area / Throat Area
eps = 10 # expansion ratio Exit Area / Throat Area
theta_c = np.radians(30) # converging half angle in degrees converted to radians
theta_d = np.radians(15) # divergence half angle in degrees converted to radians

# step 11 real inputs 
CP = 7.0e6 # Chamber Pressure in Pascals
CT = 3500 # Chamber Temperature in Kelvin
engineGamma = 1.20 # engine Gamma
molar_mass = 22.0 # Molar Mass in kg/kmol
R = 8314.46 / molar_mass # Gas Constant proportional to molar mass, J/kgK

# step 12 inputs
pa = 101325 # pressure, ambient in pascals
g0 = 9.80665 # gravity at sea level in m/s**2

#step 13 eps array

eps_array = np.linspace(2, 100, 200) # array of eps values to plot

# step 1: temperature ratio function (docstrings added in step 3, np.any for arrays added in step 5)
def TempRatio(Gamma, MachNum):
    """
    Calculate the temperature ratio for the flow utilizing the following equation:

    T/Tstag = 1 / (1 + ((Gamma - 1) / 2) * MachNum^2)

    Parameters:
    Gamma (float): Ratio of specific heats (Cp/Cv) for the gas.
    MachNum (float): Mach number of the flow speed.

    Returns:
    float: Temperature ratio T/Tstag for the flow
    """
    if np.any(MachNum < 0):
        raise ValueError("Mach number must be 0 or higher for flow.")
    
    T_Tstag = 1/((1+((Gamma-1)/2)*MachNum**2))
    
    return T_Tstag

# step 2: pressure and density ratio functions

def PressureRatio(Gamma, t_Tstag):
    """
    Calculate the pressure ratio for the flow utilizing the following equation:
    P/Pstag = (T/Tstag)^(Gamma/(Gamma-1))

    Parameters:
    Gamma (float): Ratio of specific heats (Cp/Cv) for the gas.
    t_Tstag (float): Temperature ratio T/Tstag for the flow.

    Returns:
    float: Pressure ratio P/Pstag for the flow
    """
    if np.any(t_Tstag <=0) or np.any(t_Tstag > 1):
        raise ValueError("Temperature ratio must be between 0 and 1 for flow.")
    
    P_Pstag = t_Tstag**(Gamma/(Gamma-1))
    
    return P_Pstag

def DensityRatio(Gamma, t_Tstag):
    """
    Calculate the density ratio for the flow utilizing the following equation:
    rho/rhostag = (T/Tstag)^(1/(Gamma-1))

    Parameters:
    Gamma (float): Ratio of specific heats (Cp/Cv) for the gas.
    t_Tstag (float): Temperature ratio T/Tstag for the flow.

    Returns:
    float: Density ratio rho/rhostag for the flow
    """
    if np.any(t_Tstag <=0) or np.any(t_Tstag > 1):
        raise ValueError("Temperature ratio must be between 0 and 1 for flow.")
    
    rho_rhostag = t_Tstag**(1/(Gamma-1))
    
    return rho_rhostag

# step 4: PASS/FAIL check helper
def check(label, computed, expected, tolerance=1e-4, shout=False):
    """validation check computations for known values.
    Shout is a boolean flag to print the passed result of the check

    Parameters: 
    Label (str) for the check
    computed: The computed (float) value from the function
    expected: The expected (float) value for the check
    tolerance: The acceptable (float) difference between computed and expected values"""
    if abs(computed - expected) > tolerance:
        print(f"Check failed for {label}: computed {computed}, expected {expected}")
        return False
    if shout == True:
        print(f"Check passed for {label}: computed {computed}, expected {expected}")
    return True


# step 6: area ratio A/A* vs Mach number
def area_Ratio(Gamma, MachNum):
    """
    Calculate the nozzle area and throat arearatio for the flow utilizing the following equation:
    A/A* = (1/MachNum) * ((2/(Gamma+1)) * (1 + ((Gamma-1)/2) * MachNum^2))^((Gamma+1)/(2*(Gamma-1)))

    Parameters:
    Gamma (float): Ratio of specific heats (Cp/Cv) for the gas.
    MachNum (float): Mach number of the flow speed.
    A = cross sectional area of the nozzle at a given point
    A* = cross sectional area of the nozzle at the throat

    Returns:
    float: Area ratio A/A* for the flow
    """
    if np.any(MachNum <= 0):
        raise ValueError("Mach number must be greater than 0 for area ratio calculation.")
    
    area_ratio = (1/MachNum) * ((2/(Gamma+1)) * (1 + ((Gamma-1)/2) * MachNum**2))**((Gamma+1)/(2*(Gamma-1)))
    
    return area_ratio


# step 7: Mach number from A/A* with brentq (subsonic); step 8 added the supersonic flag
def MRootFinder(Gamma, target_area_ratio, supersonic=False):
    """Finds mach number for given target area ratio using brentq root finding method:
    
    Parameters:
    Gamma (float): Ratio of specific heats (Cp/Cv) for the gas.
    target_area_ratio (float): The target area ratio A/A* for which we want to
    find the corresponding Mach number.
    A/A* (float): The area ratio A/A* for the flow.
        A = Cross Sectional Area of point of interest
        A* = Cross sectional area of throat
    Supersonic (bool) default False: If True, find the supersonic Mach number (M>=1). If False, find the subsonic Mach number (0<M<=1).

    returns:
    Mach Number (float): 
        If Supersonic False: The Subsonic (0<M<=1) Mach number corresponding to the given target area ratio. 
        If Supersonic True: The Supersonic (M>=1) Mach number corresponding to the given target area ratio.
    Raises:
    ValueError if A/A* < 1
    """
    def area_ratio_func(MachNum, target_area_ratio):
        return area_Ratio(Gamma, MachNum) - target_area_ratio
    
    if target_area_ratio < 1:
        raise ValueError("Target area ratio must be at least 1 for subsonic flow.")

    if supersonic:
        mach_number = bq(area_ratio_func, 1, 50, args=(target_area_ratio,))
    else:
        # Find the Mach number using brentq root finding method
        mach_number = bq(area_ratio_func, 1e-6, 1, args=(target_area_ratio,))

    return mach_number

# step 5 (T, P, rho) and step 6 (A/A*): arrays over the Mach ranges for plotting
TempRatios = TempRatio(Gamma, mach_Range)
PressureRatios = PressureRatio(Gamma, TempRatios)
DensityRatios = DensityRatio(Gamma, TempRatios)
area_ratios = area_Ratio(Gamma, areaMach_Range)

# step 9 nozzle construction

r_inlet = r_t * np.sqrt(CR) # radius inlet
Lc = (r_inlet - r_t)/ np.tan(theta_c)

r_exit = r_t * np.sqrt(eps) # radius exit
Ld = (r_exit - r_t) / np.tan(theta_d) # 

def nozzle(r_t, CR, eps, theta_c, theta_d):
    """nozzle construction formula
    
    Parameters:
    r_t (float): nozzle throat radius (m)
    CR (float): Contraction Ratio. Ratio of Inlet Area and Throat Area.
    eps (float): epsilon, expansion ratio of the nozzle, the area of the exit divided by the throat.
    theta_c (float): converging section half angle in radians.
    theta_d (float): diverging section half angle in radians.
    
    Returns:
    x (numpy array): length position through the axis (m).
    r (numpy array): radius as a function of x (m).
    """

    r_inlet = r_t * np.sqrt(CR) # radius inlet
    Lc = (r_inlet - r_t)/ np.tan(theta_c) # length of converging section

    r_exit = r_t * np.sqrt(eps) # radius exit
    Ld = (r_exit - r_t) / np.tan(theta_d) # length of divergin section

    xC = np.linspace(-Lc, 0, 250, endpoint=False)
    xD = np.linspace(0, Ld, 250)
    x = np.concatenate((xC, xD))
    r = np.where(x < 0, r_t + np.tan(theta_c)*(-x), r_t + np.tan(theta_d)*(x))  
    return x, r 

lengthx, nozzRad = nozzle(r_t, CR, eps, theta_c, theta_d)

# STEP 10, Mach Iteration through nozzle

ar = nozzRad**2 / r_t**2
# print(ar) # just printing to make sure the array works feel free to comment out 

def MCaller(Gamma):
    Mach = np.zeros_like(ar)
    for i in range(len(ar)):
        if lengthx[i] < 0:
            Mach[i] = MRootFinder(Gamma, ar[i], supersonic=False)
        else:
            Mach[i] = MRootFinder(Gamma, ar[i], supersonic=True)
    return Mach

engineMach = MCaller(engineGamma)
Mach = MCaller(Gamma)

# print(f"Mach array is: {Mach}")
# added ratios not needed for spec so commenting out area and density.

# areaRatMach = area_Ratio(Gamma, Mach)
T_TstagMach = TempRatio(Gamma, Mach)
# rho_rhostagMach = DensityRatio(Gamma, T_TstagMach)
P_PstagMach = PressureRatio(Gamma, T_TstagMach)


# print(f"Area Ratio at each point along axis: {areaRatMach}")
# print(f"Temperature Ratio at each point along axis: {T_TstagMach}")
# print(f"Density Ratio at each point along axis: {rho_rhostagMach}")
# print(f"Pressure ratio at each point along axis: {P_PstagMach}")

realTempRatio = TempRatio(engineGamma, engineMach)
realPressureRatio = PressureRatio(engineGamma, realTempRatio)

Tx = CT * realTempRatio # Kelvin
Px = CP * realPressureRatio # Pascals

a = np.sqrt(engineGamma * R * Tx) # speed of sound m/s
u = engineMach * a # velocity in m/s


# Step 12
A_t = np.pi*r_t**2
A_e = eps * A_t
mdot = (CP * A_t / (np.sqrt(R * CT))) * np.sqrt(engineGamma) * (2/(engineGamma+1))**((engineGamma+1)/(2*(engineGamma-1)))
cstar = CP * A_t / mdot

exitMach = engineMach[-1] # exit Mach Number
exitPressure = Px[-1] # exit Pressure (Pa)
exitVelocity = u[-1] # exit velocity m/s

F_sl= mdot * exitVelocity + (exitPressure - pa) * A_e # sea level Thrust
F_vac = mdot * exitVelocity + (exitPressure - 0) * A_e # vaccum Thrust
C_Fsl = F_sl / (CP * A_t)
C_Fvac = F_vac / (CP * A_t)
Isp_sl = F_sl / (mdot * g0)
Isp_vac = F_vac / (mdot * g0)

#Step 13: expansion ratio trade study (What expansion ratio should we have?)
def eps_trade_study(eps, pa):
    """Calculates thrust coefficient for a given expansion ratio and ambient pressure. Utilizing
    the engine inputs above for the real engine case. (engineGamma, CP, CT, R, A_t, mdot)

    Parameters:
    eps (float): The expansion ratio (A_exit / A_throat) of the nozzle.
    pa (float): The ambient pressure in pascals for which we want to calculate the thrust coefficient.
    
    returns:
    C_F (float): The thrust coefficient for the given expansion ratio and ambient pressure.
    """
    M_e = MRootFinder(engineGamma, eps, supersonic=True)
    t_e = CT * TempRatio(engineGamma, M_e)
    ss = np.sqrt(engineGamma * R * t_e)
    pe = PressureRatio(engineGamma, TempRatio(engineGamma, M_e)) * CP
    u_e = M_e * ss
    A_e = eps * A_t # new A_e 
    C_F = (mdot * u_e + (pe - pa) * A_e) / (CP * A_t)
    return C_F

eps_C_F = [eps_trade_study(eps, pa) for eps in eps_array]
eps_C_F_50 = [eps_trade_study(eps, 50000) for eps in eps_array]
eps_C_F_0 = [eps_trade_study(eps, 0) for eps in eps_array]

# Step 13 Expansion Ratio Root Finder
def EPSRootFinder(pa):
    """Finds optimal eps using brentq root finding method:

    p_e = p_a is the optimum for thrust coefficient because it maximizes the thrust value.
    that is, F = mdot * u_e + (p_e - p_a) * A_e is maximized when p_e = p_a, which is the condition for maximum thrust coefficient.
    Consider:
        p_e < p_a: the nozzle is overexpanded, and the flow can separate, which reduces thrust.
        p_e > p_a: the nozzle is underexpanded, and the flow is not fully expanded, which also reduces thrust.
    Therefore, the optimum expansion ratio is the one that makes p_e = p_a. However, 
    the vacuum curve has no optimum in the given plots because p_a is effectively 0. That is, the vacuum curve will always be
    underexpanded relative to the ambient pressure and thus the thrust coefficient will always be increasing with increasing expansion ratio
    which is why there is such a large Y difference between the vacuum curve and the other two curves.
    
    Parameters:
    pa (float): The ambient pressure in pascals for which we want to find the corresponding expansion ratio. 

    returns:
    eps (float): The expansion ratio (A_exit / A_throat) that maximizes the thrust coefficient for the given ambient pressure.
    """
    def epsPressure(eps, pa):
        M_e = MRootFinder(engineGamma, eps, supersonic=True)
        pe = PressureRatio(engineGamma, TempRatio(engineGamma, M_e)) * CP   
        return pe - pa
    
    eps = bq(epsPressure, 2, 100, args=(pa,))

    return eps

eps_checkSL = EPSRootFinder(101325)
eps_check50 = EPSRootFinder(50000)

# i had claude do this for me because we had to move all of this into the if file and it was all over the place
# doing so avoided the issue of potentially breaking the code and saved a lot of time.
# Everything below runs only when this file is run directly (python nozzle.py).
# When another file imports nozzle, Python skips this block: the inputs, functions
# and results above are still available, but no checks print and no plots are saved.
if __name__ == "__main__":
    # step 7 and step 8 example usage
    print(f"Mach number for area ratio 1.3398: {MRootFinder(Gamma, 1.3398):.6f}")  # Example usage of MRootFinder (function)
    print(f"Mach number for area ratio 1.6875: {MRootFinder(Gamma, 1.6875, supersonic=True):.6f}")  # Example usage of MRootFinder (function)


    # validation counters: step 4, step 6, step 7, step 8 (in that order)
    validation_checks = 0
    validation_checks_Area = 0
    validation_checks_SubMach = 0
    validation_checks_SupersonicMach = 0

    # step 4: T, P, rho ratio checks against known values
    if len(M_Known) != len(T_TstagExpecteds) or len(M_Known) != len(P_PstagExpecteds) or len(M_Known) != len(rho_rhostagExpecteds):
        raise ValueError("The lengths of the Mach number list and expected lists must be the same")
    for i in range(len(M_Known)):
        t_ratio = TempRatio(Gamma, M_Known[i])
        p_ratio = PressureRatio(Gamma, t_ratio)
        rho_ratio = DensityRatio(Gamma, t_ratio)
     #   print(f"Temperature ratio T/Tstag for Mach {M_Known[i]}: {t_ratio:.4g}, Pressure ratio P/Pstag: {p_ratio:.4g}, Density ratio rho/rhostag: {rho_ratio:.4g}")
        if check(f"Temperature ratio for Mach {M_Known[i]}", t_ratio, T_TstagExpecteds[i]):
            validation_checks += 1
        if check(f"Pressure ratio for Mach {M_Known[i]}", p_ratio, P_PstagExpecteds[i]):
            validation_checks += 1
        if check(f"Density ratio for Mach {M_Known[i]}", rho_ratio, rho_rhostagExpecteds[i]):
            validation_checks += 1
    print(f"Total validation checks passed: {validation_checks} out of {3*len(M_Known)}")

    # step 6: area ratio checks against known values
    if len(area_Mach) != len(area_RatioExpecteds):
        raise ValueError("The lengths of the area Mach number list and expected area ratio list must be the same")
    for i in range(len(area_RatioExpecteds)):
        area_ratio = area_Ratio(Gamma, area_Mach[i])
        if check(f"Area ratio for Mach {area_Mach[i]}", area_ratio, area_RatioExpecteds[i], tolerance=1e-4):
            validation_checks_Area += 1
    print(f"Total area ratio validation checks passed: {validation_checks_Area} out of {len(area_RatioExpecteds)}")

    # step 7: subsonic round trip checks and known value checks
    for i in range(len(subsonic_mach_range)):
        start_mach = subsonic_mach_range[i] # Passes subsonic mach list to variable
        forward_ratio = area_Ratio(Gamma, start_mach) # computes area ratio per pass from subsonic machs above
        back_mach = MRootFinder(Gamma, forward_ratio) # A/A* ratio then fed back in to validate mach number
        if check(f"Round trip Mach {start_mach}", back_mach, start_mach, tolerance=1e-6):
            validation_checks_SubMach += 1
    if check(f"Mach for area ratio {area_RatioExpecteds[0]}", MRootFinder(Gamma, area_RatioExpecteds[0]), area_Mach[0], tolerance=1e-3):
        validation_checks_SubMach += 1
    if check(f"Mach for area ratio {area_RatioExpecteds[1]}", MRootFinder(Gamma, area_RatioExpecteds[1]), area_Mach[1], tolerance=1e-6):
        validation_checks_SubMach += 1

    # step 8: supersonic round trip checks
    for i in range(len(supersonic_mach_range)):
        start_mach = supersonic_mach_range[i] # Passes supersonic mach list to variable
        forward_ratio = area_Ratio(Gamma, start_mach) # computes area ratio per pass from supersonic machs above
        back_mach = MRootFinder(Gamma, forward_ratio, supersonic=True) # A/A* ratio then fed back in to validate mach number
        if check(f"Round trip Mach {start_mach}", back_mach, start_mach, tolerance=1e-6):
            validation_checks_SupersonicMach += 1

    print(f"Total Subsonic Mach number validation checks passed: {validation_checks_SubMach} out of {2 + len(subsonic_mach_range)}")
    print(f"Total Supersonic Mach number validation checks passed: {validation_checks_SupersonicMach} out of {len(supersonic_mach_range)}")

    check("Lc value", Lc, 0.0433013, tolerance=1e-6)
    print(f"Lc value: {Lc:.7f}")
    check("Ld Value", Ld, 0.2017433, tolerance=1e-6)
    print(f"Ld Value: {Ld:.7f}")

    check("Converging Nozzle Max Radius", nozzRad[0], 0.05, tolerance=1e-6)
    print(f"Converging Nozzle Max Radius: {nozzRad[0]:.7f}")
    check("Diverging Nozzle Max Radius", nozzRad[-1], 0.0790569, tolerance=1e-6)
    print(f"Diverging Nozzle Max Radius: {nozzRad[-1]:.7f}")
    check("Nozzle Throat Radius", nozzRad.min(), r_t, tolerance=1e-6)
    print(f"Nozzle Throat Radius: {nozzRad.min():.7f}")

    aC_aT = nozzRad[0]**2 / nozzRad.min()**2
    check("Converging Throat Area Ratio", aC_aT, 4, tolerance=1e-6)
    print(f"Constructed Nozzle Area Conv Throat Ratio: {aC_aT:.7f}")
    aD_aT = nozzRad[-1]**2 / nozzRad.min()**2
    check("Diverging Throat Area Ratio", aD_aT, 10, tolerance=1e-6)
    print(f"Constructed Nozzle Area Diverge Throat Ratio: {aD_aT:.7f}")

    print("initial Mach: ", Mach[0], "Mid Mach: ", Mach[250],"Exhaust Mach :", Mach[-1])

    print("Inlet Temp: ", T_TstagMach[0], "Throat Temp: ", T_TstagMach[250], "Exhaust Temp: ", T_TstagMach[-1])
    print("Inlet Pressure: ", P_PstagMach[0], "Throat Pressure: ", P_PstagMach[250], "Exhaust Pressure: ", P_PstagMach[-1])

    # step 10 checks

    check("Inlet Temp", T_TstagMach[0], 0.995723, tolerance=1e-6)
    check("Throat Temp", T_TstagMach[250], 0.833333, tolerance=1e-6)
    check("Exhaust Temp", T_TstagMach[-1], 0.245261, tolerance=1e-6)
    check("Inlet Pressure", P_PstagMach[0], 0.985111, tolerance=1e-6)
    check("Throat Pressure", P_PstagMach[250], 0.528282, tolerance=1e-6)
    check("Exhaust Pressure", P_PstagMach[-1], 0.007306, tolerance=1e-6)
    check("Inlet Mach", Mach[0], 0.146548, tolerance=1e-6)
    check("Throat Mach", Mach[250], 1.000000, tolerance=1e-6)
    check("Exhaust Mach", Mach[-1], 3.922552, tolerance=1e-6)

    testareasub = MRootFinder(Gamma, 2.0)
    testareasuper = MRootFinder(Gamma, 2.0, supersonic=True)
    check("Test Area Subsonic", testareasub, 0.305904, tolerance=1e-4)
    check("Test Area Supersonic", testareasuper, 2.197198, tolerance=1e-4)

    # derivative test to make sure mach is always increasing along the nozzle

    if np.all(np.diff(Mach) > 0):
        print("All Machs increase: PASS")
    else:
        print("Mach Stall detected: FAIL")
    # print("Inlet Engine Mach: ", engineMach[0], "Throat Engine Mach: ", engineMach[250], "Exhaust Engine Mach: ", engineMach[-1])

    # Step 11 checks and prints
    check("Inlet Engine Mach", engineMach[0], 0.149843, tolerance=1e-4)
    check("Throat Engine Mach", engineMach[250], 1.00000, tolerance=1e-4)
    check("Exit Engine Mach", engineMach[-1], 3.278341, tolerance=1e-4)
    check("Inlet Temp", Tx[0], 3492.16, tolerance=0.01)
    check("Throat Temp", Tx[250], 3181.82, tolerance=0.01)
    check("Exhaust Temp", Tx[-1], 1686.95,tolerance=0.01)
    check("Inlet Pressure", Px[0], 6906434.0, tolerance=1.0)
    check("Throat Pressure", Px[250], 3951317.5, tolerance=1.0)
    check("Exhaust Pressure", Px[-1], 87760.9, tolerance=1.0)
    check("Inlet Velocity", u[0], 188.57, tolerance=0.01)
    check("Throat Velocity", u[250], 1201.25, tolerance=0.01)
    check("Exhaust Velocity", u[-1], 2867.49, tolerance=0.01)


    # Step 12 readouts
    print("Engine Performance: ")
    print(f"Chamber Pressure:  {CP/1e6:.3f} MPa, Chamber Temperature: {CT:.3f} Kelvin, Expansion Ratio: {eps:.2f}")
    print("=" * 45)
    print(" ")

    # Engine
    print("Engine: ")
    print(f"{'Mass Flow':.<35}{mdot:>10.3f} kg/s")
    print(f"{'Characteristic Velocity':.<35}{cstar:>10.3f} m/s")
    print(" ")
    # exhaust
    print('Exhaust: ')
    print(f"{'Exhaust Velocity':.<35}{exitVelocity:>10.3f} m/s")
    print(f"{'Exhaust Mach':.<35}{exitMach:>10.3f}  ")
    print(f"{'Exhaust Pressure':.<35}{exitPressure:>10.3f} Pa")
    print(" ")
    #Sea Level
    print("Sea Level: ")
    print(f"{'Thrust':.<35}{F_sl:>10.3f} N")
    print(f"{'Thrust Coefficient':.<35}{C_Fsl:>10.3f}  ")
    print(f"{'Specific Impulse':.<35}{Isp_sl:>10.3f} s")
    print(" ")
    #vacuum
    print("Vacuum: ")
    print(f"{'Thrust':.<35}{F_vac:>10.3f} N")
    print(f"{'Thrust Coefficient':.<35}{C_Fvac:>10.3f}  ")
    print(f"{'Specific Impulse':.<35}{Isp_vac:>10.3f} s")



    # Step 12 checks
    check("Throat Area", A_t, 1.963495e-3, tolerance=1e-9)
    check("Mass Flow Rate", mdot, 7.750310, tolerance=1e-4)
    check("C star velocity", cstar, 1773.409, tolerance=0.01)
    check("Thrust at Sea Level", F_sl, 21957.58, tolerance=0.01)
    check("Vacuum Thrust", F_vac, 23947.09, tolerance=0.01)
    check("Thrust Coefficient, Sea Level", C_Fsl, 1.597557, tolerance=1e-4)
    check("Thrust Coefficient, Vacuum", C_Fvac, 1.742307, tolerance=1e-4)
    check("Specific Impulse, Sea Level", Isp_sl, 288.898, tolerance=0.01)
    check("Specific Impulse, Vacuum", Isp_vac, 315.074, tolerance=0.01)
    check("Computational Consistency, Sea Level", F_sl, mdot * cstar * C_Fsl, tolerance=0.01)
    check("Computational Consistency, Vacuum", F_vac, mdot * cstar * C_Fvac, tolerance=0.01)

    # Step 13 validation checks
    check("EPS Trade Study", eps_trade_study(10, 101325), 1.597557,tolerance=1e-4)
    check("EPS Trade Study", eps_trade_study(2, 101325), 1.436797, tolerance=1e-4)
    check("EPS Trade Study", eps_trade_study(50, 50000), 1.545216, tolerance=1e-4)
    check("EPS Trade Study", eps_trade_study(100, 0), 1.952230, tolerance=1e-4)

    # step 13 eps validation checks
    check("EPS Root Finder", eps_checkSL, 8.9731, tolerance=1e-3)
    check("EPS Root Finder", eps_check50, 15.3546, tolerance=1e-3)

    # step 13 cf validation checks
    check("EPS Trade Study", eps_trade_study(eps_checkSL, 101325), 1.598595, tolerance=1e-4)
    check("EPS Trade Study", eps_trade_study(eps_check50, 50000), 1.682916, tolerance=1e-4)

    # step 5 plot: isentropic flow ratios
    plt.figure(figsize=(12, 8))
    plt.title('Isentropic Flow Ratios vs Mach Number')
    plt.xlabel('Mach Number')
    plt.ylabel('Isentropic Flow Ratio')
    plt.plot(mach_Range, TempRatios, label='Temperature Ratio T/Tstag', color='blue')
    plt.plot(mach_Range, PressureRatios, label='Pressure Ratio P/Pstag', color='orange')
    plt.plot(mach_Range, DensityRatios, label='Density Ratio rho/rhostag', color='green')
    plt.legend()
    plt.grid(True)
    plt.savefig('isentropic_flow_ratios.png')

    # step 6 plot: area ratio
    plt.figure(figsize=(12, 8))
    plt.title('Area Ratio vs Mach Number')
    plt.xlabel('Mach Number')
    plt.ylabel('Area Ratio A/A*')
    plt.plot(areaMach_Range, area_ratios, label='Area Ratio A/A*', color='purple')
    plt.legend()
    plt.grid(True)
    plt.savefig('area_ratio.png')

    #Step 9.4 plotting the nozzle
    plt.figure(figsize=(12, 8))
    plt.title('Nozzle Geometry as a function of length')
    plt.xlabel('Position in nozzle (m)')
    plt.ylabel('Radius at point (m)')
    plt.plot(lengthx, nozzRad, label='Top Wall', color = 'black')
    plt.plot(lengthx, -nozzRad, label='Bottom Wall', color = 'black')
    plt.axis('equal')
    plt.legend()
    plt.grid(True)
    plt.savefig('nozzle_geometry.png')

    #Step 10 plotting the mach flow
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, sharex=True, figsize=(12,8))
    fig.suptitle('Mach Number, Temp and Pressure Ratio as function of position in nozzle')
    ax3.set_xlabel('Position in Nozzle (m)')
    ax1.set_ylabel('Mach Number')
    ax1.grid(True)
    ax1.plot(lengthx, Mach)
    ax2.set_ylabel('Temp Ratio')
    ax2.grid(True)
    ax2.plot(lengthx, T_TstagMach)
    ax3.set_ylabel('Pressure Ratio')
    ax3.grid(True)
    ax3.plot(lengthx, P_PstagMach)
    plt.savefig('nozzle_flow.png')

    # Step 11 plotting real temp pressure and nozzle radius
    fig, (ax1, ax2, ax3, ax4) = plt.subplots(4, 1, sharex=True, figsize=(12,8))
    fig.suptitle('Nozzle Radius, Mach Number, Pressure, and Temperature as a function of position in nozzle')
    ax4.set_xlabel('Position in Nozzle(m)')
    ax1.set_ylabel('Nozzle Radius (m)')
    ax1.grid(True)
    ax1.plot(lengthx, nozzRad)
    ax2.set_ylabel('Mach Number')
    ax2.grid(True)
    ax2.plot(lengthx, engineMach)
    ax3.set_ylabel('Pressure (MPa)')
    ax3.grid(True)
    ax3.plot(lengthx, Px/1e6)
    ax4.set_ylabel('Temperature (K)')
    ax4.grid(True)
    ax4.plot(lengthx, Tx)
    plt.savefig('nozzle_engine.png')

    # Step 13 plotting expansion ratio and C_F
    plt.figure(figsize=(12, 8))
    plt.title('Thrust Coefficient vs Expansion Ratio')
    plt.xlabel('Expansion Ratio (Dimensionless)')
    plt.ylabel('Thrust Coefficient (Dimensionless)')
    plt.grid(True)
    plt.plot(eps_array, eps_C_F, label='Thrust Coefficient, Sea Level')
    plt.plot(eps_array, eps_C_F_50, label='Thrust Coefficient 50,000 Pa')
    plt.plot(eps_array, eps_C_F_0, label='Thrust Coefficient 0 Pa')
    plt.plot(eps_checkSL, eps_trade_study(eps_checkSL, 101325), '*', label='Sea Level Optimum', color='red', markersize=10)
    plt.plot(eps_check50, eps_trade_study(eps_check50, 50000), '*', label='50,000 Pa Optimum', color='orange', markersize=10)
    plt.legend()
    plt.savefig('cf_trade_study.png')
    # keep plt.show() last: it pauses the script until the plot windows are closed
    plt.show()
