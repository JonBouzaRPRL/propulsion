from rocketcea.cea_obj_w_units import CEA_Obj


oxidizer = 'LOX' # fuel oxidizer type. LOX is liquid oxygen, N2O is nitrous oxide, etc.
fuel = 'RP-1' # fuel type. RP-1 is kerosene, LH2 is liquid hydrogen, etc.
Pc = 7.0e6  # chamber pressure in Pa
MR = 2.6    # mixture ratio (O/F)

biliskirnr = CEA_Obj(oxName=oxidizer, fuelName=fuel, pressure_units='Pa', temperature_units='K')

print(f"Combustion temperature: {biliskirnr.get_Tcomb(Pc = Pc, MR = MR)} K")

