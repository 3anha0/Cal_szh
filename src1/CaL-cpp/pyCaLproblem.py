import geatpy as ea
import numpy as np
import concurrent.futures
from pyCaL import CalcinerSide, CarbonatorSide

# global parameters
T_amb = 20
p_amb = 101325
convey_consumption = 10e3/100  # reference: https://doi.org/10.1016/j.ecmx.2019.100025
# storage_carbonator_distance = 100  # reference: https://doi.org/10.1016/j.ecmx.2019.100025
cooling_eff = 0.8e-2  # reference: https://doi.org/10.1016/j.ecmx.2019.100025
isentropic_eff_comp = 0.88 # reference: https://doi.org/10.1016/j.ecmx.2020.100039
isentropic_eff_fan= 0.80 # reference: https://doi.org/10.1016/j.ecmx.2020.100038
mechanical_eff = 0.98 # reference: https://doi.org/10.1016/j.ecmx.2020.100039
p_co2_storage=75e5 # reference: https://doi.org/10.1016/j.ecmx.2019.100025
# delta_T_pinch=15 # reference: https://doi.org/10.1016/j.ecmx.2019.100025
# carbonator_thermal_loss=0.01  # reference: https://doi.org/10.1016/j.ecmx.2019.100025
flue_gas_pressure_loss_ratio = 0.01 #https://doi.org/10.1016/j.ecmx.2019.100025
decarbon_flue_gas_pressure_loss_ratio  = 0.02 #estimated based on flue_gas_pressure_loss_ratio
carbonator_pressure_loss=15e3 #https://doi.org/10.1016/j.jclepro.2019.02.049
deltaTmin_SSHX=20  #https://doi.org/10.1016/j.apenergy.2016.04.053
deltaTmin_SGHX=15  #https://doi.org/10.1016/j.apenergy.2016.04.053
T_cooling_co2=20   #https://doi.org/10.1016/j.apenergy.2016.04.053
n_compression=6    #https://doi.org/10.1016/j.apenergy.2016.04.053
HTC_SSHX=200 ## TODO: too big ,150?
HTC_SGHX=300 #https://doi.org/10.1016/j.ecmx.2020.100039 ## TODO: too big ,150?


class CalcProblem(object):
    def __init__(self,parameters) -> None:
        ## plant variables
        self._T_calc=parameters["T_calc"]
        self._cao_conversion=parameters["cao_conversion"]
        self._flue_gas_composistion=parameters["flue_gas_composition"]
        self._decarbonized_rate=parameters["decarbonized_rate"]
        self._storage_carbonator_distance=parameters["storage_carbonator_distance"]
        self._calciner_thermal_loss=parameters["calciner_thermal_loss"]
        calc_para=self._compose_calc_parameters()
        self._calcs=CalcinerSide(calc_para)

    def _compose_calc_parameters(self):
        parameters={}
        parameters["flue_gas_composition"] = self._flue_gas_composistion
        parameters["isentropic_eff_comp"] = isentropic_eff_comp  #压缩机等熵效率
        parameters["mechanical_eff"] = mechanical_eff
        parameters["decarbonized_rate"] = self._decarbonized_rate
        parameters["cao_conversion"] = self._cao_conversion
        parameters["calciner_eff"] = 1-self._calciner_thermal_loss
        parameters["convey_consumption"] = convey_consumption
        parameters["storage_carbonator_distance"] = self._storage_carbonator_distance
        parameters["T_amb"] = T_amb
        parameters["p_amb"] = p_amb
        parameters["T_calc"]= self._T_calc
        parameters["deltaTmin_SSHX"]=deltaTmin_SSHX
        parameters["deltaTmin_SGHX"]=deltaTmin_SGHX
        parameters["T_cooling_co2"]=T_cooling_co2
        parameters["p_co2_storage"]=p_co2_storage
        parameters["n_compression"]=n_compression
        parameters["cooling_eff"]=cooling_eff
        parameters["HTC_SSHX"]=HTC_SSHX
        parameters["HTC_SGHX"]=HTC_SGHX
        return parameters

    def solve(self,mass_camix,mass_caco3_make_up,calc_mfrac):
        results=self._calcs.solve(mass_camix,mass_caco3_make_up,calc_mfrac)
        return results

    def opt(self, mfrac, mass_camix, mass_caco3_make_up):
        results=self._calcs.calciner(mass_camix,mass_caco3_make_up, mfrac)
        return results["We_calc"]


class CarbProblem(object):  
    def __init__(self,carbonator_parameters):
        name = 'CaLProblem'  # 初始化name（函数名称，可以随意设置）
        ##  plant variabels
        self._T_carb=carbonator_parameters["T_carb"]
        self._cao_conversion=carbonator_parameters["cao_conversion"]
        self._flue_gas_composistion=carbonator_parameters["flue_gas_composition"]
        self._vol_rate_flue_gas=carbonator_parameters["vol_rate_flue_gas"]
        self._decarbonized_rate=carbonator_parameters["decarbonized_rate"]
        self._T_flue_gas=carbonator_parameters["T_flue_gas"]
        self._storage_carbonator_distance=carbonator_parameters["storage_carbonator_distance"]
        self._delta_T_pinch=carbonator_parameters["delta_T_pinch"]
        self._carbonator_thermal_loss=carbonator_parameters["carbonator_thermal_loss"]

        # initialize plant
        carbonator_parameters=self._compose_carbonator_parameters()
        self._carbonatorSide = CarbonatorSide(carbonator_parameters)

    def _compose_carbonator_parameters(self):
        parameters={}
        parameters["flue_gas_composition"]=self._flue_gas_composistion
        parameters["isentropic_eff_fan"] = isentropic_eff_fan
        parameters["mechanical_eff"] = mechanical_eff
        parameters["flue_gas_pressure_loss_ratio"] = flue_gas_pressure_loss_ratio
        parameters["decarbon_flue_gas_pressure_loss_ratio"] = decarbon_flue_gas_pressure_loss_ratio
        parameters["carbonator_pressure_loss"]=carbonator_pressure_loss
        parameters["decarbonized_rate"]=self._decarbonized_rate
        parameters["vol_rate_flue_gas"]=self._vol_rate_flue_gas
        parameters["T_flue_gas"]=self._T_flue_gas
        parameters["T_carb"]=self._T_carb
        parameters["cao_conversion"]=self._cao_conversion
        parameters["carbonator_eff"]=1-self._carbonator_thermal_loss
        parameters["convey_consumption"]=convey_consumption 
        parameters["storage_carbonator_distance"]=self._storage_carbonator_distance 
        parameters["cooling_eff "]=cooling_eff
        parameters["delta_T_pinch"]=self._delta_T_pinch 
        parameters["T_amb"]=T_amb 
        parameters["p_amb"] = p_amb
        parameters["p_water_supply_in"] = parameters["p_amb"]

        return parameters

    def solve(self,inputs):
        results=self._carbonatorSide.solve(inputs)
        return results
