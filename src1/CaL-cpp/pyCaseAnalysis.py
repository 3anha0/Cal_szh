import os
import sys
CaLRepo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# print(CaLRepo)
sys.path.append(f"{CaLRepo}/utilities/")


import math
import copy
import geatpy as ea
from scipy import optimize
import CoolProp.CoolProp as CP
from pyBoilerProblem import BoProblem
from pyBoiler import Boiler
from pyCaLproblem import CalcProblem,CarbProblem

M_cao = 56e-3  # kg/mol
M_caco3 = 100e-3  # kg/mol
rho_CaCO3=2710 # kg/m3


class Analyser(object):
    def __init__(self):
        self.results={}

    def solve(self,boiler_parameters, boiler_vars, cal_parameters):
        # boiler side
        boiler = BoProblem(boiler_parameters)
        boiler_results = boiler.solve(boiler_vars)
        Q_reheater = boiler_results["Q_rh"]

        # carbonator side
        Q_reheat_total = boiler._boiler._boiler_standard_results["Q_rh"]
        Q_reheat_carb = Q_reheat_total - Q_reheater
        flue_gas_rate_s=0
        flue_gas_rate_e=100
        vol_rate_flue_gas = optimize.brentq(self._solve_carb_side,flue_gas_rate_s,flue_gas_rate_e,
                            args=(Q_reheat_carb, cal_parameters))
        print(f"calculated flue gas volumetric rate: {vol_rate_flue_gas}")
        carb_results=self._carb_results
        
        # calciner side 
        calc_side=CalcProblem(cal_parameters)
        calciner_capacity_factor=cal_parameters["calciner_capacity_factor"]
        mass_camix=carb_results["m_camix_out"]*calciner_capacity_factor
        M_camix=cal_parameters["cao_conversion"]*M_caco3+(1-cal_parameters["cao_conversion"])*M_cao
        mole_camix=mass_camix/M_camix
        make_up_ratio=calc_side._calcs._make_up_ratio
        mass_caco3_make_up=mole_camix*make_up_ratio*M_caco3
        #求解最佳分流比
        calc_opt_results=optimize.minimize_scalar(calc_side.opt,args=(mass_camix,mass_caco3_make_up),
                                                  method='bounded',bounds=(0, 1)) 
        calc_mfrac=calc_opt_results.x #与cao热交换部分的分流比
        calc_results=calc_side.solve(mass_camix,mass_caco3_make_up,calc_mfrac)

        # post process
        calc_results["calciner_capacity_factor"]=calciner_capacity_factor
        calc_results["CaCO3_storage_duration_hours"]=cal_parameters["CaCO3_storage_duration_hours"] #存储小时数
        calc_results["make-up_limestone_percentage"]=make_up_ratio
        mole_Ca_initial_storage=carb_results["mole_cao_in"]*3600*cal_parameters["CaCO3_storage_duration_hours"]
        calc_results["CaCO3_storage_mass_circulated"]=mole_Ca_initial_storage*(1-make_up_ratio)*M_caco3
        calc_results["CaCO3_storage_volume_circulated"]=calc_results["CaCO3_storage_mass_circulated"]/rho_CaCO3
        calc_results["CaCO3_storage_mass_make_up"]=mole_Ca_initial_storage*make_up_ratio*M_caco3
        calc_results["CaCO3_storage_volume_make_up"]=calc_results["CaCO3_storage_mass_make_up"]/rho_CaCO3

        #compose  results
        results={}
        results["boiler"] = boiler_results
        results["carb"]=carb_results
        results["calc"]=calc_results
        return results


    def _solve_carb_side(self, vol_rate_flue_gas, Q_reheat_carb, other_parameters):
        carb_parameters = copy.deepcopy(other_parameters)
        carb_parameters["vol_rate_flue_gas"]=vol_rate_flue_gas
        carb_prb=CarbProblem(carb_parameters)
        inputs = {}
        inputs["T_flue_gas_reactor_in"] = carb_prb._T_carb - carb_prb._delta_T_pinch
        inputs["T_cao_reactor_in"] = carb_prb._T_carb - carb_prb._delta_T_pinch
        carb_results=carb_prb.solve(inputs)
        self._carb_results=carb_results

        Q_heat = carb_results["Q_heat"]
        error = Q_heat- Q_reheat_carb
        print(f"the calculated heat load: {Q_heat}, the error: {error}")

        return error

    #能量指标分析
    def analyze_energy_metric(self,results):
        analysis_results={}
        calciner_capacity_factor=results["calc"]["calciner_capacity_factor"]
        # thermal storage rate
        #CaL
        total_auxiliary_power=results["carb"]["carb_auxiliary_power"]+\
            results["calc"]["calc_auxiliary_power"]/calciner_capacity_factor
        total_power=results["calc"]["We_calc"]/calciner_capacity_factor + total_auxiliary_power
        analysis_results["We_calc"]=results["calc"]["We_calc"]
        analysis_results["total_auxiliary_power"]=total_auxiliary_power
        analysis_results["total_electric_power"]=total_power
        analysis_results["Q_reheat_carb"]=results["carb"]["Q_heat"]
        analysis_results["heat_storage_eff"]=analysis_results["Q_reheat_carb"]/total_power #电-热效率

        #boiler
        analysis_results["Q_reheater"]=results["boiler"]["Q_rh"]
        analysis_results["Q_reheat_total"] = analysis_results["Q_reheater"]+analysis_results["Q_reheat_carb"]
        analysis_results["substitution_reheat_eff"] = results["boiler"]["energy_eff"] #热-电效率
        analysis_results["We_transformed"]=analysis_results["Q_reheat_carb"]*analysis_results["substitution_reheat_eff"]
        analysis_results["round_trip_eff"] = analysis_results["heat_storage_eff"]*   \
                                             analysis_results["substitution_reheat_eff"]#等效往返效率

        #seperation effeciency
        vol_rate_flue_gas=results["carb"]["vol_rate_flue_gas"]
        flue_gas_composition = results["carb"]["flue_gas_composition"]
        co2_percent=flue_gas_composition["co2"]
        T_flue_gas_in = results["carb"]["T_flue_gas_in"]
        mass_co2_i =vol_rate_flue_gas*co2_percent *\
            CP.PropsSI('D', 'T', T_flue_gas_in+273.15,'P', results["carb"]["p_flue_gas_in"], "REFPROP::co2")
        M_CO2=44e-3
        mole_co2_in=mass_co2_i/M_CO2
        deconbonized_rate = results["carb"]["deconbonized_rate"]
        specific_sep_power=self._seperation_power(T_flue_gas_in,flue_gas_composition,deconbonized_rate)
        specific_sep_power_=self._specific_seperation_power(T_flue_gas_in,flue_gas_composition,deconbonized_rate)
        total_sep_power=mole_co2_in*deconbonized_rate*specific_sep_power_
        average_capture_power_unit = 2.8e6 #J/kg
        average_capture_power = average_capture_power_unit*mass_co2_i*deconbonized_rate
        average_capture_eff = total_sep_power/average_capture_power

        analysis_results["average_capture_power"]=average_capture_power
        analysis_results["average_capture_eff"]=average_capture_eff
        analysis_results["total_sep_power"]=total_sep_power
        T_amb = results["carb"]["T_amb"]+273.15
        T_carb = results["carb"]["T_carb"]+273.15
        sep_eff=total_sep_power/(total_power-analysis_results["Q_reheat_carb"]*(1-T_amb/T_carb))
        analysis_results["sep_eff"]=sep_eff
        analysis_results["sys_eff"]= analysis_results["We_transformed"]/   \
                                     (analysis_results["total_electric_power"]-analysis_results["total_sep_power"])
        analysis_results["sys_eff_"]=analysis_results["We_transformed"]/   \
                                     (analysis_results["total_electric_power"]-analysis_results["average_capture_power"])       
                          
        analysis_results["W_CO2"] = (total_power-analysis_results["We_transformed"])/results["carb"]["m_co2_capture"]
        return analysis_results

    # J/mol (CO2)
    def _specific_seperation_power(self,T,comps,deconbonized_rate):
        R=8.3145
        T=T+273.15
        gibbs=0
        ns=1
        for i in comps.keys():
            yi=comps[i]
            gibbs=gibbs+R*T*ns*yi*math.log(yi)
        ne=1-comps["co2"]*deconbonized_rate
        compe={}
        for i in comps.keys():
            if i=="co2":
                compe["co2"]=comps["co2"]*(1-deconbonized_rate)/ne
            else:
                compe[i]=comps[i]/ne
        gibbe=0
        for i in compe.keys():
            yi=compe[i]
            gibbe=gibbe+R*T*ne*yi*math.log(yi)
        sep_power=gibbe-gibbs
        specific_sep_power=sep_power/(deconbonized_rate*comps["co2"])
        return specific_sep_power

    def _seperation_power(self,T,comps,deconbonized_rate):
        R=8.3145
        T=T+273.15
        ns = 1
        y_co2 = comps["co2"]
        y_else = 1-y_co2
        gibbs = R*T*(y_co2*math.log(y_co2/ns)+y_else*math.log(y_else/ns))
        ne=1-comps["co2"]*deconbonized_rate
        y_co2_1 = y_co2-comps["co2"]*deconbonized_rate
        gibbe = R*T*(y_co2_1/ne*math.log(y_co2_1/ne)+y_else/ne*math.log(y_else/ne))
        sep_power=gibbe-gibbs
        specific_sep_power=sep_power/(deconbonized_rate*comps["co2"])
        return specific_sep_power

    def _seperation_power1(self,T,comps,deconbonized_rate):
        R=8.3145
        T=T+273.15
        ns = 1
        y_co2 = comps["co2"]
        y_else = 1-y_co2
        gibbs1 = R*T*(y_co2*math.log(y_co2/ns)+y_else*math.log(y_else/ns))
        ne=1-comps["co2"]*deconbonized_rate
        y_co2_1 = y_co2-comps["co2"]*deconbonized_rate
        gibbs2 = R*T*(y_co2_1/ne*math.log(y_co2_1/ne)+y_else/ne*math.log(y_else/ne))
        sep_power=gibbs2-gibbs1
        specific_sep_power=sep_power/(deconbonized_rate*comps["co2"])
        return specific_sep_power



if __name__=="__main__":
    flue_gas_composition_cal={}
    flue_gas_composition_cal["co2"]=0.1338
    flue_gas_composition_cal["o2"]=0.0384
    flue_gas_composition_cal["n2"]=0.6975 
    cal_inputs={}
    cal_inputs["flue_gas_composition"]=flue_gas_composition_cal       
    cal_inputs["decarbonized_rate"]=0.9
    cal_inputs["T_flue_gas"]=40
    cal_inputs["T_carb"]=650
    cal_inputs["T_calc"]=900
    cal_inputs["calciner_thermal_loss"]=0.06
    cal_inputs["carbonator_thermal_loss"]=0.01
    cal_inputs["cao_conversion"]=0.3
    cal_inputs["storage_carbonator_distance"]=100
    cal_inputs["delta_T_pinch"]=15
    cal_inputs["calciner_capacity_factor"]=1
    cal_inputs["CaCO3_storage_duration_hours"]=24*7

    boiler_inputs = dict()
    flue_gas_composition_boiler = dict()
    flue_gas_composition_boiler["co2"] = 0.1327
    flue_gas_composition_boiler["n2"] = 0.7737
    flue_gas_composition_boiler["o2"] = 0.018
    flue_gas_composition_boiler["h2o"] = 0.0641
    flue_gas_composition_boiler["co"] = 0.005
    boiler_inputs["flue_gas_composition"] = flue_gas_composition_boiler
    boiler_inputs["p_flue_gas"] = 101325
    boiler_inputs["T_combustion"] = 1900
    boiler_inputs["T_water_supply"]=251
    boiler_inputs["p_water_supply"]=190e5
    boiler_inputs["m_water_supply"]=334
    boiler_inputs["T_water_reheat_in"]=334
    boiler_inputs["p_water_reheat_in"]=38e5
    boiler_inputs["m_water_reheat_total"]=300
    boiler_inputs["p_stream_exhaust"]=0.043e5

    boiler_vars = {}
    boiler_vars["reheat_proportion"] = 0.5849656451514447   # 0.4 ~ 1
    boiler_vars["HXA_sh_h"] = 525.4394480523027  #m2        # 443.59(标况下面积) ~ 600
    boiler_vars["HXA_rh"] = 365.60897676395496   #m2        # 250 ~ 534.18(标况下面积)

    an=Analyser()
    results={}
    plant_results=an.solve(boiler_inputs, boiler_vars, cal_inputs)
    results["plant"]=plant_results
    analysis_results=an.analyze_energy_metric(plant_results)
    results["metrics"]=analysis_results

    print(results)
