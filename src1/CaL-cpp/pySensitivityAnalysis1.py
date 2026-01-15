import os
import sys
CaLRepo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# print(CaLRepo)
sys.path.append(f"{CaLRepo}/utilities/")

import numpy as np
import shutil 
import json
import copy
from pyCaseAnalysis import Analyser

def save(results,folder,key,value):
    dst=os.path.join(folder,key)
    if not os.path.exists(dst):
        os.makedirs(dst)
    if isinstance(value,int):
        file_name=f"{value}.json"
    else:
        file_name=f"{round(value,3)}.json"
    file_path=os.path.join(dst,file_name)
    if os.path.exists(file_path):
            os.remove(file_path)
    with open(file_path,"w") as fp:
        json.dump(results,fp,indent=4)

def run(parameters,results_folder,key_parameter,value):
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
    cal_inputs["calciner_thermal_loss"]=parameters["calciner_thermal_loss"]
    cal_inputs["carbonator_thermal_loss"]=0.01
    cal_inputs["cao_conversion"]=parameters["cao_conversion"]
    cal_inputs["storage_carbonator_distance"]=100
    cal_inputs["delta_T_pinch"]=15
    cal_inputs["calciner_capacity_factor"]=parameters["calciner_capacity_factor"]
    cal_inputs["CaCO3_storage_duration_hours"]=24*7
        #cal_inputs["obj"]="energy" 

    boiler_inputs = dict()
    flue_gas_composition_boiler = dict()
    flue_gas_composition_boiler["co2"] = 0.1327
    flue_gas_composition_boiler["n2"] = 0.7737
    flue_gas_composition_boiler["o2"] = 0.018
    flue_gas_composition_boiler["h2o"] = 0.0641
    flue_gas_composition_boiler["co"] = 0.005
    #flue_gas_composition_boiler["so2"] = 0.002
    #flue_gas_composition_boiler["no"] = 0.0037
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
    boiler_vars["HXA_sh_h"] = 525.4394480523027   # 443.59(标况下面积) ~ 600
    boiler_vars["HXA_rh"] = 365.60897676395496     # 250 ~ 534.18(标况下面积)

    ca=Analyser()
    results={}
    plant_results=ca.solve(boiler_inputs, boiler_vars, cal_inputs)
    results["plant"]=plant_results
    analysis_results=ca.analyze_energy_metric(plant_results)
    results["metrics"]=analysis_results

    save(results,results_folder,key_parameter,value)



if __name__=="__main__":
    base_parameters={
        "cao_conversion":0.3,
        "calciner_capacity_factor":1,
        "calciner_thermal_loss":0.06,
    }

    results_folder="/home/sunzihao/workplace/CaL/src1/CaL-cp2/SAresults/withmakeup1"
    variables={
        "cao_conversion":[0.1,0.11,0.12,0.13,0.14,0.15,0.16,0.17,0.18,0.19,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.55,0.6],
        #"calciner_capacity_factor":[1,1.5,2,2.5,3],
        #"calciner_thermal_loss":[0.02,0.04,0.06,0.08,0.10]
    }

    for key_parameter in variables.keys():
        for value in variables[key_parameter]:
            print(f"solve parameter: {key_parameter} with value: {value} ")
            parameters=copy.deepcopy(base_parameters)
            parameters[key_parameter]=value
            run(parameters,results_folder,key_parameter,value)

