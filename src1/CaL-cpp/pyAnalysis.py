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
from pyCaL import CarbonatorSide,CalcinerSide
from pyCaLproblem import CalcProblem,CarbProblem

M_cao = 56e-3  # kg/mol
M_caco3 = 100e-3  # kg/mol
rho_CaCO3=2710 # kg/m3


class Analyser(object):
    def __init__(self):
        self.results={}

    def solve(self,boiler_parameters, cal_parameters):
        # boiler side
        boiler_results = self._solve_boiler_side(boiler_parameters)
        boiler = self._boiler
        Q_reheater = boiler_results["Q_rh"]

        # carbonator side
        Q_reheat_total = boiler._boiler._boiler_standard_results["Q_rh"]
        Q_reheat_carb = Q_reheat_total - Q_reheater
        flue_gas_rate_s=0
        flue_gas_rate_e=100
        vol_rate_flue_gas = optimize.brentq(self._solve_carb_side,flue_gas_rate_s,flue_gas_rate_e,
                            args=(Q_reheat_carb, cal_parameters),rtol=1e-5)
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
            method='bounded',bounds=(0, 1),tol=1e-5) 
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

    def _solve_boiler_side(self, boiler_parameters):
        boiler_problem = BoProblem(boiler_parameters)
        self._boiler = boiler_problem
        algorithm = ea.soea_DE_currentToBest_1_bin_templet(boiler_problem,   #差分进化DE/current-to-best/1/bin算法模板
                                ea.Population(Encoding='RI', NIND=30), #它的取值范围一般在[5D，10D]之间（D为每个个体的维度）。
                                MAXGEN=100,  # 最大进化代数。
                                logTras=1, #,  # 表示每隔多少代记录一次日志信息，0表示不记录。
                                trappedValue=1e-6,  # 单目标优化陷入停滞的判断阈值。
                                maxTrappedCount=50)  # # 进化停滞计数器最大上限值。
        #变异概率 #[0.4，0.95]
        #增大F 可以加大算法的搜索空间，提高种群多样性，有利于算法搜索最优解，但会降低收敛速率。
        #减小F 可以增加算法的开发能力，提高算法的收敛速度，但同时增加陷入早熟收敛的风险。
        algorithm.mutOper.F=0.95
        #交叉概率因子(CR)起着平衡算法全局与局部搜索能力的作用。它的取值范围一般在[0.3, 0.9]之间。
        #增大CR 可以提高种群多样性，但可能会造成算法后期收敛速度变慢。
        #减小CR 有利于分析个体各维可分离问题
        algorithm.recOper.XOVR = 0.9  # 重组概率

        #求解
        res = ea.optimize(algorithm, seed=1, verbose=True, drawing=1, outputMsg=True, drawLog=True, saveFlag=False)
        print(f"boiler optimation results: {res}")
        print(f'lastPop:\n {res["lastPop"].Phen}')
        best_vars=res["Vars"]

        boiler_opt_results = {}  #获取最佳决策变量
        boiler_opt_results["reheat_proportion"] = best_vars[0,0]
        boiler_opt_results["HXA_sh_h"] = best_vars[0,1]
        boiler_opt_results["HXA_rh"] = best_vars[0,2] 
        boiler_results = boiler_problem.solve(boiler_opt_results)
        
        return boiler_results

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
        total_power=results["calc"]["We_calc"]/calciner_capacity_factor+total_auxiliary_power
        analysis_results["total_power"]=total_power
        analysis_results["Q_reheat_carb"]=results["carb"]["Q_heat"]
        analysis_results["heat_storage_eff"]=analysis_results["Q_reheat_carb"]/total_power #电-热效率

        #boiler
        analysis_results["Q_reheater"]=results["boiler"]["Q_rh"]
        analysis_results["Q_reheat_total"] = analysis_results["Q_reheater"]+analysis_results["Q_reheat_carb"]
        analysis_results["substitution_reheat_eff"] = results["boiler"]["energy_eff"] #热-电效率
        analysis_results["round_trip_eff"] = analysis_results["heat_storage_eff"]*   \
                                             analysis_results["substitution_reheat_eff"]#等效往返效率
        return analysis_results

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


    ca=Analyser()
    results={}
    plant_results=ca.solve(boiler_inputs, cal_inputs)
    results["plant"]=plant_results
    analysis_results=ca.analyze_energy_metric(plant_results)
    results["metrics"]=analysis_results

    print(results)
        

