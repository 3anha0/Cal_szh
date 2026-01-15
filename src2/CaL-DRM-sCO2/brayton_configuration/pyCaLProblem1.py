import geatpy as ea
import numpy as np
import concurrent.futures
from pyCaL import CalcinerSide, CarbonatorSide
from pyBraytoncycle1 import Braytoncycle

# global parameters
T_amb = 20
p_amb = 101325
convey_consumption = 10e3/100  # reference: https://doi.org/10.1016/j.ecmx.2019.100025
# storage_carbonator_distance = 100  # reference: https://doi.org/10.1016/j.ecmx.2019.100025
cooling_eff = 0.8e-2  # reference: https://doi.org/10.1016/j.ecmx.2019.100025
isentropic_eff_comp = 0.88 # reference: https://doi.org/10.1016/j.ecmx.2020.100039
isentropic_eff_turb = 0.92 # reference: https://doi.org/10.1016/j.ecmx.2020.100039
isentropic_eff_fan= 0.80 # reference: https://doi.org/10.1016/j.ecmx.2020.100038
mechanical_eff = 0.98 # reference: https://doi.org/10.1016/j.ecmx.2020.100039
# delta_T_pinch=15 # reference: https://doi.org/10.1016/j.ecmx.2019.100025
# carbonator_thermal_loss=0.01  # reference: https://doi.org/10.1016/j.ecmx.2019.100025
flue_gas_pressure_loss_ratio = 0.01 #https://doi.org/10.1016/j.ecmx.2019.100025
decarbon_flue_gas_pressure_loss_ratio  = 0.02 #estimated based on flue_gas_pressure_loss_ratio
carbonator_pressure_loss=15e3 #https://doi.org/10.1016/j.jclepro.2019.02.049
calciner_pressure_loss=15e3
deltaTmin_SSHX=20  #https://doi.org/10.1016/j.apenergy.2016.04.053
deltaTmin_SGHX=15  #https://doi.org/10.1016/j.apenergy.2016.04.053
HTC_SSHX=200 ## TODO: too big ,150?
HTC_SGHX=300 #https://doi.org/10.1016/j.ecmx.2020.100039 ## TODO: too big ,150?


class CalcProblem(ea.Problem):
    def __init__(self,parameters):
        name = 'CalcProblem'  # 初始化name（函数名称，可以随意设置）
        ## plant variables
        self._T_calc=parameters["T_calc"]
        self._cao_conversion=parameters["cao_conversion"]
        self._flue_gas_composition=parameters["flue_gas_composition"]
        self._decarbonized_rate=parameters["decarbonized_rate"]
        self._storage_carbonator_distance=parameters["storage_carbonator_distance"]
        self._calciner_thermal_loss=parameters["calciner_thermal_loss"]
        self._delta_T_pinch = parameters["delta_T_pinch"]
        self._mass_camix_in = parameters["mass_camix_in"]

        # initialize plant
        calc_para=self._compose_calc_parameters()
        self._calcs=CalcinerSide(calc_para)
        # for concurrent worker
        self._max_map_executor=10
        M, maxormins, Dim, varTypes, lb, ub, lbin, ubin = self._compose_generic_algorithm_paramters()
        # 调用父类构造方法完成实例化
        ea.Problem.__init__(self, name, M, maxormins, Dim, varTypes, lb, ub, lbin, ubin)

    def _compose_generic_algorithm_paramters(self):
        ## generic algorithm parameters 
        M = 1  # 优化目标个数
        maxormins = [-1] * M  # 初始化maxormins（目标最小最大化标记列表，1：最小化该目标；-1：最大化该目标）
        Dim = 3  # 初始化Dim（决策变量维数）
        varTypes = [0] * Dim # 初始化varTypes（决策变量的类型，0：实数；1：整数）
        lb = [20,  #T_camix_calc_in
              20,  #T_H2_calc_in
              2000]  #mole_H2       
        ub = [self._T_calc - self._delta_T_pinch,  #T_camix_calc_in
              self._T_calc - self._delta_T_pinch,  #T_H2_calc_in
              10000]  #mole_H2 
        lbin = [0, 0, 1] # 决策变量下边界（0表示不包含该变量的下边界，1表示包含）
        ubin = [1, 1, 1] # 决策变量上边界（0表示不包含该变量的上边界，1表示包含）

        return M,maxormins,Dim,varTypes,lb,ub,lbin,ubin



    def _compose_calc_parameters(self):
        parameters={}
        parameters["flue_gas_composition"] = self._flue_gas_composition
        parameters["cao_conversion"] = self._cao_conversion
        parameters["decarbonized_rate"] = self._decarbonized_rate
        parameters["isentropic_eff_fan"] = isentropic_eff_fan
        parameters["mechanical_eff"] = mechanical_eff
        parameters["calciner_eff"] = 1-self._calciner_thermal_loss
        parameters["H2_pressure_loss_ratio"] = flue_gas_pressure_loss_ratio
        parameters["H2_out_pressure_loss_ratio"] = decarbon_flue_gas_pressure_loss_ratio
        parameters["calciner_pressure_loss"] = calciner_pressure_loss
        parameters["convey_consumption"] = convey_consumption
        parameters["storage_carbonator_distance"] = self._storage_carbonator_distance
        parameters["T_amb"] = T_amb
        parameters["p_amb"] = p_amb
        parameters["T_calc"]= self._T_calc
        parameters["delta_T_pinch"]=self._delta_T_pinch
        parameters["cooling_eff"]=cooling_eff
        parameters["T_H2_in"] = parameters["T_amb"]
        parameters["mass_camix_in"] = self._mass_camix_in
        return parameters

    def evalVars(self, Vars):  # 目标函数
        with concurrent.futures.ProcessPoolExecutor(max_workers=self._max_map_executor) as map_executor_pool:
            futures=[]
            objs=[]
            constraints=[]
            case_num=Vars.shape[0] #获取变量Vars行数
            # map
            for i in np.arange(0,case_num,1): #遍历每一行（1代表步长为1）
                inputs={}
                inputs["T_camix_calc_in"] = Vars[i,0]
                inputs["T_H2_calc_in"] = Vars[i,1]
                inputs["mole_H2_in"] = Vars[i,2]
                future = map_executor_pool.submit(self._calcs.solve, inputs)
                futures.append(future)
            # reduce
            for _, future in enumerate(futures):
                results=future.result()
                # objective function
                obj = results["eff_calcside"] #目标函数
                objs.append(obj)
                #constrainst
                c0 = 0-results["hot_utility"]

                constraints.append([c0])
            f=np.reshape(objs,(-1,1)) # 计算目标函数值矩阵
            CV=np.array(constraints) # 构建违反约束程度矩阵
            return f, CV

    def solve(self,inputs):
        results=self._calcs.solve(inputs)
        return results

    def opt(self, inputs):
        results=self._calcs.calciner(inputs)
        return results["We_calc"]


class CarbProblem(object):  
    def __init__(self,carbonator_parameters):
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

class BraytonProblem(ea.Problem):  # 继承Problem父类
    def __init__(self,brayton_parameters):
        name = 'BraytonProblem'  # 初始化name（函数名称，可以随意设置）
        self._T_carb = brayton_parameters["T_carb"]
        self._p_carb = brayton_parameters["p_carb"]
        self._delta_T_HEX = brayton_parameters["delta_T_HEX"]
        self._HEX_loss_eff = brayton_parameters["HEX_loss_eff"]
        self._carbonator_thermal_loss=brayton_parameters["carbonator_thermal_loss"]
        self._p_bray_L = brayton_parameters["p_bray_L"]
        self._T_L = brayton_parameters["T_L"]
        self._Q = brayton_parameters["Q"]

        # initialize plant
        brayton_parameters=self._compose_brayton_parameters()
        self._brayton = Braytoncycle(brayton_parameters)
        # for concurrent worker
        self._max_map_executor=10
        M, maxormins, Dim, varTypes, lb, ub, lbin, ubin = self._compose_generic_algorithm_paramters()
        # 调用父类构造方法完成实例化
        ea.Problem.__init__(self, name, M, maxormins, Dim, varTypes, lb, ub, lbin, ubin)

    def _compose_generic_algorithm_paramters(self):
        ## generic algorithm parameters 
        M = 1  # 优化目标个数
        maxormins = [-1] * M  # 初始化maxormins（目标最小最大化标记列表，1：最小化该目标；-1：最大化该目标）
        Dim = 5  # 初始化Dim（决策变量维数）
        varTypes = [0] * Dim # 初始化varTypes（决策变量的类型，0：实数；1：整数）
        lb = [100,     #T_M
              20e6,    #p_H
              12e6,   #p_MH
              8e6,   #p_ML
              0]       #split ratio
        ub = [200,     #T_M
              30e6,    #p_H
              20e6,     #p_MH
              16e6,     #p_ML
              1]       #split ratio
        lbin = [0, 1, 0, 0, 1] # 决策变量下边界（0表示不包含该变量的下边界，1表示包含）
        ubin = [1, 1, 1, 1, 1] # 决策变量上边界（0表示不包含该变量的上边界，1表示包含）

        return M,maxormins,Dim,varTypes,lb,ub,lbin,ubin

    def _compose_brayton_parameters(self):
        parameters={}
        parameters["isentropic_eff_comp"] = isentropic_eff_comp
        parameters["isentropic_eff_turb"] = isentropic_eff_turb
        parameters["mechanical_eff"] = mechanical_eff
        parameters["delta_T_HEX"] = self._delta_T_HEX
        parameters["HEX_loss_eff"] =  self._HEX_loss_eff
        parameters["T_amb"]=T_amb 
        parameters["p_amb"] = p_amb
        parameters["p_bray_L"] = self._p_bray_L
        parameters["T_L"] = self._T_L
        parameters["carbonator_eff"] = 1-self._carbonator_thermal_loss
        parameters["T_carb"] = self._T_carb
        parameters["p_carb"] = self._p_carb
        parameters["Q"] = self._Q
        return parameters

    def evalVars(self, Vars):  # 目标函数
        with concurrent.futures.ProcessPoolExecutor(max_workers=self._max_map_executor) as map_executor_pool:
            futures=[]
            objs=[]
            constraints=[]
            case_num=Vars.shape[0] #获取变量Vars行数
            # map
            for i in np.arange(0,case_num,1): #遍历每一行（1代表步长为1）
                inputs={}
                inputs["T_M"] = Vars[i,0]
                inputs["p_bray_H"] = Vars[i,1]
                inputs["p_bray_MH"] = Vars[i,2]
                inputs["p_bray_ML"] = Vars[i,3]
                inputs["split_ratio"] = Vars[i,4]
                future = map_executor_pool.submit(self._brayton.solve, inputs)
                futures.append(future)
            # reduce
            for _, future in enumerate(futures):
                try:
                    results = future.result()
                    # objective function
                    obj = results["evaluation_indicators"]["exergy_efficiency"]  # 目标函数，热→电效率
                    objs.append(obj)
                    # constraints
                    c0 = results["Turbine_1"]["p_out"] - results["Turbine_1"]["p_in"]
                    c1 = results["Compressor_2"]["p_in"] - results["Compressor_2"]["p_out"]
                    c2 = results["low_heat_recovery"]["T_cold_out"] - results["low_heat_recovery"]["T_hot_in"] + results["delta_T_HEX"]
                    c3 = results["T_L"] - results["Compressor_2"]["T_out"]
                    c4 = 0-results["Heater_3"]["q"]
                    constraints.append([c0, c1, c2, c3, c4])
                except:
                    objs.append(0)  # 出错的决策变量组对应的目标函数值记为0
                    constraints.append([1, 1, 1, 1, 1])  # 出错的决策变量组对应的约束条件记为1
                    continue  # 跳过当前错误结果，继续下一个计算
            f=np.reshape(objs,(-1,1)) # 计算目标函数值矩阵
            CV=np.array(constraints) # 构建违反约束程度矩阵
            return f, CV

    def solve(self,inputs):
        results=self._brayton.solve(inputs)
        return results
    

if __name__ == '__main__':
    flue_gas_composition = dict()
    flue_gas_composition["co2"] = 0.1338
    flue_gas_composition["o2"] = 0.0384
    flue_gas_composition["n2"] = 0.6975
    parameters = dict()
    parameters["T_calc"] = 700
    parameters["cao_conversion"] = 0.4
    parameters["flue_gas_composition"] = flue_gas_composition
    parameters["storage_carbonator_distance"] = 100
    parameters["calciner_thermal_loss"] = 0.06
    parameters["delta_T_pinch"] = 15
    parameters["decarbonized_rate"] = 0.9
    parameters["mass_camix_in"] = 82.40969064062475

    calc = CalcProblem(parameters)