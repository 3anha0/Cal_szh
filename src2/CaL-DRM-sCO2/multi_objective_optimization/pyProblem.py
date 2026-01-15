import copy
import numpy as np
import geatpy as ea
from scipy import optimize
from scipy.interpolate import interp1d  
import concurrent.futures
from pyCaL import CalcinerSide, CarbonatorSide, Braytoncycle
from pyCostEstimator import Cost_Estimator
from pyEconomicAnalyzer import economic_analyzer
from CarbSolve import Carbsolve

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


class Myproblem(ea.Problem):
    def __init__(self, cal_parameters, brayton_parameters, economic_parameters):
        name = 'SystemProblem'  # 初始化name（函数名称，可以随意设置）
        # plant variables
        # CaL_calciner
        self._cal_parameters = cal_parameters
        self._T_calc = cal_parameters["T_calc"]
        self._flue_gas_composition = cal_parameters["flue_gas_composition"]
        self._decarbonized_rate = cal_parameters["decarbonized_rate"]
        self._storage_calciner_distance = cal_parameters["storage_reactor_distance"]
        self._calciner_thermal_loss = cal_parameters["calciner_thermal_loss"]
        self._delta_T_pinch = cal_parameters["delta_T_pinch"]
        self._calciner_capacity_factor = cal_parameters["calciner_capacity_factor"]
        self._CaCO3_storage_duration_hours = cal_parameters["CaCO3_storage_duration_hours"]
        #CaL_carbonator
        self._T_carb = cal_parameters["T_carb"]
        self._T_flue_gas = cal_parameters["T_flue_gas"]
        self._storage_carbonator_distance = cal_parameters["storage_reactor_distance"]
        self._carbonator_thermal_loss = cal_parameters["carbonator_thermal_loss"]
        self._Q_carb = cal_parameters["Q_carb"]
        #Brayton
        self._delta_T_HEX = brayton_parameters["delta_T_HEX"]
        self._HEX_loss_eff = brayton_parameters["HEX_loss_eff"]
        self._p_bray_L = brayton_parameters["p_bray_L"]
        self._T_L = brayton_parameters["T_L"]
        self._T_M = brayton_parameters["T_industrial_waste_heat"]
        self._m_flue_gas = 10*self._Q_carb/1e6
        #economic
        self._economic = economic_parameters

        # initialize plant
        calciner_parameters=self._compose_calciner_parameters()
        self._calciner=CalcinerSide(calciner_parameters)
        brayton_parameters=self._compose_brayton_parameters()
        self._brayton = Braytoncycle(brayton_parameters)

        # for concurrent worker
        self._max_map_executor=16
        M, maxormins, Dim, varTypes, lb, ub, lbin, ubin = self._compose_generic_algorithm_paramters()
        # 调用父类构造方法完成实例化
        ea.Problem.__init__(self, name, M, maxormins, Dim, varTypes, lb, ub, lbin, ubin)

    def _compose_calciner_parameters(self):
        parameters={}
        parameters["flue_gas_composition"] = self._flue_gas_composition
        parameters["decarbonized_rate"] = self._decarbonized_rate
        parameters["isentropic_eff_fan"] = isentropic_eff_fan
        parameters["mechanical_eff"] = mechanical_eff
        parameters["calciner_eff"] = 1-self._calciner_thermal_loss
        parameters["CH4_pressure_loss_ratio"] = flue_gas_pressure_loss_ratio
        parameters["CH4_out_pressure_loss_ratio"] = decarbon_flue_gas_pressure_loss_ratio
        parameters["calciner_pressure_loss"] = calciner_pressure_loss
        parameters["convey_consumption"] = convey_consumption
        parameters["storage_carbonator_distance"] = self._storage_carbonator_distance
        parameters["T_amb"] = T_amb
        parameters["p_amb"] = p_amb
        parameters["T_calc"]= self._T_calc
        parameters["delta_T_pinch"]=self._delta_T_pinch
        parameters["cooling_eff"]=cooling_eff
        parameters["T_CH4_in"] = parameters["T_amb"]
        parameters["calciner_capacity_factor"] = self._calciner_capacity_factor
        parameters["CaCO3_storage_duration_hours"] = self._CaCO3_storage_duration_hours
        return parameters
    
    def _compose_brayton_parameters(self):
        parameters={}
        parameters["flue_gas_composition"] = self._flue_gas_composition
        parameters["decarbonized_rate"] = self._decarbonized_rate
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
        parameters["Q"] = self._Q_carb/(1-self._carbonator_thermal_loss)
        parameters["T_industrial_waste_heat"] = self._T_M
        parameters["m_flue_gas"] = self._m_flue_gas
        return parameters

    def _compose_generic_algorithm_paramters(self):
        ## generic algorithm parameters 
        M = 2  # 优化目标个数
        maxormins = [-1, 1]   # 初始化maxormins（目标最小最大化标记列表，1：最小化该目标；-1：最大化该目标）
        Dim = 5  # 初始化Dim（决策变量维数）
        varTypes = [0] * Dim # 初始化varTypes（决策变量的类型，0：实数；1：整数）
        lb = [
              0.1,     #cao conversion
              20e6,    #p_H
              10e6,    #p_MH
              8e6,      #p_ML
              0
              ]      
        ub = [
              0.7,    #cao conversion
              30e6,    #p_H
              18e6,    #p_MH
              15e6,    #p_ML
              1        #split_ratio
              ]    
        lbin = [1, 1, 0, 0, 0] # 决策变量下边界（0表示不包含该变量的下边界，1表示包含）
        ubin = [1, 1, 1, 1, 1] # 决策变量上边界（0表示不包含该变量的上边界，1表示包含）

        return M,maxormins,Dim,varTypes,lb,ub,lbin,ubin
    
    def aimFunc(self, pop): # 目标函数
        with concurrent.futures.ProcessPoolExecutor(max_workers=self._max_map_executor) as map_executor_pool:
            futures=[]
            objs=[]
            constraints=[]
            Vars = pop.Phen # 得到决策变量矩阵
            case_num=len(Vars) # 获取变量pop行数
            # map
            for i in np.arange(0,case_num,1): #遍历每一行（1代表步长为1）
                inputs={}
                inputs["cao_conversion"] = Vars[i,0]
                inputs["p_bray_H"] = Vars[i,1]
                inputs["p_bray_MH"] = Vars[i,2]
                inputs["p_bray_ML"] = Vars[i,3]
                inputs["split_ratio"] = Vars[i,4]
                flue_gas_rate_s=0
                flue_gas_rate_e=500
                vol_rate_flue_gas = optimize.brentq(self._solve_carb_side,flue_gas_rate_s,flue_gas_rate_e,
                            args=(self._Q_carb, self._cal_parameters,inputs),rtol=1e-5)
                carb_parameters = copy.deepcopy(self._cal_parameters)
                carb_parameters["vol_rate_flue_gas"]=vol_rate_flue_gas
                carb_solve=Carbsolve(carb_parameters)
                carbonator_future = map_executor_pool.submit(carb_solve.solve, inputs)  
                carbonator_result = carbonator_future.result() 
                inputs["mass_camix"]=carbonator_result["m_camix_out"]*self._calciner_capacity_factor
                inputs["p_carb"]=carbonator_result["p_carb"]
                calciner_future = map_executor_pool.submit(self._calciner.solve, inputs)  
                brayton_future = map_executor_pool.submit(self._brayton.solve, inputs)
                futures.append((carbonator_future, calciner_future, brayton_future))  
            # reduce
            for _, (carbonator_future, calciner_future, brayton_future) in enumerate(futures):
                try:
                    carbonator_result = carbonator_future.result()   # 获取carbonator的结果  
                    calciner_result = calciner_future.result()       # 获取calciner的结果  
                    brayton_result = brayton_future.result()         # 获取brayton的结果
                    results = {}
                    plant_results = {  
                    "carb": carbonator_result,  
                    "calc": calciner_result,  
                    "brayton": brayton_result  
                    } 
                    results["plant"] = plant_results
                    analysis_results=self.analyze(plant_results,self._economic)
                    results["metrics"]=analysis_results
                    compare=economic_analyzer(self._economic)
                    results["comparision"]=compare.analyze(results)
                    # objective function
                    obj = [results["metrics"]["energy"]["round_trip_ex_eff"], results["comparision"]["LCOE"]]  # 目标函数，能量效率、LCOE
                    objs.append(obj)
                    # constraints  (<=0)
                    c0 = results["plant"]["brayton"]["Turbine_1"]["p_out"] - results["plant"]["brayton"]["Turbine_1"]["p_in"]
                    c1 = results["plant"]["brayton"]["Compressor_2"]["p_in"] - results["plant"]["brayton"]["Compressor_2"]["p_out"]
                    c2 = results["plant"]["brayton"]["low_heat_recovery"]["T_cold_out"] - \
                         results["plant"]["brayton"]["low_heat_recovery"]["T_hot_in"] + results["plant"]["brayton"]["delta_T_HEX"]
                    c3 = results["plant"]["brayton"]["T_L"] - results["plant"]["brayton"]["Compressor_2"]["T_out"]
                    c4 = 0-results["plant"]["brayton"]["Waste_Heater"]["q"]
                    c5 = results["plant"]["brayton"]["Waste_heat_recovery"]["T_in"] - results["plant"]["brayton"]["Waste_heat_recovery"]["T_flue_gas_out"]
                    constraints.append([c0, c1, c2, c3, c4, c5])
                except Exception as e:
                    print(f"An error occurred:{e}")
                    objs.append([0,0])  # 出错的决策变量组对应的目标函数值记为0
                    constraints.append([1, 1, 1, 1, 1, 1])  # 出错的决策变量组对应的约束条件记为1
                    continue  # 跳过当前错误结果，继续下一个计算
            
            # 采用可行性法则处理约束
            pop.CV = np.array(constraints) # 构建违反约束程度矩阵
            # 把求得的目标函数值赋值给种群pop的ObjV
            pop.ObjV = np.array(objs)

    def calReferObjV(self): # 计算全局最优解
        with concurrent.futures.ProcessPoolExecutor(max_workers=self._max_map_executor) as map_executor_pool:
            futures=[]
            objs=[]
            N = 1000 # 欲得到1000个真实前沿点
            x1 = np.linspace(0.1, 0.7, N)
            x2 = np.linspace(20e6, 30e6, N)
            x3 = np.linspace(12e6, 18e6, N)
            x4 = np.linspace(8e6, 15e6, N)
            x5 = np.linspace(0, 1, N)
            # map
            for i in np.arange(0,N,1): #遍历每一行（1代表步长为1）
                inputs={}
                inputs["cao_conversion"] = x1[i]
                inputs["p_bray_H"] = x2[i]
                inputs["p_bray_MH"] = x3[i]
                inputs["p_bray_ML"] = x4[i]
                inputs["split_ratio"] = x5[i]
                flue_gas_rate_s=0
                flue_gas_rate_e=500
                vol_rate_flue_gas = optimize.brentq(self._solve_carb_side,flue_gas_rate_s,flue_gas_rate_e,
                            args=(self._Q_carb, self._cal_parameters,inputs),rtol=1e-5)
                carb_parameters = copy.deepcopy(self._cal_parameters)
                carb_parameters["vol_rate_flue_gas"]=vol_rate_flue_gas
                carb_solve=Carbsolve(carb_parameters)
                carbonator_future = map_executor_pool.submit(carb_solve.solve, inputs)  
                carbonator_result = carbonator_future.result() 
                inputs["mass_camix"]=carbonator_result["m_camix_out"]*self._calciner_capacity_factor
                inputs["p_carb"]=carbonator_result["p_carb"]
                calciner_future = map_executor_pool.submit(self._calciner.solve, inputs)  
                brayton_future = map_executor_pool.submit(self._brayton.solve, inputs)
                futures.append((carbonator_future, calciner_future, brayton_future))  
            # reduce
            for _, (carbonator_future, calciner_future, brayton_future) in enumerate(futures):
                try:
                    carbonator_result = carbonator_future.result()   # 获取carbonator的结果  
                    calciner_result = calciner_future.result()       # 获取calciner的结果  
                    brayton_result = brayton_future.result()         # 获取brayton的结果
                    results = {}
                    plant_results = {  
                    "carb": carbonator_result,  
                    "calc": calciner_result,  
                    "brayton": brayton_result  
                    } 
                    results["plant"] = plant_results
                    analysis_results=self.analyze(plant_results,self._economic)
                    results["metrics"]=analysis_results
                    compare=economic_analyzer(self._economic)
                    results["comparision"]=compare.analyze(results)
                    # objective function
                    obj = [results["metrics"]["energy"]["round_trip_ex_eff"], results["comparision"]["LCOE"]]  # 目标函数，能量效率、LCOE
                    objs.append(obj)
                except:
                    objs.append([0,0])  # 出错的决策变量组对应的目标函数值记为0
                    continue  # 跳过当前错误结果，继续下一个计算

        return np.array(objs)

    def solve_calciner(self,inputs):
        results=self._calciner.solve(inputs)
        return results
    
    def solve_brayton(self,inputs):
        results=self._brayton.solve(inputs)
        return results
    
    def analyze(self,plant_results,economic_inputs):
        results={}
        results["energy"]=self.analyze_energy_metric(plant_results)
        economic_inputs["limestone_price"] =  self.limestone_price(plant_results["calc"]["cao_conversion"])
        results["economic"]=self.analyze_economic_metric(plant_results,results["energy"],economic_inputs)
        return results

    def analyze_economic_metric(self,plant_results,energy_analysis_results,economic_inputs):
        cost_estimator=Cost_Estimator()
        invCosts=cost_estimator.solve(plant_results,energy_analysis_results,economic_inputs)
        return invCosts
    
    def analyze_energy_metric(self,results):
        analysis_results={}
        calciner_capacity_factor=results["calc"]["calciner_capacity_factor"]
        # thermal storage rate
        #CaL
        analysis_results["cao_conversion"] = results["calc"]["cao_conversion"]
        analysis_results["make-up_persentage"] = results["calc"]["make-up_limestone_percentage"]
        analysis_results["E_calc"] = results["calc"]["We_calc"]/calciner_capacity_factor
        analysis_results["calc_auxiliary_power"] = results["calc"]["calc_auxiliary_power"]/calciner_capacity_factor
        analysis_results["carb_auxiliary_power"] = results["carb"]["carb_auxiliary_power"]
        analysis_results["total_auxiliary_power"]= analysis_results["calc_auxiliary_power"] + analysis_results["carb_auxiliary_power"]
        total_power = analysis_results["E_calc"]+analysis_results["total_auxiliary_power"]
        total_power_CaCO3 = results["calc"]["We_calc_CaCO3"]+analysis_results["total_auxiliary_power"]
        analysis_results["E_input"]=total_power
        analysis_results["E_input_CaCO3"] = total_power_CaCO3
        analysis_results["Q_heat"]=results["carb"]["Q_heat"]
        T_carb = results["carb"]["T_carb"]+273.15
        T_amb = 20+273.15
        analysis_results["charging_En_output"] = analysis_results["Q_heat"]+results["calc"]["En_chem_H2"]+results["calc"]["En_chem_CO"] 
        analysis_results["charging_En_input"] = analysis_results["E_input"]+results["calc"]["En_chem_CH4"]
        analysis_results["charging_En_eff"] = analysis_results["charging_En_output"]/analysis_results["charging_En_input"]  #储能过程能量效率
        analysis_results["charging_Ex_output"] = analysis_results["Q_heat"]*(1-T_amb/T_carb) + results["calc"]["Ex_chem_H2"] + results["calc"]["Ex_chem_CO"]
        analysis_results["charging_Ex_intput"] = analysis_results["E_input"] + results["calc"]["Ex_chem_CH4"]
        analysis_results["charging_Ex_eff"] = analysis_results["charging_Ex_output"]/analysis_results["charging_Ex_intput"]  #储能过程火用效率

        #brayton
        analysis_results["discharging_En_eff"] = results["brayton"]["evaluation_indicators"]["energy_efficiency"] #释能过程能量效率
        analysis_results["discharging_Ex_eff"] = results["brayton"]["evaluation_indicators"]["brayton_eff"]  #释能过程火用效率
        analysis_results["E_output"] = results["brayton"]["evaluation_indicators"]["power"]
        analysis_results["Q_waste_heat"] = results["brayton"]["Waste_heat_recovery"]["Q"]
        analysis_results["Ex_Q_waste_heat"] = results["brayton"]["evaluation_indicators"]["Ex_Q_Waste_Heater"]
        analysis_results["round_trip_elec_eff"] =  analysis_results["E_output"]/analysis_results["E_input"] #电能往返效率
        analysis_results["round_trip_en_eff"] =  (analysis_results["E_output"]+results["calc"]["En_chem_H2"]+results["calc"]["En_chem_CO"])/  \
                                                 (total_power+analysis_results["Q_waste_heat"]+results["calc"]["En_chem_CH4"])  #能量效率
        analysis_results["round_trip_ex_eff"] =  (analysis_results["E_output"]+results["calc"]["Ex_chem_H2"]+results["calc"]["Ex_chem_CO"])/   \
                                                 (total_power+analysis_results["Ex_Q_waste_heat"]+results["calc"]["Ex_chem_CH4"])   #火用效率
        analysis_results["CO2_capture_capacity"] = total_power/1e6/results["carb"]["m_co2_capture"]  #MJ/kg
        return analysis_results
    
    def limestone_price(self,cao_conversion):
        # 指数函数拟合
        def exponential_func(x, a, b):  
            return a * np.exp(b * x)  
        # 数据点  
        x_data = np.array([0,0.1,0.2325, 0.5])  
        y_data = np.array([0,70,160, 1500])  

        # 获得指数拟合函数的参数  
        params, _ = optimize.curve_fit(exponential_func, x_data, y_data)  
        a, b = params  
        limestone_price = exponential_func(cao_conversion, a, b)  
        return limestone_price 

    def _solve_carb_side(self, vol_rate_flue_gas, Q, other_parameters,inputs):
        carb_parameters = copy.deepcopy(other_parameters)
        carb_parameters["vol_rate_flue_gas"]=vol_rate_flue_gas
        carb_prb=Carbsolve(carb_parameters)
        carb_results=carb_prb.solve(inputs)
        Q_heat = carb_results["Q_heat"]
        error = Q_heat- Q
        return error
    

