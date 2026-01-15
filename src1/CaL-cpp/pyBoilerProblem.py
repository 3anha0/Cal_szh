import geatpy as ea
import numpy as np
import concurrent.futures
from pyBoiler import Boiler

# global parameters
T_amb = 25  #℃
p_amb = 101325 # pa
T_water_superheat = 538
coal_air_ratio = 11.307
ash_fraction = 0.104
HTC = 850 

class BoProblem(ea.Problem):
    def __init__(self, boiler_parameters):
        name = 'BoProblem'  # 初始化name（函数名称，可以随意设置）

        ##  boiler variabels
        self._T_combustion = boiler_parameters["T_combustion"]
        self._flue_gas_composition = boiler_parameters["flue_gas_composition"]
        self._p_flue_gas = boiler_parameters["p_flue_gas"]
        self._p_water_supply = boiler_parameters["p_water_supply"]
        self._T_water_supply = boiler_parameters["T_water_supply"]
        self._m_water_supply = boiler_parameters["m_water_supply"]
        self._p_water_reheat_in = boiler_parameters["p_water_reheat_in"]
        self._m_water_reheat_total =boiler_parameters["m_water_reheat_total"]
        self._T_water_reheat_in = boiler_parameters["T_water_reheat_in"]
        self._p_stream_exhaust = boiler_parameters["p_stream_exhaust"]

        # initialize plant
        boiler_parameters = self._compose_boiler_parameters()
        self._boiler = Boiler(boiler_parameters)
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
        lb = [0.4,   # reheat_proportion 锅炉再热比例
              self._boiler._HXA_sh_h,   # HXA_sh_h  高过面积
              250]  # HXA_rh  再热器面积
        ub = [1,   # reheat_proportion 锅炉再热比例
              600, # HXA_sh_h  高过面积
              self._boiler._HXA_rh]   
        lbin = [1, 1, 1] # 决策变量下边界（0表示不包含该变量的下边界，1表示包含）
        ubin = [1, 1, 1] # 决策变量上边界（0表示不包含该变量的上边界，1表示包含）

        return M,maxormins,Dim,varTypes,lb,ub,lbin,ubin

    def _compose_boiler_parameters(self):
        parameters = {}
        parameters["flue_gas_composition"] = self._flue_gas_composition
        parameters["p_flue_gas"] = self._p_flue_gas
        parameters["T_amb"] = T_amb
        parameters["p_amb"] = p_amb
        parameters["T_water_superheat"] = T_water_superheat
        parameters["coal_air_ratio"] = coal_air_ratio
        parameters["ash_fraction"] = ash_fraction
        parameters["HTC_EHS"] = HTC
        parameters["HTC_SH_H"] = HTC
        parameters["HTC_RH"] = HTC
        parameters["HTC_SH_L"] = HTC
        parameters["HTC_ECO"] = HTC
        parameters["HTC_AH"] = HTC
        parameters["T_combustion"] = self._T_combustion
        parameters["p_water_supply"] = self._p_water_supply
        parameters["T_water_supply"] = self._T_water_supply
        parameters["m_water_supply"] = self._m_water_supply
        parameters["p_water_reheat_in"] = self._p_water_reheat_in
        parameters["m_water_reheat_total"] = self._m_water_reheat_total
        parameters["T_water_reheat_in"] = self._T_water_reheat_in
        parameters["p_stream_exhaust"] = self._p_stream_exhaust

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
                inputs["reheat_proportion"] = Vars[i,0]
                inputs["HXA_sh_h"] = Vars[i,1]
                inputs["HXA_rh"] = Vars[i,2]
                future = map_executor_pool.submit(self._boiler.solve, inputs)
                futures.append(future)
            # reduce
            for _, future in enumerate(futures):
                results=future.result()
                # objective function
                obj = results["m_coal_decrease_rate"] #目标函数，减煤比
                objs.append(obj)
                #constrainst
                c0 = 537.5 - results["T_w4"]  
                c1 = results["T_w4"] - 538.5  # 过热蒸汽温度 
                c2 = 130 - results["T_fg6"]  
                c3 = results["T_fg6"] - 145  # 排烟温度约束s
                c4 = results["T_fg3"] - self._boiler._boiler_standard_results["T_fg3"]   # 壁温约束  T_fg3 不超过标况温度
                c5 = 0.95 - results["q_w2"]   #水冷壁出口蒸汽干度
                constraints.append([c0,c1,c2,c3,c4,c5])
            f=np.reshape(objs,(-1,1)) # 计算目标函数值矩阵
            CV=np.array(constraints) # 构建违反约束程度矩阵
            return f, CV

    def solve(self,inputs):
        results=self._boiler.solve(inputs)
        return results
