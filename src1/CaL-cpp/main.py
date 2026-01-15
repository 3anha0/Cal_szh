import os 
import pandas as pd
from pyBoilerProblem import BoProblem
import geatpy as ea
import numpy as np
import shutil

if __name__ == '__main__':
    # 实例化问题对象
    T_combustion = 1900 # ℃
    flue_gas_composition = dict()
    flue_gas_composition["co2"] = 0.1327
    flue_gas_composition["n2"] = 0.7737
    flue_gas_composition["o2"] = 0.018
    flue_gas_composition["h2o"] = 0.0641
    flue_gas_composition["co"] = 0.005
    p_flue_gas = 101325 #pa
    p_water_supply = 190e5 #pa
    T_water_supply = 251
    m_water_supply = 334 #kg/s
    p_water_reheat_in = 38e5
    T_water_reheat_in = 334
    m_water_reheat_total = 300

    all_boiler_results={}
    all_best_variables={}
    convergence_plots_folder="./convergence_plots"
    #folders=[convergence_plots_folder]
    #检查文件夹是否存在。如果不存在，则创建该文件夹。如果文件夹已经存在，则删除该文件夹及其所有内容，然后再次创建该文件夹
    if not os.path.exists(convergence_plots_folder):
        os.mkdir(convergence_plots_folder)
    else:
        shutil.rmtree(convergence_plots_folder)
        os.mkdir(convergence_plots_folder)

    parameters = dict()
    parameters["T_combustion"] = T_combustion
    parameters["flue_gas_composition"] = flue_gas_composition
    parameters["p_flue_gas"] = p_flue_gas
    parameters["p_water_supply"] = p_water_supply
    parameters["T_water_supply"] = T_water_supply
    parameters["m_water_supply"] = m_water_supply
    parameters["p_water_reheat_in"] = p_water_reheat_in
    parameters["T_water_reheat_in"] = T_water_reheat_in
    parameters["m_water_reheat_total"] = m_water_reheat_total

    problem = BoProblem(parameters)

    algorithm = ea.soea_DE_currentToBest_1_bin_templet(problem,   #差分进化DE/current-to-best/1/bin算法模板
                                ea.Population(Encoding='RI', NIND=30), #它的取值范围一般在[5D，10D]之间（D为每个个体的维度）。
                                MAXGEN=100,  # 最大进化代数。
                                logTras=1, #,  # 表示每隔多少代记录一次日志信息，0表示不记录。
                                trappedValue=1e-6,  # 单目标优化陷入停滞的判断阈值。
                                maxTrappedCount=60)  # # 进化停滞计数器最大上限值。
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
    all_best_variables = best_vars[0]
    print(f"all_best_variables: {all_best_variables}")

    # copy the trace plot to folder
    shutil.copyfile("./Trace Plot.svg",f"{convergence_plots_folder}/trace_plot.svg")

    # solve the plant status with the best choice
    inputs = {}
    inputs["reheat_proportion"] = best_vars[0,0]
    inputs["HXA_sh_h"] = best_vars[0,1]
    inputs["HXA_rh"] = best_vars[0,2]

    boiler_results = problem._boiler.solve(inputs)
    print(f"boiler results: {boiler_results}")

    #df_boiler_results=pd.DataFrame(boiler_results).T # .T表转置
    #df_boiler_results.to_csv("boiler_results.csv")

    #df_best_variables = pd.DataFrame(all_best_variables, index=["reheat_proportion","HXA_sh_h","HXA_rh"]).T
    #df_best_variables.to_csv("best_variables.csv")
    print("Succeed to output the results")