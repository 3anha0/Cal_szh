import math
import numpy as np
import CoolProp.CoolProp as CP
from scipy.interpolate import interp1d  

## construct cost indictor
construct_labour_cost_indictor=0.27
engineering_project_cost_indictor=0.18
TASC_multiplier=1.12
piping_integration_cost_indictor=0.03
M_cao = 56e-3  # kg/mol
M_caco3 = 100e-3  # kg/mol

class Cost_Estimator(object):
    def __init__(self) -> None:
        self._Eur2Dollars={2014:39.9116/30.3287,2018:35.3758/30.1162}
        self._Dollars2RMB={2020:6.901}
        self._CEPCIs={2001:394.3, 2005:468.2, 2007:525.4, 2009:521.9, 
                      2014:576.1, 2015:556.8, 2017:567.5, 2018:603.1, 2019:607.5, 
                      2020:596.2, 2021:708}
        self._target_year=2020
        
    def solve(self,design,energy_analysis_results,economic_inputs):
        ## construct costs
        construct_costs={}
        equipment_costs=self.calculate_equipment_costs(design,economic_inputs)
        construct_costs["equipment"]=equipment_costs
        construct_costs["installation"]=piping_integration_cost_indictor*equipment_costs["total"]
        construct_costs["labour"]=construct_labour_cost_indictor*(equipment_costs["total"]+construct_costs["installation"])
        construct_costs["engineering&project"]=engineering_project_cost_indictor*(equipment_costs["total"]+construct_costs["installation"])
        construct_costs["total as-spent"]=TASC_multiplier*(equipment_costs["total"]+construct_costs["installation"]+
            construct_costs["labour"]+construct_costs["engineering&project"])
        # total_cost = 1.12*(1+0.27+0.18)*(1+0.03)*equipment_cost = 1.67272*equipment_cost   
        # CaL侧设备共花费 110.91634139086376 百万元   CaL_total: 185.53198257132564 百万元 

        ## operational costs
        operation_costs={}
        make_up_limestone_percentage=design["calc"]["make-up_limestone_percentage"]
        operation_costs["make-up_limestone"]=design["carb"]["mole_cao_in"]*M_caco3*make_up_limestone_percentage \
                                            *economic_inputs["operation_hours"]*3.6*economic_inputs["limestone_price"]/1e6
        #operation_costs["make-up_limestone"]=0
        operation_costs["limestone_renew"] = design["carb"]["mole_cao_in"]*M_caco3*3600/1000*economic_inputs["limestone_price"]\
                                             *economic_inputs["CaCO3_storage_duration_hours"]*economic_inputs["limestone_renew_times"]/1e6
        operation_costs["CH4_supply"] = design["calc"]["mass_CH4_in"]*economic_inputs["CH4_price"]*economic_inputs["operation_hours"]*3600/1e6
        operation_costs["labour"]=economic_inputs["operation_labour_cost_indictor"]*construct_costs["total as-spent"]
        operation_costs["maintain"]=economic_inputs["maintain_cost_indictor"]*construct_costs["total as-spent"]
        operation_costs["electricity"]=economic_inputs["elec_price"]*(energy_analysis_results["E_input"])/1000* \
            economic_inputs["operation_hours"]/1e6
        operation_costs["total as-spent"]=operation_costs["labour"]+operation_costs["maintain"]+operation_costs["electricity"]+\
                                          operation_costs["make-up_limestone"]+operation_costs["CH4_supply"]+operation_costs["limestone_renew"]
  
        ## compose results
        investment_costs={}
        investment_costs["construction"]=construct_costs
        investment_costs["operation"]=operation_costs
    
        return investment_costs

    def calculate_equipment_costs(self,design,economic_inputs):
        equipment_costs={}
        equipment_costs.update(self.calculate_calciner_costs(design["calc"],economic_inputs))
        equipment_costs.update(self.calculate_carbonator_costs(design["carb"]))
        equipment_costs.update(self.calculate_brayton_costs1(design["brayton"]))
        equipment_costs["total"]=np.sum(list(equipment_costs.values()))
        return equipment_costs

    def calculate_carbonator_costs(self,carb_design):
        invCosts={}
        # # carbonator
        # # if the reaction heat is recovered at the carbonator wall
        Qcarb=carb_design["Q_carbonation"]
        invCosts["carb"]=self._cost_fluidized_bed_carbonator2(Qcarb)

        #v_flue_gas=carb_design["vol_rate_flue_gas"]
        #invCosts["carb"]=self._cost_entrained_flow_carbonator(v_flue_gas)
        
        # Flue gas fan 
        PFF=carb_design["flue_gas_fan_power"]
        invCosts["flue_gas_fan"]=self._cost_fan(PFF)
        # Heat tranfer network
        AHENCarb=carb_design["total_HEN_area"]
        pHENCarb=carb_design["p_carb"]
        invCosts["HENCarb"]=self._cost_HEN(AHENCarb,pHENCarb)

        # TODO: solid conveying system
        return invCosts


    def calculate_calciner_costs(self,calc_design,economic_inputs):
        invCosts={}
        # Calciner
        Qcalc=calc_design["We_calc"]
        #invCosts["calc"]=self._cost_rotary_kiln_calciner(Qcalc)*economic_inputs["calciner_cost_factor"]
        invCosts["calc"]=self._cost_fluidized_bed_calciner(Qcalc)*economic_inputs["calciner_cost_factor"]

        # H2 fan
        PF=calc_design["CH4_fan_power"]
        invCosts["CH4_fan"]=self._cost_fan(PF)
 
        # Heat tranfer network
        AHENCalc=calc_design["total_HEN_area"]
        pHENCalc=calc_design["p_calc"]
        invCosts["HENCalc"]=self._cost_HEN(AHENCalc,pHENCalc)

        # TODO: solid conveying system
        return invCosts
    
    def calculate_brayton_costs(self, brayton_design):
        invCosts={}

        # Heater 吸热器
        UA_heater1 = brayton_design["UA"]["Heater_1"]
        UA_heater2 = brayton_design["UA"]["Heater_2"]
        UA_waste_heater = brayton_design["UA"]["Waste_Heater"]
        invCosts["Brayton_heater1"]=self._cost_heater(UA_heater1)
        invCosts["Brayton_heater2"]=self._cost_heater(UA_heater2)
        invCosts["Brayton_waste_heater"]=self._cost_heater(UA_waste_heater)

        # recuperator 
        UA_High_heat_recovery = brayton_design["UA"]["high_heat_recovery"]
        UA_Low_heat_recovery = brayton_design["UA"]["low_heat_recovery"]
        invCosts["Brayton_high_heat_recovery"]=self._cost_recuperator(UA_High_heat_recovery)
        invCosts["Brayton_low_heat_recovery"]=self._cost_recuperator(UA_Low_heat_recovery)

        # compressor
        W_comp1 = brayton_design["W"]["Compressor_1"]
        W_comp2 = brayton_design["W"]["Compressor_2"]
        W_comp3 = brayton_design["W"]["Compressor_3"]
        invCosts["Brayton_compressor1"]=self._cost_compressor3(W_comp1)
        invCosts["Brayton_compressor2"]=self._cost_compressor3(W_comp2)
        invCosts["Brayton_compressor3"]=self._cost_compressor3(W_comp3)

        # turbine
        W_turb1 = brayton_design["W"]["Turbine_1"]
        W_turb2 = brayton_design["W"]["Turbine_2"]
        invCosts["Brayton_turbine1"]=self._cost_turbine3(W_turb1)
        invCosts["Brayton_turbine2"]=self._cost_turbine3(W_turb2)

        # generator
        P_generator = brayton_design["W"]["Generator"]
        invCosts["Brayton_generator"]=self._cost_generator(P_generator)

        # cooler
        Q_cooler = brayton_design["W"]["Cooler"]
        Q_intercooler = brayton_design["W"]["Intercooler"]
        invCosts["Brayton_cooler"]=self._cost_cooler(Q_cooler)
        invCosts["Brayton_intercooler"]=self._cost_cooler(Q_intercooler)

        return invCosts
    
    def calculate_brayton_costs1(self, brayton_design):
        invCosts={}

        # Heater 吸热器
        f_T_heater1 = 1+5.4e-5*math.pow((brayton_design["Heater_1"]["T_out"]-550),2)
        f_T_heater2 = 1+5.4e-5*math.pow((brayton_design["Heater_2"]["T_out"]-550),2)
        Q_heater1 = brayton_design["W"]["Heater_1"]
        Q_heater2 = brayton_design["W"]["Heater_2"]
        Q_waste_heater = brayton_design["W"]["Waste_Heater"]
        UA_heater1 = brayton_design["UA"]["Heater_1"]
        UA_heater2 = brayton_design["UA"]["Heater_2"]
        UA_waste_heater = brayton_design["UA"]["Waste_Heater"]
        #invCosts["Brayton_heater1"]=self._cost_heater1(Q_heater1,f_T_heater1)
        #invCosts["Brayton_heater2"]=self._cost_heater1(Q_heater2,f_T_heater2)
        invCosts["Brayton_heater1"]=self._cost_heater(UA_heater1)
        invCosts["Brayton_heater2"]=self._cost_heater(UA_heater2)
        invCosts["Brayton_waste_heater"]=self._cost_heater(UA_waste_heater)
        
        # recuperator 
        if brayton_design["high_heat_recovery"]["T_hot_in"]<550 :
            f_T_recup_h = 1
        else : 
            f_T_recup_h = 1+0.02141*(brayton_design["high_heat_recovery"]["T_hot_in"]-550)
        if brayton_design["low_heat_recovery"]["T_hot_in"]<550 :
            f_T_recup_l = 1
        else : 
            f_T_recup_l = 1+0.02141*(brayton_design["low_heat_recovery"]["T_hot_in"]-550)
        UA_High_heat_recovery = brayton_design["UA"]["high_heat_recovery"]
        UA_Low_heat_recovery = brayton_design["UA"]["low_heat_recovery"]
        UA_waste_heater = brayton_design["UA"]["Waste_Heater"]
        invCosts["Brayton_high_heat_recovery"]=self._cost_recuperator1(UA_High_heat_recovery,f_T_recup_h)
        invCosts["Brayton_low_heat_recovery"]=self._cost_recuperator1(UA_Low_heat_recovery,f_T_recup_l)
        #invCosts["Brayton_waste_heater"]=self._cost_recuperator1(UA_waste_heater,1)

        # compressor
        W_comp1 = brayton_design["W"]["Compressor_1"]
        W_comp2 = brayton_design["W"]["Compressor_2"]
        W_comp3 = brayton_design["W"]["Compressor_3"]
        invCosts["Brayton_compressor1"]=self._cost_compressor4(W_comp1)
        invCosts["Brayton_compressor2"]=self._cost_compressor4(W_comp2)
        invCosts["Brayton_compressor3"]=self._cost_compressor4(W_comp3)

        # turbine
        f_T_turbine1 = 1+1.106e-4*math.pow((brayton_design["Turbine_1"]["T_in"]-550),2)
        f_T_turbine2 = 1+1.106e-4*math.pow((brayton_design["Turbine_2"]["T_in"]-550),2)
        W_turb1 = brayton_design["W"]["Turbine_1"]
        W_turb2 = brayton_design["W"]["Turbine_2"]
        invCosts["Brayton_turbine1"]=self._cost_turbine4(W_turb1,f_T_turbine1)
        invCosts["Brayton_turbine2"]=self._cost_turbine4(W_turb2,f_T_turbine2)

        # generator
        P_generator = brayton_design["W"]["Generator"]
        invCosts["Brayton_generator"]=self._cost_generator1(P_generator)

        # cooler
        Q_cooler = brayton_design["W"]["Cooler"]
        Q_intercooler = brayton_design["W"]["Intercooler"]
        invCosts["Brayton_cooler"]=self._cost_cooler(Q_cooler)
        invCosts["Brayton_intercooler"]=self._cost_cooler(Q_intercooler)

        return invCosts
    
    def _cost_entrained_flow_carbonator(self,Vi):   #夹带流碳化器
        #reference: https://doi.org/10.1016/j.ijggc.2019.01.005, https://doi.org/10.1016/j.rser.2019.109252
        #the referred Year: 2014
        #the given Money unit: EUR 
        #Vi unit: m3/s
        year=2014
        EF_Dollars=85.9*1e-3*math.pow(Vi,0.5)*self._Eur2Dollars[year] #unit Dollars
        EF=self._convert_to_RMB_in_target_year(EF_Dollars,year)
        return EF

    def _cost_fluidized_bed_carbonator1(self,Qc):   #流化床碳化器1
        #reference:https://doi.org/10.1016/j.ijggc.2019.01.005
        #the referred year: 2014
        #the given Money unit: EUR
        #Qc unit: W
        year=2014
        FC_Dollars=(0.217*math.pow(Qc/1e6,0.65)+3.83)*self._Eur2Dollars[year]  #unit M$
        FC=self._convert_to_RMB_in_target_year(FC_Dollars,year)
        return FC
    
    def _cost_fluidized_bed_carbonator2(self,Qc):   #流化床碳化器2
        #reference:https://doi.org/10.1016/j.ecmx.2020.100039
        #the referred year: 2018
        #the given Money unit: Dollar
        #Qc unit: W
        year=2018
        FC_Dollars=19594*math.pow(Qc/1000,0.5)/1e6  #unit M$
        FC=self._convert_to_RMB_in_target_year(FC_Dollars,year)
        return FC
    
    def _cost_fluidized_bed_carbonator3(self,Qc):   #流化床碳化器3
        #reference:https://doi.org/10.1016/j.energy.2021.122466
        #the referred year: 2014
        #the given Money unit: Dollar
        #Qc unit: W
        year=2014
        FC_Dollars=(0.2882*Qc/1e6+5.0874)  #unit M$
        FC=self._convert_to_RMB_in_target_year(FC_Dollars,year)
        return FC
    
    def _cost_oxy_cfb_calciner(self,Qc):
        #reference:https://doi.org/10.1016/j.ecmx.2020.100039
        #the referred year: 2018
        #the given Money unit: EUR
        #Qc unit: W
        year=2018
        HC_Dollars=13140*math.pow(Qc/1000,0.67)*self._Eur2Dollars[year]/1e6  #unit M$
        HC=self._convert_to_RMB_in_target_year(HC_Dollars,year)
        return HC
    
    def _cost_rotary_kiln_calciner(self,Qc):
        #reference: https://doi.org/10.1016/j.ecmx.2020.100039
        #the referred year: 2018
        #the given Money unit: Dollar
        #Qc unit: W
        year=2018
        HC_Dollars=533394*math.pow(Qc/1000/293,0.48)/1e6  #unit M$
        HC=self._convert_to_RMB_in_target_year(HC_Dollars,year)
        return HC

    def _cost_fluidized_bed_calciner(self,Qc):
        #reference: https://doi.org/10.1016/j.energy.2021.122466
        #the referred year: 2014
        #the given Money unit: Dollar
        #Qc unit: W
        year=2014
        HC_Dollars=0.2564*math.pow(Qc/1e6,0.65)  #unit M$
        HC=self._convert_to_RMB_in_target_year(HC_Dollars,year)
        return HC
    
    def _cost_fan(self,Pi):
        #reference:https://doi.org/10.1016/j.jclepro.2019.02.049
        #the referred year: 2018
        #the given Money unit: EUR
        #Pi unit: W
        year=2018
        CF_Dollars=103193*math.pow(Pi/445/1000,0.67)*self._Eur2Dollars[year]/1e6  #unit M$ 
        CF=self._convert_to_RMB_in_target_year(CF_Dollars,year)
        return CF

    def _cost_HEN(self,At,p):
        #reference:https://doi.org/10.1016/j.jclepro.2019.02.049
        #the referred year: 2018
        #the given Money unit: EUR
        #Ai unit: m2,p: Pa
        year=2018
        p=p/1e5  # bar
        CHEN_Dollars=2546.9*math.pow(At,0.67)*math.pow(p,0.28)*self._Eur2Dollars[year]/1e6  #unit M$ 
        CHEN=self._convert_to_RMB_in_target_year(CHEN_Dollars,year)
        return CHEN
    
    def _cost_heater(self,UA):
        #reference:ASME 2017 
        #the given Money unit: Dollar
        year = 2017
        x = np.array([5000, 30000, 100000, 300000, 1000000])  
        y = np.array([1.9, 1.3, 1.1, 1.0, 1.0])  

        log_x = np.log10(x)  
        linear_interp = interp1d(log_x, y, fill_value='extrapolate')  # 创建线性插值函数 

        log_UA = np.log10(UA)  
        cost_per_UA = linear_interp(log_UA)          # $
        cost_heater_dollars = cost_per_UA*UA/1e6     # unit M$ 
        CH = self._convert_to_RMB_in_target_year(cost_heater_dollars,year)
        return CH
    
    def _cost_heater1(self,Q,f):
        #reference:ASME 2019
        #the given Money unit: Dollar
        #the referred year: 2017
        year = 2017
        Q = Q
        f = f
        cost_recuperator_dollars = 632900*math.pow(Q/1e6,0.6)*f/1e6     # unit M$ 
        CH = self._convert_to_RMB_in_target_year(cost_recuperator_dollars,year) 
        return CH

    def _cost_recuperator(self,UA):
        #reference:ASME 2017 
        #the given Money unit: Dollar
        year = 2017
        x = np.array([5000, 30000, 100000, 300000, 1000000])  
        y = np.array([6.3, 1.4, 1.3, 1.1, 1.0])  

        log_x = np.log10(x)  
        linear_interp = interp1d(log_x, y, fill_value='extrapolate')  # 创建线性插值函数 

        log_UA = np.log10(UA)  
        cost_per_UA = linear_interp(log_UA)          # $
        cost_recuperator_dollars = cost_per_UA*UA/1e6     # unit M$ 
        CR = self._convert_to_RMB_in_target_year(cost_recuperator_dollars,year) 
        return CR
    
    def _cost_recuperator1(self,UA,f):
        #reference:ASME 2019
        #the given Money unit: Dollar
        #the referred year: 2017
        year = 2017
        cost_recuperator_dollars = 49.45*math.pow(UA,0.7544)*f/1e6     # unit M$ 
        CR = self._convert_to_RMB_in_target_year(cost_recuperator_dollars,year) 
        return CR
    
    def _cost_compressor1(self, isentropic_eff, p_in, p_out, T_in, T_out, mass_flow):
        #reference:https://doi.org/10.1016/j.jclepro.2019.02.049
        #the referred year: 2018
        #the given Money unit: EUR
        year = 2018
        m_co2 = mass_flow
        D_air_in = CP.PropsSI('D', 'P', p_in, 'T', T_in+273.15, 'air')  #密度
        D_CO2_in = CP.PropsSI('D', 'P', p_in, 'T', T_in+273.15, 'CO2')
        m_air_equivalent = m_co2*D_air_in/D_CO2_in    #等效空气流量
        D_CO2_out = CP.PropsSI('D', 'P', p_out, 'T', T_out+273.15, 'CO2')
        D_air_out_eq = m_air_equivalent/m_co2*D_CO2_out
        p_air_out_eq = CP.PropsSI('P', 'D', D_air_out_eq, 'T', T_out+273.15, 'air')  #等效出口空气压力
        cost_compressor_Dollars = m_air_equivalent*(47.1/(1-isentropic_eff))*(p_air_out_eq/p_in)*math.log(p_air_out_eq/p_in)*self._Eur2Dollars[year]/1e6
        cost_compressor = self._convert_to_RMB_in_target_year(cost_compressor_Dollars,year)
        return cost_compressor
    
    def _cost_compressor2(self, W):
        #reference:https://doi.org/10.1016/j.ecmx.2020.100039
        #the referred year: 2018
        #the given Money unit: Dollar
        year = 2018
        cost_compressor_Dollars = 7331*math.pow(W/1000,0.7865)/1e6  #unit M$ 
        cost_compressor = self._convert_to_RMB_in_target_year(cost_compressor_Dollars,year)
        return cost_compressor
    
    def _cost_compressor3(self, W):
        #reference:ASME 2017 
        #the referred year: 2017
        #the given Money unit: Dollar
        year = 2017
        cost_compressor_Dollars = 6898*math.pow(W/1000,0.7865)/1e6  #unit M$ 
        cost_compressor = self._convert_to_RMB_in_target_year(cost_compressor_Dollars,year)
        return cost_compressor
    
    def _cost_compressor4(self, W):
        #reference:ASME 2019
        #the given Money unit: Dollar
        #the referred year: 2017
        year = 2017
        cost_compressor_Dollars = 1230000*math.pow(W/1e6,0.3992)/1e6  #unit M$ 
        cost_compressor = self._convert_to_RMB_in_target_year(cost_compressor_Dollars,year)
        return cost_compressor
    
    def _cost_turbine1(self, isentropic_eff, p_in, p_out, T_in, T_out, mass_flow):
        #reference:https://doi.org/10.1016/j.jclepro.2019.02.049
        #the referred year: 2018
        #the given Money unit: EUR
        year = 2018
        m_co2 = mass_flow
        D_air_in = CP.PropsSI('D', 'P', p_in, 'T', T_in+273.15, 'air')  #密度
        D_CO2_in = CP.PropsSI('D', 'P', p_in, 'T', T_in+273.15, 'CO2')
        m_air_equivalent = m_co2*D_air_in/D_CO2_in    #等效空气流量
        D_CO2_out = CP.PropsSI('D', 'P', p_out, 'T', T_out+273.15, 'CO2')
        D_air_out_eq = m_air_equivalent/m_co2*D_CO2_out
        p_air_out_eq = CP.PropsSI('P', 'D', D_air_out_eq, 'T', T_out+273.15, 'air')  #等效出口空气压力
        cost_turbine_Dollars = m_air_equivalent*(392.2/(1-isentropic_eff))*(p_in/p_air_out_eq)*math.log(p_in/p_air_out_eq)*\
                               (1+math.exp(0.036*(T_in+273.15)-65.66))*self._Eur2Dollars[year]/1e6
        cost_turbine = self._convert_to_RMB_in_target_year(cost_turbine_Dollars,year)
        return cost_turbine
    
    def _cost_turbine2(self, W):
        #reference:https://doi.org/10.1016/j.ecmx.2020.100039
        #the referred year: 2018
        #the given Money unit: Dollar
        year = 2018
        cost_turbine_Dollars = 8279*math.pow(W/1000,0.6842)/1e6  #unit M$ 
        cost_turbine = self._convert_to_RMB_in_target_year(cost_turbine_Dollars,year)
        return cost_turbine
    
    def _cost_turbine3(self, W):
        #reference:ASME 2017 
        #the referred year: 2017
        #the given Money unit: Dollar
        year = 2017
        cost_turbine_Dollars = 7790*math.pow(W/1000,0.6842)/1e6  #unit M$ 
        cost_turbine = self._convert_to_RMB_in_target_year(cost_turbine_Dollars,year)
        return cost_turbine
    
    def _cost_turbine4(self, W,f):
        #reference:ASME 2019
        #the given Money unit: Dollar
        #the referred year: 2017
        year = 2017
        cost_turbine_Dollars = 182600*math.pow(W/1e6,0.5561)*f/1e6  #unit M$ 
        cost_turbine = self._convert_to_RMB_in_target_year(cost_turbine_Dollars,year)
        return cost_turbine
    
    def _cost_generator(self, P):
        #reference:https://doi.org/10.1016/j.jclepro.2019.02.049
        #the referred year: 2018
        #the given Money unit: EUR
        #P unit： W
        year = 2018
        P = P/1000   #kW
        cost_generator_Dollars = 84.5*math.pow(P,0.95)*self._Eur2Dollars[year]/1e6
        cost_generator = self._convert_to_RMB_in_target_year(cost_generator_Dollars,year)
        return cost_generator
    
    def _cost_generator1(self, P):
        #reference:ASME 2019
        #the given Money unit: Dollar
        #the referred year: 2017
        year = 2017
        cost_generator_Dollars = 108900*math.pow(P/1e6,0.5463)/1e6
        cost_generator = self._convert_to_RMB_in_target_year(cost_generator_Dollars,year)
        return cost_generator
    
    def _cost_cooler(self, Q):
        #reference:https://doi.org/10.1016/j.jclepro.2019.02.049
        #the referred year: 2018
        #the given Money unit: EUR
        #Q unit： W
        year = 2018
        Q = Q/1000   #kW
        cost_cooler_Dollars = 32.3*Q*self._Eur2Dollars[year]/1e6
        cost_cooler = self._convert_to_RMB_in_target_year(cost_cooler_Dollars,year)
        return cost_cooler
    
    def _convert_to_RMB_in_target_year(self,cost_dollars,given_year):
        cost_RMB=cost_dollars/self._CEPCIs[given_year]*self._CEPCIs[self._target_year]*self._Dollars2RMB[self._target_year]
        return cost_RMB 

    
if __name__ == '__main__':
    isentropic_eff = 0.88
    p_in = 8000000.564116555
    p_out = 30e6
    T_in = 32
    T_out = 70.09606836130547
    mass_flow = 2.7319050127834514
    a = Cost_Estimator()
    cost_compressor = a._cost_compressor1(isentropic_eff, p_in, p_out, T_in, T_out, mass_flow)
    print(cost_compressor)
    


